/*!
    A speaker's voice set up as asked and a score sounded on it: the one way a reading (vtl-say) and a probe of the body
    (parting.rs) build the engine -- the body and its folds (setup.rs `lay_body`), the passive core on it (`vocalwind`) at
    the steps its physics asks or more, its loss law as the name asks (`acoustics=vocalwind` or `vocalfork`; else 2.4's own
    network), and its larynx (`larynx_asked`). A document is performed on it by performed.rs. */
use super::constants::{AUDIO_SAMPLING_RATE_HZ, LUNGS_GREATEST_KPA};
use crate::constants::DPA_PER_KPA;
use super::gestural::{Curves, GesturalScore};
use super::masses::bilateral::Bilateral;
use super::masses::exposure::{Exposure, Softening};
use super::masses::longitudinal::CoverMemory;
use super::passive::{PassiveModel, Trace};
use super::setup::{self, Larynx, Masses};
use super::speaker::Speaker;
use super::synth::{self, Synthesizer, NUM_CHUNK_SAMPLES};
use super::tds::{Solver, TdsModel};
use super::tract::VocalTract;
use crate::segments::said_of;
use crate::technique::FoldSite;
use musebots_registry::arithmetic::{HALF, PAIR};

/// How many frames ahead a rendering's workers make the tract's (live.rs `render_v24_jittered`).
const FRAMES_AHEAD: usize = 8;

include!(concat!(env!("OUT_DIR"), "/registry-rendered.rs"));

/**
    A speaker's voice as asked. `core`: the passive core built on the body and the steps a sample its physics asks, none
    where 2.4's own network sounds it; `oversampling`: the steps asked; `workers`: the threads that make a rendering's tract
    ahead of its acoustics. `open_muscles` holds the reader's limit of adduction for breathy singing,
    on the same pitches and registers as the body's measured muscles. */
#[derive(Clone)]
pub struct Voice {
    pub technique: crate::technique::Gestures,
    pub open_muscles: Option<super::masses::Muscles>,
    #[cfg_attr(not(feature = "espeak"), expect(dead_code, reason = "the reader of documents alone lays a focus"))]
    pub(crate) focus_switches: Option<Vec<String>>,
    pub speaker: Speaker,
    pub masses: Masses,
    pub larynx: Larynx,
    pub core: Option<(PassiveModel, usize)>,
    pub oversampling: usize,
    pub solver: Solver,
    pub workers: usize,
}

/// A setting's value among `args`, the last given: a setting given again holds over the one before it.
pub fn asked<'a>(args: &'a [String], key: &str) -> Option<&'a str> {
    args.iter().rev().find_map(|a| a.strip_prefix(key)?.strip_prefix('='))
}

/// A number asked for: none is assumed.
pub fn number(args: &[String], key: &str) -> Result<f64, String> {
    let given = asked(args, key).ok_or_else(|| format!("{key}= is asked for (none is assumed)"))?;
    given.parse().map_err(|_| format!("{key}={given}: not a number"))
}

/// Contact work, fibre history and resting volume carried between phrases of the same body.
#[derive(Clone, Debug, Default)]
pub struct History {
    dose_erg_cm3: Option<f64>,
    slit_strain: [f64; PAIR],
    cover: Option<CoverMemory>,
    breath: Option<(f64, f64)>,
}

impl History {
    pub fn dose(&self) -> Option<f64> {
        self.dose_erg_cm3
    }
}

impl Voice {
    /**
        The speaker of `file` set up as `args` ask: `mended`, `oversampling` and `workers` asked for, `solver` 2.4's order
        (`envelope`) or the tube's own (`tree`), the body's, folds', core's and larynx's settings as setup.rs reads them. */
    pub fn asked(file: &str, args: &[String]) -> Result<Voice, String> {
        Self::asked_with(file, args, |path| Speaker::read(path))
    }

    /** Apply the same setup to a speaker supplied by the caller, before
    any of these settings or changes to its anatomy have been made. */
    pub fn asked_with(file: &str, args: &[String], load: impl FnOnce(&str) -> Result<Speaker, String>) -> Result<Voice, String> {
        let solver = match asked(args, "solver") {
            None | Some("envelope") => Solver::Envelope,
            Some("tree") => Solver::Tree,
            Some(x) => return Err(format!("solver={x}: envelope (2.4's order) or tree (the tube's own)")),
        };
        let masses = setup::masses_asked(args)?;
        let mut speaker = load(file)?;
        let mended = number(args, "mended")? != 0.0;
        speaker.tract.mended = mended;
        speaker.glottis.mended = mended;
        setup::lay_body(&mut speaker, args, &masses, file)?;
        let larynx = setup::larynx_asked(args, masses.on)?;
        let mut core = PassiveModel::acoustics(args).map(|switches| setup::vocalwind(&speaker.tract, &speaker.glottis, TdsModel::new().options, &switches));
        speaker.tract.trial_geometry = Some(Default::default());
        let technique = crate::technique::Gestures::read(args)?;
        if technique.inhales() && (core.is_none() || !masses.exact) {
            return Err("inhalation needs VocalWind with the air and folds stepped together".into());
        }
        for i in technique.inlets().into_iter().flatten() {
            let site = i.model.site();
            if !(masses.exact && core.as_ref().is_some_and(|(m, _)| m.supports_slit(site))) {
                return Err(format!("{} folds require the sampled VocalWind solver with yielding walls and exact air-driven vocal folds", site.name()));
            }
        }
        if (technique.motion.intrinsic() || technique.laugh.intrinsic()) && !speaker.glottis.masses.as_ref().is_some_and(|m| {
            core.is_some() && m.exact && m.paced && m.measured.as_ref().is_some_and(|law| law.is_wedged())
        }) {
            return Err("intrinsic muscle activity requires VocalWind with the measured folds paced and stepped with the air".into());
        }
        let coupled = masses.exact && core.as_ref().is_some_and(|(model, _)| model.is_sampled());
        if let Some(text) = technique.breathing(asked(args, "respiration"), coupled) {
            let (model, _) = core.as_mut().filter(|_| masses.exact)
                .ok_or("respiration requires air and folds stepped together")?;
            model.respiratory_system(text)?;
        }
        if technique.motion.chest() && !core.as_ref().and_then(|(m, _)| m.respiration()).is_some_and(|r| r.partitioned()) {
            return Err("individual respiratory effort requires respiration=thorax".into());
        }
        let taper = asked(args, "posterior-taper").map(|v| {
            v.parse::<f64>().ok().filter(|t| (-1.0..=1.0).contains(t))
                .ok_or("posterior-taper needs a fraction between -1 and 1")
        }).transpose()?;
        let rear = asked(args, "posterior-jet").map(|v| {
            use super::glottis::{CHINK_LENGTH, LEAST_CHINK_LENGTH_CM, REST_LENGTH};
            let statics = &speaker.glottis.statics;
            if v == "triangle" { return Ok(statics[CHINK_LENGTH].x) }
            let fraction = v.parse::<f64>().ok().filter(|&f| f > 0. && f < 1.)
                .ok_or("posterior-jet needs triangle or the share of total glottal length strictly between zero and one")?;
            let length = speaker.glottis.masses.as_ref().and_then(|m| m.measured.as_ref())
                .map_or(statics[REST_LENGTH].x, |law| law.rest_length);
            let back = length * fraction / (1. - fraction);
            (back.is_finite() && back >= LEAST_CHINK_LENGTH_CM).then_some(back)
                .ok_or("posterior-jet gives an unreachable length")
        }).transpose()?;
        let material = asked(args, "contact-softening").map(Softening::read).transpose()?;
        let bilateral = asked(args, "bilateral").map(Bilateral::read).transpose()?;
        let cover = asked(args, "cover-memory").map(CoverMemory::read).transpose()?;
        let carried = asked(args, "contact-dose");
        let measuring = core.as_ref().is_some_and(|(c, _)| c.account.is_some());
        let meter = material.is_some() || carried.is_some() || measuring;
        if meter || bilateral.is_some() || taper.is_some() || rear.is_some() || cover.is_some() {
            let dose_erg_cm3 = if carried.is_some() { number(args, "contact-dose")? } else { 0.0 };
            if !dose_erg_cm3.is_finite() || dose_erg_cm3 < 0. {
                return Err("contact-dose needs a finite nonnegative work in erg/cm³".into());
            }
            if let Some(body) = speaker.glottis.masses.as_mut().filter(|m| {
                core.is_some() && m.exact && m.measured.as_ref().is_some_and(|law| law.is_wedged())
            }) {
                body.bilateral = bilateral.map(Box::new);
                body.posterior_taper = taper.unwrap_or_default();
                body.posterior_jet_cm = rear;
                body.cover_memory = cover.map(Box::new);
                if meter {
                    body.exposure = Some(Box::new(Exposure { material, dose_erg_cm3, ..Exposure::default() }));
                }
            } else if bilateral.is_some() {
                return Err("bilateral requires VocalWind stepping the measured section and air together".into());
            } else if cover.is_some() {
                return Err("cover-memory requires VocalWind stepping the measured section and air together".into());
            } else if rear.is_some() {
                return Err("posterior-jet requires VocalWind stepping the measured section and air together".into());
            } else if taper.is_some() {
                return Err("posterior-taper requires VocalWind stepping the measured section and air together".into());
            } else if material.is_some() || carried.is_some() {
                return Err("contact work requires VocalWind stepping the measured section and air together".into());
            }
        }
        let focus_switches = if technique.focuses() {
            Some(PassiveModel::acoustics(args).ok_or("overtone focus needs VocalWind acoustics")?)
        } else { None };
        Ok(Voice { speaker, masses, larynx, core, technique, focus_switches, open_muscles: None, oversampling: number(args, "oversampling")? as usize, solver, workers: number(args, "workers")? as usize })
    }

    /// The pitches the voice has: its glottis's pitch control's range, without its ceiling where the passive core plays it.
    pub fn pitches(&self) -> (f64, f64) {
        synth::pitches(&self.speaker.glottis, self.core.is_some())
    }

    /** The pressures the reader can ask of the breath and of each of its muscles, in dPa. Where the air moves the folds
    the lungs' own strength bounds them; 2.4's range is that of its folds' formula. */
    pub fn pressure_range(&self) -> (f64, f64) {
        let mut p = self.speaker.glottis.control[super::glottis::PRESSURE].clone();
        if self.core.is_some() {
            p.max = LUNGS_GREATEST_KPA * DPA_PER_KPA;
        }
        if self.core.as_ref().is_some_and(|(model, _)| model.respiration().is_some()) {
            (-p.max, p.max)
        } else if self.technique.inhales() {
            (-p.max, 0.)
        } else {
            (p.min, p.max)
        }
    }

    /// How many steps a sample its acoustics take.
    pub fn steps(&self) -> usize {
        self.core.as_ref().map_or(1, |(_, needed)| *needed).max(self.oversampling)
    }

    /// The voice with its mouth's own shapes alone, none of those a language laid on its body beside them (`segments::said_shape`).
    pub fn of_no_language(&self) -> Voice {
        let mut own = self.clone();
        own.speaker.tract.shapes.retain(|(name, _)| said_of(name).is_none());
        own
    }

    /// A score's curves, its larynx's own law laid on them.
    pub fn curves(&self, tract: &VocalTract, score: &GesturalScore) -> Curves {
        let mut curves = score.curves(tract, &self.speaker.glottis);
        self.larynx.lay_on_score(&mut curves, score, &self.speaker.glottis);
        curves
    }

    /**
        A score's curves sounded on a copy of the voice, on `tract` -- the speaker's, with whatever shapes the reading has
        laid on it -- each step's record kept in `trace`: the sound at 48 kHz from the score's start, as the record in memory
        is, how far the engine is behind it dropped from both, and the synthesizer as it stands at the end. */
    pub fn sound(&self, tract: &VocalTract, score: &GesturalScore, curves: &Curves, trace: Trace) -> (Vec<f64>, Synthesizer) {
        self.sound_trial(tract, score, curves, trace, None)
    }

    /// A held-vowel trial can supply a place to keep its first geometry.
    pub(crate) fn sound_trial(&self, tract: &VocalTract, score: &GesturalScore, curves: &Curves, trace: Trace, trial: Option<&std::sync::OnceLock<crate::live::TrialGeometry>>) -> (Vec<f64>, Synthesizer) {
        self.sound_using(tract, score, curves, trace, crate::live::Rendering { trial, singing: None }, None)
    }

    /** A reading's next phrase. Keep the previous tissue exposure and lung volume. Acoustic
    waves and the folds' motion start afresh for this phrase, and it lasts until it has died away. */
    pub fn sound_next(&self, tract: &VocalTract, score: &GesturalScore, curves: &Curves, trace: Trace, history: &mut History) -> (Vec<f64>, Synthesizer) {
        self.sound_using(tract, score, curves, trace, crate::live::Rendering::default(), Some(history))
    }

    pub(super) fn sound_using(&self, tract: &VocalTract, score: &GesturalScore, curves: &Curves, trace: Trace, rendering: crate::live::Rendering<'_>, reading: Option<&mut History>) -> (Vec<f64>, Synthesizer) {
        let mut fresh = History::default();
        let rings = reading.is_some();
        let history = reading.unwrap_or(&mut fresh);
        let frames = score.frames_of(curves);
        let mut synth = Synthesizer::new(self.speaker.glottis.clone(), TdsModel::new());
        if let (Some(dose), Some(meter)) = (history.dose(), synth.glottis.masses.as_mut().and_then(|m| m.exposure.as_mut())) {
            meter.dose_erg_cm3 = dose;
        }
        if let (Some(was), Some(current)) = (&history.cover, synth.glottis.masses.as_mut().and_then(|m| m.cover_memory.as_mut())) {
            current.continue_from(was);
        }
        if let Some((model, _)) = &self.core {
            let mut own = model.clone();
            own.trace = trace;
            if let Some(held) = history.breath {
                own.continue_breath(held);
            }
            own.noise.inhaling = self.technique.inhales();
            synth.stepper.inlets = self.technique.inlets();
            for &i in synth.stepper.inlets.iter().flatten() {
                let site = i.model.site();
                own.lay_slit(i.frequency(&frames), i.depth, i.model, self.technique.layer(i), self.technique.covers[site as usize]);
                own.continue_shear(site, history.slit_strain[site as usize]);
            }
            synth.use_vocalfork(own);
            if self.pressure_range().0 < 0.0 {
                synth.glottis.control[super::glottis::PRESSURE].min = f64::NEG_INFINITY;
            }
        } else {
            synth.tds_trace = trace.tds_log();
        }
        synth.set_oversampling(self.steps());
        synth.tds.options.solver = self.solver;
        self.larynx.give(&mut synth);
        let late = synth.latency_samples().round() as usize;
        let tract = self.technique.motion.sounding(tract);
        let mut audio = crate::live::render_v24_trial(&tract, &mut synth, &frames, self.workers, FRAMES_AHEAD, self.larynx.jitter, rendering);
        if let Some(last) = frames.last().filter(|_| rings) {
            ring_down(&mut synth, &tract, last, &mut audio);
        }
        audio.drain(..late.min(audio.len()));
        let behind = synth.behind_steps().round() as usize;
        if let Some(passive) = synth.passive.as_mut() {
            passive.trace.behind(behind);
            for site in FoldSite::BOTH {
                if let Some(s) = passive.slit_shear(site).filter(|s| s.limit.is_some()) {
                    history.slit_strain[site as usize] = s.largest_strain;
                }
            }
            history.breath = passive.respiration().map(|r| r.posture());
        }
        history.dose_erg_cm3 = synth.glottis.masses.as_ref().and_then(|m| m.exposure.as_ref()).map(|m| m.dose_erg_cm3);
        history.cover = synth.glottis.masses.as_ref().and_then(|m| m.cover_memory.as_deref()).cloned();
        (audio, synth)
    }
}

/** The last posture held, its lungs let go, until what was sounded rounds to nothing in a rendered file, half its smallest
    step -- a loud phrase's breath is longer going than a soft one's -- and no longer than any render's tail. */
fn ring_down(synth: &mut Synthesizer, tract: &VocalTract, (shape, glottis): &(Vec<f64>, Vec<f64>), audio: &mut Vec<f64>) {
    let mut held = tract.clone();
    held.calculate(shape);
    let mut resting = glottis.clone();
    resting[super::glottis::PRESSURE] = 0.;
    let samples = |seconds: f64| (seconds * f64::from(AUDIO_SAMPLING_RATE_HZ)) as usize;
    let most = audio.len() + samples(LONGEST_TAIL_S);
    while audio.len() < most && audio[audio.len().saturating_sub(samples(ENDS_S))..].iter().any(|x| x.abs() > HALF * SILENT) {
        let from = audio.len();
        audio.resize(from + NUM_CHUNK_SAMPLES, 0.);
        synth.add_tract(&mut held, shape, &resting, &mut audio[from..]);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::v24::glottis::PRESSURE;

    /** A reading that ends with breath still in it is let go: it dies away, well before the longest tail there is. */
    #[test]
    fn a_reading_that_ends_under_breath_dies_away() {
        let Some(speaker) = crate::parting::tests::jd2() else { return };
        let mut tract = speaker.tract.clone();
        let last = (tract.shape("a").unwrap().to_vec(), speaker.glottis.shape("modal").unwrap().to_vec());
        assert!(last.1[PRESSURE] > 0., "a modal voice under no breath");
        let mut synth = Synthesizer::new(speaker.glottis.clone(), TdsModel::new());
        let mut audio = vec![0.; AUDIO_SAMPLING_RATE_HZ as usize / NUM_CHUNK_SAMPLES * PAIR];
        audio.chunks_mut(NUM_CHUNK_SAMPLES).for_each(|chunk| synth.add_tract(&mut tract, &last.0, &last.1, chunk));
        let spoken = audio.len();
        ring_down(&mut synth, &tract, &last, &mut audio);
        let rung_s = (audio.len() - spoken) as f64 / f64::from(AUDIO_SAMPLING_RATE_HZ);
        assert!((ENDS_S..HALF * LONGEST_TAIL_S).contains(&rung_s), "it rang for {rung_s} s");
    }
}
