/*!
    A speaker's voice set up as asked and a score sounded on it: the one way a reading (vtl-say) and a probe of the body
    (parting.rs) build the engine -- the body and its folds (setup.rs `lay_body`), the passive core on it (`vocalwind`) at
    the steps its physics asks or more, its loss law as the name asks (`acoustics=vocalwind` or `vocalfork`; else 2.4's own
    network), and its larynx (`larynx_asked`). A document is performed on it by performed.rs. */
use super::gestural::{Curves, GesturalScore};
use super::passive::{PassiveModel, Trace};
use super::setup::{self, Larynx, Masses};
use super::speaker::Speaker;
use super::synth::{self, Synthesizer};
use super::tds::{Solver, TdsModel};
use super::tract::VocalTract;
use crate::segments::said_of;

/// How many frames ahead a rendering's workers make the tract's (live.rs `render_v24_jittered`).
const FRAMES_AHEAD: usize = 8;

/**
    A speaker's voice as asked. `core`: the passive core built on the body and the steps a sample its physics asks, none
    where 2.4's own network sounds it; `oversampling`: the steps asked; `workers`: the threads that make a rendering's tract
    ahead of its acoustics. */
#[derive(Clone)]
pub struct Voice {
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

impl Voice {
    /**
        The speaker of `file` set up as `args` ask: `mended`, `oversampling` and `workers` asked for, `solver` 2.4's order
        (`envelope`) or the tube's own (`tree`), the body's, folds', core's and larynx's settings as setup.rs reads them. */
    pub fn asked(file: &str, args: &[String]) -> Result<Voice, String> {
        let solver = match asked(args, "solver") {
            None | Some("envelope") => Solver::Envelope,
            Some("tree") => Solver::Tree,
            Some(x) => return Err(format!("solver={x}: envelope (2.4's order) or tree (the tube's own)")),
        };
        let masses = setup::masses_asked(args)?;
        let mut speaker = Speaker::read(file)?;
        let mended = number(args, "mended")? != 0.0;
        speaker.tract.mended = mended;
        speaker.glottis.mended = mended;
        setup::lay_body(&mut speaker, args, &masses, file)?;
        let larynx = setup::larynx_asked(args, masses.on)?;
        let core = PassiveModel::acoustics(args).map(|switches| setup::vocalwind(&speaker.tract, &speaker.glottis, TdsModel::new().options, &switches));
        speaker.tract.trial_geometry = Some(Default::default());
        Ok(Voice { speaker, masses, larynx, core, oversampling: number(args, "oversampling")? as usize, solver, workers: number(args, "workers")? as usize })
    }

    /// The pitches the voice has: its glottis's pitch control's range, without its ceiling where the passive core plays it.
    pub fn pitches(&self) -> (f64, f64) {
        synth::pitches(&self.speaker.glottis, self.core.is_some())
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
        let frames = score.frames_of(curves);
        let mut synth = Synthesizer::new(self.speaker.glottis.clone(), TdsModel::new());
        if let Some((model, _)) = &self.core {
            let mut own = model.clone();
            own.trace = trace;
            synth.use_vocalfork(own);
        }
        synth.set_oversampling(self.steps());
        synth.tds.options.solver = self.solver;
        self.larynx.give(&mut synth);
        let late = synth.latency_samples().round() as usize;
        let mut audio = crate::live::render_v24_trial(tract, &mut synth, &frames, self.workers, FRAMES_AHEAD, self.larynx.jitter, trial);
        audio.drain(..late.min(audio.len()));
        let behind = synth.behind_steps().round() as usize;
        if let Some(passive) = synth.passive.as_mut() {
            passive.trace.behind(behind);
        }
        (audio, synth)
    }
}
