/*!
    A document performed on a speaker's voice (voice.rs), its folds and its breath laid by what its body answers
    (parting.rs): the one way a reading is sounded, by the reader (vtl-say) and beside a recording of it (vtl-speech). */
use super::constants::AUDIO_SAMPLING_RATE_HZ;
use super::gestural::{Curves, GesturalScore, CURVE_SAMPLING_RATE};
use super::glottis::{FREQUENCY, REGISTER, REST_F0};
use super::passive::{Breath, Trace};
use super::segments::Laid;
use super::swings::{self, Swung};
use super::tract::VocalTract;
use super::voice::{self, Voice};
use crate::blend::{self, Voices};
use crate::gestural::{f0_hz, F0, LUNG_PRESSURE, MIN_GESTURE_DURATION_S};
use crate::measures::Segment;
use crate::parting::{self, Returns};
use crate::postures::Unspoken;
use crate::ssml::{Reading, Settings};
use crate::{airstreams, f0_targets, fold_law, made, muscles};
use musebots_registry::arithmetic::ZERO;

const MS_PER_S: f64 = 1000.0;

/// An utterance as a voice performs it: where its score begins on its reading's time line (s), its sounds on the score's own, that score, what the rules laid of them on it, and its curves.
pub struct Performed {
    pub origin_s: f64,
    pub sounds: Vec<Segment>,
    pub score: GesturalScore,
    pub laid: Laid,
    pub curves: Curves,
}

/** The actual score, curves and tract behind a recording. Keep these when
another medium needs the performance on the same clock. */
pub struct Saying {
    pub audio: Vec<f64>,
    pub report: String,
    pub tract: VocalTract,
    pub phrases: Vec<Performed>,
}

/** The measured speaker and the stream's pitch response. With an external
contour, the SSML level names are neutral and add no second contour. */
pub fn contour_options(mut settings: Vec<String>, speaking: &serde_json::Value, singing: &serde_json::Value, body: &str) -> Result<Vec<String>, String> {
    let flat = ["0"; crate::ssml::LEVELS].join(",");
    let base = speaking["baseHz"][body].as_f64().ok_or_else(|| format!("no speaking pitch for {body}"))?;
    let tau = singing["stream"]["f0TauS"].as_f64().ok_or("no stream pitch response")?;
    settings.extend([format!("base_hz={base}"), format!("f0_tau={tau}"), format!("pitch_levels={flat}"), format!("volume_levels={flat}"), "intonation=none".into()]);
    Ok(settings)
}

impl Performed {
    /// What the folds of each of its sounds did beside what they were to, by the record of its breath, `rate` of it a second.
    pub fn swung(&self, breath: &[Breath], rate: f64) -> Result<Vec<Swung>, String> {
        let hz = &self.curves.glottis[FREQUENCY];
        let at = |s: f64| hz[((s * CURVE_SAMPLING_RATE as f64) as usize).min(hz.len() - 1)];
        swings::swung(&self.sounds, &self.laid, breath, rate, at)
    }
}

impl Voice {
    /**
        The speaker of `file` set up as `args` ask, to read as they ask: where the air moves its folds, on the section its
        body's returns were read on where none is asked, its muscles as found for it (voices/voice-muscles.json) unless `muscles=`
        says others or `none`, each pitch given its folds as they sound it, and those returns given the reading
        (voices/voice-returns.json). */
    pub fn reader(file: &str, args: &[String]) -> Result<(Voice, Settings), String> {
        Self::reader_with(file, args, |path| super::speaker::Speaker::read(path))
    }

    /// `reader` with an existing speaker, as in `Voice::asked_with`.
    pub fn reader_with(file: &str, args: &[String], load: impl FnOnce(&str) -> Result<super::speaker::Speaker, String>) -> Result<(Voice, Settings), String> {
        let args = parting::File::open()?.spoken_on(args)?;
        let (mut voice, mut settings) = (Voice::asked_with(file, &args, load)?, Settings::asked(&args)?);
        if voice.masses.on {
            let voices = Voices::read(&blend::voices_file())?;
            let body = voices.body(file, &voice.speaker.root)?;
            if let Some(manner) = settings.manner.as_mut().filter(|m| m.pressure > 1.0) {
                let total: f64 = body.iter().map(|(_, w)| w).sum();
                for (id, w) in &body {
                    let speaker = voices.speakers.get(id).ok_or_else(|| format!("unknown speaker {id}"))?;
                    manner.effort_db += w / total * fold_law::loudness(&speaker.walls)?.rise_db(manner.pressure);
                }
            }
            let glottis = &mut voice.speaker.glottis;
            let returns = Returns::of(&body, glottis.statics[REST_F0].x)?;
            if let Some(m) = settings.manner.as_mut().filter(|m| m.whisper > 0.) {
                let by = crate::whisper::reference(&voices, &body, m.whisper_level, m.whisper_adduction)?;
                let pose = crate::whisper::Gesture::of(by, glottis, &returns, m.pressure, m.whisper_front)?;
                m.pressure *= pose.pressure.powf(m.whisper);
                m.whisper_pose = Some(pose);
            }
            if voice::asked(&args, muscles::ASKED).is_none() {
                voice.open_muscles = muscles::File::open()?.laid(&body, glottis)?.map(|found| found.opened(glottis.statics[REST_F0].x));
                if voice::asked(&args, "pitchhold") == Some("0") {
                    if let Some(folds) = glottis.masses.as_mut() {
                        folds.hold = None;
                    }
                }
            }
            let map = returns.pitch_map();
            if let Some(folds) = glottis.masses.as_mut().filter(|folds| folds.map.is_none()) {
                folds.map = Some(map);
            }
            settings.returns = Some(returns);
            settings.threshold_kpa = Some(fold_law::threshold_kpa()?);
        }
        voice.technique.prepare(&mut settings, voice.masses.on)?;
        Ok((voice, settings))
    }

    /**
        A reading's utterances performed on `tract`, the speaker's, given whatever shapes its sounds ask for and it has not
        (made.rs; what could not be made is warned of in the reading), its sounds leaning as the voice's table has them. Each score rings down for `tail_s` past its end, its
        lungs letting go and its pitch played on; its folds take its notes' register, and stand apart as those are breathy (`opening_cm`); its lungs press as
        loud as its vowels are to be, and as hard as its notes' pitches ask; its folds are parted and shut
        by its body's returns; its airstreams move; and its manner is laid last, on the curves. */
    pub fn perform(&self, reading: &mut Reading, settings: &Settings, tract: &mut VocalTract, tail_s: f64) -> Result<Vec<Performed>, String> {
        let (pitches, glottis) = (self.pitches(), &self.speaker.glottis);
        if let Some(table) = &settings.leans {
            let lasts: Vec<f64> = reading.phones.iter().map(|p| p.duration_s).collect();
            reading.lean(&table.leans(&reading.sounds(), &lasts));
        }
        let unmade = made::lay_for(tract, reading.phones.iter().map(|p| p.gesture()));
        reading.warnings.extend(unmade);
        let scores = reading.scores_v24(settings, tract, pitches)?;
        let unspoken = Unspoken::of(tract, reading.phones.iter().find_map(|p| p.pauses_by));
        let performed = |(origin_s, mut score, mut laid): (f64, GesturalScore, Laid)| -> Result<Performed, String> {
            let fries = settings.manner.as_ref().map(|manner| reading.fries(origin_s, manner)).unwrap_or_default();
            laid.creaky.extend(&fries);
            score.seq[LUNG_PRESSURE].let_go(tail_s);
            let (until, values) = (score.duration_s(), f0_targets::range(&score.seq[F0], pitches)?);
            f0_targets::run_on(&mut score.seq[F0].gestures, until, values);
            if let Some((start_s, _)) = self.technique.laughing().then(|| self.technique.laugh.interval(&reading.sounds_from(origin_s))).flatten() {
                laid.shut.retain(|s| (s.back_s - start_s).abs() > MIN_GESTURE_DURATION_S);
            }
            let mut curves = self.curves(tract, &score);
            lay_register(reading, origin_s, &mut curves);
            if let Some(returns) = &settings.returns {
                let pressed = |s: f64| reading.pressed(settings, origin_s + s);
                let pressure = |s: f64| settings.pressure() * pressed(s) * laid.risen(s);
                parting::press(&mut curves, &pressed);
                if let Some(apart) = reading.apart() {
                    parting::rest(&mut curves, &|s| apart(origin_s + s));
                }
                if !reading.notes.is_empty() {
                    parting::rest_at_note(&mut curves, |s, hz, register| {
                        let share = reading.breathy(MS_PER_S * (origin_s + s));
                        if share == ZERO { return ZERO }
                        share * self.opening_cm(hz, register).unwrap_or_else(|| returns.at(pressure(s)).breathy_cm())
                    });
                }
                let manner = settings.manner.as_ref();
                parting::lay_folds(&laid, returns, &pressure, &mut curves, (glottis, unspoken.as_ref()), manner.map_or(1., |m| m.voiced_gap), |curves| {
                    if let Some((pose, share)) = manner.and_then(|m| m.whisper_pose.map(|pose| (pose, m.whisper))) {
                        pose.lay(curves, &score.glottal_shape_weight("modal"), glottis, share);
                    }
                })?;
            }
            airstreams::lay(&laid.moved, &mut curves, tract);
            if let Some(manner) = &settings.manner {
                manner.lay_on_curves(&mut curves, &score.glottal_shape_weight("modal"), tract, glottis, &fries);
            }
            if self.core.as_ref().and_then(|(model, _)| model.respiration()).is_some_and(|r| r.partitioned()) {
                use super::glottis::{NUM_CONTROL_PARAMS, PRESSURE};
                use musebots_registry::arithmetic::TRIPLE;
                let n = curves.glottis[PRESSURE].len();
                curves.glottis.resize_with(NUM_CONTROL_PARAMS + TRIPLE, || vec![0.; n]);
            }
            let sounds = reading.sounds_from(origin_s);
            if let Some(m) = &settings.manner {
                crate::technique::Motion::clear_lips(&mut curves, tract, &sounds, m)?;
            }
            if !self.technique.techniques.is_empty() {
                let level_hz = |i: usize| reading.level_at(MS_PER_S * (origin_s + i as f64 / CURVE_SAMPLING_RATE as f64), settings).map(f0_hz);
                let frames = if self.technique.laughing() { curves.glottis[FREQUENCY].len() } else { 0 };
                let level_hz = (0..frames).map(level_hz).collect::<Result<Vec<f64>, _>>()?;
                let warnings = self.technique.lay(&mut curves, &level_hz, &score.glottal_shape_weight("modal"), glottis, tract, &sounds, self.focus_switches.as_deref())?;
                reading.warnings.extend(warnings);
            }
            let start = origin_s + reading.reach_s;
            let motion = self.technique.motion.timed(start, &sounds)?;
            motion.lay(&mut curves, start, tract, glottis, [pitches, self.pressure_range()], (self.core.as_ref().map(|(model, _)| model.strength), self.technique.inlets()))?;
            Ok(Performed { origin_s, sounds, score, laid, curves })
        };
        scores.into_iter().map(performed).collect()
    }

    /** When the singer is aiming for a note, on the local clock of
    this utterance. Spoken and partially pitched gestures still move
    the pitch command. They carry no requirement to correct a cycle
    against a musical target. Explicit pitchhold takes precedence. */
    pub fn pitch_control<'a>(&self, reading: &'a Reading, phrase: &Performed) -> impl Fn(f64) -> bool + 'a {
        let available = self.speaker.glottis.masses.as_ref().is_some_and(|m| m.hold.is_some());
        let always = self.masses.held;
        let origin = phrase.origin_s;
        let laughing = self.technique.laughing().then(|| self.technique.laugh.interval(&phrase.sounds)).flatten();
        move |at| available && (always || (reading.held_at(MS_PER_S * (origin + at)).is_some_and(|(_, share)| share == 1.)
            && !laughing.is_some_and(|(start, duration)| at >= start && at < start + duration)))
    }

    /** Sound a reading on its existing pitch contour. The first
    frame of a new sung passage takes up feedback from zero. Pass
    history to carry breath and tissue exposure between phrases. */
    pub fn sound_performed(&self, tract: &VocalTract, reading: &Reading, phrase: &Performed, trace: Trace, history: Option<&mut voice::History>) -> (Vec<f64>, super::synth::Synthesizer) {
        let singing = self.pitch_control(reading, phrase);
        let rendering = crate::live::Rendering { trial: None, singing: Some(&singing) };
        self.sound_using(tract, &phrase.score, &phrase.curves, trace, rendering, history)
    }

    /** The extra half-width a sung note can sustain, by the change in the lateral cricoarytenoid
        found on this body. Titze and Story's adduction rule displaces both margins equally.
        Thickness cancels. A note found only at its usual adduction has zero measured travel.
        Only a voice without measured muscles falls back to the opening for intervocalic [h]. */
    pub fn opening_cm(&self, hz: f64, register: f64) -> Option<f64> {
        let law = self.speaker.glottis.masses.as_ref()?.measured.as_ref()?;
        let [ta, closed] = law.muscles.as_ref()?.at(hz, register);
        let [_, open] = self.open_muscles.as_ref()?.at(hz, register);
        let width = |lc| law.posture(ta, lc, ZERO)[1];
        Some((width(open) - width(closed)).max(ZERO))
    }

    /// A reading performed and sounded, `tail_s` of ringing down after it: its sound, and its report by `version`.
    pub fn say(&self, reading: &mut Reading, settings: &Settings, tail_s: f64, version: &str) -> Result<(Vec<f64>, String), String> {
        let Saying { audio, report, .. } = self.saying(reading, settings, tail_s, version)?;
        Ok((audio, report))
    }

    /// Sound this reading once and retain the physical performance that produced the samples.
    pub fn saying(&self, reading: &mut Reading, settings: &Settings, tail_s: f64, version: &str) -> Result<Saying, String> {
        let began = std::time::Instant::now();
        let mut tract = self.speaker.tract.clone();
        let performed = self.perform(reading, settings, &mut tract, tail_s)?;
        let read_s = began.elapsed().as_secs_f64();
        let mut history = super::voice::History::default();
        let sounded: Vec<(f64, Vec<f64>)> = performed.iter().map(|p| (p.origin_s, self.sound_performed(&tract, reading, p, Trace::default(), Some(&mut history)).0)).collect();
        let (rate, lead_s) = (f64::from(AUDIO_SAMPLING_RATE_HZ), reading.reach_s);
        let sound = reading.mixed(&sounded, rate, lead_s)?;
        let report = reading.report(version, rate, lead_s, &sounded, sound.len(), (read_s, began.elapsed().as_secs_f64()));
        let tract = match self.technique.motion.sounding(&tract) {
            std::borrow::Cow::Owned(resolved) => resolved,
            std::borrow::Cow::Borrowed(_) => tract,
        };
        Ok(Saying { audio: sound, report, tract, phrases: performed })
    }
}

/// A reading's notes' register laid on its folds.
fn lay_register(reading: &Reading, origin_s: f64, curves: &mut Curves) {
    let at_ms = |i: usize| MS_PER_S * (origin_s + i as f64 / CURVE_SAMPLING_RATE as f64);
    if !reading.notes.is_empty() {
        curves.glottis[REGISTER].iter_mut().enumerate().for_each(|(i, x)| *x = reading.register(at_ms(i)));
    }
}

/// A saying written in a folder by its name: its sound, 32-bit floats, and its report beside it, as `recorded::said` reads them.
pub fn written(folder: &std::path::Path, name: &str, (sound, report): &(Vec<f64>, String)) -> Result<(), String> {
    let put = |ends: &str, bytes: Vec<u8>| {
        let path = folder.join(format!("{name}.{ends}"));
        std::fs::write(&path, bytes).map_err(|e| format!("{}: {e}", path.display()))
    };
    put("f32", sound.iter().flat_map(|x| (*x as f32).to_le_bytes()).collect())?;
    put("json", report.clone().into_bytes())
}
