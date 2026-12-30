/*
    A manner of speaking, laid on an utterance: what a speaker changes beyond the words -- how long each kind of sound
    lasts, where the pitch lies and how far and how fast it moves, how hard the lungs press and how the folds are held,
    how far each vowel reaches from the neutral tract, and the tract's setting (the owner, 26 November 2026: "we need
    credible and diverse speaking voices, including diversity of rhythm, emotion, and speaker physiometrics, and the full
    complexity of parameters that change in speech"; "Precise, intelligible, and diverse articulation are required";
    research/VOCALWIND_SPEAKING.md). A manner is numbers alone: who speaks so, and in what state, is worked out where
    the measured speakers are (voices/measured-speech.json; src/speaking.rs), each number a measured
    speaker's change from their own neutral reading, or given directly as `manner=KEY:VALUE,...`. None given, nothing is
    changed: every reading is as it was.

    What is laid, and on what:
      - **lengths** (the reading's phones, before any rule sees them: ssml.rs Reading::retime): a stressed vowel's, an
        unstressed one's, the last nucleus's before a pause, a consonant's and a pause's, each a factor on the length the
        reading gave it; and a voiceless plosive's voice onset time (the IPA's aspiration as a continuum), a factor on
        the rules' own, given the rules as they place the plosive (v24::segments from_segments_with);
      - **pitch** (the reading's contour, before its targets are fitted: ssml.rs pitch_at): its level (semitones), the
        span of its movement about the document's own pitch (a factor on the intonation's every departure), its tilt
        over each utterance (semitones a second, about the utterance's middle), where its last nucleus ends, and how
        fast it approaches each target (a factor on the pitch's time constant's inverse);
      - **the breath's lead** (the rules' lung pressure: v24::segments from_segments_with): how long before a run of
        sounds the lungs begin to press, a stated input in the place of the rules' own lead (the owner, 26 November
        2026: "Explicit input."). VocalTractLab's leads, 40 to 100 ms by the first sound's kind, are made for a glottis
        that swings by formula as soon as there is pressure; folds the air must set swinging begin only once the
        pressure has passed their threshold, and the sooner the more pressure there is, so that a speaker's breath
        begins earlier, or presses harder. The time a body's voice takes to arrive at a pressure is read on the engine
        (parting.rs `Returns`) and is the lead of folds the air moves where none is stated, and the reading's score begins
        as long before its first sound as the lead asks (ssml.rs Reading `reach_s`). And **its hold**: how long after a
        run's last sound has ended the lungs begin to let go, likewise in the place of the rules' fall, which has the
        pressure down to a fifth as a last plosive ends -- its burst then a fifth of a plosive's within the phrase; such
        folds' breath is held to that end where nothing is stated;
      - **breath and folds** (the score and its curves): the lung pressure (a factor), and after the fold law the gap
        at the vocal processes and the chink behind them (added, as far as the glottis is in its modal shape, as a sung
        phrase's are: stream.rs sing_with), and the flutter;
      - **reach** (the score's vowel gestures): how far each vowel's sound stands from the neutral tract's, against its
        own (under 1 drawn in, over 1 past it), stressed vowels' and unstressed vowels' apart. It is the sound's, as it
        was measured and verified by ear -- formant targets overshot and undershot (F. Burkhardt & W. F. Sendlmeier
        2000, "Verification of acoustical correlates of emotional speech using formant-synthesis", ISCA ITRW on Speech
        and Emotion, 151-156) -- and is found on the speaker's own tract: the shape on the vowel's line from the
        neutral tract (each parameter a share of its way: the centralization of P. Birkholz, L. Martin, Y. Xu, S.
        Scherbaum & C. Neuschaefer-Rube 2017, "Manipulation of the prosodic features of vocal tract length, nasality
        and articulatory precision using articulatory synthesis", Computer Speech & Language 41, 116-127,
        doi:10.1016/j.csl.2016.06.004, their equation 2) whose first two resonances stand that far (`reached`). Nothing
        bounds it but the tract itself (the owner, 26 November 2026: "the only bounds should be what is physically
        possible"; "We never want to bound based on which inputs we've modelled outputs for - the point of a physical
        model is to be able to go out of distribution"); the consonants' targets are left as they are;
      - **a whisper and a fry** (the curves and the pitch): the folds taken toward the body’s whisper posture by the
        whisper's share; a share of each utterance's end at the fry's own pitch, its lung pressure by a factor and its
        folds toward the speaker's pressed shape (research/VOCALWIND_SPEAKING.md, 8: what was measured of each);
      - **the tract's setting** (the curves): the larynx raised or lowered and the lips protruded or drawn back, in cm
        (the same paper's longer and shorter tract: a centimetre each way), each held within the parameter's range. */
use crate::gestural::{LUNG_PRESSURE, VOWEL};
use crate::v24::gestural::{Curves, GesturalScore};
use crate::v24::glottis::{Glottis2025, CHINK_AREA, FLUTTER, LOWER_END_X, PRESSURE, RELATIVE_AMPLITUDE, UPPER_END_X};
use crate::v24::tract::{VocalTract, HY, LD, LP, NUM_PARAMS};
use crate::vowel_space::{bark, sound};

include!(concat!(env!("OUT_DIR"), "/registry-manner.rs"));

/// How long a fry takes to come on (s): the folds' and the breath's change into it, a line.
const FRY_ONSET_S: f64 = 0.03;

/**
    How a vowel's reach is found on the tract (`reached`): the steps its march past the vowel would take to the reach
    asked were a tract's sound to move as its parameters do, the most steps it takes, and how many times the stretch
    between two steps is halved to close on the reach. */
const REACH_STEPS: f64 = 4.0;
const REACH_STEPS_MOST: usize = 16;
const REACH_HALVINGS: usize = 8;

/**
    The shape a vowel's reach is measured from: the neutral tract's, as the rules lay it beneath every utterance
    (languages/rules-2.4.json `neutral_vowel`). */
fn neutral_shape() -> &'static str {
    &crate::rules::rules24().neutral_vowel
}

/**
    Where a sound stands on a vowel's own way from the neutral tract's sound, on the first two resonances in Bark: 0
    the neutral tract's, 1 the vowel's. None where the vowel sounds as the neutral tract does. */
fn way(heard: (f64, f64), neutral: (f64, f64), own: (f64, f64)) -> Option<f64> {
    let (dx, dy) = (bark(own.0) - bark(neutral.0), bark(own.1) - bark(neutral.1));
    let far = dx * dx + dy * dy;
    (far > 0.0).then(|| ((bark(heard.0) - bark(neutral.0)) * dx + (bark(heard.1) - bark(neutral.1)) * dy) / far)
}

/**
    A vowel's shape at a reach of its sound: on the vowel's own line from the neutral tract -- each parameter the
    neutral's plus a share of the way to the vowel's, held within its range -- the shape whose first two resonances,
    on the speaker's own engine (vowel_space::sound), stand `reach` times as far from the neutral tract's as the
    vowel's own do. The share is not the reach, since a tract's resonances do not move as its parameters do: [a]
    taken 1.3 of its way shuts the pharynx, and the voice with it. Drawn in, the share is closed on between the
    neutral tract and the vowel; past the vowel it is marched out a step at a time until the sound has come as far
    as asked, then closed on between the last two steps. Nothing bounds it but the tract: where every parameter has
    come to its range's end, or the sound turns back or is gone (a tract closing), the shape is the farthest the
    tract sounds on that line. `neutral`: the neutral tract's shape and its sound; a vowel that sounds as it does, or
    has not two resonances, is left its own shape. */
/*
    (The stretch the reach lies in: `lo` a share whose sound has not come so far, `got` how far it has, `hi` one
    whose sound has, or has turned back, or is gone.)

    (every parameter at its range's end: the tract goes no farther) */
pub fn reached(tract: &mut VocalTract, neutral: (&[f64; NUM_PARAMS], Option<(f64, f64)>), own: &[f64; NUM_PARAMS], reach: f64) -> [f64; NUM_PARAMS] {
    let (rest, from) = neutral;
    let at = |tract: &VocalTract, share: f64| -> [f64; NUM_PARAMS] { std::array::from_fn(|i| (rest[i] + share * (own[i] - rest[i])).clamp(tract.param[i].min, tract.param[i].max)) };
    let (Some(from), Ok(to)) = (from, sound(tract, own)) else { return at(tract, 1.0) };
    if way(to, from, to).is_none() {
        return at(tract, 1.0);
    }
    let heard = |tract: &mut VocalTract, share: f64| sound(tract, &at(tract, share)).ok().and_then(|s| way(s, from, to));
    let (mut lo, mut got, mut hi) = (0.0, 0.0, 1.0);
    if reach > 1.0 {
        let step = (reach - 1.0) / REACH_STEPS;
        (lo, got) = (1.0, 1.0);
        let mut turned = false;
        for k in 1..=REACH_STEPS_MOST {
            hi = 1.0 + k as f64 * step;
            if at(tract, hi) == at(tract, lo) {
                break;
            }
            match heard(tract, hi) {
                Some(w) if w > got && w < reach => (lo, got) = (hi, w),
                _ => {
                    turned = true;
                    break;
                }
            }
        }
        if !turned {
            return at(tract, lo);
        }
    }
    for _ in 0..REACH_HALVINGS {
        let mid = 0.5 * (lo + hi);
        match heard(tract, mid) {
            Some(w) if w > got && w < reach => (lo, got) = (mid, w),
            _ => hi = mid,
        }
    }
    at(tract, lo)
}

/**
    A manner: every factor 1 and every addition 0 changes nothing.

    `stressed`: A stressed vowel's length, an unstressed one's, the last nucleus's before a pause (on its own), a consonant's
    and a pause's: each a factor.

    `onset`: A voiceless plosive's voice onset time: a factor.

    `voicing` extends the time in the closer posture of a voiced oral fricative from the usual duration at 0 to the
    whole sound at 1. `voiced_gap` sets how much of that posture's extra separation to retain, normally 1.
    Air and tissue determine whether this actually keeps the voice going.

    `hiss_clearance` and `vowel_clearance` let the lips open a share of the way to the tract's ordinary open passage
    for a hiss made with the tongue and for a vowel respectively. Both leave protrusion independent.

    `level_st`: The pitch's level (semitones), its span (a factor on the intonation's departures), its tilt (semitones a
    second), its last nucleus's end (semitones) and its steepness (a factor on how fast it approaches a target).

    `pressure`: The lung pressure (a factor); the folds' gap (cm) and chink (cm2), added; their flutter (2.4's percent), where
    given. `effort_db` is the rise in level predicted from the pressure ratio.

    `stressed_reach`: How far a stressed vowel's target reaches from the neutral tract's, and an unstressed one's: a share of its own.

    `larynx_cm`: The larynx raised (cm; lowered under 0) and the lips protruded (cm; drawn back under 0).

    `whisper` goes from ordinary voicing to whispered speech. `whisper_front` takes
    the aperture from a posterior gap toward separated vocal processes.
    `whisper_level` goes from soft through medium to loud. `whisper_adduction` goes from breathy
    through normal to pressed. Both run from −1 through 0 to 1 in the group measurements.
    The physical reader prepares `whisper_pose` on the selected body.

    `fry`: The share of each utterance's end spoken in fry (0 none, 1 the whole), the fry's own pitch (Hz), and its lung
    pressure against the modal voice's (a factor); its folds toward the speaker's pressed shape, where it has one.

    `whole`: The reading spoken whole: one score and one airstream from its first phone to its last, the reader's shortest
    pauses (under ssml.rs PHRASE_PAUSE_S) no pauses of the breath -- before a vowel a glottal stop, elsewhere the
    phone before held through -- where each run of phones between any two pauses was sung apart from rest and the
    pieces added.

    `voiced_plosive_s`: The least a voiced plosive lasts, and a voiceless one (s; 0 none): its closure and its release as measured of
    speakers, the time it lacks taken from the phone before it (the reader's phones begin a plosive at its
    release, its closure counted to the vowel before).

    `breath_lead_s`: How long before each run of sounds its lung pressure begins (s), where stated; the rules' own lead where not.

    `breath_hold_s`: How long after each run's last sound has ended its lung pressure begins to fall (s), where stated; the rules'
    own fall where not.
 */
#[derive(Clone, Debug, PartialEq)]
pub struct Manner {
    pub stressed: f64,
    pub unstressed: f64,
    pub last: f64,
    pub consonant: f64,
    pub pause: f64,
    pub onset: f64,
    pub voicing: f64,
    pub voiced_gap: f64,
    pub hiss_clearance: f64,
    pub vowel_clearance: f64,
    pub level_st: f64,
    pub span: f64,
    pub tilt_st_s: f64,
    pub final_st: f64,
    pub steepness: f64,
    pub pressure: f64,
    pub effort_db: f64,
    pub gap_cm: f64,
    pub chink_cm2: f64,
    pub flutter: Option<f64>,
    pub stressed_reach: f64,
    pub unstressed_reach: f64,
    pub larynx_cm: f64,
    pub lips_cm: f64,
    pub whisper: f64,
    pub whisper_front: f64,
    pub whisper_level: f64,
    pub whisper_adduction: f64,
    pub whisper_pose: Option<crate::whisper::Gesture>,
    pub fry: f64,
    pub fry_hz: f64,
    pub fry_pressure: f64,
    pub whole: bool,
    pub voiced_plosive_s: f64,
    pub voiceless_plosive_s: f64,
    pub breath_lead_s: Option<f64>,
    pub breath_hold_s: Option<f64>,
}

impl Default for Manner {
    fn default() -> Manner {
        Manner {
            stressed: 1.0,
            unstressed: 1.0,
            last: 1.0,
            consonant: 1.0,
            pause: 1.0,
            onset: 1.0,
            voicing: 0.0,
            voiced_gap: 1.0,
            hiss_clearance: 0.,
            vowel_clearance: 0.,
            level_st: 0.0,
            span: 1.0,
            tilt_st_s: 0.0,
            final_st: 0.0,
            steepness: 1.0,
            pressure: 1.0,
            effort_db: 0.0,
            gap_cm: 0.0,
            chink_cm2: 0.0,
            flutter: None,
            stressed_reach: 1.0,
            unstressed_reach: 1.0,
            larynx_cm: 0.0,
            lips_cm: 0.0,
            whisper: 0.0,
            whisper_front: 0.0,
            whisper_level: 0.0,
            whisper_adduction: 0.0,
            whisper_pose: None,
            fry: 0.0,
            fry_hz: 0.0,
            fry_pressure: 1.0,
            whole: false,
            voiced_plosive_s: 0.0,
            voiceless_plosive_s: 0.0,
            breath_lead_s: None,
            breath_hold_s: None,
        }
    }
}

/**
    A phone's vowel movement from its onset through its hold on the score (s), whether it is a nucleus, and its stress (the
    reading's: 0 none, 1 primary, 2 secondary). */
#[derive(Clone, Copy, Debug)]
pub struct Spoken {
    pub begin_s: f64,
    pub end_s: f64,
    pub nucleus: bool,
    pub stress: u8,
}

impl Manner {
    /// `manner=KEY:VALUE,...` among `args` (the last given), each key one of its numbers; none given, none.
    pub fn asked(args: &[String]) -> Result<Option<Manner>, String> {
        let Some(text) = args.iter().rev().find_map(|a| a.strip_prefix("manner=")) else { return Ok(None) };
        let mut manner = Manner::default();
        for part in text.split(',').filter(|p| !p.trim().is_empty()) {
            let (key, value) = part.split_once(':').ok_or_else(|| format!("manner={text}: KEY:VALUE,... ({part})"))?;
            let x: f64 = value.trim().parse().map_err(|_| format!("manner: {key}: not a number ({value})"))?;
            let factor = |x: f64| if x > 0.0 { Ok(x) } else { Err(format!("manner: {key}: a factor, over 0 ({x})")) };
            let share = |x: f64| if (0.0..=1.0).contains(&x) { Ok(x) } else { Err(format!("manner: {key}: a share, 0 to 1 ({x})")) };
            let scale = |x: f64| if (-1.0..=1.0).contains(&x) { Ok(x) } else { Err(format!("manner: {key}: -1 to 1 ({x})")) };
            match key.trim() {
                "stressed" => manner.stressed = factor(x)?,
                "unstressed" => manner.unstressed = factor(x)?,
                "last" => manner.last = factor(x)?,
                "consonant" => manner.consonant = factor(x)?,
                "pause" => manner.pause = factor(x)?,
                "onset" => manner.onset = factor(x)?,
                "voicing" => manner.voicing = share(x)?,
                "voiced_gap" => manner.voiced_gap = share(x)?,
                "hiss_clearance" => manner.hiss_clearance = share(x)?,
                "vowel_clearance" => manner.vowel_clearance = share(x)?,
                "level" => manner.level_st = x,
                "span" => manner.span = if x >= 0.0 { x } else { return Err(format!("manner: span: a factor, 0 or more ({x})")) },
                "tilt" => manner.tilt_st_s = x,
                "final" => manner.final_st = x,
                "steepness" => manner.steepness = factor(x)?,
                "pressure" => manner.pressure = factor(x)?,
                "gap" => manner.gap_cm = x,
                "chink" => manner.chink_cm2 = x,
                "flutter" => manner.flutter = if x >= 0.0 { Some(x) } else { return Err(format!("manner: flutter: a percent, 0 or more ({x})")) },
                "stressed_reach" => manner.stressed_reach = factor(x)?,
                "unstressed_reach" => manner.unstressed_reach = factor(x)?,
                "larynx" => manner.larynx_cm = x,
                "lips" => manner.lips_cm = x,
                "whisper" => manner.whisper = share(x)?,
                "whisper_front" => manner.whisper_front = share(x)?,
                "whisper_level" => manner.whisper_level = scale(x)?,
                "whisper_adduction" => manner.whisper_adduction = scale(x)?,
                "fry" => manner.fry = share(x)?,
                "fry_hz" => manner.fry_hz = factor(x)?,
                "fry_pressure" => manner.fry_pressure = factor(x)?,
                "whole" => manner.whole = x != 0.0,
                "voiced_plosive" => manner.voiced_plosive_s = x.max(0.0),
                "voiceless_plosive" => manner.voiceless_plosive_s = x.max(0.0),
                "breath_lead" => manner.breath_lead_s = if x >= 0.0 { Some(x) } else { return Err(format!("manner: breath_lead: seconds, 0 or more ({x})")) },
                "breath_hold" => manner.breath_hold_s = if x >= 0.0 { Some(x) } else { return Err(format!("manner: breath_hold: seconds, 0 or more ({x})")) },
                other => {
                    return Err(format!(
                        "manner: {other}: stressed, unstressed, last, consonant, pause, onset, voicing, voiced_gap, hiss_clearance, vowel_clearance, level, span, tilt, final, steepness, pressure, gap, chink, flutter, stressed_reach, unstressed_reach, larynx, lips, breath_lead, breath_hold, whisper, whisper_front, whisper_level, whisper_adduction, fry, fry_hz, fry_pressure, whole, voiced_plosive or voiceless_plosive"
                    ))
                }
            }
        }
        if manner.fry > 0.0 && manner.fry_hz <= 0.0 {
            return Err("manner: fry: its pitch is asked for (fry_hz: none is assumed)".to_string());
        }
        Ok(Some(manner))
    }

    /**
        A vowel's length's factor by its stress: the stressed's with a primary stress, the unstressed's with none, and
        with a secondary stress the mean of the two (their geometric mean: a factor between two factors). */
    pub fn vowel(&self, stress: u8) -> f64 {
        match stress {
            1 => self.stressed,
            2 => (self.stressed * self.unstressed).sqrt(),
            _ => self.unstressed,
        }
    }

    /// A vowel's reach by its stress, likewise.
    pub fn reach(&self, stress: u8) -> f64 {
        match stress {
            1 => self.stressed_reach,
            2 => (self.stressed_reach * self.unstressed_reach).sqrt(),
            _ => self.unstressed_reach,
        }
    }

    /// The score's lung pressure given its factor.
    pub fn lay_pressure(&self, score: &mut GesturalScore) {
        if self.pressure != 1.0 {
            for g in score.seq[LUNG_PRESSURE].gestures.iter_mut() {
                g.d_val *= self.pressure;
            }
        }
    }

    /// Interpolate between the measured ordinary and loud vowels. No extrapolation to whispers or screams.
    fn open_vowel(&self, tract: &VocalTract, shape: &mut [f64; NUM_PARAMS]) {
        let share = (self.effort_db / LOUDER_DB).clamp(0.0, 1.0);
        for (i, delta) in [(LD, LOUD_OPENING_CM), (HY, LOUD_RISE_CM)] {
            shape[i] = (shape[i] + share * delta).clamp(tract.param[i].min, tract.param[i].max);
        }
    }

    /**
        Each vowel gesture given its reach and opening, once the rules have laid the vowels and before they place a consonant
        (v24::segments from_segments_spoken). A later movement replaces an earlier hold from the instant it begins,
        even where both gestures precede the audible vowel. A gesture takes its own nucleus's stress,
        its target a shape of its own name with its reach, made on the tract where it is not there yet (`reached`:
        the shape on its line from the neutral tract whose sound stands so far from the neutral tract's). */
    // (A reach is found on a copy of the tract, the reader's own left as it is laid.)
    pub fn lay_reach(&self, score: &mut GesturalScore, tract: &mut VocalTract, spoken: &[Spoken]) {
        let change_reach = self.stressed_reach != 1.0 || self.unstressed_reach != 1.0;
        if !change_reach && self.effort_db <= 0.0 {
            return;
        }
        let Some(neutral) = tract.shape(neutral_shape()) else { return };
        let mut probe = change_reach.then(|| tract.clone());
        let from = probe.as_mut().and_then(|vt| sound(vt, &neutral).ok());
        let mut t = 0.0;
        for g in score.seq[VOWEL].gestures.iter_mut() {
            let middle = t + 0.5 * g.duration_s;
            t += g.duration_s;
            if g.neutral {
                continue;
            }
            let Some(phone) = spoken.iter().rev().find(|p| middle >= p.begin_s && middle < p.end_s).filter(|p| p.nucleus) else { continue };
            let reach = if g.s_val == neutral_shape() { 1.0 } else { self.reach(phone.stress) };
            if reach == 1.0 && self.effort_db <= 0.0 {
                continue;
            }
            let Some(own) = tract.shape(&g.s_val) else { continue };
            let named = format!("{}*{reach}+{}", g.s_val, self.effort_db);
            if !tract.shapes.iter().any(|(n, _)| *n == named) {
                let mut shape = match &mut probe {
                    Some(vt) if reach != 1.0 => reached(vt, (&neutral, from), &own, reach),
                    _ => own,
                };
                if self.effort_db > 0.0 {
                    self.open_vowel(tract, &mut shape);
                }
                if let Some(weight) = tract.weights.get(&g.s_val).copied() {
                    tract.weights.insert(named.clone(), weight);
                }
                tract.shapes.push((named.clone(), shape));
            }
            g.s_val = named;
        }
    }

    /**
        The curves given the folds' gap, their chink and their flutter, as far as the glottis is in its modal shape
        (`modal`: GesturalScore::glottal_shape_weight), and the tract's setting throughout. After the fold law.
        `glottis`: the speaker's, for its /h/; `fries`: where on the score each phrase's fry
        begins and its speech ends (ssml.rs Reading::fries). */
    /*
        (The geometric model uses its own /h/. Air-driven folds share their aperture with the consonants.)

        (A fry: from where it begins to the speech's end, the lung pressure by its factor, coming on over the fry's onset;
        its folds are laid pressed as a creaky voice's are, v24/performed.rs.) */
    pub fn lay_on_curves(&self, curves: &mut Curves, modal: &[f64], tract: &VocalTract, glottis: &Glottis2025, fries: &[(f64, f64)]) {
        let rate = crate::v24::gestural::CURVE_SAMPLING_RATE as f64;
        if let (true, Some(h), Some(m)) = (self.whisper > 0.0 && self.whisper_pose.is_none(), glottis.shape("h"), glottis.shape("modal")) {
            for i in 0..modal.len().min(curves.glottis[CHINK_AREA].len()) {
                let s = modal[i].clamp(0.0, 1.0) * self.whisper;
                for c in [LOWER_END_X, UPPER_END_X, CHINK_AREA, RELATIVE_AMPLITUDE] {
                    curves.glottis[c][i] += s * (h[c] - m[c]);
                }
            }
        }
        for &(from, to) in fries.iter().filter(|_| self.fry > 0.0) {
            let (first, last) = ((from * rate).max(0.0) as usize, ((to * rate) as usize).min(curves.glottis[PRESSURE].len().saturating_sub(1)));
            for i in first..=last.max(first).min(curves.glottis[PRESSURE].len().saturating_sub(1)) {
                let on = ((i as f64 / rate - from) / FRY_ONSET_S).clamp(0.0, 1.0);
                curves.glottis[PRESSURE][i] *= 1.0 + on * (self.fry_pressure - 1.0);
            }
        }
        if self.gap_cm != 0.0 || self.chink_cm2 != 0.0 {
            for i in 0..modal.len().min(curves.glottis[CHINK_AREA].len()) {
                let w = modal[i].clamp(0.0, 1.0);
                if w == 0.0 {
                    continue;
                }
                for c in [LOWER_END_X, UPPER_END_X] {
                    curves.glottis[c][i] += w * self.gap_cm;
                }
                curves.glottis[CHINK_AREA][i] += w * self.chink_cm2;
            }
        }
        if let Some(percent) = self.flutter {
            curves.glottis[FLUTTER].iter_mut().for_each(|x| *x = percent);
        }
        for (param, moved) in [(HY, self.larynx_cm), (LP, self.lips_cm)] {
            if moved != 0.0 {
                let (min, max) = (tract.param[param].min, tract.param[param].max);
                curves.tract[param].iter_mut().for_each(|x| *x = (*x + moved).clamp(min, max));
            }
        }
    }

    /**
        Where an utterance's fry begins, spoken from `spoken.0` to `spoken.1` (s): its share of the end; none where no
        fry is asked. */
    pub fn fry_from(&self, spoken: (f64, f64)) -> Option<f64> {
        (self.fry > 0.0).then(|| spoken.1 - self.fry * (spoken.1 - spoken.0))
    }

    /**
        The pitch's addition (semitones) at `t` s of an utterance spoken from `spoken.0` to `spoken.1`, its last
        nucleus beginning at `last_nucleus_s`: its level, its tilt about the utterance's middle, and its end's move,
        rising from the last nucleus's beginning to the utterance's end. */
    pub fn pitch_added(&self, t: f64, spoken: (f64, f64), last_nucleus_s: f64) -> f64 {
        let middle = 0.5 * (spoken.0 + spoken.1);
        let within = t.clamp(spoken.0, spoken.1);
        let ending = if spoken.1 > last_nucleus_s { ((within - last_nucleus_s) / (spoken.1 - last_nucleus_s)).clamp(0.0, 1.0) } else { 0.0 };
        self.level_st + self.tilt_st_s * (within - middle) + self.final_st * ending
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn args(text: &str) -> Vec<String> {
        text.split_whitespace().map(str::to_string).collect()
    }

    // (A whisper and a fry are shares; a fry's pitch is asked for, none assumed.)
    #[test]
    fn a_manner_not_asked_is_none_and_one_asked_changes_only_what_it_names() {
        assert_eq!(Manner::asked(&args("base_hz=110 tail=0.3")).unwrap(), None);
        let m = Manner::asked(&args("manner=stressed:1.2,level:8.7,span:1.4")).unwrap().unwrap();
        assert_eq!(m, Manner { stressed: 1.2, level_st: 8.7, span: 1.4, ..Manner::default() });
        assert!(Manner::asked(&args("manner=loud:2")).is_err());
        assert!(Manner::asked(&args("manner=stressed:0")).is_err());
        assert!(Manner::asked(&args("manner=stressed")).is_err());
        let m = Manner::asked(&args("manner=whisper:1,fry:0.3,fry_hz:49.1,fry_pressure:0.667")).unwrap().unwrap();
        assert_eq!((m.whisper, m.fry, m.fry_hz, m.fry_pressure), (1.0, 0.3, 49.1, 0.667));
        assert!(Manner::asked(&args("manner=fry:0.3")).is_err());
        assert!(Manner::asked(&args("manner=whisper:1.5")).is_err());
        assert_eq!(m.fry_from((1.0, 3.0)), Some(2.4));
        assert_eq!(Manner::default().fry_from((1.0, 3.0)), None);
    }

    #[test]
    fn a_secondary_stress_lies_between_the_stressed_and_the_unstressed() {
        let m = Manner { stressed: 1.44, unstressed: 1.0, stressed_reach: 1.21, unstressed_reach: 0.81, ..Manner::default() };
        assert!((m.vowel(2) - 1.2).abs() < 1e-12);
        assert!((m.reach(2) - 0.99).abs() < 1e-12);
        assert_eq!((m.vowel(1), m.vowel(0)), (1.44, 1.0));
    }

    /// A speaker's tract where its file is on this machine.
    fn speaker(name: &str) -> Option<VocalTract> {
        let file = crate::blend::Voices::read(&crate::blend::voices_file()).unwrap().file(&crate::blend::synthesis_home(), name).unwrap();
        if !std::path::Path::new(&file).exists() {
            eprintln!("skipped: {name}'s file is not on this machine");
            return None;
        }
        Some(crate::v24::speaker::Speaker::read(&file).unwrap_or_else(|e| panic!("{e}")).tract)
    }

    #[test]
    fn the_vowel_is_opened_even_when_the_mouth_moves_in_the_preceding_consonant() {
        use crate::segments::Segment;
        use crate::v24::segments::Laying;
        let Some(mut tract) = speaker("M01") else { return };
        let loud = Manner { effort_db: LOUDER_DB, ..Manner::default() };
        let vowel = neutral_shape();
        let closure = crate::rules::rules24().vowels.longest_movement_s;
        let segments = ["", "s", vowel, ""].map(|name| Segment { name: name.into(), duration_s: closure, labels: Vec::new() });
        let mut score = GesturalScore::new();
        let asked = Laying { standing: true, ..Laying::default() };
        score.from_segments_spoken(&segments, &mut tract, &mut |s, vt, movements| loud.lay_reach(s, vt, movements), &asked);
        let opened: Vec<_> = score.seq[VOWEL].gestures.iter().filter(|g| g.s_val != vowel).collect();
        assert_eq!(opened.len(), 1);
        let own = tract.shape(vowel).unwrap();
        let moved = tract.shape(&opened[0].s_val).unwrap();
        assert!(moved[LD] > own[LD] && moved[HY] > own[HY]);
    }

    #[test]
    fn louder_vowels_open_within_the_speakers_limits() {
        for name in ["JD2", "W02", "M01"] {
            let Some(mut tract) = speaker(name) else { continue };
            let loud = Manner { effort_db: LOUDER_DB, ..Manner::default() };
            for vowel in ["a", "i", "u", "e", "o", neutral_shape()] {
                let Some(own) = tract.shape(vowel) else { continue };
                let mut raised = own;
                loud.open_vowel(&tract, &mut raised);
                assert_eq!(raised[LD], (own[LD] + LOUD_OPENING_CM).min(tract.param[LD].max));
                assert_eq!(raised[HY], (own[HY] + LOUD_RISE_CM).min(tract.param[HY].max));
                let f = sound(&mut tract, &own).unwrap().0;
                let g = sound(&mut tract, &raised).unwrap().0;
                eprintln!("{name} {vowel} R1 {f:.1} to {g:.1} Hz, ratio {:.4}", g / f);
            }
        }
    }

    /*
        (Drawn in: its sound four fifths of its way, closed on from under it.)

        (Past it: as far as asked or the farthest the tract sounds on its line -- never back from the vowel
        itself, and never a tract that has shut, which has no such resonances at all.)

        (The share is not the reach: [a]'s parameters taken 1.3 of their way lay a tract whose sound has gone more
        than twice as far as its own, or -- shut -- has no such sound.) */
    #[test]
    fn a_vowels_reach_is_its_sounds_and_the_tract_alone_bounds_it() {
        let Some(mut tract) = speaker("JD2") else { return };
        let neutral = tract.shape(neutral_shape()).unwrap();
        let from = sound(&mut tract, &neutral).unwrap();
        for name in ["a", "i", "u", "e", "o"] {
            let own = tract.shape(name).unwrap();
            let to = sound(&mut tract, &own).unwrap();
            let drawn = reached(&mut tract, (&neutral, Some(from)), &own, 0.8);
            let w = way(sound(&mut tract, &drawn).unwrap(), from, to).unwrap();
            assert!(w <= 0.8 && w > 0.75, "{name} drawn in to 0.8 of its sound's way stands at {w}");
            let past = reached(&mut tract, (&neutral, Some(from)), &own, 1.3);
            let w = way(sound(&mut tract, &past).unwrap(), from, to).unwrap();
            assert!((1.0..=1.3).contains(&w), "{name} taken to 1.3 of its sound's way stands at {w}");
            eprintln!("{name}: its sound at 1.3 asked stands at {w:.3} of its way");
        }
        let own = tract.shape("a").unwrap();
        let to = sound(&mut tract, &own).unwrap();
        let shared: [f64; NUM_PARAMS] = std::array::from_fn(|i| (neutral[i] + 1.3 * (own[i] - neutral[i])).clamp(tract.param[i].min, tract.param[i].max));
        let w = sound(&mut tract, &shared).ok().and_then(|s| way(s, from, to));
        eprintln!("a: its parameters at 1.3 of their way sound at {w:?} of its sound's way");
        assert!(w.is_none_or(|w| w > 2.0), "[a]'s parameters at 1.3 of their way sound at {w:?}");
    }

    // (Beyond the utterance it holds what it had at its nearer end.)
    #[test]
    fn the_pitch_added_tilts_about_the_middle_and_moves_the_end_over_the_last_nucleus() {
        let m = Manner { level_st: 2.0, tilt_st_s: -1.0, final_st: -3.0, ..Manner::default() };
        assert!((m.pitch_added(1.0, (0.0, 2.0), 1.5) - 2.0).abs() < 1e-12);
        assert!((m.pitch_added(0.0, (0.0, 2.0), 1.5) - 3.0).abs() < 1e-12);
        assert!((m.pitch_added(2.0, (0.0, 2.0), 1.5) - (2.0 - 1.0 - 3.0)).abs() < 1e-12);
        assert!((m.pitch_added(1.75, (0.0, 2.0), 1.5) - (2.0 - 0.75 - 1.5)).abs() < 1e-12);
        assert_eq!(m.pitch_added(5.0, (0.0, 2.0), 1.5), m.pitch_added(2.0, (0.0, 2.0), 1.5));
    }
}
