/*!
    Each body's two muscles that nobody has measured on a singer, by pitch and register (voices/voice-muscles.json): the
    thyroarytenoid's activity and the lateral cricoarytenoid's, by which the law from measured larynges lays its folds
    (v24::masses `MeasuredLaw`; Titze & Story 2002), the cricothyroid's being whatever brings them to the pitch. They are found
    on the engine as it plays (native/voice-tuner src/muscles.rs) where the folds sound as people's do, and laid on every
    voice that speaks or sings (`Voice::reader`), so that a woman's folds stand as hers must and not as a man's made smaller,
    and falsetto and chest are two ends of one line.

    `hold` sounds a vowel held at one pitch, register and breath, and reads its last part: whether it repeats, at what pitch,
    how loud, and for how much of each cycle its folds touch, as an electroglottograph has it (N. Henrich, C. d'Alessandro, B.
    Doval & M. Castellengo 2005, doi:10.1121/1.1850031: from the contact's fastest rise to its fastest fall). */
use crate::fold_law;
use crate::gestural::{f0_hz, f0_st, Gesture, F0, LUNG_PRESSURE};
use crate::laws::median;
use crate::parting::CENTS_ST;
use crate::rules::rules24;
use crate::segments::Segment;
use crate::v24::constants::AUDIO_SAMPLING_RATE_HZ;
use crate::v24::gestural::{GesturalScore, DEFAULT_TIME_CONSTANT_S as TAU_S};
use crate::v24::glottis::{Glottis2025, FLUTTER, REGISTER, REST_F0};
use crate::v24::masses::{Muscles, PitchHold, PitchMap};
use crate::v24::passive::Trace;
use crate::v24::segments::Laying;
use crate::v24::voice::Voice;
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;
use musebots_registry::arithmetic::{HALF, PAIR, TWO};
use musebots_registry::pitch::semitone_ratio;
use musebots_registry::units::DB_PER_BEL;

/// The setting that gives a voice other muscles than those found for it, or `none`.
pub const ASKED: &str = "muscles";
/// The vowel held.
const OPEN: &str = "a";
/// Between which shares of the cycle asked its own is sought, and how near the best repeat a shorter one comes to be the cycle: a voice every second cycle of which differs repeats best over two.
const SOUGHT: [f64; 2] = [0.45, 2.2];
const AS_GOOD: f64 = 0.95;
/// How far above its noise a repeat is told (dB): past it there is no telling.
const MOST_DB: f64 = 40.0;
/// No power at all (of full scale).
const SILENT: f64 = 1e-14;

/// How the muscles are sought: `sought` of voices/voice-muscles.json, whose `about` says what each is and why.
#[derive(Clone, Debug, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct Sought {
    pub about: String,
    pub registers: Vec<Register>,
    pub ta: Vec<f64>,
    pub lc: Vec<f64>,
    pub over_threshold: Vec<f64>,
    pub lead_s: f64,
    pub vowel_s: f64,
    pub read_s: f64,
    pub least_db: f64,
    pub least_repeat: f64,
    pub cents: f64,
    pub repeat_db: [f64; PAIR],
    pub chest_contact: [f64; PAIR],
    pub head_contact_spread: f64,
    pub louder_db: [f64; PAIR],
    pub part_most: f64,
    pub silent_costs: f64,
    pub near: [f64; PAIR],
    pub near_st: f64,
    pub between_st: f64,
}

impl Sought {
    /// The three breaths at a body's rest pitch, over the lungs' pressure as the rules have it.
    pub fn breaths(&self) -> Result<Vec<f64>, String> {
        let threshold = threshold_dpa(fold_law::threshold_kpa()?, 0.0);
        Ok(self.over_threshold.iter().map(|over| over * threshold / rules24().lungs.pressure_dpa).collect())
    }
}

/// The pitches one register is sought at (semitones from the body's rest pitch).
#[derive(Clone, Debug, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct Register {
    pub register: f64,
    pub st: Vec<f64>,
}

/**
    A note's muscles as found: its pitch (semitones from the rest pitch) and register; the thyroarytenoid's activity and the
    lateral cricoarytenoid's; `opens_lc`: the least the latter may be with the folds still sounding at every breath they do
    here, so how far they may be let apart; and at each breath, whether it sounds (always at the middle one), what its tension
    was told over its pitch (cents), its level (dB re full scale), how far it repeats over its noise (dB), and its contact's
    share of a cycle. */
#[derive(Clone, Debug, Default, Deserialize, PartialEq, Serialize)]
#[serde(deny_unknown_fields)]
pub struct Note {
    pub st: f64,
    pub register: f64,
    pub ta: f64,
    pub lc: f64,
    pub opens_lc: f64,
    pub sounds: Vec<bool>,
    pub told_cents: Vec<f64>,
    pub level_db: Vec<f64>,
    pub repeat_db: Vec<f64>,
    pub contact: Vec<f64>,
}

impl Note {
    /// Notes of a register weighed, their weights one in all, the pitch theirs too: a breath sounds where it does at each of them.
    fn weighed(each: &[(f64, &Note)]) -> Option<Note> {
        let (_, first) = each.first()?;
        let one = |of: &dyn Fn(&Note) -> f64| each.iter().map(|(w, n)| w * of(n)).sum::<f64>();
        let row = |of: &dyn Fn(&Note) -> &Vec<f64>| (0..of(first).len()).map(|k| one(&|n| of(n)[k])).collect();
        let sounds = (0..first.sounds.len()).map(|k| each.iter().all(|(_, n)| n.sounds[k])).collect();
        let (told_cents, level_db, repeat_db, contact) = (row(&|n| &n.told_cents), row(&|n| &n.level_db), row(&|n| &n.repeat_db), row(&|n| &n.contact));
        Some(Note { st: one(&|n| n.st), register: first.register, ta: one(&|n| n.ta), lc: one(&|n| n.lc), opens_lc: one(&|n| n.opens_lc), sounds, told_cents, level_db, repeat_db, contact })
    }
}

/// A body's notes, their pitches rising in each register, chest's first.
#[derive(Clone, Debug, Default, Deserialize, PartialEq, Serialize)]
#[serde(deny_unknown_fields)]
pub struct Body {
    pub found: String,
    pub notes: Vec<Note>,
}

/// voices/voice-muscles.json: how they are sought, on which settings of the engine, and each speaker's.
#[derive(Clone, Debug, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct File {
    pub about: String,
    pub sought: Sought,
    pub settings: Vec<String>,
    pub speakers: BTreeMap<String, Body>,
}

impl File {
    pub fn path() -> String {
        format!("{}/voices/voice-muscles.json", crate::home())
    }

    pub fn open() -> Result<File, String> {
        let path = File::path();
        crate::read_json(&path)
    }

    /// The muscles of a body weighed from speakers (`blend::weights`): at each pitch one of them was found at, theirs weighed, within what every one of them reaches; none where one's are not found.
    pub fn of(&self, body: &[(String, f64)]) -> Option<Body> {
        let theirs: Vec<(f64, &Body)> = body.iter().filter(|(_, w)| *w > 0.0).map(|(id, w)| self.speakers.get(id).map(|b| (*w, b))).collect::<Option<_>>()?;
        let whole: f64 = theirs.iter().map(|(w, _)| w).sum();
        let (_, first) = theirs.first()?;
        let weighed = |(register, st): &(f64, f64)| -> Option<Note> {
            let each: Vec<(f64, Note)> = theirs.iter().map(|(w, b)| b.at(*register, *st).map(|n| (w / whole, n))).collect::<Option<_>>()?;
            Note::weighed(&each.iter().map(|(w, n)| (*w, n)).collect::<Vec<_>>()).map(|n| Note { st: *st, ..n })
        };
        let mut pitches: Vec<(f64, f64)> = theirs.iter().flat_map(|(_, b)| b.notes.iter().map(|n| (n.register, n.st))).collect();
        pitches.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.total_cmp(&b.1)));
        pitches.dedup();
        Some(Body { found: first.found.clone(), notes: pitches.iter().filter_map(weighed).collect() })
    }
}

impl File {
    /**
        A body's muscles laid on its folds, where the law from measured larynges lays them and every speaker it is weighed from
        has its own found: with them each pitch's tension as it was told there, held by the voice to the pitch asked as a singer
        holds it. Whether they were. */
    pub fn lay_on(&self, body: &[(String, f64)], glottis: &mut Glottis2025) -> Result<bool, String> {
        Ok(self.laid(body, glottis)?.is_some())
    }

    /// Return the same weighted notes so the singer can read how far each one could open.
    pub(crate) fn laid(&self, body: &[(String, f64)], glottis: &mut Glottis2025) -> Result<Option<Body>, String> {
        let rest_hz = glottis.statics[REST_F0].x;
        let Some((folds, found)) = glottis.masses.as_mut().filter(|m| m.measured.is_some()).zip(self.of(body)) else { return Ok(None) };
        if let Some(law) = folds.measured.as_mut() {
            law.lay_muscles(found.muscles(rest_hz));
        }
        folds.map = Some(found.pitch_map(&self.sought, rest_hz, fold_law::threshold_kpa()?));
        folds.hold = Some(PitchHold::default());
        Ok(Some(found))
    }
}

impl Body {
    /// Its registers, rising.
    fn registers(&self) -> Vec<f64> {
        let mut all: Vec<f64> = self.notes.iter().map(|n| n.register).collect();
        all.sort_by(f64::total_cmp);
        all.dedup();
        all
    }

    /// A register's note nearest a pitch.
    fn nearest(&self, register: f64, st: f64) -> Option<&Note> {
        self.notes.iter().filter(|n| n.register == register).min_by(|a, b| (a.st - st).abs().total_cmp(&(b.st - st).abs()))
    }

    /// A register's note at a pitch, read between the two about it; none past those found.
    pub fn at(&self, register: f64, st: f64) -> Option<Note> {
        let own: Vec<&Note> = self.notes.iter().filter(|n| n.register == register).collect();
        let over = own.iter().position(|n| n.st >= st)?;
        if own[over].st == st {
            return Some(own[over].clone());
        }
        let (from, to) = (own[over.checked_sub(1)?], own[over]);
        let share = (st - from.st) / (to.st - from.st);
        Note::weighed(&[(1.0 - share, from), (share, to)]).map(|n| Note { st, ..n })
    }

    /// Its muscles as the law takes them, on folds that rest at `rest_hz`: at each pitch every register's, one not found so high or so low its nearest's.
    pub fn muscles(&self, rest_hz: f64) -> Muscles {
        self.activities(rest_hz, |note| note.lc)
    }

    /// The same notes at the least adduction found to preserve voicing on all the breaths they support.
    pub fn opened(&self, rest_hz: f64) -> Muscles {
        self.activities(rest_hz, |note| note.opens_lc)
    }

    fn activities(&self, rest_hz: f64, lateral: impl Fn(&Note) -> f64) -> Muscles {
        let mut pitches: Vec<f64> = self.notes.iter().map(|n| n.st).collect();
        pitches.sort_by(f64::total_cmp);
        pitches.dedup();
        let registers = self.registers();
        let of = |r: f64, st: f64| self.at(r, st).or_else(|| self.nearest(r, st).cloned()).map(|n| (r, [n.ta, lateral(&n)]));
        Muscles::of(pitches.iter().map(|st| (f0_hz(f0_st(rest_hz) + st), registers.iter().filter_map(|r| of(*r, *st)).collect())).collect())
    }

    /// What their tension is told over each pitch, by register and breath, as those notes settled.
    pub fn pitch_map(&self, sought: &Sought, rest_hz: f64, threshold_kpa: [f64; PAIR]) -> PitchMap {
        let line = |n: &Note| {
            let breaths = sought.over_threshold.iter().map(|over| over * threshold_dpa(threshold_kpa, n.st));
            (f0_hz(f0_st(rest_hz) + n.st), breaths.zip(n.told_cents.iter().copied()).zip(&n.sounds).filter(|(_, sounds)| **sounds).map(|(told, _)| told).collect())
        };
        PitchMap::by_register(self.registers().into_iter().map(|r| (r, self.notes.iter().filter(|n| n.register == r).map(line).collect())).collect())
    }
}

/// The breath that starts people's folds `st` over their own pitch (dPa): Titze & Sundberg 1992's eq. (37), its two constants (fold_law::threshold_kpa).
pub fn threshold_dpa([still, rising]: [f64; PAIR], st: f64) -> f64 {
    const DPA_A_KPA: f64 = 10_000.0;
    DPA_A_KPA * (still + rising * semitone_ratio(st).powi(2))
}

/// A held vowel as it sounded: its level (dB re full scale), how much of it repeats (1 whole) and at what pitch (Hz), the contact's share of its cycles, and what its tension was told over its pitch (cents).
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Heard {
    pub level_db: f64,
    pub repeats: f64,
    pub hz: f64,
    pub contact: f64,
    pub told_cents: f64,
}

impl Heard {
    /// How far over its noise it repeats (dB).
    pub fn repeat_db(&self) -> f64 {
        let r = self.repeats.clamp(0.0, 1.0);
        (DB_PER_BEL * (r / (1.0 - r).max(SILENT)).max(SILENT).log10()).min(MOST_DB)
    }

    /// How far from a pitch it sounds (cents).
    pub fn off_cents(&self, hz: f64) -> f64 {
        CENTS_ST * (f0_st(self.hz) - f0_st(hz))
    }
}

/// How well `x`, its mean taken out, repeats `lag` steps on.
pub fn repeats(x: &[f64], lag: usize) -> f64 {
    if lag >= x.len() { return 0.0; }
    let (a, b) = (&x[..x.len() - lag], &x[lag..]);
    let (ab, aa, bb) = a.iter().zip(b).fold((0.0, 0.0, 0.0), |(ab, aa, bb), (p, q)| (ab + p * q, aa + p * p, bb + q * q));
    if aa * bb > 0.0 { ab / (aa * bb).sqrt() } else { 0.0 }
}

/// The cycle `x` repeats at, about the one asked (steps), and how well.
pub fn cycle(x: &[f64], asked: f64) -> (f64, f64) {
    let mean = x.iter().sum::<f64>() / x.len().max(1) as f64;
    let x: Vec<f64> = x.iter().map(|v| v - mean).collect();
    let [from, to] = SOUGHT.map(|share| (share * asked) as usize);
    let at: Vec<f64> = (from..=to.min(x.len() / 2)).map(|lag| repeats(&x, lag)).collect();
    let tops: Vec<usize> = (1..at.len().saturating_sub(1)).filter(|&k| at[k] > at[k - 1] && at[k] >= at[k + 1]).collect();
    let best = tops.iter().map(|&k| at[k]).fold(0.0, f64::max);
    let Some(&k) = tops.iter().find(|&&k| at[k] >= AS_GOOD * best) else { return (asked, 0.0) };
    let bend = at[k - 1] - TWO * at[k] + at[k + 1];
    let past = if bend < 0.0 { HALF * (at[k - 1] - at[k + 1]) / bend } else { 0.0 };
    ((from + k) as f64 + past, at[k])
}

/// The share of its cycles the folds touch for, from their contact's fastest rise to its fastest fall, in the median; none where they never do.
pub fn touching(contact: &[f64], cycle: f64) -> f64 {
    let moved: Vec<f64> = contact.windows(PAIR).map(|w| w[1] - w[0]).collect();
    let long = cycle.round().max(TWO) as usize;
    let most = |some: &[f64], sign: f64| (0..some.len()).max_by(|&a, &b| (sign * some[a]).total_cmp(&(sign * some[b]))).unwrap_or(0);
    let shares: Vec<f64> = (0..(moved.len() / long).saturating_sub(1)).map(|k| {
        let rises = k * long + most(&moved[k * long..(k + 1) * long], 1.0);
        let next = &moved[rises..(rises + long).min(moved.len())];
        if moved[rises] > 0.0 { most(next, -1.0) as f64 / long as f64 } else { 0.0 }
    }).collect();
    if shares.is_empty() { 0.0 } else { median(shares) }
}

/** A vowel held by a voice at a pitch, a register and a lung pressure (dPa), its folds' wander left out, heard over its last part. What its tension came to
be told is read as the vowel stands: let go, its folds take it with them, and where they stop it is none. */
pub fn hold(voice: &Voice, sought: &Sought, asked: (f64, f64, f64)) -> Result<Heard, String> {
    held_samples(voice, sought, asked).map(|(heard, _)| heard)
}

/// The same trial with its complete samples, so the reference and the cost probe use the same signal.
pub fn held_samples(voice: &Voice, sought: &Sought, (hz, register, dpa): (f64, f64, f64)) -> Result<(Heard, Vec<f64>), String> {
    let mut tract = voice.speaker.tract.clone();
    let begins_s = rules24().start_end_pause_s + sought.lead_s;
    let said = [("", begins_s), (OPEN, sought.vowel_s)].map(|(name, duration_s)| Segment { name: name.into(), duration_s, labels: Vec::new() });
    let mut score = GesturalScore::new();
    score.from_segments_with(&said, &mut tract, &mut |_, _| {}, &Laying { breath_lead: Some(sought.lead_s), breath_hold: Some(0.0), standing: true, parted: true, ..Laying::default() });
    score.seq[LUNG_PRESSURE].gestures.iter_mut().filter(|g| g.d_val > 0.0).for_each(|g| (g.d_val, g.slope) = (dpa, 0.0));
    score.seq[F0].gestures = vec![Gesture { duration_s: score.duration_s(), d_val: f0_st(hz), slope: 0.0, s_val: String::new(), tau_s: TAU_S, neutral: false }];
    let mut curves = voice.curves(&tract, &score);
    curves.glottis[REGISTER].iter_mut().for_each(|x| *x = register);
    curves.glottis[FLUTTER].iter_mut().for_each(|x| *x = 0.0);
    score.end_at(begins_s + sought.vowel_s);
    let trial = tract.trial_geometry.take();
    let (sound, mut synth) = crate::tally::whole(crate::tally::Piece::Sound, || voice.sound_trial(&tract, &score, &curves, Trace::pulses(), trial.as_deref()));
    let (flow, contact) = synth.passive.as_mut().and_then(|p| p.trace.take_pulses()).ok_or("a held vowel is read on the passive core")?;
    let told_cents = synth.glottis.masses.as_ref().and_then(|m| m.hold.as_ref()).map_or(0.0, |h| h.cents);
    let rate = f64::from(AUDIO_SAMPLING_RATE_HZ);
    let last = |of: usize, rate: f64| {
        let end = (((begins_s + sought.vowel_s) * rate) as usize).min(of);
        end.saturating_sub((sought.read_s * rate) as usize)..end
    };
    let steps = rate * voice.steps() as f64;
    let folds = last(flow.len(), steps);
    let (long, repeats) = cycle(&flow[folds.clone()], steps / hz);
    let part = &sound[last(sound.len(), rate)];
    let power = part.iter().map(|x| x * x).sum::<f64>() / part.len().max(1) as f64;
    let contact = touching(&contact[folds], long);
    Ok((Heard { level_db: DB_PER_BEL * (power + SILENT).log10(), repeats, hz: steps / long, contact, told_cents }, sound))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A cycle is told from one twice as long where every second differs, and its pitch between two steps.
    #[test]
    fn a_cycle_is_what_repeats() {
        let wave = |every: f64| (0..4800).map(|k| k as f64 / 100.3).map(|t| (std::f64::consts::TAU * t).sin() + every * (std::f64::consts::PI * t).sin()).collect::<Vec<f64>>();
        let (long, repeats) = cycle(&wave(0.0), 95.0);
        assert!((long - 100.3).abs() < 0.05 && repeats > 0.999, "{long} {repeats}");
        let (long, _) = cycle(&wave(0.6), 95.0);
        assert!((long - 200.6).abs() < 0.2, "{long}");
    }

    /// The contact's share is from its fastest rise to its fastest fall.
    #[test]
    fn a_contact_lasts_from_its_rise_to_its_fall() {
        let touched: Vec<f64> = (0..3000).map(|k| f64::from(u8::from(k % 100 < 40))).collect();
        assert!((touching(&touched, 100.0) - 0.4).abs() < 0.02);
        assert_eq!(touching(&vec![0.0; 3000], 100.0), 0.0);
    }

    fn note(st: f64, register: f64, ta: f64) -> Note {
        Note { st, register, ta, lc: 0.4, told_cents: vec![10.0 * st], sounds: vec![true], ..Note::default() }
    }

    /// A register not found so high or so low is its nearest's there, so that the two are asked at every pitch; between two of its notes it is read between them, at the pitches of the other register's too.
    #[test]
    fn every_pitch_has_every_register() {
        let body = Body { found: String::new(), notes: vec![note(0.0, 0.0, 0.2), note(3.0, 0.0, 0.3), note(1.5, 1.0, 0.5), note(12.0, 1.0, 0.6)] };
        let (muscles, hz) = (body.muscles(110.0), |st: f64| 110.0 * semitone_ratio(st));
        assert_eq!(muscles.rows(), 4);
        let ta = |st: f64, register: f64| (muscles.at(hz(st), register)[0] * 1e6).round() / 1e6;
        assert_eq!([ta(0.0, 1.0), ta(12.0, 0.0), ta(0.0, 0.5), ta(1.5, 0.0), ta(1.5, 1.0)], [0.5, 0.3, 0.35, 0.25, 0.5]);
    }

    #[test]
    fn measured_opening_follows_the_note_through_pitch_and_register() {
        let open = |st, register, opens_lc| Note { opens_lc, ..note(st, register, 0.2) };
        let body = Body { found: String::new(), notes: vec![
            open(0.0, 0.0, 0.4), open(12.0, 0.0, 0.3), open(6.0, 1.0, 0.2),
        ] };
        let (closed, opened) = (body.muscles(110.0), body.opened(110.0));
        let middle = 110.0 * semitone_ratio(6.0);
        assert_eq!(closed.at(110.0, 0.0), opened.at(110.0, 0.0));
        assert_eq!(opened.at(220.0, 1.0), [0.2, 0.2]);
        assert!((opened.at(middle, 0.0)[1] - 0.35).abs() < 1e-12);
        assert!((opened.at(middle, 0.5)[1] - 0.275).abs() < 1e-12);
        assert_eq!(closed.at(middle, 0.5)[1], 0.4);
    }

    /// Two bodies weighed whose notes were found at other pitches have a note at each of both's, as far as both of them reach.
    #[test]
    fn bodies_found_at_other_pitches_are_weighed_at_all_of_them() {
        let mut file = File::open().unwrap();
        let body = |notes: Vec<Note>| Body { found: String::new(), notes };
        file.speakers = [("one".into(), body(vec![note(0.0, 0.0, 0.2), note(3.0, 0.0, 0.4)])), ("other".into(), body(vec![note(0.0, 0.0, 0.4), note(1.5, 0.0, 0.8), note(6.0, 0.0, 0.8)]))].into();
        let both = file.of(&[("one".into(), 0.5), ("other".into(), 0.5)]).unwrap();
        let rounded = |x: f64| (x * 1e6).round() / 1e6;
        assert_eq!(both.notes.iter().map(|n| (n.st, rounded(n.ta), rounded(n.told_cents[0]))).collect::<Vec<_>>(), [(0.0, 0.3, 0.0), (1.5, 0.55, 15.0), (3.0, 0.6, 30.0)]);
        assert_eq!(file.of(&[("other".into(), 1.0)]).unwrap(), file.speakers["other"]);
    }
}
