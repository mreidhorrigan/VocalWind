/*!
    Whether a voice's folds swing where they are to (research/VOCALWIND_SPEAKING.md, 18).

    Nothing in the engine is voiced or voiceless. The folds swing by themselves where they stand near enough to one another
    for the pressure across them, and what the rules lay is how they stand and how the breath is behind them, so that the
    voice stops and is back when recorded speakers' does (`Laid`). Whether it did is read here from the breath through the
    folds, for every sound of a reading alike: in any language, on any body, at any pitch, spoken or sung. A sound that did
    otherwise is told with the two things that decide it, how far apart its folds stood and the pressure across them; and one
    whose folds swing at another pitch than was asked of them, with how far off it is. */
use super::passive::Breath;
use super::segments::Laid;
use crate::gestural::f0_st;
use crate::inventory::{inventory, phone, Manner};
use crate::laws::median;
use crate::measures::{pitches, Segment, VOICE_DROP_DB};
use crate::parting::CENTS_ST;
use crate::segments::is_nucleus;
use musebots_registry::arithmetic::{HALF, PAIR, QUARTER, TRIPLE};
use musebots_registry::units::{DB_AMPLITUDE, DPA_PER_CM_H2O as CM_H2O, MS_PER_SECOND};

/// How often the folds are looked at (s), and over how many of the pitch's cycles: one and a half hold a whole rise and a whole fall wherever they begin.
const HOP_S: f64 = 0.001;
const CYCLES: f64 = 1.5;
/// How long a sound's folds may do otherwise than they are meant to before it is told, two cycles of a low voice; and how long after a phrase's last sound they are looked at still (s).
const TOLD_S: f64 = 0.02;
const AFTER_S: f64 = 0.15;
/// The share of a score's sounds its report tells the pitch of beside half of them.
const NEARLY_ALL: f64 = 0.9;
/// How far from the pitch asked a sound's folds may swing before it is told (st): a quarter of a tone.
const OFF_ST: f64 = 0.5;
/// The share of a voiced closure from which its voice may end, the mouth behind it full.
const FULL_AT: f64 = 0.5;
/// How far under the vowels' the folds' swing is no swing at all (dB).
const STILL_DB: f64 = 60.0;

/// The folds about one moment: how much the flow through them both rises and falls, and how much what leaves the body does (cm3/s); how far apart they stand where they are nearest (cm2), and the pressure across them (dPa).
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Swing {
    pub flow: f64,
    pub out: f64,
    pub gap: f64,
    pub across: f64,
}

/// How much a flow both rises and falls, the lesser of the two (cm3/s): what swings does, what only climbs does not.
#[derive(Clone, Copy, Debug)]
struct Both {
    least: f64,
    most: f64,
    rises: f64,
    falls: f64,
}

impl Both {
    const NONE: Both = Both { least: f64::INFINITY, most: f64::NEG_INFINITY, rises: 0.0, falls: 0.0 };

    fn with(self, x: f64) -> Both {
        let (least, most) = (self.least.min(x), self.most.max(x));
        Both { least, most, rises: self.rises.max(x - least), falls: self.falls.max(most - x) }
    }

    fn swing(self) -> f64 {
        self.rises.min(self.falls)
    }
}

/// The folds every `HOP_S` of a record of the breath, `rate` of it a second, at the pitch `hz` says they have then.
pub fn swings(breath: &[Breath], rate: f64, hz: impl Fn(f64) -> f64) -> Vec<Swing> {
    let about = |k: usize| {
        let s = k as f64 * HOP_S;
        let half = HALF * CYCLES / hz(s);
        let at = |s: f64| ((s * rate).max(0.0) as usize).min(breath.len());
        let some = &breath[at(s - half)..at(s + half)];
        let (flow, out) = some.iter().fold((Both::NONE, Both::NONE), |(flow, out), b| (flow.with(b.flow), out.with(b.out)));
        let n = some.len().max(1) as f64;
        let mean = |of: fn(&Breath) -> f64| some.iter().map(of).sum::<f64>() / n;
        Swing { flow: flow.swing(), out: out.swing(), gap: mean(|b| b.gap), across: mean(|b| b.under - b.over) }
    };
    (0..(breath.len() as f64 / rate / HOP_S) as usize).map(about).collect()
}

/// Which of the folds' looks is at `s`, or past the last.
fn look(all: &[Swing], s: f64) -> usize {
    ((s / HOP_S).round().max(0.0) as usize).min(all.len())
}

/// A sound's middle half, from when until when (s).
fn middle_half(s: &Segment) -> [f64; PAIR] {
    [QUARTER, 1.0 - QUARTER].map(|share| s.begin_s + share * (s.end_s - s.begin_s))
}

/// The folds' looks in a sound's middle half.
fn about_middle<'a>(all: &'a [Swing], s: &Segment) -> &'a [Swing] {
    let [from, until] = middle_half(s).map(|s| look(all, s));
    &all[from..until]
}

/// How much the folds swing in a score's vowels, by the middle one of all their looks; without end where there are none.
fn of_vowels(all: &[Swing], sounds: &[Segment], of: fn(&Swing) -> f64) -> f64 {
    let looks: Vec<f64> = sounds.iter().filter(|s| is_nucleus(&s.phone)).flat_map(|s| about_middle(all, s).iter().map(of)).collect();
    if looks.is_empty() { f64::INFINITY } else { median(looks) }
}

/// How far a swing is from the vowels' (dB).
fn level_db(x: f64, vowel: f64) -> f64 {
    (DB_AMPLITUDE * (x / vowel).log10()).max(-STILL_DB)
}

/// How much of each third of one of `sounds` its folds swing in within `VOICE_DROP_DB` of the vowels, whatever was laid for them: by the breath through them, and by what of it leaves the body.
pub fn in_thirds(all: &[Swing], sounds: &[Segment], k: usize) -> [[f64; TRIPLE]; PAIR] {
    let own = &sounds[k];
    let at = |third: usize| look(all, own.begin_s + third as f64 / TRIPLE as f64 * (own.end_s - own.begin_s));
    [|x: &Swing| x.flow, |x: &Swing| x.out].map(|of: fn(&Swing) -> f64| {
        let vowels = of_vowels(all, sounds, of);
        std::array::from_fn(|third| {
            let looks = &all[at(third)..at(third + 1)];
            looks.iter().filter(|x| level_db(of(x), vowels) >= -VOICE_DROP_DB).count() as f64 / looks.len().max(1) as f64
        })
    })
}

/// What the folds are to do at a moment.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
enum Meant {
    Swing,
    Stand,
    Either,
}

/// What the folds of the sound `k` are to do at `s` (s, the score's): what the rules laid, but that a voice may be on its way as a run begins, and a voiced closure's may have ended.
fn meant(sounds: &[Segment], k: usize, laid: &Laid, s: f64) -> Meant {
    let within = |from: f64, until: f64| s >= from && s < until;
    let next_breath = |after: f64| laid.runs.iter().map(|run| run.breath_s).find(|b| *b > after).unwrap_or(f64::INFINITY);
    let stands = laid.stretches.iter().any(|x| within(x.stops_s, x.back_s.unwrap_or_else(|| next_breath(x.stops_s))))
        || laid.shut.iter().any(|x| within(x.stops_s, x.back_s))
        || laid.runs.iter().any(|run| within(run.fades_s, next_breath(run.breath_s)))
        || laid.runs.first().is_none_or(|run| s < run.breath_s);
    let sound = &sounds[k];
    let begins = laid.runs.iter().any(|run| within(run.breath_s, run.breath_s.max(sound.begin_s) + inventory().breath.voice_after_s));
    let closes = phone(&sound.phone).is_some_and(|p| matches!(p.manner, Some(Manner::Plosive | Manner::Affricate)));
    let first = k == 0 || sounds[k - 1].phone.is_empty();
    match (stands, begins, closes) {
        (true, ..) => Meant::Stand,
        (_, true, _) => Meant::Either,
        (_, _, true) if first || s > sound.begin_s + FULL_AT * (sound.end_s - sound.begin_s) => Meant::Either,
        _ => Meant::Swing,
    }
}

/**
    What one sound's folds did: how long they swung where they were to stand, and stood where they were to swing (s); and
    where they were furthest from what they were to do, how loud they swung against the vowels (dB), how far apart they stood
    (cm2) and the pressure across them (cm H2O). `off_st`: how far from the pitch asked they swung about its middle (st), none
    where they were not to, or no pitch is heard. */
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Swung {
    pub swings_s: f64,
    pub stands_s: f64,
    pub level_db: f64,
    pub gap_cm2: f64,
    pub across_cm_h2o: f64,
    pub off_st: Option<f64>,
}

impl Swung {
    /// Whether they did as they were meant to.
    pub fn as_meant(&self) -> bool {
        self.swings_s.max(self.stands_s) < TOLD_S
    }
}

/**
    What the folds of each of a score's `sounds`, on its own time, did beside what was `laid` for them, by its breath's
    record. They swing where the flow through them does within `VOICE_DROP_DB` of the vowels', as a recorded voice is judged to be
    on, or in a phrase's first sound, whose voice is still growing, of what it does about that sound's middle, itself a voice; where they are to stand, only as much of that counts as is heard outside the body, for that is how the speakers' own
    times were read: folds still swinging behind a mouth already shut are no fault. A phrase's last sound has the silence after it
    too. Their pitch is heard in that flow, over each sound's middle half, as a recorded voice's is, against the `hz` asked. */
pub fn swung(sounds: &[Segment], laid: &Laid, breath: &[Breath], rate: f64, hz: impl Fn(f64) -> f64) -> Result<Vec<Swung>, String> {
    let all = swings(breath, rate, &hz);
    let flow: Vec<f64> = breath.iter().map(|b| b.flow).collect();
    let heard_st = pitches(&flow, rate, &sounds.iter().flat_map(middle_half).collect::<Vec<f64>>())?;
    let (within, heard) = (of_vowels(&all, sounds, |x| x.flow), of_vowels(&all, sounds, |x| x.out));
    let did = |k: usize| {
        let middle_s = HALF * (sounds[k].begin_s + sounds[k].end_s);
        let mut out = Swung { off_st: heard_st[PAIR * k].filter(|_| meant(sounds, k, laid, middle_s) == Meant::Swing).map(|st| st - f0_st(hz(middle_s))), ..Swung::default() };
        let mut worst = 0.0;
        let grown = median(about_middle(&all, &sounds[k]).iter().map(|x| x.flow).collect());
        let first = k == 0 || sounds[k - 1].phone.is_empty();
        let within = if first && level_db(grown, within) >= -VOICE_DROP_DB { grown.min(within) } else { within };
        let last = sounds.get(k + 1).is_none_or(|next| next.phone.is_empty());
        let until = sounds[k].end_s + if last { sounds.get(k + 1).map_or(AFTER_S, |next| (next.end_s - next.begin_s).min(AFTER_S)) } else { 0.0 };
        for i in look(&all, sounds[k].begin_s)..look(&all, until) {
            let x = &all[i];
            let (out_db, flow_db) = (level_db(x.out, heard), level_db(x.flow, within));
            let (wrong, db) = match meant(sounds, k, laid, i as f64 * HOP_S) {
                Meant::Stand if out_db > -VOICE_DROP_DB => (&mut out.swings_s, out_db),
                Meant::Swing if flow_db < -VOICE_DROP_DB => (&mut out.stands_s, flow_db),
                _ => continue,
            };
            *wrong += HOP_S;
            if (db + VOICE_DROP_DB).abs() > worst {
                worst = (db + VOICE_DROP_DB).abs();
                (out.level_db, out.gap_cm2, out.across_cm_h2o) = (db, x.gap, x.across / CM_H2O);
            }
        }
        out
    };
    Ok((0..sounds.len()).map(|k| if sounds[k].phone.is_empty() { Swung::default() } else { did(k) }).collect())
}

/// Every sound whose folds did otherwise than they were to, or swung off their pitch, one a line, each time `origin_s` after the score's; how many of all did not; and how near their pitch half of those heard lie, and nine in ten.
pub fn told(sounds: &[Segment], swung: &[Swung], origin_s: f64) -> String {
    let beside = |k: Option<usize>| k.and_then(|k| sounds.get(k)).map_or("|", |s| if s.phone.is_empty() { "|" } else { &s.phone });
    let ms = |s: f64| MS_PER_SECOND * s;
    let place = |k: usize| {
        let [name, before, after] = [Some(k), k.checked_sub(1), Some(k + 1)].map(beside);
        format!("{:8.3} {before:>4} [{name}] {after:<4} the folds", origin_s + sounds[k].begin_s)
    };
    let line = |(k, x): (usize, &Swung)| {
        let did = if x.swings_s > x.stands_s { format!("swing {:.0} ms where they are to stand", ms(x.swings_s)) } else { format!("stand {:.0} ms where they are to swing", ms(x.stands_s)) };
        format!("{} {did}: {:.0} dB from the vowels', {:.3} cm2 apart, {:.1} cm H2O across them\n", place(k), x.level_db, x.gap_cm2, x.across_cm_h2o)
    };
    let cents = |st: f64| CENTS_ST * st;
    let astray = |(k, x): (usize, &Swung)| x.off_st.filter(|st| st.abs() >= OFF_ST).map(|st| format!("{} swing {:+.0} cents from their pitch\n", place(k), cents(st)));
    let wrong: Vec<String> = swung.iter().enumerate().filter(|(_, x)| !x.as_meant()).map(line).collect();
    let said = sounds.iter().filter(|s| !s.phone.is_empty()).count();
    let mut off: Vec<f64> = swung.iter().filter_map(|x| x.off_st).map(f64::abs).collect();
    off.sort_by(f64::total_cmp);
    let within = |share: f64| cents(off[(share * (off.len() - 1) as f64).round() as usize]);
    let pitched = if off.is_empty() { String::new() } else { format!("{} heard at a pitch: half of them within {:.0} cents of theirs, nine in ten within {:.0}\n", off.len(), within(HALF), within(NEARLY_ALL)) };
    format!("{}{}{} of {said} sounds' folds did as they were to\n{pitched}", wrong.concat(), swung.iter().enumerate().filter_map(astray).collect::<String>(), said - wrong.len())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::v24::segments::{Run, Stretch};
    use std::f64::consts::TAU;

    const RATE: f64 = 48000.0;
    const PITCH_HZ: f64 = 100.0;

    /// "a t a b a p": its sounds, and what was laid of them.
    fn said() -> (Vec<Segment>, Laid) {
        let ends = [("", 0.2), ("a", 0.4), ("t", 0.5), ("a", 0.7), ("b", 0.8), ("a", 1.0), ("p", 1.1)];
        let sounds = (0..ends.len()).map(|k| Segment::of(ends[k].0, 0, if k == 0 { 0.0 } else { ends[k - 1].1 }, ends[k].1)).collect();
        let stands = |stops_s: f64, back_s: Option<f64>| Stretch { stops_s, back_s, shuts: true, ..Stretch::default() };
        (sounds, Laid { stretches: vec![stands(0.41, Some(0.52)), stands(1.01, None)], runs: vec![Run { breath_s: 0.1, rises_s: 0.1, let_go_s: 1.05, fades_s: 1.1, ..Run::default() }], ..Laid::default() })
    }

    /// Folds that swing as `loud` says at each time (s), on a flow that climbs.
    fn breath(loud: impl Fn(f64) -> f64) -> Vec<Breath> {
        let at = |s: f64| {
            let flow = 200.0 + 100.0 * s + 100.0 * loud(s) * (TAU * PITCH_HZ * s).sin();
            Breath { flow, out: 0.8 * flow, under: 8.0 * CM_H2O, over: CM_H2O, gap: 0.1, contact: 0.0, least: 1.0, from_lips_cm: 0.0, thinnest: 0.0, port: 0.0 }
        };
        (0..(1.3 * RATE) as usize).map(|i| at(i as f64 / RATE)).collect()
    }

    fn as_meant(s: f64) -> f64 {
        f64::from([(0.2, 0.41), (0.52, 0.76), (0.8, 1.01)].iter().any(|&(from, until)| s >= from && s < until))
    }

    /** Folds that swing in the vowels and into a voiced closure, and stand through the voiceless ones and after the last, do as they were to, whatever a flow climbs by meanwhile. */
    #[test]
    fn folds_that_do_as_they_are_to_are_told_of_none() {
        let (sounds, laid) = said();
        let did = swung(&sounds, &laid, &breath(as_meant), RATE, |_| PITCH_HZ).unwrap();
        assert!(did.iter().all(Swung::as_meant), "{did:?}");
        assert_eq!(told(&sounds, &did, 0.0), "6 of 6 sounds' folds did as they were to\n4 heard at a pitch: half of them within 0 cents of theirs, nine in ten within 0\n");
    }

    /** How much of a sound's thirds its folds swing in is read as they do, whatever was laid for them: all of a vowel's, none of a [t]'s, and behind a [b]'s shut lips the first of its thirds, of which nothing leaves the body. */
    #[test]
    fn folds_are_read_a_third_at_a_time() {
        let (sounds, _) = said();
        let mut breath = breath(|s| if (0.7..0.733).contains(&s) { 1.0 } else { as_meant(s) * f64::from(!(0.7..0.8).contains(&s)) });
        breath.iter_mut().enumerate().filter(|(i, _)| (0.7..0.8).contains(&(*i as f64 / RATE))).for_each(|(_, b)| b.out = 0.0);
        let all = swings(&breath, RATE, |_| PITCH_HZ);
        let of = |k: usize| in_thirds(&all, &sounds, k).map(|thirds| thirds.map(f64::round));
        assert_eq!((of(3), of(2), of(4)), ([[1.0; 3]; 2], [[0.0; 3]; 2], [[1.0, 0.0, 0.0], [0.0; 3]]));
    }

    /** Folds that swing at another pitch than was asked of them are told of it, by how far; half a tone's quarter is let pass. */
    #[test]
    fn folds_off_their_pitch_are_told_by_how_far() {
        let (sounds, laid) = said();
        let asked = |cents: f64| told(&sounds, &swung(&sounds, &laid, &breath(as_meant), RATE, |_| PITCH_HZ * (-cents / 1200.0).exp2()).unwrap(), 0.0);
        assert!(asked(-80.0).contains("the folds swing -80 cents from their pitch\n") && !asked(-20.0).contains("from their pitch"), "{}", asked(-80.0));
    }

    /** Folds still swinging behind a mouth that is shut are none of what is told: nothing of it is heard. */
    #[test]
    fn a_shut_mouth_hides_the_folds() {
        let (sounds, laid) = said();
        let shut = |s: f64| (0.4..0.48).contains(&s);
        let mut breath = breath(|s| if shut(s) { 1.0 } else { as_meant(s) });
        breath.iter_mut().enumerate().filter(|(i, _)| shut(*i as f64 / RATE)).for_each(|(_, b)| b.out = 0.0);
        let did = swung(&sounds, &laid, &breath, RATE, |_| PITCH_HZ).unwrap();
        assert!(did.iter().all(Swung::as_meant), "{did:?}");
    }

    /** A first [z]'s folds are held to what they do about its middle, where that is a voice; where it is none, they are told of as standing. */
    #[test]
    fn a_first_sounds_folds_grow() {
        let sounds = vec![Segment::of("", 0, 0.0, 0.2), Segment::of("z", 0, 0.2, 0.3), Segment::of("a", 0, 0.3, 0.6)];
        let laid = Laid { runs: vec![Run { breath_s: 0.1, rises_s: 0.1, let_go_s: 0.55, fades_s: 0.6, ..Run::default() }], ..Laid::default() };
        let stands_s = |most: f64| {
            let grows = |s: f64| if s < 0.3 { most * ((s - 0.15) / 0.1).clamp(0.0, 1.0) } else { f64::from(s < 0.6) };
            swung(&sounds, &laid, &breath(grows), RATE, |_| PITCH_HZ).unwrap()[1].stands_s
        };
        assert!(stands_s(0.4) < 0.01 && stands_s(0.2) > 0.07, "{} {}", stands_s(0.4), stands_s(0.2));
    }

    /** Folds that swing again behind a last [p]'s release are told of it, and those that stand a while in a vowel are of that, each for as long as it was and with what was across them. */
    #[test]
    fn folds_that_do_otherwise_are_told_with_what_decides_it() {
        let (sounds, laid) = said();
        let again = |s: f64| if (1.12..1.2).contains(&s) { 0.5 } else if (0.58..0.64).contains(&s) { 0.0 } else { as_meant(s) };
        let did = swung(&sounds, &laid, &breath(again), RATE, |_| PITCH_HZ).unwrap();
        let wrong: Vec<usize> = (0..did.len()).filter(|&k| !did[k].as_meant()).collect();
        assert_eq!(wrong, [3, 6]);
        let (vowel, last) = (did[3], did[6]);
        assert!((vowel.stands_s - 0.06).abs() < 0.02 && vowel.swings_s < 0.01, "{vowel:?}");
        assert!((last.swings_s - 0.08).abs() < 0.02 && (last.level_db + 6.0).abs() < 0.5 && (last.gap_cm2 - 0.1).abs() < 1e-9 && (last.across_cm_h2o - 7.0).abs() < 1e-9, "{last:?}");
        let told = told(&sounds, &did, 0.5);
        assert!(told.contains("   1.500    a [p] |") && told.contains("4 of 6 sounds' folds did as they were to\n"), "{told}");
    }
}
