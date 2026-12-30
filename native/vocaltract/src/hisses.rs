/*!
    The passage each hiss is made through (research/VOCALWIND_SPEAKING.md, "A hiss's breath").

    VocalTractLab's speakers have every fricative at one area, 0.15 cm2, which nobody measured. People's follow from what
    their breath does there, measured under the folds, above them and at the lips at once (languages/phones.json `hisses`):
    the flow over the speed Bernoulli's law gives it at the pressure the folds leave, each place's the mean of the two
    sounds made there. A body's own shape of the place is given that area as VocalTractLab's tongue keeps a channel open, by
    how far its sides are braced, and the lips' by what the lower lip leaves open on the teeth; its place along the tract is its
    own.

    In front of that passage a hiss rings, and there a speaker's shape is moved to ring as recorded speakers' hisses do
    (`Found`; research/VOCALWIND_FITS.md, "The hisses' mouth shapes"). */
use crate::carry::least_closable_area;
use crate::inventory::{inventory, phone, Articulator, Blown};
use crate::{made, marks};
use crate::v24::constants::AMBIENT_DENSITY_CGS;
use crate::v24::tube::NUM_PHARYNX_SECTIONS;
use crate::v24::tract::{VocalTract, LD, NUM_PARAMS, TBX, TBY, TCX, TCY, TRX, TRY, TS2, TS3, TTX, TTY};
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, BTreeSet};
use musebots_registry::arithmetic::TWO;

/// By how much each parameter of a speaker's shapes for a hiss is moved, by the shape: the same beside every vowel.
pub type Moved = BTreeMap<String, BTreeMap<String, f64>>;

/// What was found of each speaker's shapes for its hisses (voices/hiss-shapes.json; native/voice-tuner, `vtl-tune hisses`): fitted, nobody having measured these speakers' own.
#[derive(Clone, Debug, Default, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct Found {
    pub about: String,
    pub speakers: BTreeMap<String, Moved>,
}

impl Found {
    pub fn path() -> String {
        format!("{}/voices/hiss-shapes.json", crate::home())
    }

    /// What was found so far: nothing where there is no such file yet.
    pub fn open() -> Result<Found, String> {
        let path = Found::path();
        match std::fs::read_to_string(&path) {
            Ok(text) => serde_json::from_str(&text).map_err(|e| format!("{path}: {e}")),
            Err(e) if e.kind() == std::io::ErrorKind::NotFound => Ok(Found::default()),
            Err(e) => Err(format!("{path}: {e}")),
        }
    }

    pub fn write(&self) -> Result<(), String> {
        let path = Found::path();
        let text = serde_json::to_string_pretty(self).map_err(|e| format!("{path}: {e}"))?;
        std::fs::write(&path, text + "\n").map_err(|e| format!("{path}: {e}"))
    }
}

/// The step an articulator is raised by until its shape is no wider than its passage, of its height's range; and how many it may take.
const RAISED_BY: f64 = 0.005;
const RAISINGS: usize = 60;
/// How much wider than its passage a shape may stand and be taken as at it, and one of two passages than the other and they be taken as one: the geometry's own rounding.
pub(crate) const WITHIN: f64 = 1e-6;

/// The hisses whose breath was measured above the folds and under them.
pub fn all() -> impl Iterator<Item = &'static str> {
    inventory().hisses.measured.keys().map(|name| name.as_str())
}

/// The sounds the folds alone make, and the breath measured through each, a centimetre of the folds' length (cm3/s).
pub fn at_folds() -> impl Iterator<Item = (&'static str, f64)> {
    inventory().hisses.at_folds.iter().map(|(name, flow)| (name.as_str(), *flow))
}

/// The hiss a sound is taken as, at the mouth or at the folds, a marked one as its letter; itself where it is taken as none.
pub fn taken_as(name: &str) -> &str {
    let name = marks::letter(name);
    inventory().hisses.like.get(name).map_or(name, |like| like.as_str())
}

/// The measured hiss a sound is or is taken as; none for a sound that is none made at the mouth.
pub fn measured(name: &str) -> Option<&'static str> {
    inventory().hisses.measured.get_key_value(taken_as(name)).map(|(name, _)| name.as_str())
}

/// A sound's name as a language's speakers' own sounds are counted by: an [ɦ], their [h] between two voices, that [h].
pub fn counted(name: &str) -> &str {
    Some(taken_as(name)).filter(|like| inventory().hisses.at_folds.contains_key(*like)).unwrap_or(name)
}

/// The share of the breath's pressure the folds take in a hiss.
pub fn across_folds(name: &str) -> Option<f64> {
    let b = inventory().hisses.measured[measured(name)?];
    Some(b.across_folds_dpa / b.breath_dpa)
}

/// The area the flow of a hiss goes through at Bernoulli's speed (cm2).
fn passed(b: Blown) -> f64 {
    b.flow_cm3_s / (TWO * (b.breath_dpa - b.across_folds_dpa) / AMBIENT_DENSITY_CGS).sqrt()
}

/// The passage of the hisses made with an oral shape (cm2), and the articulator that makes it; none for a shape no hiss is made with.
pub(crate) fn passage(oral: &str) -> Option<(f64, Articulator)> {
    let plain = made::plain(oral);
    let made = || inventory().phones.iter().filter(|(_, p)| p.oral.as_deref() == Some(plain.as_str()));
    let blown: BTreeSet<&str> = made().filter_map(|(name, _)| measured(name)).collect();
    let articulator = made().find_map(|(_, p)| p.articulator)?;
    let sum: f64 = blown.iter().map(|name| passed(inventory().hisses.measured[*name])).sum();
    (!blown.is_empty()).then_some((sum / blown.len() as f64, articulator))
}

/**
    A hiss's shape given its passage: a channel along the tongue as wide as its braced sides keep it (tongue.rs), or beside it
    as far as a lateral's are let down, or the lower lip's on the teeth as wide as it leaves them (`lay_passages`); or two lips
    that would shut let off until they are as far apart, nothing between them keeping it open; and its
    articulator raised, where that is not what bounds it, until it is. Another sound's is left as it is. `on`: a tract to try it on. An error where it cannot have it. */
pub fn lay_passage(on: &mut VocalTract, name: &str, shape: &mut [f64; NUM_PARAMS]) -> Result<(), String> {
    let Some((area, articulator)) = passage(name.split('(').next().unwrap_or(name)) else { return Ok(()) };
    let (height, closes) = match articulator {
        Articulator::Lips => (LD, -1.0),
        Articulator::TongueTip => (TTY, 1.0),
        Articulator::TongueBody => (TCY, 1.0),
        Articulator::Glottis => return Ok(()),
    };
    if articulator == Articulator::Lips {
        let own = std::mem::replace(shape, made::lips_let_off(on, *shape, area, false));
        if *shape != own {
            return Ok(());
        }
    } else {
        let missing = || format!("{name}: no tongue's side keeps {area:.3} cm2 open");
        for side in [TS2, TS3] {
            if VocalTract::side_braced(shape[side]) == 1.0 {
                shape[side] = VocalTract::braced_side(area).ok_or_else(missing)?;
            } else if VocalTract::side_lowered(shape[side]) {
                shape[side] = on.lowered_side(area).ok_or_else(missing)?;
            }
        }
    }
    let step = closes * RAISED_BY * (on.param[height].max - on.param[height].min);
    let own = shape[height];
    let reached = (0..RAISINGS).any(|k| {
        shape[height] = own + k as f64 * step;
        on.calculate(&shape[..]);
        let tube = on.tube();
        made::mouth_least(name, &tube).unwrap_or_else(|| least_closable_area(&tube)) <= area * (1.0 + WITHIN)
    });
    if !reached {
        return Err(format!("{name}: its articulator does not reach {area:.3} cm2"));
    }
    if made::mouth_least(name, &on.tube()).is_some() {
        *shape = made::cleared(on, *shape);
    }
    Ok(())
}

/// What VocalWind has of a tract's anatomy beside VocalTractLab's: the passage the lower lip and the tongue leave on the teeth, the mean of the hisses' the lip makes there, and what a tongue let down leaves beside it; its tongue's sides sooner to a hiss than its middle, and later away; each articulator's own time; which of its consonants are made in the throat; and how far the tongue goes with its vowel in the others.
pub fn own_anatomy(tract: &mut VocalTract) {
    tract.anatomy.beside_tongue_cm2 = Some(inventory().laterals.beside_cm2);
    tract.anatomy.on_teeth_cm2 = tract.shapes.iter().filter_map(|(name, _)| passage(name.split('(').next()?)).find(|(_, by)| *by == Articulator::Lips).map(|(area, _)| area);
    tract.anatomy.sides_lead = Some(inventory().hisses.sides_lead);
    tract.anatomy.own_times = true;
    let mut on = tract.clone();
    let mut in_the_throat = |shape: &[f64; NUM_PARAMS]| {
        on.calculate(&shape[..]);
        let areas = on.tube().area_cm2;
        (0..areas.len()).min_by(|&a, &b| areas[a].total_cmp(&areas[b])).is_some_and(|k| k < NUM_PHARYNX_SECTIONS)
    };
    let consonants = || tract.shapes.iter().filter_map(|(name, shape)| Some((name.strip_suffix("(a)")?, shape)));
    let made_there: Vec<String> = consonants().filter(|(_, shape)| in_the_throat(shape)).map(|(name, _)| name.to_string()).collect();
    let follows = consonants().map(|(name, _)| name).filter(|name| !made_there.iter().any(|there| there == name)).filter_map(|name| Some((name.to_string(), followed(tract, name)?))).collect();
    (tract.anatomy.in_the_throat, tract.anatomy.follows) = (made_there, follows);
}

/// How far one of a tract's consonants goes with the vowel beside it (`followed`), read again from its shapes as they now are.
pub fn follow(tract: &mut VocalTract, name: &str) {
    if let Some(share) = followed(tract, name).filter(|_| tract.anatomy.follows.contains_key(name)) {
        tract.anatomy.follows.insert(name.to_string(), share);
    }
}

/**
    How far each of the tongue's parameters goes with the vowel beside a consonant (0 not at all, 1 all the way): the
    slope of the consonant's shapes on the vowels', over the three the speaker was scanned holding it beside, by least squares. The tip that
    makes a consonant, and the height of a tongue's body that does, are its own; so are the jaw, the lips and the tongue's sides. None without all of the scans. */
fn followed(tract: &VocalTract, name: &str) -> Option<[f64; NUM_PARAMS]> {
    const BESIDE: [&str; 3] = ["a", "i", "u"];
    let vowels: Vec<[f64; NUM_PARAMS]> = BESIDE.iter().map(|v| tract.shape(v)).collect::<Option<_>>()?;
    let shapes: Vec<[f64; NUM_PARAMS]> = BESIDE.iter().map(|v| tract.shape(&format!("{name}({v})"))).collect::<Option<_>>()?;
    let own: &[usize] = match name.split('-').next() {
        Some("tt") => &[TTX, TTY],
        Some("tb") => &[TCY, TBY],
        _ => &[],
    };
    let mut share = [0.0; NUM_PARAMS];
    for k in [TCX, TCY, TTX, TTY, TBX, TBY, TRX, TRY].into_iter().filter(|k| !own.contains(k)) {
        let mean = |of: &[[f64; NUM_PARAMS]]| of.iter().map(|shape| shape[k]).sum::<f64>() / of.len() as f64;
        let (v, c) = (mean(&vowels), mean(&shapes));
        let (along, over) = vowels.iter().zip(&shapes).fold((0.0, 0.0), |(along, over), (x, y)| (along + (x[k] - v) * (y[k] - c), over + (x[k] - v).powi(2)));
        share[k] = if over > 0.0 { (along / over).clamp(0.0, 1.0) } else { 0.0 };
    }
    Some(share)
}

/// Whether a sound may ask for a speaker's shape of this name, beside a vowel (`(a)`) or alone: for a scan as it was, kept beside what was made of it (`(a)-raw`), none does.
pub fn asked_for(shape: &str) -> bool {
    shape.split_once('(').is_none_or(|(_, beside)| beside.ends_with(')'))
}

/// A tract's own anatomy (`own_anatomy`), and of its shapes that are asked for the closures shut (made.rs `shut`) and the hisses each with its passage (`lay_passage`).
pub fn lay_passages(tract: &mut VocalTract) -> Result<(), String> {
    own_anatomy(tract);
    let mut on = tract.clone();
    tract.shapes.iter_mut().filter(|(name, _)| asked_for(name)).try_for_each(|(name, shape)| {
        *shape = crate::made::shut(&mut on, name, *shape)?;
        lay_passage(&mut on, name, shape)
    })
}

/// The voiceless hiss made where a hiss is: itself, or for a voiced one the one with its oral shape.
pub fn voiceless(name: &str) -> &str {
    let Some(own) = phone(name).filter(|p| p.voiced == Some(true)) else { return name };
    inventory().phones.iter().find(|(_, p)| p.voiced == Some(false) && p.oral.is_some() && p.oral == own.oral).map_or(name, |(n, _)| n)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::v24::speaker::Speaker;
    use crate::v24::tract::{HY, LP};

    /** The passages people's flow and pressure give: a fine one at the ridge, a wider one behind it, the lips' between. */
    #[test]
    fn the_passages_are_the_flow_over_its_speed() {
        for (oral, cm2) in [("tt-alveolar-fricative", 0.089), ("tt-postalveolar-fricative", 0.126), ("ll-dental-fricative", 0.086)] {
            let (area, _) = passage(oral).unwrap();
            assert!((area - cm2).abs() < 1e-3, "{oral}: {area}");
        }
        assert!(passage("tt-alveolar-closure").is_none() && passage("a").is_none());
        assert_eq!((voiceless("z"), voiceless("s"), voiceless("D")), ("s", "s", "T"));
        assert!((across_folds("z").unwrap() - 0.564).abs() < 1e-3 && across_folds("T") == across_folds("f") && across_folds("a").is_none());
    }

    /// JD2's tract, where its file is on this machine.
    fn jd2() -> Option<VocalTract> {
        let file = crate::blend::Voices::read(&crate::blend::voices_file()).unwrap().file(&crate::blend::synthesis_home(), "JD2").unwrap();
        if !std::path::Path::new(&file).exists() {
            eprintln!("skipped: JD2's file is not on this machine");
            return None;
        }
        Some(VocalTract { mended: true, ..Speaker::read(&file).unwrap_or_else(|e| panic!("{e}")).tract })
    }

    /** As the tongue comes to a hiss between vowels and leaves it, its groove is there before it is near and until it has gone: from the hiss's beginning to its end narrower than an approximant's passage, and at no moment pinched to under three quarters of its own, whichever vowel it goes to. */
    #[test]
    fn no_hiss_is_pinched_as_it_comes_or_goes() {
        const BESIDE_S: f64 = 0.12;
        const LASTS_S: f64 = 0.09;
        const EVERY_S: f64 = 1.0 / 400.0;
        let Some(mut tract) = jd2() else { return };
        lay_passages(&mut tract).unwrap();
        let asked = crate::v24::segments::Laying { standing: true, parted: true, ..Default::default() };
        let mut astray = Vec::new();
        for hiss in ["s", "z", "S", "Z", "T", "D"] {
            let (area, _) = passage(phone(hiss).unwrap().oral.as_deref().unwrap()).unwrap();
            for (before, after) in [("a", "i"), ("i", "u"), ("u", "@"), ("@", "a"), ("a", "u"), ("@", "i")] {
                let segments = [("", BESIDE_S), (before, BESIDE_S), (hiss, LASTS_S), (after, BESIDE_S), ("", BESIDE_S)].map(|(name, duration_s)| crate::segments::Segment { name: name.into(), duration_s, labels: Vec::new() });
                let mut score = crate::v24::gestural::GesturalScore::new();
                score.from_segments_with(&segments, &mut tract, &mut |_, _| {}, &asked);
                let begins = 2.0 * BESIDE_S;
                let mut at = begins - LASTS_S;
                while at < begins + 2.0 * LASTS_S {
                    tract.calculate(&score.tract_params_at(&tract, at));
                    let least = least_closable_area(&tract.tube());
                    if least < 0.75 * area || ((begins..begins + LASTS_S).contains(&at) && least > inventory().made.open_cm2) {
                        astray.push(format!("[{before} {hiss} {after}] {least:.3} cm2 of its {area:.3} at {:.0} ms", 1000.0 * (at - begins)));
                    }
                    at += EVERY_S;
                }
            }
        }
        assert!(astray.is_empty(), "{}", astray.join("\n"));
    }

    /** A hiss held long between two vowels alike comes to where a score holds it beside that vowel, its jaw and its lips with its tongue: within 7% of each parameter's range. */
    #[test]
    fn a_hiss_is_held_at_the_whole_of_its_shape() {
        const LASTS_S: f64 = 0.3;
        const AT_S: f64 = 0.8;
        let Some(mut tract) = jd2() else { return };
        lay_passages(&mut tract).unwrap();
        let asked = crate::v24::segments::Laying { standing: true, parted: true, ..Default::default() };
        let mut short = Vec::new();
        for hiss in ["s", "S", "f"] {
            let shape = phone(hiss).unwrap().oral.as_deref().unwrap();
            for vowel in ["a", "i", "u"] {
                let segments = ["", vowel, hiss, vowel, ""].map(|name| crate::segments::Segment { name: name.into(), duration_s: LASTS_S, labels: Vec::new() });
                let mut score = crate::v24::gestural::GesturalScore::new();
                score.from_segments_with(&segments, &mut tract, &mut |_, _| {}, &asked);
                let (stands, held) = (score.tract_params_at(&tract, AT_S), crate::v24::gestural::held_beside(&tract, shape, vowel).unwrap());
                let off = |k: &usize| (stands[*k] - held[*k]).abs() / (tract.param[*k].max - tract.param[*k].min);
                short.extend((0..NUM_PARAMS).filter(|k| off(k) > 0.07).map(|k| format!("[{vowel} {hiss} {vowel}] {} {:.0}% off", tract.param[k].name, 100.0 * off(&k))));
            }
        }
        assert!(short.is_empty(), "{}", short.join("\n"));
        assert!(crate::v24::gestural::held_beside(&tract, "tt-no-such", "a").is_none());
    }

    /** A consonant of the mouth leaves the larynx where its vowels have it, however low it stood as its own shape was scanned; without the anatomy that says so it is moved. */
    #[test]
    fn a_consonant_of_the_mouth_leaves_the_larynx() {
        const LASTS_S: f64 = 0.12;
        let Some(raw) = jd2() else { return };
        let mut own = raw.clone();
        own_anatomy(&mut own);
        assert!(!own.anatomy.in_the_throat.iter().any(|name| name.starts_with("tb-velar") || name.starts_with("tb-palatal")), "{:?}", own.anatomy.in_the_throat);
        let asked = crate::v24::segments::Laying { standing: true, parted: true, ..Default::default() };
        let segments = ["", "a", "t", "a", "k", "a", "p", "a", ""].map(|name| crate::segments::Segment { name: name.into(), duration_s: LASTS_S, labels: Vec::new() });
        let swings = |tract: &mut VocalTract| {
            let mut score = crate::v24::gestural::GesturalScore::new();
            score.from_segments_with(&segments, tract, &mut |_, _| {}, &asked);
            let heights: Vec<f64> = (1..8).flat_map(|k| [0.25, 0.5, 0.75].map(|x| (k as f64 + x) * LASTS_S)).map(|s| score.tract_params_at(tract, s)[HY]).collect();
            heights.iter().fold(f64::NEG_INFINITY, |a, &b| a.max(b)) - heights.iter().fold(f64::INFINITY, |a, &b| a.min(b))
        };
        let (still, moved) = (swings(&mut own), swings(&mut raw.clone()));
        assert!(still < 0.01 && moved > 0.3, "{still} and {moved} cm");
    }

    /** A tongue's consonant between rounded vowels leaves the lips no less rounded than they are, and between open ones as its own shape has them; without the anatomy that says so it spreads the rounded ones'. */
    #[test]
    fn a_consonant_of_the_tongue_leaves_the_lips_rounded() {
        const LASTS_S: f64 = 0.12;
        let Some(raw) = jd2() else { return };
        let mut own = raw.clone();
        own_anatomy(&mut own);
        let asked = crate::v24::segments::Laying { standing: true, parted: true, ..Default::default() };
        let lips = |tract: &mut VocalTract, vowel: &str| {
            let segments = ["", vowel, "t", vowel, ""].map(|name| crate::segments::Segment { name: name.into(), duration_s: LASTS_S, labels: Vec::new() });
            let mut score = crate::v24::gestural::GesturalScore::new();
            score.from_segments_with(&segments, tract, &mut |_, _| {}, &asked);
            [1.5, 2.5].map(|k| score.tract_params_at(tract, k * LASTS_S)).map(|at| [at[LP], at[LD]])
        };
        let ([[lp, ld], [through, apart]], [_, [_, spread]]) = (lips(&mut own, "u"), lips(&mut raw.clone(), "u"));
        assert!(through > lp - 0.02 && apart < ld + 0.02 && spread > ld + 0.3, "{through} for {lp}, {apart} for {ld}, {spread} cm");
        let (open, scanned) = (lips(&mut own, "a")[1], lips(&mut raw.clone(), "a")[1]);
        assert!(open.iter().zip(scanned).all(|(x, was)| (x - was).abs() < 0.05), "{open:?} for {scanned:?}");
    }

    /** Beside a vowel it was scanned with a consonant keeps its scan; beside another its tongue goes on with it, its tip and its passage staying. */
    #[test]
    fn a_consonant_s_tongue_goes_with_its_vowel() {
        const LASTS_S: f64 = 0.12;
        const SHUT: f64 = 2.3;
        let Some(raw) = jd2() else { return };
        let mut own = raw.clone();
        own_anatomy(&mut own);
        let asked = crate::v24::segments::Laying { standing: true, parted: true, ..Default::default() };
        let held = |tract: &VocalTract, vowel: &str| {
            let mut tract = tract.clone();
            let segments = ["", vowel, "t", vowel, ""].map(|name| crate::segments::Segment { name: name.into(), duration_s: LASTS_S, labels: Vec::new() });
            let mut score = crate::v24::gestural::GesturalScore::new();
            score.from_segments_with(&segments, &mut tract, &mut |_, _| {}, &asked);
            let shape = score.tract_params_at(&tract, SHUT * LASTS_S);
            tract.calculate(&shape);
            (shape, least_closable_area(&tract.tube()))
        };
        let mut without = own.clone();
        without.anatomy.follows.clear();
        for scanned in ["a", "i", "u"] {
            let (with, was) = (held(&own, scanned).0, held(&without, scanned).0);
            assert!([TCX, TBX, TBY, TRX].iter().all(|&k| (with[k] - was[k]).abs() < 0.02), "{scanned}");
        }
        let far = "O";
        let vowel = own.shape(far).unwrap();
        let ((with, area), (was, _)) = (held(&own, far), held(&without, far));
        let nearer = [TCX, TBX, TBY, TRX].iter().filter(|&&k| (with[k] - vowel[k]).abs() < (was[k] - vowel[k]).abs()).count();
        assert!(nearer >= 3 && area < 1e-2, "{nearer} of 4 nearer the vowel, {area} cm2 at the tip");
    }

    /** Each of a speaker's hisses has its passage afterwards, by its sides' bracing and its articulator's height alone; no other shape is touched. */
    #[test]
    fn a_speaker_s_hisses_are_brought_to_their_passages() {
        let Some(mut tract) = jd2() else { return };
        let before = tract.shapes.clone();
        lay_passages(&mut tract).unwrap();
        let mut brought = 0;
        for ((name, was), (_, is)) in before.iter().zip(&tract.shapes.clone()) {
            let moved: Vec<usize> = (0..NUM_PARAMS).filter(|&k| was[k] != is[k]).collect();
            let Some((area, _)) = passage(name.split('(').next().unwrap()) else {
                assert!(moved.is_empty(), "{name}");
                continue;
            };
            tract.calculate(is);
            let least = least_closable_area(&tract.tube());
            assert!((least - area).abs() < 1e-3 * area, "{name}: {least} for {area}");
            assert!(moved.iter().all(|k| [LD, TTY, TCY, TS2, TS3].contains(k)), "{name}: {moved:?}");
            brought += 1;
        }
        assert!(brought >= 15, "{brought}");
    }
}
