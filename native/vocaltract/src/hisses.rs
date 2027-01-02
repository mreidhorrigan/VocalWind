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
use crate::rules::rules24;
use crate::still::{Noise, Still};
use crate::{made, marks};
use crate::v24::constants::AMBIENT_DENSITY_CGS;
use crate::v24::tds::LIPS_JET;
use crate::v24::tube::{self, NUM_PHARYNX_SECTIONS};
use crate::v24::tract::{VocalTract, LD, NUM_PARAMS, TBX, TBY, TCX, TCY, TRX, TRY, TS2, TS3, TTX, TTY};
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, BTreeSet};
use musebots_registry::arithmetic::TWO;
use musebots_registry::units::{DB_AMPLITUDE, DECADE};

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

/// Whether a hiss, by its shape's name, is made by the lower lip on the upper teeth.
fn lip_on_teeth(name: &str) -> bool {
    maker(name.split('(').next().unwrap_or(name)) == Some(Articulator::Lips) && made::on_teeth(name)
}

/// What a lower lip leaves open under the upper teeth, as a tract stands (cm2): its narrowest cut's, no farther forward than their edge. The tube's section there holds some of the open lips before them too, and is the wider for it: a lip raised until that is as narrow meets the other lip.
fn behind_teeths_edge(on: &VocalTract) -> f64 {
    on.cuts.iter().filter(|cut| cut.articulator == tube::Articulator::LowerLip && cut.pos <= on.incisor_pos_cm).map(|cut| cut.area).fold(f64::INFINITY, f64::min)
}

/**
    A hiss's shape given its passage: a channel along the tongue as wide as its braced sides keep it (tongue.rs), or beside it
    as far as a lateral's are let down, or the lower lip's on the teeth as wide as it leaves them (`lay_passages`); or two lips
    let off until they are as far apart, nothing between them keeping it open; and its
    articulator raised, where its own passage is wider, until it is no wider, however narrow another part of the mouth is: a lip on the teeth until it lies on them, the other lip clear of it (`behind_teeths_edge`). Another sound's is left as it is. `on`: a tract to try it on. An error where it cannot have it. */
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
        let least = if lip_on_teeth(name) { behind_teeths_edge(on) } else { made::own_least(name, &tube).unwrap_or_else(|| least_closable_area(&tube)) };
        least <= area * (1.0 + WITHIN)
    });
    if !reached {
        return Err(format!("{name}: its articulator does not reach {area:.3} cm2"));
    }
    if articulator == Articulator::Lips && !lip_on_teeth(name) {
        *shape = made::lips_let_off(on, *shape, area, false);
    }
    if made::by_the_body(name) {
        *shape = made::cleared(on, *shape);
    }
    Ok(())
}

/// What makes a hiss's noise, by its shape's name: the lips, the tongue's tip or its body. None of another sound's, nor of one the folds make.
fn maker(name: &str) -> Option<Articulator> {
    passage(name).map(|(_, by)| by).filter(|by| *by != Articulator::Glottis)
}

/// By how much more than is asked the noise of a hiss of the mouth's, laid in this shape, is the one heard (`spared`); less than nothing where it is not, or where it makes none. None of another sound's.
pub fn spared_db(on: &mut VocalTract, still: &mut Still, name: &str, shape: &[f64; NUM_PARAMS]) -> Option<f64> {
    let by = maker(name)?;
    Some(spared(on, still, (name, by), shape).map_or(f64::NEG_INFINITY, |(spared_db, _)| spared_db))
}

/// What share of a breath's pressure is left as it comes to a hiss's own passage, at the least (0 to 1), as it is asked to be heard (languages/phones.json `hisses.alone`): its noise goes as that, and is no more softer than with the whole of it than it is to be louder than any other.
pub fn left_at_least() -> f64 {
    DECADE.powf(-inventory().hisses.alone.over_others_db / DB_AMPLITUDE)
}

/**
    By how much more than is asked (languages/phones.json `hisses.alone`) the noise of a hiss's own passage -- the lips', the tongue's
    nearest the teeth for its tip, or its narrowest for its body -- is the one heard, a mouth held still in this shape: over any other its
    breath makes on its way out, and with the breath's pressure left for it and not spent before (dB, the lesser); and how far behind the
    teeth's edge that passage ends (cm), nothing where it reaches them. None where its passage makes none. */
fn spared(on: &mut VocalTract, still: &mut Still, (name, by): (&str, Articulator), shape: &[f64; NUM_PARAMS]) -> Option<(f64, f64)> {
    on.calculate(shape);
    let tube = on.tube();
    let noises = still.noises(&tube, rules24().lungs.pressure_dpa);
    let apart = |noise: &Noise| noise.stands.map_or(f64::INFINITY, |jet| jet.apart_cm);
    let wide = |noise: &Noise| noise.stands.map_or(f64::INFINITY, |jet| jet.area_cm2);
    let nearest = |noise: &Noise| if by == Articulator::TongueBody { wide(noise) } else { apart(noise).abs() };
    let own = noises.iter().filter(|noise| (noise.kind == LIPS_JET) == (by == Articulator::Lips) && made::at_its_own(name, &tube, noise.at_cm)).min_by(|a, b| nearest(a).total_cmp(&nearest(b)))?;
    let others = noises.iter().filter(|noise| noise.kind != own.kind).map(|noise| noise.heard_db).fold(f64::NEG_INFINITY, f64::max);
    let left_db = DB_AMPLITUDE * (own.left / left_at_least()).log10();
    Some(((own.heard_db - others - inventory().hisses.alone.over_others_db).min(left_db), apart(own)))
}

/**
    A hiss of the mouth's, made so that its own noise is the one heard (languages/phones.json `hisses.alone`), of
    the shapes `let_down` gives, its tongue so far lower (cm) where it does not make it: a tip on the teeth taken forward until its
    passage ends at their edge, so that its air goes out between them; and the tongue let down until as much is heard of it as is
    asked (`spared`), or as far as it is heard best. Another sound's shape is as `let_down` has it. */
pub fn alone(on: &mut VocalTract, still: &mut Still, name: &str, let_down: impl Fn(&mut VocalTract, f64) -> Result<[f64; NUM_PARAMS], String>) -> Result<[f64; NUM_PARAMS], String> {
    let (asked, mut best) = (inventory().hisses.alone, let_down(on, 0.0)?);
    let Some(by) = maker(name) else { return Ok(best) };
    let steps = (asked.at_most_cm / asked.by_cm).round() as usize;
    let mut heard = f64::NEG_INFINITY;
    for down in 0..=steps {
        let Ok(mut shape) = (if down == 0 { Ok(best) } else { let_down(on, down as f64 * asked.by_cm) }) else { break };
        let mut told = spared(on, still, (name, by), &shape);
        for _ in 0..steps {
            let mut further = shape;
            further[TTX] = (shape[TTX] + asked.by_cm).min(on.param[TTX].max);
            let behind = by == Articulator::TongueTip && made::on_teeth(name) && told.is_some_and(|(_, apart)| apart > 0.0);
            if !behind || lay_passage(on, name, &mut further).is_err() {
                break;
            }
            (shape, told) = (further, spared(on, still, (name, by), &further));
        }
        let spared_db = told.map_or(f64::NEG_INFINITY, |(spared_db, _)| spared_db);
        if spared_db > heard {
            (best, heard) = (shape, spared_db);
        }
        if heard >= 0.0 {
            break;
        }
    }
    Ok(best)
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
    use crate::v24::tract::{HY, JA, LP};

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

    /// A speaker's own tract as scanned, where its file is on this machine.
    fn scanned(speaker: &str) -> Option<VocalTract> {
        let file = crate::blend::Voices::read(&crate::blend::voices_file()).unwrap().file(&crate::blend::synthesis_home(), speaker).unwrap();
        if !std::path::Path::new(&file).exists() {
            eprintln!("skipped: {speaker}'s file is not on this machine");
            return None;
        }
        Some(VocalTract { mended: true, ..Speaker::read(&file).unwrap_or_else(|e| panic!("{e}")).tract })
    }

    fn jd2() -> Option<VocalTract> {
        scanned("JD2")
    }

    /// The narrowest two lips leave before the upper teeth, as a tract stands (cm2): of the tube's sections that begin there; nothing where its lips end at them.
    fn before_the_teeth(on: &VocalTract) -> f64 {
        let tube = on.tube();
        let begins = (0..tube.length_cm.len()).map(|section| tube.length_cm[..section].iter().sum::<f64>());
        begins.zip(&tube.area_cm2).filter(|(begins, _)| *begins > on.incisor_pos_cm).map(|(_, area)| *area).fold(f64::INFINITY, f64::min)
    }

    /** An [f] is a lower lip on the upper teeth: it lies on them as people's do, with what is open there theirs, and the upper lip stands clear of it, so that no more than a tenth of its breath's pressure is spent between the two. In each of three speakers, beside each vowel it was scanned with, its jaw as it was and let down as far as the most English has any of theirs. */
    #[test]
    fn a_lip_on_the_teeth_is_clear_of_the_other() {
        const LET_DOWN_DEG: f64 = 0.6;
        const SPENT_BETWEEN_THE_LIPS: f64 = 0.1;
        let (area, _) = passage("ll-dental-fricative").unwrap();
        let mut astray = Vec::new();
        for speaker in ["JD2", "M01", "W02"] {
            let Some(mut tract) = scanned(speaker) else { continue };
            lay_passages(&mut tract).unwrap();
            let mut on = tract.clone();
            for name in ["a", "i", "u"].map(|vowel| format!("ll-dental-fricative({vowel})")) {
                for down in [0.0, LET_DOWN_DEG] {
                    let mut shape = tract.shape(&name).unwrap();
                    shape[JA] -= down;
                    lay_passage(&mut on, &name, &mut shape).unwrap();
                    on.calculate(&shape);
                    let (at_teeth, before) = (behind_teeths_edge(&on), before_the_teeth(&on));
                    if (at_teeth - area).abs() > WITHIN * area || (area / before).powi(2) > SPENT_BETWEEN_THE_LIPS {
                        astray.push(format!("{speaker} {name}, its jaw {down} degrees down: {at_teeth:.3} cm2 on the teeth, {before:.3} between the lips"));
                    }
                }
            }
        }
        assert!(astray.is_empty(), "{}", astray.join("\n"));
    }

    /** An [f] after an [m], in the next word or the same, is made: its lips have let go of each other by a quarter of its way and stand clear until it ends, in each of three speakers ("some fish", "comfort"). */
    #[test]
    fn an_f_after_an_m_is_made() {
        const LASTS_S: f64 = 0.1;
        const EVERY: usize = 20;
        let asked = crate::v24::segments::Laying { standing: true, parted: true, ..Default::default() };
        let mut shut = Vec::new();
        for speaker in ["JD2", "M01", "W02"] {
            let Some(mut tract) = scanned(speaker) else { continue };
            lay_passages(&mut tract).unwrap();
            for (before, after) in [("a", "i"), ("i", "a"), ("u", "u")] {
                let segments = ["", before, "m", "f", after, ""].map(|name| crate::segments::Segment { name: name.into(), duration_s: LASTS_S, labels: Vec::new() });
                let mut score = crate::v24::gestural::GesturalScore::new();
                score.from_segments_with(&segments, &mut tract, &mut |_, _| {}, &asked);
                let stands = (EVERY / 4..EVERY).map(|k| (3.0 + k as f64 / EVERY as f64) * LASTS_S).map(|at| {
                    let shape = score.tract_params_at(&tract, at);
                    tract.calculate(&shape);
                    before_the_teeth(&tract)
                });
                let least = stands.fold(f64::INFINITY, f64::min);
                if least < passage("ll-dental-fricative").unwrap().0 {
                    shut.push(format!("{speaker} [{before} m f {after}]: {least:.3} cm2 between the lips"));
                }
            }
        }
        assert!(shut.is_empty(), "{}", shut.join("\n"));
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
            let least = if lip_on_teeth(name) { behind_teeths_edge(&tract) } else { least_closable_area(&tract.tube()) };
            assert!((least - area).abs() < 1e-3 * area, "{name}: {least} for {area}");
            assert!(moved.iter().all(|k| [LD, TTY, TCY, TS2, TS3].contains(k)), "{name}: {moved:?}");
            brought += 1;
        }
        assert!(brought >= 15, "{brought}");
    }
}
