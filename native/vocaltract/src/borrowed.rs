/*!
    Whose each part of saying a sound is, for a variety of a language (varieties.rs): its own speakers', those of a wider
    variety it takes from, those of one that stands in for it, or nobody's -- the shape of a scanned speaker of German, or
    VocalTractLab's rule, German's too. Falling back is how a variety little is measured of is said at all; falling back
    where its own speakers were measured, or could be, is a fault, and is heard as another language's accent. So what a
    variety still borrows is listed (languages/borrowed.json), and nothing beyond the list may be.

    `vtl-speech whose TAG` says it of any tag. */
use crate::inventory::{language_file, phone, Articulator, Kind, Manner, Phone};
use crate::varieties::{self, Relation};
use crate::{accents, coils, made, nasals, resonances, timing};
use serde::Deserialize;
use std::collections::{BTreeMap, BTreeSet};

/// A part of saying a sound: how it sounds; how the tongue and the jaw are held; how the lips are; how high the tongue's sides stand; how wide the throat is; where along the palate the tongue's tip makes it; how long it lasts; when the voice begins after its closure; how long that is held; how much of it is voiced; how it is gone to; when the nose opens for it; and its pitch and level.
#[derive(Clone, Copy, Debug, Deserialize, Eq, Ord, PartialEq, PartialOrd)]
#[serde(rename_all = "kebab-case")]
pub enum Part {
    Sound,
    Mouth,
    Lips,
    Sides,
    Throat,
    Contact,
    Length,
    Onset,
    Closure,
    Voicing,
    Way,
    Nose,
    Pitch,
}

/// Whose a part is: a variety's, and what that is to the one asked for; none where nobody's of any was measured.
pub type Whose = Option<(Relation, &'static str)>;

/// What tells one part: whether a sound has it, whose measure is found, and whether that has the sound.
struct Told {
    part: Part,
    of: fn(&Phone) -> bool,
    variety: fn(&str) -> Option<&'static str>,
    has: fn(&str, &str, &Phone) -> bool,
}

fn resonant(p: &Phone) -> bool {
    p.kind != Kind::Consonant || matches!(p.manner, Some(Manner::Lateral | Manner::Approximant))
}

fn vowel(p: &Phone) -> bool {
    matches!(p.kind, Kind::Vowel | Kind::Diphthong)
}

fn stops(p: &Phone) -> bool {
    matches!(p.manner, Some(Manner::Plosive | Manner::Affricate)) && p.articulator.is_some()
}

fn plosive(p: &Phone) -> bool {
    p.manner == Some(Manner::Plosive)
}

fn in_the_mouth(p: &Phone) -> bool {
    resonant(p) || p.closure.is_some() || p.oral.is_some()
}

fn timed(tag: &str, has: impl Fn(&timing::Speaker) -> bool) -> bool {
    timing::language(tag).is_some_and(|of| of.speakers.values().any(has))
}

/// What tells each part. What a lateral's sides leave open is as four Americans' did, phones.json `laterals`; how high they stand in any other sound nobody was measured.
const PARTS: [Told; 13] = [
    Told { part: Part::Sound, of: resonant, variety: resonances::variety, has: |tag, sound, _| resonances::language(tag).is_some_and(|of| of.phones().any(|p| p == sound)) },
    Told { part: Part::Mouth, of: in_the_mouth, variety: coils::variety, has: |tag, sound, p| coils::of(tag).is_some_and(|of| if resonant(p) { of.sounds.contains_key(sound) } else { [&p.closure, &p.oral].into_iter().flatten().all(|shape| of.goes.contains_key(shape)) }) },
    Told { part: Part::Lips, of: in_the_mouth, variety: coils::variety, has: |tag, sound, p| resonant(p) && coils::of(tag).is_some_and(|of| of.sounds.contains_key(sound)) },
    Told { part: Part::Sides, of: in_the_mouth, variety: coils::variety, has: |_, _, p| p.manner == Some(Manner::Lateral) },
    Told { part: Part::Throat, of: in_the_mouth, variety: coils::throats, has: |_, _, p| vowel(p) },
    Told { part: Part::Contact, of: |p| !resonant(p) && in_the_mouth(p) && p.articulator == Some(Articulator::TongueTip), variety: made::variety, has: |tag, _, p| made::held(tag).is_some_and(|of| [&p.closure, &p.oral].into_iter().flatten().all(|shape| of.contains_key(shape))) },
    Told { part: Part::Length, of: |_| true, variety: timing::variety, has: |tag, sound, _| timed(tag, |s| s.lengths.sounds.contains_key(sound)) },
    Told { part: Part::Onset, of: plosive, variety: timing::variety, has: |tag, sound, _| timed(tag, |s| s.onsets.sounds.contains_key(sound) || s.voiced_onsets.sounds.contains_key(sound)) },
    Told { part: Part::Closure, of: stops, variety: timing::variety, has: |tag, sound, _| timed(tag, |s| s.closures.sounds.contains_key(sound)) },
    Told { part: Part::Voicing, of: |p| p.manner == Some(Manner::Fricative) && p.voiced == Some(true), variety: timing::variety, has: |tag, sound, _| timed(tag, |s| s.voiced.contains_key(sound)) },
    Told { part: Part::Way, of: resonant, variety: resonances::variety, has: |tag, _, _| resonances::language(tag).is_some() },
    Told { part: Part::Nose, of: |p| p.manner == Some(Manner::Nasal), variety: nasals::variety, has: |tag, _, _| nasals::opens(tag).is_some() },
    Told { part: Part::Pitch, of: vowel, variety: accents::variety, has: |tag, _, _| accents::language(tag).is_some() },
];

/// The sounds a variety is said with: all its speakers, or those whose measures it takes, were heard to say.
pub fn sounds(tag: &str) -> BTreeSet<&'static str> {
    timing::language(tag).into_iter().flat_map(|of| of.speakers.values()).flat_map(|s| s.lengths.sounds.keys()).map(String::as_str).filter(|sound| phone(sound).is_some()).collect()
}

/// Whose each part of each of a variety's sounds is.
pub fn whose(tag: &str) -> BTreeMap<Part, BTreeMap<&'static str, Whose>> {
    let mut out: BTreeMap<Part, BTreeMap<&'static str, Whose>> = BTreeMap::new();
    for sound in sounds(tag) {
        let Some(p) = phone(sound) else { continue };
        for told in PARTS.iter().filter(|told| (told.of)(p)) {
            let whose = (told.variety)(tag).filter(|_| (told.has)(tag, sound, p)).and_then(|name| Some((varieties::relation(tag, name)?, name)));
            out.entry(told.part).or_default().insert(sound, whose);
        }
    }
    out
}

/// What a variety is said with that is not its own, by the part: the sounds.
pub fn borrowed(tag: &str) -> BTreeMap<Part, BTreeSet<String>> {
    let others = |of: BTreeMap<&'static str, Whose>| of.into_iter().filter(|(_, whose)| !matches!(whose, Some((Relation::Own, _)))).map(|(sound, _)| sound.to_string()).collect::<BTreeSet<_>>();
    whose(tag).into_iter().map(|(part, of)| (part, others(of))).filter(|(_, sounds)| !sounds.is_empty()).collect()
}

/// What each variety is known to borrow and is yet to be given of its own.
pub fn known() -> BTreeMap<String, BTreeMap<Part, BTreeSet<String>>> {
    #[derive(Deserialize)]
    #[serde(deny_unknown_fields)]
    struct File {
        #[allow(dead_code)]
        about: String,
        varieties: BTreeMap<String, BTreeMap<Part, BTreeSet<String>>>,
    }
    serde_json::from_str::<File>(&language_file("borrowed.json", include_str!("../languages/borrowed.json"))).unwrap_or_else(|e| panic!("languages/borrowed.json: {e}")).varieties
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A variety measured of its own borrows what is listed and no more; what it no longer borrows is struck off the list.
    #[test]
    fn a_measured_variety_borrows_only_what_is_known() {
        let known = known();
        assert!(!known.is_empty());
        for (variety, listed) in known {
            assert_eq!(borrowed(&variety), listed, "{variety}");
        }
    }

    /// A character says all of it as the accent it comes from does; a variety nobody was measured of says so; and German's own is nobody's but the scans'.
    #[test]
    fn whose_a_part_is_is_told_by_what_the_variety_is_to_it() {
        let american = whose("en-us");
        assert!(matches!(american[&Part::Sound]["i:"], Some((Relation::Own, _))));
        assert!(whose("en-us-x-clb")[&Part::Sound].values().all(|w| matches!(w, Some((Relation::Wider, _)))));
        assert!(matches!(whose("en")[&Part::Sound]["i:"], Some((Relation::StandsIn, _))));
        assert!(whose("de").values().flat_map(BTreeMap::values).all(|w| !matches!(w, Some((_, name)) if name.contains("english"))));
    }
}
