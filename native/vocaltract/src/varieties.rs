/*!
    The varieties of a language: each named by when and where it is spoken, as the composer's styles are, and what each
    takes from which (languages/varieties.json). What was measured of a variety's speakers is under its name in
    languages/' other files, each with only what is that variety's own; anything asked of one that has none is its
    nearest relative's (`found`), by one path for every kind of measure.

    The narrowest is a character: one person's way of speaking, or some persons' between them. It is a variety as any other, that
    takes from the wider one its speaker was recorded in and names them (`speakers`), so that of all that was measured of that
    variety's speakers theirs is said, and anything found of the character alone stands under its own name before that.

    A variety is how its speakers use their mouths, breath and voices. Whose mouth it is, its size and its folds, is the
    voice's own (voices/), and how a voice makes what a variety asks is the engine's: neither is written here. */
use crate::inventory::language_file;
use serde::Deserialize;
use std::collections::BTreeMap;
use std::sync::OnceLock;

/** A variety: the tags it is asked for by, those it takes from with their weights, whose measures stand in for its own where neither it
nor they have any, and, of a character, which of the recorded speakers it is, and how much of each. */
#[derive(Clone, Debug, Default, Deserialize)]
#[serde(default, deny_unknown_fields)]
struct Variety {
    tags: Vec<String>,
    from: BTreeMap<String, f64>,
    stands_in: Option<String>,
    speakers: BTreeMap<String, f64>,
}

#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
struct File {
    #[allow(dead_code)]
    about: String,
    varieties: BTreeMap<String, Variety>,
}

fn all() -> &'static BTreeMap<String, Variety> {
    static ALL: OnceLock<BTreeMap<String, Variety>> = OnceLock::new();
    let read = || serde_json::from_str::<File>(&language_file("varieties.json", include_str!("../languages/varieties.json"))).unwrap_or_else(|e| panic!("languages/varieties.json: {e}"));
    ALL.get_or_init(|| read().varieties)
}

/// A language tag, then the tag less its last subtag, and so on ("en-gb-x-rp", "en-gb-x", "en-gb", "en").
fn shorter(tag: &str) -> Vec<String> {
    let tag = tag.to_lowercase().replace('_', "-");
    std::iter::successors(Some(tag.as_str()), |tag| Some(tag.rsplit_once('-')?.0)).map(str::to_string).collect()
}

/// The name of the variety a tag asks for, or of that whose name it is; none for a language with none.
pub fn name(tag: &str) -> Option<&'static str> {
    if let Some((name, _)) = all().get_key_value(tag) {
        return Some(name);
    }
    shorter(tag).iter().find_map(|tag| all().iter().find(|(_, v)| v.tags.contains(tag))).map(|(name, _)| name.as_str())
}

/// A variety and all it takes from, the nearest first and the heaviest of as near.
fn ancestry(of: &'static str) -> Vec<&'static str> {
    let mut line = vec![of];
    let mut at = 0;
    while let Some(v) = line.get(at).and_then(|name| all().get(*name)) {
        let mut parents: Vec<(&String, &f64)> = v.from.iter().collect();
        parents.sort_by(|a, b| b.1.total_cmp(a.1));
        for (parent, _) in parents {
            if !line.contains(&parent.as_str()) {
                line.push(parent);
            }
        }
        at += 1;
    }
    line
}

/// Whose measures are taken for a variety's: its own and its ancestry's, then those of who stand in for any of them, in that order.
fn lineage(of: &'static str) -> Vec<&'static str> {
    let mut line = ancestry(of);
    for name in line.clone() {
        if let Some(other) = all()[name].stands_in.as_deref().filter(|other| !line.contains(other)) {
            line.push(other);
        }
    }
    line
}

/// What `measured` has of a variety: under its name, or a tag it is asked for by.
fn own<'a, T>(measured: &'a BTreeMap<String, T>, name: &str) -> Option<&'a T> {
    measured.get(name).or_else(|| all().get(name)?.tags.iter().find_map(|tag| measured.get(tag)))
}

/// Which recorded speakers a character asked for by a tag is, and how much of each; none for a variety that is nobody's in particular.
pub fn speakers(tag: &str) -> Option<&'static BTreeMap<String, f64>> {
    ancestry(name(tag)?).into_iter().map(|name| &all()[name].speakers).find(|of| !of.is_empty())
}

/// The tag a dictionary has a tag's words under: its own, or for a character that of the accent it comes from, whose words are its own.
pub fn words(tag: &str) -> &str {
    let nobodys = |of: &&'static str| all()[*of].speakers.is_empty();
    let line = name(tag).filter(|of| !nobodys(of)).map(ancestry).unwrap_or_default();
    line.into_iter().filter(nobodys).find_map(|of| all()[of].tags.first()).map_or(tag, String::as_str)
}

/// Whose measure `found` gives for a tag.
pub fn whose<T>(measured: &BTreeMap<String, T>, tag: &str) -> Option<&'static str> {
    lineage(name(tag)?).into_iter().find(|name| own(measured, name).is_some())
}

/// What a variety whose measures are taken is to the one asked for: itself; one it takes from; or one that stands in for it or for one of those.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum Relation {
    Own,
    Wider,
    StandsIn,
}

/// What the variety `of` is to the one a tag asks for; none where it is nothing to it.
pub fn relation(tag: &str, of: &str) -> Option<Relation> {
    let asked = name(tag)?;
    match (asked == of, ancestry(asked).contains(&of), lineage(asked).contains(&of)) {
        (true, ..) => Some(Relation::Own),
        (_, true, _) => Some(Relation::Wider),
        (.., true) => Some(Relation::StandsIn),
        _ => None,
    }
}

/// What `measured` has of the variety a tag asks for: its own, else that of the nearest of those it takes from, else of who stands in for them.
pub fn found<'a, T>(measured: &'a BTreeMap<String, T>, tag: &str) -> Option<&'a T> {
    own(measured, whose(measured, tag)?)
}

/// What `measured` has of the nearest a variety takes from, itself left out.
pub fn wider<'a, T>(measured: &'a BTreeMap<String, T>, tag: &str) -> Option<&'a T> {
    lineage(name(tag)?).into_iter().skip(1).find_map(|name| own(measured, name))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Every variety is named by its years, its place and what it is called, no two are asked for by one tag, and what each takes from is there and never itself.
    #[test]
    fn every_variety_has_its_place_and_time_and_comes_from_others() {
        let mut tags: Vec<&String> = Vec::new();
        for (name, v) in all() {
            let parts: Vec<&str> = name.split('_').collect();
            let [years, place, called] = parts[..] else { panic!("{name}") };
            assert!(years.chars().all(|c| c.is_ascii_digit() || "-~.".contains(c)) && years.starts_with(|c: char| c.is_ascii_digit()), "{name}");
            assert!(place.chars().all(|c| c.is_ascii_uppercase() || c.is_ascii_digit() || c == '-') && !place.is_empty() && !called.is_empty(), "{name}");
            for other in v.from.keys().chain(&v.stands_in) {
                assert!(all().contains_key(other) && other != name, "{name} from {other}");
            }
            assert!(v.from.values().all(|w| *w > 0.0), "{name}");
            for parent in v.from.keys() {
                assert!(!ancestry(all().get_key_value(parent).unwrap().0).contains(&name.as_str()), "{name} takes from itself by {parent}");
            }
            tags.extend(&v.tags);
        }
        let n = tags.len();
        tags.sort();
        tags.dedup();
        assert_eq!(tags.len(), n);
    }

    /// A variety with nothing measured of its own is said as its nearest relative is, and a language none is known of as none.
    #[test]
    fn what_a_variety_has_not_is_its_nearest_relatives() {
        let [english, american, british, southern, scottish] = ["en", "en-us", "1900~--.._GB_british", "en-gb", "en-gb-scotland"].map(|tag| name(tag).unwrap());
        let has = |names: &[&str]| -> BTreeMap<String, String> { names.iter().map(|n| (n.to_string(), n.to_string())).collect() };
        let at = |names: &[&str], tag: &str| found(&has(names), tag).cloned();
        assert_eq!(at(&[american, southern, scottish], "EN_GB_scotland").as_deref(), Some(scottish));
        assert_eq!(at(&[american, southern], "en-gb-scotland").as_deref(), Some(southern));
        assert_eq!(at(&[american, southern, british], "en-gb-scotland").as_deref(), Some(british));
        assert_eq!(at(&[american], "en-gb-x-rp").as_deref(), Some(american));
        assert_eq!(at(&[american, english], "en-gb").as_deref(), Some(english));
        assert_eq!(at(&[american, southern], "en-gb-x-rp").as_deref(), Some(southern));
        assert_eq!((at(&[american], "de"), at(&[american], ""), at(&[scottish], "en-us")), (None, None, None));
        assert_eq!(at(&["en"], "en-us").as_deref(), Some("en"));
        assert_eq!(wider(&has(&[american, scottish]), "en-gb-scotland").map(String::as_str), Some(american));
    }

    /// A character is somebody recorded, says what it has not of its own as its accent does, and has its accent's words; an accent is nobody in particular.
    #[test]
    fn a_character_is_the_narrowest_of_accents() {
        let [american, character] = ["en-us", "en-us-x-clb"].map(|tag| name(tag).unwrap());
        assert_eq!(speakers(character).unwrap().keys().collect::<Vec<_>>(), ["clb"]);
        assert!(speakers("en-us").is_none() && speakers("de").is_none() && speakers("").is_none());
        let has = |names: &[&str]| -> BTreeMap<String, String> { names.iter().map(|n| (n.to_string(), n.to_string())).collect() };
        assert_eq!(found(&has(&[american]), "en-us-x-clb").map(String::as_str), Some(american));
        assert_eq!(found(&has(&[american, character]), "en-us-x-clb").map(String::as_str), Some(character));
        assert_eq!(found(&has(&[american, character]), "en-us").map(String::as_str), Some(american));
        assert_eq!(["en-us-x-clb", "en-gb-scotland", "en-gb-x-rp", "de", "pt-br"].map(words), ["en-us", "en-gb-scotland", "en-gb-x-rp", "de", "pt-br"]);
        for (of, v) in all().iter().filter(|(_, v)| !v.speakers.is_empty()) {
            assert!(!v.from.is_empty() && v.speakers.values().all(|share| *share > 0.0), "{of}");
        }
    }

    /// Whatever is measured under languages/ is some variety's.
    #[test]
    fn every_measure_is_a_varietys() {
        for file in ["accents", "timing", "resonances", "nasals", "postures", "vowel-places", "consonant-places"] {
            let text = std::fs::read_to_string(format!("{}/languages/{file}.json", env!("CARGO_MANIFEST_DIR"))).unwrap();
            let read: serde_json::Value = serde_json::from_str(&text).unwrap();
            let of = ["languages", "pauses"].iter().find_map(|k| read[*k].as_object()).unwrap();
            assert!(!of.is_empty() && of.keys().all(|k| all().contains_key(k) || name(k).is_some_and(|n| all()[n].tags.contains(k))), "{file}: {:?}", of.keys());
        }
    }
}
