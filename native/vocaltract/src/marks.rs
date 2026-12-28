/*!
    The marks the IPA writes on its letters (languages/phones.json `marks`; research/VOCALWIND_LANGUAGES.md, "The IPA's
    chart"): what each makes of a phone it is written on. Any may be written on any it holds for, and one after another:
    a phone so marked is made as it is first asked for, named by the letter's and its marks' names in X-SAMPA (J. C. Wells
    1995), [t̪ʼ] `t_d_>`.

    A mark that moves a letter's place names the mouth's shape it is said to after itself: a vowel's by the phone, made at
    its place among the speaker's own vowels (vowel_space.rs); a consonant's by its place, `tb-velar_+-closure`, made from
    the speaker's shape of the place it is written on (made.rs). */
use crate::inventory::{inventory, laid, phone, Articulator, Inventory, Kind, Manner, Phone};
use crate::made;
use serde::Deserialize;
use serde_json::Value;
use std::collections::BTreeMap;
use std::sync::{OnceLock, RwLock};

/// A mark: its characters; what it makes of a phone, by the first of `on` that holds for it; and how it moves a consonant's place.
#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Mark {
    pub ipa: Vec<char>,
    on: Vec<Written>,
    #[serde(default)]
    pub moves: Option<Moves>,
}

/**
    What a mark makes of the phones of these kinds or manners, by these articulators and with or without a voice, where
    those are said.

    `pulmonic`: Of those the lungs alone move the air of, at one place of the mouth.

    `makes`: Fields in the place of the phone's own.

    `voice`: No phone of its own, but the one made as it is but for its voice.

    `placed`: Said to a shape of its own, where the mark puts it.

    `degree`: A consonant's place narrowed so and no other way (made.rs). */
#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
struct Written {
    #[serde(default)]
    kinds: Vec<Kind>,
    #[serde(default)]
    manners: Vec<Manner>,
    #[serde(default)]
    articulators: Vec<Articulator>,
    #[serde(default)]
    voiced: Option<bool>,
    #[serde(default)]
    pulmonic: bool,
    #[serde(default = "nothing")]
    makes: Value,
    #[serde(default)]
    voice: bool,
    #[serde(default)]
    placed: bool,
    #[serde(default)]
    degree: Option<String>,
}

fn nothing() -> Value {
    Value::Object(Default::default())
}

/// How a mark moves a consonant's place: a share of the way to the one before it or behind it; its shape begun with these of the tract's parameters moved so far; closed by another of them.
#[derive(Clone, Debug, Default, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Moves {
    #[serde(default)]
    pub before: Option<f64>,
    #[serde(default)]
    pub behind: Option<f64>,
    #[serde(default)]
    pub moved: BTreeMap<String, f64>,
    #[serde(default)]
    pub by: Option<String>,
}

impl Written {
    fn holds(&self, p: &Phone) -> bool {
        let among = self.kinds.contains(&p.kind) || p.manner.is_some_and(|m| self.manners.contains(&m));
        let by = self.articulators.is_empty() || p.articulator.is_some_and(|a| self.articulators.contains(&a));
        let sounds = self.voiced.is_none_or(|voiced| p.voiced.unwrap_or(true) == voiced);
        among && by && sounds && !(self.pulmonic && (p.airstream.is_some() || p.second.is_some()))
    }
}

/// The fields of a phone that name the shapes its mouth is brought to; and those that name another beside a postalveolar, which a sound put elsewhere by a mark has not.
const SHAPES: [&str; 3] = ["closure", "oral", "strike"];
const BESIDE_POSTALVEOLARS: [&str; 2] = ["closure_postalveolar", "oral_postalveolar"];

/// A name that ends in a mark's: what the mark is written on, and the mark, by its name and as it is; the longest where one's name ends another's.
fn off<'a>(marks: &'a BTreeMap<String, Mark>, name: &'a str) -> Option<(&'a str, &'a str, &'a Mark)> {
    let written = |(suffix, mark): (&'a String, &'a Mark)| Some((name.strip_suffix(suffix.as_str()).filter(|on| !on.is_empty())?, suffix.as_str(), mark));
    marks.iter().filter_map(written).max_by_key(|(_, suffix, _)| suffix.len())
}

/// A marked place's name without its last mark, and that mark.
pub fn off_place(place: &str) -> Option<(&str, &Mark)> {
    off(&inventory().marks, place).map(|(on, _, mark)| (on, mark))
}

impl Inventory {
    /// The phone a marked one is written on, by its name, and the mark's; none for a phone defined.
    pub fn unmarked<'a>(&'a self, name: &'a str) -> Option<(&'a str, &'a str)> {
        off(&self.marks, name).filter(|_| !self.phones.contains_key(name)).map(|(on, suffix, _)| (on, suffix))
    }

    /// A phone's fields: those it is defined with, or, marked, its letter's as the mark has them; none where there is no such phone, or its mark is not written on one like it.
    fn told(&self, name: &str) -> Option<Value> {
        if let Some(own) = self.defined.get(name) {
            return Some(own.clone());
        }
        let (on, suffix, mark) = off(&self.marks, name)?;
        let own = self.told(on)?;
        let p: Phone = serde_json::from_value(own.clone()).ok()?;
        let how = mark.on.iter().find(|how| how.holds(&p)).filter(|how| !how.voice)?;
        let place = SHAPES.iter().find_map(|field| made::parted(own[*field].as_str()?)).map(|(place, _)| place.to_string());
        let mut made = laid(&own, &how.makes);
        made["ipa"] = p.ipa.iter().flat_map(|letter| mark.ipa.iter().map(move |c| format!("{letter}{c}"))).collect();
        if let Some(parts) = made.get_mut("parts").and_then(Value::as_array_mut) {
            let marked = |part: &Value| part.as_str().map(|part| format!("{part}{suffix}")).filter(|part| self.told(part).is_some());
            parts.iter_mut().for_each(|part| *part = marked(part).map_or_else(|| part.clone(), Value::from));
        }
        if let Some(degree) = &how.degree {
            SHAPES.iter().for_each(|field| made[*field] = Value::Null);
            made["oral"] = format!("{}-{degree}", place?).into();
        }
        if how.placed && p.vowel_shape().is_some() {
            made["shape"] = name.into();
        }
        if how.placed || how.degree.is_some() {
            made["alveolar"] = false.into();
            BESIDE_POSTALVEOLARS.iter().for_each(|field| made[*field] = Value::Null);
        }
        for field in SHAPES.iter().filter(|_| how.placed) {
            if let Some(moved) = made[*field].as_str().and_then(made::parted).map(|(place, degree)| format!("{place}{suffix}-{degree}")) {
                made[*field] = moved.into();
            }
        }
        Some(made)
    }
}

/// A phone some mark makes, by its name, with the name: made once, when first asked for; none for what no mark makes.
pub fn made(name: &str) -> Option<(&'static str, &'static Phone)> {
    type Named = Option<(&'static str, &'static Phone)>;
    static MADE: OnceLock<RwLock<BTreeMap<String, Named>>> = OnceLock::new();
    let all = MADE.get_or_init(Default::default);
    if let Some(known) = all.read().expect("the marked phones").get(name) {
        return *known;
    }
    let make = |told: Value| -> (&'static str, &'static Phone) {
        let phone = serde_json::from_value::<Phone>(told).map_err(|e| e.to_string()).and_then(|p| inventory().whole(name, &p).map(|()| p)).unwrap_or_else(|e| panic!("languages/phones.json: {name}: {e}"));
        (Box::leak(name.to_string().into_boxed_str()), Box::leak(Box::new(phone)))
    };
    let made = inventory().unmarked(name).and_then(|_| inventory().told(name)).map(make);
    *all.write().expect("the marked phones").entry(name.to_string()).or_insert(made)
}

/// Whether a character is a mark's.
pub fn is_mark(c: char) -> bool {
    inventory().marks.values().any(|mark| mark.ipa.contains(&c))
}

/// The phone made as another is but for its voice.
fn partner(p: &Phone) -> Option<&'static str> {
    let but_for_voice = |q: &Phone| q.voiced == p.voiced.map(|voiced| !voiced) && q.manner == p.manner && q.airstream == p.airstream && q.mouth_shapes() == p.mouth_shapes();
    inventory().phones.iter().find(|(_, q)| but_for_voice(q)).map(|(name, _)| name.as_str())
}

/// The phone `name` with one mark more, by its character: a phone defined, the one the mark makes, or the one it says this is.
pub fn with(name: &str, mark: char) -> Option<&'static str> {
    let inv = inventory();
    let (suffix, mark) = inv.marks.iter().find(|(_, m)| m.ipa.contains(&mark))?;
    let marked = format!("{name}{suffix}");
    let own = inv.phones.get_key_value(&marked).map(|(name, _)| name.as_str());
    let turned = || phone(name).filter(|p| mark.on.iter().find(|how| how.holds(p)).is_some_and(|how| how.voice)).and_then(partner);
    own.or_else(turned).or_else(|| made(&marked).map(|(name, _)| name))
}

/// The phone all of a name's marks are written on; a phone's own name where it is defined.
pub fn letter(name: &str) -> &str {
    inventory().unmarked(name).map_or(name, |(on, _)| letter(on))
}

/// The marks written on a phone, as the IPA writes them, the first nearest its letter.
pub fn written(name: &str) -> String {
    inventory().unmarked(name).map_or(String::new(), |(on, suffix)| written(on) + &inventory().marks[suffix].ipa[..1].iter().collect::<String>())
}

#[cfg(test)]
mod tests {
    use super::*;

    /** A mark makes a phone of the one it is written on, named and written as both are; a mark of a letter's voice gives the letter made as it is but for that; one written on no such sound makes none; and each has its own mark's fields and its letter's others. */
    #[test]
    fn a_mark_makes_a_phone_of_the_one_it_is_written_on() {
        for (on, mark, made) in [("k", '\u{31f}', "k_+"), ("k_+", 'ʼ', "k_+_>"), ("t", '\u{32a}', "t_d"), ("d", '\u{330}', "d_k"), ("a", '\u{324}', "a_t"), ("i:", '\u{31e}', "i:_o"), ("s", '\u{32c}', "z")] {
            assert_eq!(with(on, mark), Some(made), "{on} and {mark:?}");
        }
        assert_eq!((letter("k_+_>"), written("k_+_>").as_str()), ("k", "\u{31f}ʼ"));
        assert!(['ʼ', '\u{32a}', '\u{31a}'].into_iter().all(|mark| with("a", mark).is_none()) && with("h", 'ʼ').is_none());
        assert!(is_mark('\u{32a}') && !is_mark('t') && made("t").is_none() && made("t_nothing").is_none());
        let [own, ejective, fronted] = ["k", "k_>", "k_+"].map(|name| phone(name).unwrap());
        assert_eq!((own.airstream, ejective.manner, ejective.voiced), (None, own.manner, own.voiced));
        assert!(ejective.airstream.is_some_and(|by| by.larynx_cm > 0.0) && ejective.mouth_shapes() == own.mouth_shapes());
        assert_eq!(own.closure.as_deref().and_then(made::parted).map(|(place, degree)| format!("{place}_+-{degree}")), fronted.closure);
    }

    /** Every mark is written on something, or on nothing the tract can make, and whatever it makes of any phone is whole. */
    #[test]
    fn every_marked_phone_is_whole() {
        for mark in inventory().marks.values() {
            let makes = inventory().phones.keys().filter(|name| with(name, mark.ipa[0]).is_some()).count();
            assert_eq!(makes > 0, !mark.on.is_empty(), "{:?}", mark.ipa);
        }
    }
}
