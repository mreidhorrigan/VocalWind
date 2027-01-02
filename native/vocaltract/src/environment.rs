/*!
    A sound where it stands: the few places in a word where a language's speakers say one of its sounds as another, each a
    name of its own beside the sound's, written as phonology writes a rule's place -- `l/_V`, an [l] before a vowel;
    `O/_r`, an [ɔ] before an [ɹ] (languages/phones.json `environments`; research/VOCALWIND_LANGUAGES.md, "English").

    Four Americans' first resonance stands at 365 to 475 Hz in an [l] between a consonant and a vowel and at 487 to 677 in
    one after a vowel and before a consonant, in an [ɹ] at 402 to 518 and 453 to 632 (CMU ARCTIC): one shape for both says
    every [l] half open. [l] is known for it (R. Sproat & O. Fujimura 1993, "Allophonic variation in English /l/ and its
    implications for phonetic implementation", J. Phonetics 21(3), 291-311, doi:10.1016/S0095-4470(19)31340-3), and the
    vowels before [ɹ], [l] and the nasals are others than elsewhere too.

    Which sounds are said so, and how, is measured and never listed: where a language's speakers were heard often enough
    in a place, their sound there is found apart (heading.rs), a body made for the language has a shape of it (blend.rs,
    `shaped`), and the reader goes to that shape where the body has one (ssml.rs), else to the sound's own. The sound's phone, its
    length and its pace are the same everywhere. */
use crate::blend::is_rhotic_shape;
use crate::inventory::{inventory, phone, Kind, Manner};
use crate::segments::{is_lateral, is_nucleus};
use crate::timing::Sound;
use serde::Deserialize;

/// What joins a sound to its place in a name.
const JOINED: &str = "/_";

/// What ends the name of a sound said without stress, where such are told apart.
const UNSTRESSED: &str = "unstressed";

/// What a sound is, as the places tell sounds apart: a vowel or a diphthong, a lateral, a glide coloured as [ɹ] is, a nasal.
#[derive(Clone, Copy, Debug, Deserialize, PartialEq)]
#[serde(rename_all = "kebab-case")]
pub enum Class {
    Nucleus,
    Lateral,
    Rhotic,
    Nasal,
}

impl Class {
    pub fn holds(self, name: &str) -> bool {
        match self {
            Class::Nucleus => is_nucleus(name),
            Class::Lateral => is_lateral(name),
            Class::Rhotic => phone(name).is_some_and(|p| p.kind == Kind::Glide && p.vowel_shape().is_some_and(is_rhotic_shape)),
            Class::Nasal => phone(name).is_some_and(|p| p.manner == Some(Manner::Nasal)),
        }
    }
}

/// Whether the mouth is open in a sound as a vowel's is: a vowel, or a glide coloured as [ɹ] is.
pub fn opens(name: &str) -> bool {
    [Class::Nucleus, Class::Rhotic].into_iter().any(|class| class.holds(name))
}

/// A place in a word: which sounds are told apart in it, what comes next there, and whether a body is given shapes of them there.
#[derive(Clone, Debug, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Environment {
    of: Vec<Class>,
    before: Class,
    shaped: bool,
}

/// A name's sound and its place, "" where it has none, each with no diphthong's part ("aI/_r(2)": "aI", "/_r").
fn split(name: &str) -> (&str, &str) {
    let Some(at) = name.find(JOINED) else { return (name, "") };
    let until = name[at..].find('(').map_or(name.len(), |k| at + k);
    (&name[..at], &name[at..until])
}

/// The sound a name is of, wherever it stands.
pub fn sound(name: &str) -> &str {
    split(name).0
}

/// The same name anywhere ("aI/_r(2)": "aI(2)").
pub fn anywhere(name: &str) -> String {
    let (sound, place) = split(name);
    format!("{sound}{}", &name[sound.len() + place.len()..])
}

/// Whether a body is given a shape of a named sound: one anywhere, or in a place whose sounds are read through the mouth alone. A vowel's before a nasal are read through a nose already open: apart from its others so that it does not blur them, but no place of the tongue's, and the voice's own nose opens there (nasals.rs).
pub fn shaped(name: &str) -> bool {
    split(name).1.strip_prefix(JOINED).and_then(|place| inventory().environments.get(place)).is_none_or(|e| e.shaped)
}

/// A name's sound as it is said without stress, in the same place.
pub fn unstressed(name: &str) -> String {
    format!("{name}{}{UNSTRESSED}", if split(name).1.is_empty() { JOINED } else { " " })
}

/// The name of which this is the sound without stress; none where it is not one.
pub fn stressed(name: &str) -> Option<&str> {
    let name = name.strip_suffix(UNSTRESSED)?;
    Some(name.strip_suffix(JOINED).unwrap_or(name.trim_end()))
}

/// Another sound's name in the place this one stands in.
pub fn beside(name: &str, other: &str) -> String {
    format!("{other}{}", split(name).1)
}

/// The name of the sound at `k` where it stands in its word; none where that is no place of its own.
pub fn placed(sounds: &[Sound], k: usize) -> Option<String> {
    let (here, next) = (&sounds[k], sounds.get(k + 1)?);
    let in_word = here.word.is_some() && here.word == next.word;
    let place = inventory().environments.iter().find(|(_, e)| in_word && e.before.holds(&next.phone) && e.of.iter().any(|class| class.holds(&here.phone)))?;
    Some(format!("{}{JOINED}{}", here.phone, place.0))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn word(phones: &[&str], word: i32) -> Vec<Sound> {
        phones.iter().map(|p| Sound { phone: p.to_string(), stress: 1, word: Some(word), closes: None }).collect()
    }

    /** An [l] is another before a vowel than after one, a vowel another before [ɹ], [l] and a nasal, each only within its
        word; and a name with its place is its sound's phone. */
    #[test]
    fn a_sound_is_named_by_where_it_stands() {
        let said = [word(&["l", "I", "l", "t"], 0), word(&["O", "r\\"], 1), word(&["A", "n", "aI"], 2)].concat();
        let names: Vec<Option<String>> = (0..said.len()).map(|k| placed(&said, k)).collect();
        let named = |k: usize| names[k].as_deref();
        assert_eq!([named(0), named(1), named(2), named(3)], [Some("l/_V"), Some("I/_l"), None, None]);
        assert_eq!([named(4), named(5), named(6), named(7), named(8)], [Some("O/_r"), None, Some("A/_N"), None, None]);
        assert!(std::ptr::eq(phone("O/_r").unwrap(), phone("O").unwrap()) && is_lateral("l/_V"));
        assert!(shaped("O/_r") && shaped("A(1)") && !shaped("aI/_N(2)"));
        for name in ["V", "V/_N", "aI"] {
            let soft = unstressed(name);
            assert!(stressed(&soft) == Some(name) && stressed(name).is_none() && sound(&soft) == sound(name) && std::ptr::eq(phone(&soft).unwrap(), phone(name).unwrap()), "{soft}");
        }
        assert_eq!((anywhere("aI/_r(2)").as_str(), anywhere("aI(2)").as_str(), sound("aI/_r"), beside("l/_V", "tt-alveolar-lateral").as_str()), ("aI(2)", "aI(2)", "aI", "tt-alveolar-lateral/_V"));
    }
}
