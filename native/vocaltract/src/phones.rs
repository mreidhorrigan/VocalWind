/*
    Phones as VocalTractLab's rules take them: IPA into its German SAMPA, the reader's (ssml.rs) and the live voice's
    (vtl-stream's sing), and the pause 2.4's rules lay before a sequence's first phone. A sound is looked up in its
    language's own table (languages/ipa.json), then among the phones every language shares (languages/phones.json, each
    by its IPA: a sound learned in one language is every language's that has it), then in its language's nearest and the
    shared nearest -- which also say a learned phone for a speaker with no shape of it. */

/// The silence each 2.4 score begins with: its rules make every sequence begin with 100 ms of pause at least.
pub const RULES_REACH_24_S: f64 = 0.1;

use crate::environment::Class;
use crate::inventory::{inventory, language_file};
use crate::marks;
use crate::segments::is_voiced;
use crate::vowel_space::space;
use serde::Deserialize;
use std::collections::BTreeMap;
use std::sync::OnceLock;
use musebots_registry::arithmetic::QUADRUPLE;

/**
    The IPA table (languages/ipa.json): the marks dropped, the ties among them, which two sounds made as one keep where a
    phone is written with one; the sound a letter written small after another adds; what any language's sound is said as
    between two with a voice; each language's own phones and nearest, and which of its sounds it says as another after
    some; and the nearest of the sounds no phone is (the phones' own IPA in languages/phones.json). */
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct IpaTable {
    #[allow(dead_code)]
    about: String,
    dropped: Vec<char>,
    ties: Vec<char>,
    vowel_letters: String,
    released: BTreeMap<char, String>,
    between_voices: BTreeMap<String, String>,
    nearest: BTreeMap<String, String>,
    languages: BTreeMap<String, IpaLanguage>,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct IpaLanguage {
    #[allow(dead_code)]
    about: String,
    #[serde(default)]
    own: BTreeMap<String, String>,
    #[serde(default)]
    #[cfg_attr(not(feature = "espeak"), allow(dead_code))]
    gestures: BTreeMap<String, String>,
    #[serde(default)]
    nearest: BTreeMap<String, String>,
    #[serde(default)]
    after: BTreeMap<String, Vec<After>>,
}

/// A sound, or any of a kind (environment.rs `Class`).
#[derive(Deserialize)]
#[serde(untagged)]
enum Among {
    Kind(Class),
    Sound(String),
}

impl Among {
    fn holds(&self, name: &str) -> bool {
        match self {
            Among::Kind(class) => class.holds(name),
            Among::Sound(sound) => sound == name,
        }
    }
}

/// What a language's sound is said as right after `these`, and, where it says so, right `before` one of those, and only where that begins another word (`across`).
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct After {
    these: Vec<Among>,
    before: Option<Vec<Among>>,
    #[serde(default)]
    across: bool,
    said: String,
}

fn ipa_table() -> &'static IpaTable {
    static TABLE: OnceLock<IpaTable> = OnceLock::new();
    TABLE.get_or_init(|| serde_json::from_str(&language_file("ipa.json", include_str!("../languages/ipa.json"))).unwrap_or_else(|e| panic!("languages/ipa.json: {e}")))
}

/**
    IPA into the speakers' phones (VocalTractLab's German SAMPA) in a language (its BCP 47 tag, as eSpeak NG's voices
    are named, "pt-br"; or none, ""): the phones -- one, or several that share its time -- and whether they are the
    nearest of the speaker's, not its own (said in the warnings). Looked up in languages/ipa.json's own table of the full
    tag, the tag without any private extension, then its primary subtag ("pt"), then the phones every language shares (languages/phones.json); then as a
    letter so found with its marks (`marked`); then in the tag's and the subtag's nearest, and the shared nearest. None
    where the speaker has nothing near. Prefer a complete spelling to one with marks dropped so that a syllabic approximant stays a nucleus. */
pub fn phones_in(ipa: &str, language: &str) -> Option<(Vec<&'static str>, bool)> {
    let tables = tables(language, true);
    let forms = forms(ipa);
    let found = |near: bool| {
        let of = |s: &str| tables.iter().filter(|(_, nearest)| *nearest == near).find_map(|(m, _)| m.get(s));
        std::iter::once(ipa).chain(forms.iter().map(String::as_str)).find_map(of).map(|x| (x.split(' ').collect(), near))
    };
    let marked = || marked(&space().written_out(ipa), language);
    found(false).or_else(|| marked().filter(|(_, nearest)| !nearest)).or_else(|| found(true)).or_else(marked)
}

/**
    A sound written with a mark last: its letter's phones, the last of them marked (marks.rs); or, let go into another
    sound, that one written small after it ([tʰ]), the two; or, the mark not one of that letter's, the letter, its nearest. */
fn marked(ipa: &str, language: &str) -> Option<(Vec<&'static str>, bool)> {
    let (at, last) = ipa.char_indices().last()?;
    let into = ipa_table().released.get(&last);
    let (mut phones, nearest) = phones_in(ipa.get(..at).filter(|_| into.is_some() || marks::is_mark(last))?, language)?;
    let marked = marks::with(phones.last()?, last);
    let unsaid = marked.is_none() && into.is_none();
    match marked {
        Some(marked) => *phones.last_mut()? = marked,
        None => phones.extend(into.map(String::as_str)),
    }
    Some((phones, nearest || unsaid))
}

/// The phone `name` as a language says it between `last` and `next` ("" for none), which begins another word or not (`across`): another where it has one for that, or every language has between two voices; else itself.
pub fn said_between<'a>(last: &str, name: &'a str, (next, across): (&str, bool), language: &str) -> &'a str {
    let holds = |rule: &&After| rule.these.iter().any(|x| x.holds(last)) && rule.before.as_ref().is_none_or(|these| these.iter().any(|x| x.holds(next))) && (across || !rule.across);
    let rule = languages(language).into_iter().find_map(|l| l.after.get(name)).and_then(|rules| rules.iter().find(holds));
    let voiced = || ipa_table().between_voices.get(name).filter(|_| is_voiced(last) && is_voiced(next));
    rule.map(|rule| &rule.said).or_else(voiced).map_or(name, String::as_str)
}

/**
    What a speaker with no shape of a shared phone says its sound as in a language: the sound looked up past the
    phones every language shares (the language's nearest, then the shared nearest). None where there is none. */
pub fn stand_in(ipa: &str, language: &str) -> Option<Vec<&'static str>> {
    let tables = tables(language, false);
    forms(ipa).iter().find_map(|s| tables.iter().filter(|(_, nearest)| *nearest).find_map(|(m, _)| m.get(s).map(|x| x.split(' ').collect())))
}

/**
    A shared phone's nearest of the speaker's in no language in particular (the shared nearest of its sound, or of the
    phone a mark makes it of): what the rules make it where the speaker has no shape of it. */
pub fn nearest_phone(name: &str) -> Option<&'static str> {
    let table = ipa_table();
    let p = crate::inventory::phone(name)?;
    let own = p.ipa.iter().find_map(|s| table.nearest.get(s)).map(String::as_str).filter(|x| !x.contains(' '));
    let letter = || inventory().phones.get_key_value(marks::letter(name)).map(|(letter, _)| letter.as_str()).filter(|letter| *letter != name);
    own.or_else(|| letter().map(|letter| nearest_phone(letter).unwrap_or(letter)))
}

/**
    The same for a phone cut short (eSpeak NG's phone events hold 8 bytes: "ˈɐ̃ʊ̃" comes as "ˈɐ̃ʊ", a character cut in two
    as U+FFFD): the phones of the shortest sound in the tables that begins with what is left, looked up as phones_in does. */
pub fn phones_begun(ipa: &str, language: &str) -> Option<(Vec<&'static str>, bool)> {
    let s = bare(ipa.trim_end_matches('\u{FFFD}'));
    if s.is_empty() {
        return None;
    }
    let whole = marked(&s, language).filter(|(_, nearest)| !nearest);
    whole.or_else(|| tables(language, true).into_iter().find_map(|(m, nearest)| m.iter().filter(|(k, _)| k.starts_with(&s)).min_by_key(|(k, _)| k.len()).map(|(_, x)| (x.split(' ').collect(), nearest))))
}

/// Whether an IPA phone has one of the vowels' letters (languages/ipa.json's `vowel_letters`).
pub fn has_vowel_letter(ipa: &str) -> bool {
    let letters = &ipa_table().vowel_letters;
    ipa.chars().any(|c| letters.contains(c))
}

/// An IPA phone without the marks the table drops.
fn bare(ipa: &str) -> String {
    let table = ipa_table();
    ipa.chars().filter(|c| !table.dropped.contains(c)).collect()
}

/// An IPA phone as the tables may hold it: its letters tied as they are written, the ties' first standing for any, and without; and both again, each letter and its mark written apart.
fn forms(ipa: &str) -> [String; QUADRUPLE] {
    let table = ipa_table();
    let tied: String = ipa.chars().filter(|c| table.ties.contains(c) || !table.dropped.contains(c)).map(|c| if table.ties.contains(&c) { table.ties[0] } else { c }).collect();
    let bare = bare(ipa);
    let apart = [&tied, &bare].map(|s| space().written_out(s));
    let [tied_apart, bare_apart] = apart;
    [tied, bare, tied_apart, bare_apart]
}

/// The Mandarin voice and its aliases in eSpeak. Do not assign Mandarin rules to Cantonese.
pub(crate) fn mandarin(language: &str) -> bool {
    let mut parts = language.split(['-', '_']);
    match parts.next() {
        Some(s) if s.eq_ignore_ascii_case("cmn") => true,
        Some(s) if s.eq_ignore_ascii_case("zh") => parts.next().is_none_or(|s| {
            ["cmn", "cn", "tw", "sg", "hans", "hant"].iter().any(|code| s.eq_ignore_ascii_case(code))
        }),
        _ => false,
    }
}

/// The articulation shared by a sound with its own name and timing.
#[cfg(feature = "espeak")]
pub(crate) fn gesture(name: &str, language: &str) -> Option<&'static str> {
    languages(language).into_iter().find_map(|l| l.gestures.get(name)).map(String::as_str)
}

/// The full tag first. An eSpeak dictionary such as en-gb-x-gbclan inherits from en-gb before en.
fn languages(language: &str) -> Vec<&'static IpaLanguage> {
    let tag = language.to_lowercase().replace('_', "-");
    let primary = if mandarin(&tag) { "cmn" } else { tag.split('-').next().unwrap_or("") };
    let mut names = vec![tag.as_str()];
    if let Some((base, _)) = tag.split_once("-x-").filter(|(base, _)| *base != primary) {
        names.push(base);
    }
    if primary != tag {
        names.push(primary);
    }
    names.into_iter().filter_map(|n| ipa_table().languages.get(n)).collect()
}

/**
    The tables a language's phones are looked up in, in order, each with whether it holds the nearest phones: its own,
    the shared phones' (where asked), its nearest, the shared nearest. */
fn tables(language: &str, shared: bool) -> Vec<(&'static BTreeMap<String, String>, bool)> {
    let (table, languages) = (ipa_table(), languages(language));
    let mut out: Vec<(&BTreeMap<String, String>, bool)> = languages.iter().map(|l| (&l.own, false)).collect();
    if shared {
        out.push((inventory().ipa(), false));
    }
    out.extend(languages.iter().map(|l| (&l.nearest, true)));
    out.push((&table.nearest, true));
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    fn one(ipa: &str, language: &str) -> Option<(&'static str, bool)> {
        phones_in(ipa, language).map(|(p, n)| {
            assert_eq!(p.len(), 1, "{ipa}");
            (p[0], n)
        })
    }

    #[test]
    fn english_dictionaries_can_move_within_one_nucleus() {
        use crate::segments::diphthong_shapes_on;
        for (tag, ipa, ends) in [
            ("en-gb-x-gbcwmd", "ˈei", ["e", "i"]),
            ("en-gb-x-gbcwmd", "oɪ", ["o", "I"]),
            ("en-gb-x-gbclan", "ˈæʊ", ["{", "U"]),
            ("en-gb-x-gbcwmd", "əu", ["@", "u"]),
            ("en-gb-x-gbcwmd", "ʌʊ", ["V", "U"]),
            ("en-029", "oə", ["o", "@"]),
            ("en-029", "ɑə", ["A", "@"]),
            ("en-029", "ɔə", ["O", "@"]),
            ("en-gb-x-gbclan", "eə", ["e", "@"]),
            ("en-gb-x-gbclan", "ʊə", ["U", "@"]),
            ("en-gb-x-rp", "ˌəʊ", ["@", "U"]),
        ] {
            let (name, nearest) = one(ipa, tag).unwrap();
            assert!(!nearest, "{tag} [{ipa}]");
            assert_eq!(diphthong_shapes_on(name, |s| ends.contains(&s)).unwrap(), ends);
        }
        assert_eq!(one("ei", "cmn"), Some(("eI", false)));
        assert_eq!(one("ˈaa", "en-029"), Some(("a:", false)));
    }

    #[test]
    fn the_same_spelling_in_first_depends_on_the_english_dictionary() {
        for tag in ["en-GB", "en-gb-x-rp", "en-gb-x-gbclan", "EN_GB_X_GBCWMD", "en-029"] {
            assert_eq!(one("ˈɜː", tag), Some(("3", false)), "{tag}");
        }
        assert_eq!(one("ˈɜː", "en-us"), Some(("3`", false)));
        let tag = "en-gb-scotland";
        assert_eq!(phones_in("ˈəɹ", tag), Some((vec!["@", "r\\"], false)));
        assert_eq!(phones_in("ˈʉɹ", tag), Some((vec!["}", "r\\"], false)));
        assert_eq!(one("ˈʉː", tag), Some(("}", false)));
        assert_eq!(one("ʲ", tag), Some(("i_^", false)));
    }

    #[test]
    fn one_scottish_mouth_vowel_moves_between_two_places() {
        use crate::segments::{diphthong_shapes_on, is_nucleus};
        let (phones, approximate) = phones_in("ˌʌʉ", "en-gb-scotland").unwrap();
        assert!(!approximate);
        assert_eq!(phones, ["V}"]);
        assert!(is_nucleus(phones[0]));
        let ends = |names: &[&str]| diphthong_shapes_on(phones[0], |shape| names.contains(&shape)).unwrap();
        assert_eq!(ends(&["V", "}"]), ["V", "}"]);
        assert_eq!(ends(&["a", "y"]), ["a", "y"]);
        assert_eq!(ends(&["V}(1)", "y"]), ["V}(1)", "y"]);
    }

    /*
        (German's own one to one, its stress and tie marks dropped; a sound with none, none.)

        (A language's own way with a sound another makes otherwise: English's [j] a glide where German's is a
        fricative.)

        (A phone measured for some speakers is every language's, its nearest the stand-in of a speaker without it.)

        (A language's own table before the shared, its full tag's before its primary subtag's.)

        (A nasal vowel as eSpeak writes it, the vowel and a combining tilde.)

        (A phone eSpeak's events cut short, read as the sound it begins.)

        (A sound learned from one language any language's, its language's nearest for a speaker without its shape.) */
    #[test]
    fn ipa_into_the_speakers_sampa() {
        assert_eq!(one("ˈaː", "de"), Some(("a:", false)));
        assert_eq!(one("t͡ʃ", ""), Some(("tS", false)));
        assert_eq!(one("ɔʏ", "de-DE"), Some(("OY", false)));
        assert_eq!(one("ɔɪ", ""), Some(("OI", false)));
        assert_eq!(one("ɜ", ""), Some(("3", false)));
        assert_eq!((nearest_phone("3"), nearest_phone("a~"), nearest_phone("t`_>")), (Some("6"), Some("a"), Some("t")));
        assert_eq!((one("k͡p", ""), phones_in("kp", "")), (Some(("kp", false)), None));
        assert_eq!((one("t̪", ""), one("n̥", ""), one("tʼ", ""), one("t͡ʃʼ", "")), (Some(("t_d", false)), Some(("n_0", false)), Some(("t_>", false)), Some(("tS_>", false))));
        assert_eq!((phones_in("tʰ", ""), phones_in("t̪ʷ", "")), (Some((vec!["t", "h"], false)), Some((vec!["t_d", "w"], false))));
        assert_eq!(one("ɝ", "en-us"), Some(("3`", false)));
        assert_eq!(stand_in("ɝ", "en-us"), Some(vec!["6"]));
        assert_eq!(stand_in("ɚ", "en-us"), Some(vec!["@"]));
        assert_eq!(one("ɾ", "de"), Some(("r", false)));
        assert_eq!(one("ɾ", ""), Some(("4", false)));
        assert_eq!((one("ʘ", ""), one("r", "de"), one("r", "la"), one("ʁ", ""), one("x", "de"), one("x", "pt-br")), (Some(("O\\", false)), Some(("r", false)), Some(("r_a", false)), Some(("R", false)), Some(("x", false)), Some(("x_+", false))));
        assert_eq!(one("ɹ", "en-US"), Some(("r\\", false)));
        assert_eq!(one("j", "en-us"), Some(("i_^", false)));
        assert_eq!(one("j", "de"), Some(("j", false)));
        assert_eq!(one("y", "pt-BR"), Some(("I", false)));
        assert_eq!(one("y", "pt"), Some(("y", false)));
        assert_eq!(one("ɾ", "pt-br"), Some(("4", false)));
        assert_eq!(one("ɾ", "ko"), Some(("4", false)));
        assert_eq!(one("ˈeɪ", "en-us"), Some(("eI", false)));
        assert_eq!(phones_in("ɐ̃ʊ̃", "pt-br"), Some((vec!["6", "U"], true)));
        assert_eq!(one("u\u{303}", "pt"), Some(("u~", false)));
        assert_eq!(phones_in("ˈɐ̃ʊ", "pt-br"), None);
        assert_eq!(phones_begun("ˈɐ̃ʊ", "pt-br"), Some((vec!["6", "U"], true)));
        assert_eq!(phones_begun("ˈɐ̃\u{FFFD}", "pt-br"), Some((vec!["6~"], false)));
        assert_eq!(one("ʌ", "en-us"), Some(("V", false)));
        assert_eq!(one("ʌ", "ko"), Some(("V", false)));
        assert_eq!(stand_in("ʌ", "en-us"), Some(vec!["a"]));
        assert_eq!(stand_in("ˈʌ", "ko"), Some(vec!["O"]));
        assert_eq!(one("ɯ", "ko"), Some(("M", false)));
        assert_eq!(one("w", "pt-br"), Some(("w", false)));
        assert_eq!(nearest_phone("V"), Some("a"));
        assert_eq!(nearest_phone("M"), Some("u"));
        assert_eq!(stand_in("a", "de"), None);
        assert_eq!(one("ɐ", "ko"), Some(("a", false)));
    }

    /*
        (Each sound public/shared/vocal/latin.js reads Latin's spelling into -- its table's `durations` -- a phone or
        phones the speaker has in Latin, none a pause; its diphthong the speaker's own.) */
    #[test]
    fn every_sound_latin_is_read_into_is_the_speakers() {
        let table: serde_json::Value = serde_json::from_str(include_str!("../../../public/shared/vocal/latin.json")).unwrap();
        for ipa in table["durations"].as_object().unwrap().keys() {
            assert!(phones_in(ipa, "la").is_some(), "[{ipa}]");
        }
        assert_eq!(one("au", "la"), Some(("aU", false)));
        assert_eq!(one("ˈɛ", "la"), Some(("E", false)));
        assert_eq!(phones_in("dz", "la"), Some((vec!["d", "z"], false)));
        assert_eq!(phones_in("ɲ", "la"), Some((vec!["J"], false)));
    }

    // (A phone learned from a corpus has a nearest of the German speakers' for a speaker without its shape.)
    #[test]
    fn every_shared_phone_learned_has_a_stand_in() {
        for (name, p) in &inventory().phones {
            if p.source != "vocaltractlab-german" {
                let near = nearest_phone(name).and_then(crate::inventory::phone);
                assert!(near.is_some_and(|q| q.source == "vocaltractlab-german"), "{name} has no nearest of the German speakers'");
            }
        }
    }

    #[test]
    fn every_phone_the_table_gives_is_the_speakers() {
        let table = ipa_table();
        for (source, target) in table.languages.values().flat_map(|l| &l.gestures) {
            let (a, b) = (crate::inventory::phone(source).unwrap(), crate::inventory::phone(target).unwrap());
            assert_eq!(a.manner, b.manner);
            assert_eq!(a.voiced, b.voiced);
        }
        let maps = [inventory().ipa(), &table.nearest].into_iter().chain(table.languages.values().flat_map(|l| [&l.own, &l.nearest]));
        for m in maps {
            for (ipa, phones) in m {
                assert!(phones.split(' ').all(crate::segments::is_phoneme), "[{ipa}] as /{phones}/");
            }
        }
    }

    /** English's [uː] is another sound after a consonant of the tongue's tip, and between [j] and one, in the full tag as in its primary; after a lip's, a pause, after [j] before none and in German it is itself, and so is any other sound. An American's [t]
        between a vowel or an [ɹ] and the vowel that begins the next word is a tap; inside a word, before a pause or a consonant, after an [s] and in Britain it is not. */
    #[test]
    fn a_sound_is_said_as_another_between_some() {
        let cases = [("n", "u:", "", "en-us", "}u"), ("i_^", "u:", "z", "en", "}u"), ("i_^", "u:", "", "en", "u:"), ("i_^", "u:", "p", "en-us", "u:"), ("m", "u:", "n", "en-us", "u:"), ("", "u:", "", "en-us", "u:"), ("n", "u:", "", "de", "u:"), ("n", "i:", "", "en-us", "i:")];
        let words = [("aI", "{", "en-us", "4"), ("r\\", "V", "en-us", "4"), ("aI", "", "en-us", "t"), ("aI", "m", "en-us", "t"), ("s", "{", "en-us", "t"), ("aI", "{", "en-gb", "t")];
        let across = words.map(|(last, next, language, said)| (last, "t", (next, true), language, said)).into_iter().chain([("@", "t", ("{", false), "en-us", "t")]);
        for (last, name, next, language, said) in cases.map(|(last, name, next, language, said)| (last, name, (next, false), language, said)).into_iter().chain(across) {
            assert_eq!(said_between(last, name, next, language), said, "[{name}] between [{last}] and [{}] in {language}", next.0);
        }
    }
}
