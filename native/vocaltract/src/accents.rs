/*!
    How high and how loud a language's own speakers say each vowel (languages/accents.json, written by vtl-speech
    `accents`; research/VOCALWIND_LANGUAGES.md, "English"): its pitch and its level in each third of it, against its
    sentence's, each the sum (laws.rs) of the vowel's own, what its stress adds, its place among its phrase's stresses, its
    neighbours, and how far its phrase and its sentence have come.

    Measured as the timing is (timing.rs): on the reader's own phones, stress and phrases laid beside a recorded corpus's
    (recorded.rs), each speaker's own, so that what the reader lays on a vowel is what was measured of vowels under the
    same stress in the same place. The reader's own is one of its language's speakers, or some of them where that is asked
    (corpora.rs `Performer`), as lively as they are (`lively`). The pitch between the vowels, through their consonants, is
    a line (ssml.rs). */
use crate::corpora::{self, Made, Measured, Performer};
use crate::inventory::language_file;
pub use crate::laws::Thirds;
use crate::laws::{median, Said, ThirdsLaw};
use crate::segments::is_nucleus;
use crate::timing::{phrase, sentence, End, Sound};
use crate::varieties;
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;
use std::sync::OnceLock;
use musebots_registry::arithmetic::{HALF, THREE, TRIPLE};

/// Where the middle of a vowel's third lies, as a share of its length.
pub fn middle(third: usize) -> f64 {
    (third as f64 + HALF) / THREE
}

/**
    What adds to a vowel's pitch and to its level beyond the vowel's own.

    Its stress: `Stressed` a primary one, `HalfStressed` a secondary.

    Its place among its phrase's primary stresses: `Before` the first, `First`, `Last`, `After` the last -- and, where the
    sentence goes on after its phrase, `LastGoingOn` and `AfterGoingOn` too.

    Its neighbours in its phrase: `AfterStress` unstressed after a stressed one, `BeforeStress` unstressed before one,
    `SecondOfTwo` stressed after a stressed one.

    `Ending` its phrase's last vowel, and `EndingGoingOn` where the sentence goes on.

    `Through` and `Along`, by how much of its phrase's and of its sentence's vowels lie before it (0 to 1). */
#[derive(Clone, Copy, Debug, Deserialize, Eq, Ord, PartialEq, PartialOrd, Serialize)]
#[serde(rename_all = "kebab-case")]
pub enum Place {
    Stressed,
    HalfStressed,
    Before,
    First,
    Last,
    LastGoingOn,
    After,
    AfterGoingOn,
    AfterStress,
    BeforeStress,
    SecondOfTwo,
    Ending,
    EndingGoingOn,
    Through,
    Along,
}

/// One measured vowel: which, where it stood, each place by how much it counts, its pitch in each third (st), none where it was not voiced, and its level there (dB).
#[derive(Clone, Debug)]
pub struct Token {
    pub phone: String,
    pub places: Vec<(Place, f64)>,
    pub st: [Option<f64>; TRIPLE],
    pub db: [Option<f64>; TRIPLE],
}

/// A speaker's law of their vowels' pitch or level, from their sentence's.
pub type Law = ThirdsLaw<Place>;

/**
    A speaker's accents: `vowels` how many they were measured on; `pitch` (st, from the median pitch of the sentence) and
    `level` (dB, from the median level of its vowels) their laws; `falls_st` and `goes_on_st` how far the voice's last pitch
    in a phrase that is voiced past its last vowel lies from that vowel's last third, where the sentence is over and where
    it goes on. */
#[derive(Clone, Debug, Default, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct Speaker {
    pub vowels: usize,
    pub falls_st: f64,
    pub goes_on_st: f64,
    pub pitch: Law,
    pub level: Law,
}

/// The least distance of a pitch (st) and of a level (dB) from its law told apart.
const LEAST_APART: f64 = 0.1;

fn all() -> &'static BTreeMap<String, Measured<Speaker>> {
    static ALL: OnceLock<BTreeMap<String, Measured<Speaker>>> = OnceLock::new();
    ALL.get_or_init(|| corpora::measured(&language_file("accents.json", include_str!("../languages/accents.json")), "accents.json"))
}

/// A language's speakers as measured; none where none is.
pub fn language(tag: &str) -> Option<&'static Measured<Speaker>> {
    varieties::found(all(), tag)
}

/// The variety whose speakers `language` gives for a tag.
pub fn variety(tag: &str) -> Option<&'static str> {
    varieties::whose(all(), tag)
}

/// Whose accents the reader gives a language, as lively as they are.
pub fn speaker(tag: &str, performer: &Performer) -> Option<&'static Speaker> {
    static MADE: Made<Speaker> = Made::new(BTreeMap::new());
    corpora::performed(all(), &MADE, tag, performer, |speakers| {
        let lively: Vec<(f64, Speaker)> = speakers.iter().map(|(share, s)| (*share, s.lively())).collect();
        Speaker::between(&lively.iter().map(|(share, s)| (*share, s)).collect::<Vec<_>>())
    })
}

impl Place {
    /// Whether it is a stress's, or beside one: what a speaker makes more of in one word than in another.
    fn accents(self) -> bool {
        !matches!(self, Place::Ending | Place::EndingGoingOn | Place::Through | Place::Along)
    }
}

/// Where the vowel `k` of `sounds` stands: its places, in order; none for another sound.
pub fn places(sounds: &[Sound], k: usize) -> Vec<(Place, f64)> {
    let vowels = |range: std::ops::Range<usize>| range.filter(|&j| is_nucleus(&sounds[j].phone)).collect::<Vec<usize>>();
    let here = phrase(sounds, k);
    let goes_on = sounds[here.end - 1].closes == Some(End::GoesOn);
    let nuclei = vowels(here);
    let Some(at) = nuclei.iter().position(|&j| j == k) else { return Vec::new() };
    let stressed = |i: usize| sounds[nuclei[i]].stress == 1;
    let stresses: Vec<usize> = (0..nuclei.len()).filter(|&i| stressed(i)).collect();
    let (first, last) = (stresses.first().copied(), stresses.last().copied());
    let (after_one, before_one) = (at > 0 && stressed(at - 1), at + 1 < nuclei.len() && stressed(at + 1));
    let along = vowels(sentence(sounds, k));
    let share = |i: usize, n: usize| if n > 1 { i as f64 / (n - 1) as f64 } else { 0.0 };
    let (is_last, is_after, ends) = (last == Some(at), last.is_some_and(|l| at > l), at + 1 == nuclei.len());
    let told = [
        (Place::Stressed, stressed(at)),
        (Place::HalfStressed, sounds[k].stress > 1),
        (Place::Before, first.is_some_and(|f| at < f)),
        (Place::First, first == Some(at)),
        (Place::Last, is_last),
        (Place::LastGoingOn, is_last && goes_on),
        (Place::After, is_after),
        (Place::AfterGoingOn, is_after && goes_on),
        (Place::AfterStress, after_one && !stressed(at)),
        (Place::BeforeStress, before_one && !stressed(at)),
        (Place::SecondOfTwo, after_one && stressed(at)),
        (Place::Ending, ends),
        (Place::EndingGoingOn, ends && goes_on),
    ];
    let shares = [(Place::Through, share(at, nuclei.len())), (Place::Along, share(along.iter().position(|&j| j == k).unwrap_or(0), along.len()))];
    told.into_iter().filter(|(_, is)| *is).map(|(place, _)| (place, 1.0)).chain(shares).collect()
}

impl Speaker {
    /// The laws of these vowels, and the medians of how far their phrases' ends lie from their last vowels', over and going on.
    pub fn fitted(tokens: &[Token], falls: Vec<f64>, goes_on: Vec<f64>) -> Result<Speaker, String> {
        let law = |of: fn(&Token) -> [Option<f64>; TRIPLE]| Law::fitted(&tokens.iter().map(|t| Said { sound: &t.phone, places: &t.places, thirds: of(t) }).collect::<Vec<_>>(), LEAST_APART);
        Ok(Speaker { vowels: tokens.len(), falls_st: median(falls), goes_on_st: median(goes_on), pitch: law(|t| t.st)?, level: law(|t| t.db)? })
    }

    /**
        This speaker moving as far as they do, not as far as their law. A law is the mean of what they did in a place, and
        what it leaves over is mostly how much more they made of one word than of another; so each accent is as many times
        as large as their pitch moves more than their law (`ThirdsLaw::livelier`). How a sentence falls and how a phrase
        ends, which it does in every one, stay as measured. */
    fn lively(&self) -> Speaker {
        let times = self.pitch.livelier();
        let mut out = self.clone();
        out.pitch.places.iter_mut().filter(|(place, _)| place.accents()).for_each(|(_, st)| *st = st.map(|x| times * x));
        out
    }

    /// The speaker between several, weighed.
    pub fn between(speakers: &[(f64, &Speaker)]) -> Speaker {
        let total: f64 = speakers.iter().map(|(w, _)| w).sum();
        let mean = |of: fn(&Speaker) -> f64| speakers.iter().map(|(w, s)| w * of(s)).sum::<f64>() / total;
        let law = |of: fn(&Speaker) -> &Law| Law::between(&speakers.iter().map(|(w, s)| (*w, of(s))).collect::<Vec<_>>());
        Speaker { vowels: speakers.iter().map(|(_, s)| s.vowels).sum(), falls_st: mean(|s| s.falls_st), goes_on_st: mean(|s| s.goes_on_st), pitch: law(|s| &s.pitch), level: law(|s| &s.level) }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn said(text: &[(&str, u8, Option<End>)]) -> Vec<Sound> {
        text.iter().enumerate().map(|(k, (p, stress, closes))| Sound { phone: p.to_string(), stress: *stress, word: Some(k as i32), closes: *closes }).collect()
    }

    fn told(places: &[(Place, f64)]) -> Vec<Place> {
        places.iter().filter(|(p, _)| !matches!(p, Place::Through | Place::Along)).map(|(p, _)| *p).collect()
    }

    /** "the dog, a good man": two phrases of one sentence, the second's last stress the sentence's. */
    #[test]
    fn a_vowel_s_places_are_its_phrase_s() {
        let s = said(&[("@", 0, None), ("O", 1, None), ("g", 0, Some(End::GoesOn)), ("@", 0, None), ("U", 1, None), ("d", 0, None), ("{", 1, None), ("n", 0, Some(End::Over))]);
        assert_eq!(told(&places(&s, 0)), [Place::Before, Place::BeforeStress]);
        assert_eq!(told(&places(&s, 1)), [Place::Stressed, Place::First, Place::Last, Place::LastGoingOn, Place::Ending, Place::EndingGoingOn]);
        assert_eq!(told(&places(&s, 4)), [Place::Stressed, Place::First]);
        assert_eq!(told(&places(&s, 6)), [Place::Stressed, Place::Last, Place::SecondOfTwo, Place::Ending]);
        assert!(places(&s, 2).is_empty());
        let shares = |k: usize| places(&s, k).iter().rev().take(2).map(|(_, by)| *by).collect::<Vec<_>>();
        assert_eq!((shares(4), shares(6)), (vec![0.75, 0.5], vec![1.0, 1.0]));
    }

    /** A law made is found again from what it gives, in each third of its own, and a speaker between two lies between them. */
    #[test]
    fn a_law_of_accents_is_found_from_what_it_gives() {
        let own = BTreeMap::from([("a".to_string(), [-1.0, -0.5, 0.0]), ("i".to_string(), [0.5, 0.5, 0.5])]);
        let made = Law { own, places: BTreeMap::from([(Place::Stressed, [1.0, 3.0, 2.0]), (Place::Last, [0.0, -1.0, -4.0]), (Place::Along, [-2.0, -2.0, -2.0])]), ..Law::default() };
        let tokens: Vec<Token> = (0..2400)
            .map(|i| {
                let phone = if i % 5 < 2 { "a" } else { "i" };
                let places: Vec<(Place, f64)> = [(Place::Stressed, i % 2 == 0), (Place::Last, i % 6 == 0)].into_iter().filter(|p| p.1).map(|p| (p.0, 1.0)).chain([(Place::Along, (i % 11) as f64 / 10.0)]).collect();
                Token { phone: phone.into(), st: made.at(Some(phone), &places).map(|st| (i % 7 != 0).then_some(st)), db: [Some(1.0); 3], places }
            })
            .collect();
        let found = Speaker::fitted(&tokens, vec![-3.0, -2.0, -1.0], vec![1.0]).unwrap();
        let near = |a: &Thirds, b: &Thirds| a.iter().zip(b).all(|(a, b)| (a - b).abs() < 0.03);
        assert!(made.places.iter().all(|(place, st)| near(st, &found.pitch.places[place])) && made.own.iter().all(|(vowel, st)| near(st, &found.pitch.own[vowel])), "{:?}", found.pitch);
        assert!(found.pitch.spread < 0.03 && found.pitch.moves > 0.5 && near(&found.level.at(None, &[(Place::Stressed, 1.0)]), &[1.0; 3]));
        assert_eq!((found.falls_st, found.goes_on_st), (-2.0, 1.0));
        let moved = Speaker { pitch: Law { moves: 5.0, spread: 4.0, ..made.clone() }, ..Speaker::default() }.lively().pitch;
        assert!(near(&moved.places[&Place::Last], &[0.0, -5.0 / 3.0, -20.0 / 3.0]) && moved.places[&Place::Along] == made.places[&Place::Along] && moved.own == made.own);
        let between = Law::between(&[(1.0, &made), (3.0, &Law { own: BTreeMap::from([("a".to_string(), [1.0; 3])]), ..Law::default() })]);
        assert_eq!((between.own["a"][0], between.own["i"][0], between.places[&Place::Stressed][1]), (0.5, 0.5, 3.0));
    }
}
