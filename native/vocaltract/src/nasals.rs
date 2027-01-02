/*!
    When the nose opens before a nasal consonant. VocalTractLab opens it 10 to 30 ms before the mouth shuts, and its port
    is then a third open as the consonant begins; an American's vowel before it sounds nasal through most of its length. How
    soon is measured by language (languages/nasals.json), and read as a port by what one sounds like here: a tenth of the
    whole is already most of what is heard of it.

    How far it opens there is the mouth's to say. The soft palate comes down on to the tongue, and over a tongue as high
    behind as [o]'s it would shut the mouth as the nose opened: it comes down as far as leaves the vowel its passage
    (`Opens::beside`), which is most of what is heard of a whole opening, and the rest of the way as the mouth shuts. */
use crate::carry::{least_closable_areas, settings};
use crate::varieties::found;
use crate::environment;
use crate::inventory::{language_file, phone, Manner};
use crate::segments::is_nucleus;
use crate::timing::Sound;
use crate::v24::tract::{VocalTract, VO};
use serde::Deserialize;
use std::collections::BTreeMap;
use std::sync::OnceLock;
use musebots_registry::arithmetic::HALF;

/// How long before the mouth shuts for a nasal a language's speakers have the nose half open (s): one after its syllable's vowel, and one that begins its word or a stressed syllable.
#[derive(Clone, Copy, Debug, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct Opens {
    half_s: f64,
    beginning_half_s: f64,
}

#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
struct Nasals {
    #[allow(dead_code)]
    about: String,
    room_cm2: f64,
    least_cm2: f64,
    #[allow(dead_code)]
    sources: BTreeMap<String, String>,
    languages: BTreeMap<String, Opens>,
}

fn nasals() -> &'static Nasals {
    static READ: OnceLock<Nasals> = OnceLock::new();
    READ.get_or_init(|| serde_json::from_str(&language_file("nasals.json", include_str!("../languages/nasals.json"))).unwrap_or_else(|e| panic!("languages/nasals.json: {e}")))
}

/// How a language's speakers open the nose, where it was measured.
pub fn opens(tag: &str) -> Option<&'static Opens> {
    found(&nasals().languages, tag)
}

/// The variety whose speakers `opens` gives for a tag.
pub fn variety(tag: &str) -> Option<&'static str> {
    crate::varieties::whose(&nasals().languages, tag)
}

/// Whether the nasal at `k` begins its word, or the syllable of a stressed vowel.
fn begins(sounds: &[Sound], k: usize) -> bool {
    let in_word = |j: usize| sounds.get(j).filter(|s| s.word.is_some() && s.word == sounds[k].word);
    let first = k.checked_sub(1).and_then(in_word).is_none();
    first || in_word(k + 1).is_some_and(|next| next.stress > 0 && is_nucleus(environment::sound(&next.phone)))
}

impl Opens {
    /// How long before the sound at `k` begins the nose is half open for it (s); none where it is no nasal.
    pub fn before(&self, sounds: &[Sound], k: usize) -> Option<f64> {
        let nasal = phone(&sounds[k].phone).is_some_and(|p| p.manner == Some(Manner::Nasal));
        nasal.then(|| if begins(sounds, k) { self.beginning_half_s } else { self.half_s })
    }
}

/**
    How wide the nose's port may stand (cm^2), up to `whole`, for the soft palate to leave these shapes their passage over
    the tongue's body, or as much of it as a vowel's tuning may narrow one to where one is narrower than that by itself; none
    where that is too little to open it for. */
pub fn beside(tract: &VocalTract, shapes: &[String], whole: f64) -> Option<f64> {
    const HALVINGS: usize = 8;
    let mut at = tract.clone();
    let mut widest = whole;
    for shape in shapes.iter().filter_map(|name| tract.shape(name)) {
        let mut passage = |port_cm2: f64| {
            let mut params = shape.clone();
            params[VO] = port_cm2;
            at.calculate(&params);
            least_closable_areas(&at.tube())[1]
        };
        let room = nasals().room_cm2.min(settings().said.least_area_share * passage(0.0));
        if passage(widest) >= room {
            continue;
        }
        let (mut open, mut shut) = (0.0, widest);
        for _ in 0..HALVINGS {
            let half = HALF * (open + shut);
            (open, shut) = if passage(half) >= room { (half, shut) } else { (open, half) };
        }
        widest = open;
    }
    (widest >= nasals().least_cm2).then_some(widest)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn said(phone: &str, stress: u8, word: i32) -> Sound {
        Sound { phone: phone.into(), stress, word: Some(word), closes: None }
    }

    /** An American has the nose open sooner for a nasal after its vowel than for one that begins a word or a stressed syllable; a sound that is no nasal opens none. */
    #[test]
    fn the_nose_opens_soonest_for_a_nasal_after_its_vowel() {
        let en = opens("en-us").expect("English");
        let own = [said("oU", 1, 0), said("n", 0, 0), said("n", 0, 1), said("oU", 1, 1)];
        let another = [said("@", 0, 0), said("n", 0, 0), said("V", 1, 0), said("n", 0, 0), said("@", 0, 0)];
        assert_eq!([0, 1, 2].map(|k| en.before(&own, k)), [None, Some(en.half_s), Some(en.beginning_half_s)]);
        assert_eq!([1, 3].map(|k| en.before(&another, k)), [Some(en.beginning_half_s), Some(en.half_s)]);
        assert!(en.half_s > en.beginning_half_s);
    }
}
