/*!
    Where a language's own speakers' resonances are heading as they say its voiced sounds, and how they go from one to the
    next (languages/resonances.json, written by vtl-speech `resonances` as heading.rs finds them;
    research/VOCALWIND_LANGUAGES.md, "English"): the first three resonances of each vowel, glide and lateral, and of each of
    a diphthong's two parts -- on the reader's own phones, as their lengths are (timing.rs).

    They are carried to a body by the size of its tract, which one speaker's resonances stand to another's by (H. Wakita
    1977, "Normalization of vowels by vocal-tract length and its application to vowel identification", IEEE Transactions
    on Acoustics, Speech, and Signal Processing 25(2), 183-192, doi:10.1109/TASSP.1977.1162929), and which the third
    resonance gives, the least moved by what is said: a tract's `scale` is its third resonance's mean over the vowels the
    language and the body both have, but the r-coloured, whose third is the sound itself, and the schwa, which goes with its
    neighbours. Not by a language's [i u a] taken for the body's own: American [u] stands an octave forward of German's.

    A body says them as one person does, whoever performs, else the one nearest its size: speakers differ by more than
    their sizes -- a woman's open vowels are opener than a man's by more than hers, and of the four Americans measured the
    women's [u:] stands 7 semitones over the men's, their [w] 6 -- so that between them lie sounds none of them makes. */
use crate::corpora::{measured, performed, Made, Measured, Performer};
use crate::inventory::language_file;
use crate::varieties::found;
use crate::v24::segments::Goes;
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;
use std::sync::OnceLock;
use musebots_registry::arithmetic::{PAIR, TRIPLE};

/// A sound's first three resonances (Hz).
pub type Three = [f64; TRIPLE];

/// One speaker's sounds: each phone's resonances, a diphthong's twice.
pub type Sounds = BTreeMap<String, Vec<Three>>;

/**
    How resonances go to a sound: the time constant of their approach, of the fifth order as the reader's gestures', and
    how long after the sound's beginning they are half way to it (s). */
#[derive(Clone, Copy, Debug, Default, Deserialize, PartialEq, Serialize)]
#[serde(deny_unknown_fields)]
pub struct Pace {
    pub tau_s: f64,
    pub half_s: f64,
}

/**
    How resonances go from one voiced sound to the next: at which pace to any, and to each sound whose own was found (a
    diphthong's two parts apart); and the share of each diphthong's length after which its second part is a sound begun. */
#[derive(Clone, Debug, Default, Deserialize, PartialEq, Serialize)]
#[serde(deny_unknown_fields)]
pub struct Moves {
    pub any: Pace,
    pub own: BTreeMap<String, Pace>,
    pub parts: BTreeMap<String, f64>,
}

/// The two parts of a diphthong, by their names.
pub fn ends(name: &str) -> [String; PAIR] {
    ["(1)", "(2)"].map(|end| format!("{name}{end}"))
}

impl Moves {
    /// How a speaker between several goes, each weighed.
    fn between(speakers: &[(f64, &Spoken)]) -> Moves {
        let of = |x: &dyn Fn(&Moves) -> Option<f64>| {
            let (weights, sum) = speakers.iter().filter_map(|(w, s)| x(&s.moves).map(|x| (*w, w * x))).fold((0.0, 0.0), |s, x| (s.0 + x.0, s.1 + x.1));
            sum / weights
        };
        let pace = |x: &dyn Fn(&Moves) -> Option<Pace>| Pace { tau_s: of(&|m| Some(x(m)?.tau_s)), half_s: of(&|m| Some(x(m)?.half_s)) };
        let names = |of: fn(&Moves) -> Vec<&String>| speakers.iter().flat_map(|(_, s)| of(&s.moves)).collect::<std::collections::BTreeSet<_>>();
        Moves {
            any: pace(&|m| Some(m.any)),
            own: names(|m| m.own.keys().collect()).into_iter().map(|p| (p.clone(), pace(&|m| m.own.get(p).copied()))).collect(),
            parts: names(|m| m.parts.keys().collect()).into_iter().map(|p| (p.clone(), of(&|m| m.parts.get(p).copied()))).collect(),
        }
    }

    /// The pace a sound, or a diphthong's part, is gone to at: its own, else any's.
    pub fn pace(&self, name: &str) -> Pace {
        self.own.get(name).copied().unwrap_or(self.any)
    }

    /// How the sound `name`, so many `seconds` long, is gone to: a diphthong's second part after `first_s`, where a rhythm has it, else after its share.
    pub fn goes(&self, name: &str, seconds: f64, first_s: Option<f64>) -> Goes {
        let Some(share) = self.parts.get(name) else {
            let Pace { tau_s, half_s } = self.pace(name);
            return Goes { tau_s, half_s, second: None };
        };
        let [first, second] = ends(name).map(|end| self.pace(&end));
        Goes { tau_s: first.tau_s, half_s: first.half_s, second: Some((first_s.unwrap_or(share * seconds) + second.half_s, second.tau_s)) }
    }
}

/// One speaker, as measured.
#[derive(Clone, Debug, Default, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct Spoken {
    pub moves: Moves,
    pub sounds: Sounds,
}

/// A language's speakers, from one corpus (languages/corpora.json).
pub type Language = Measured<Spoken>;

fn all() -> &'static BTreeMap<String, Language> {
    static ALL: OnceLock<BTreeMap<String, Language>> = OnceLock::new();
    ALL.get_or_init(|| measured(&language_file("resonances.json", include_str!("../languages/resonances.json")), "resonances.json"))
}

/// A variety's measured sounds, or its nearest relative's.
pub fn language(tag: &str) -> Option<&'static Language> {
    found(all(), tag)
}

/// The variety whose measured sounds `language` gives for a tag.
pub fn variety(tag: &str) -> Option<&'static str> {
    crate::varieties::whose(all(), tag)
}

/// How the reader goes from sound to sound in a language, as `performer` does.
pub fn moves(tag: &str, performer: &Performer) -> Option<&'static Moves> {
    static MADE: Made<Moves> = Made::new(BTreeMap::new());
    performed(all(), &MADE, tag, performer, Moves::between)
}

fn mean(xs: impl Iterator<Item = f64>) -> Option<f64> {
    let (n, sum) = xs.fold((0usize, 0.0), |(n, sum), x| (n + 1, sum + x));
    (n > 0).then(|| sum / n as f64)
}

impl Language {
    /// The phones every speaker was measured saying.
    pub fn phones(&self) -> impl Iterator<Item = &str> {
        self.speakers.values().next().into_iter().flat_map(|s| s.sounds.keys()).filter(|p| self.speakers.values().all(|s| s.sounds.contains_key(*p))).map(String::as_str)
    }

    /**
        The sounds as a body of its own size says them, `third` its own third resonance (Hz) on each phone it has of its
        own among them, and whose they are: `performer`'s, else the speaker's nearest its size. None where it has no such
        phone. */
    pub fn on(&self, third: &BTreeMap<String, f64>, performer: &Performer) -> Option<(Sounds, Performer)> {
        let shared: Vec<&str> = self.phones().filter(|p| third.contains_key(*p)).collect();
        let scale = |of: &dyn Fn(&str) -> f64| mean(shared.iter().map(|p| of(p).ln()));
        let body = scale(&|p| third[p])?;
        let larger = |s: &Spoken| scale(&|p| s.sounds[p][0][2]).map(|x| body - x);
        let nearest = self.speakers.iter().filter_map(|(name, s)| Some((name, larger(s)?))).min_by(|a, b| a.1.abs().total_cmp(&b.1.abs()))?.0;
        let performer = performer.of(self, Performer::one(nearest));
        let speakers: Vec<(f64, &Sounds, f64)> = performer.among(self).into_iter().filter_map(|(share, s)| Some((share, &s.sounds, larger(s)?))).collect();
        let shares: f64 = speakers.iter().map(|(share, ..)| share).sum();
        let at = |phone: &str, end: usize, k: usize| (speakers.iter().map(|(share, s, larger)| share * (s[phone][end][k].ln() + larger)).sum::<f64>() / shares).exp();
        let ends = |phone: &str| speakers.iter().map(|(_, s, _)| s[phone].len()).min().unwrap_or(0);
        Some((self.phones().map(|p| (p.to_string(), (0..ends(p)).map(|end| std::array::from_fn(|k| at(p, end, k))).collect())).collect(), performer))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A speaker of a tract so much shorter than another's: every resonance that much higher, [a]'s first by `opener` more.
    fn speaker(shorter: f64, opener: f64) -> Spoken {
        let made = |f: Three| f.map(|hz| hz * shorter);
        let sounds = BTreeMap::from([("i:".into(), vec![made([300.0, 2300.0, 3000.0])]), ("a".into(), vec![made([700.0 * opener, 1300.0, 2600.0])]), ("aI".into(), vec![made([700.0, 1300.0, 2600.0]), made([400.0, 2000.0, 2700.0])])]);
        Spoken { moves: Moves { any: Pace { tau_s: 0.016 * shorter, half_s: 0.01 }, own: BTreeMap::from([("a".into(), Pace { tau_s: 0.02 * shorter, half_s: 0.02 })]), parts: BTreeMap::from([("aI".into(), 0.6 * shorter)]) }, sounds }
    }

    fn near(a: f64, b: f64) {
        assert!((a / b - 1.0).abs() < 1e-9, "{a} against {b}");
    }

    /** A body between two speakers says every sound as the nearer in size does, moved by its size alone, and as whoever it
        is asked to; between them, a woman's opener vowel by its share, only where both are asked for. */
    #[test]
    fn a_body_says_a_language_as_one_person_by_the_size_of_its_tract() {
        let language = Language { corpus: String::new(), speakers: BTreeMap::from([("larger".into(), speaker(1.0, 1.0)), ("smaller".into(), speaker(1.21, 1.21))]) };
        let third = |by: f64| BTreeMap::from([("i:".to_string(), 3000.0 * by), ("a".to_string(), 2600.0 * by)]);
        let as_one = |by: f64, performer: &Performer| language.on(&third(by), performer).unwrap();
        let (larger, whose) = as_one(1.05, &Performer::default());
        near(larger["i:"][0][1], 2300.0 * 1.05);
        near(larger["a"][0][0], 700.0 * 1.05);
        near(larger["aI"][1][1], 2000.0 * 1.05);
        assert_eq!(whose, Performer::one("larger"));
        let (smaller, whose) = as_one(1.15, &Performer::default());
        near(smaller["a"][0][0], 700.0 * 1.21 * 1.15);
        assert_eq!(whose, Performer::one("smaller"));
        near(as_one(1.05, &whose).0["a"][0][0], 700.0 * 1.21 * 1.05);
        let both = Performer::one("larger").and("smaller", 1.0);
        near(as_one(1.1, &both).0["a"][0][0], 700.0 * 1.21f64.sqrt() * 1.1);
        let moves = Moves::between(&language.speakers.values().map(|s| (1.0, s)).collect::<Vec<_>>());
        near(moves.pace("i:").tau_s, 0.016 * 1.105);
        near(moves.pace("i:").half_s, 0.01);
        near(moves.pace("a").tau_s, 0.02 * 1.105);
        let (second_s, tau_s) = moves.goes("aI", 0.1, None).second.unwrap();
        near(second_s, 0.01 + 0.1 * moves.parts["aI"]);
        near(tau_s, moves.any.tau_s);
        near(moves.parts["aI"], 0.6 * 1.105);
        assert!(language.on(&BTreeMap::new(), &Performer::default()).is_none());
    }
}
