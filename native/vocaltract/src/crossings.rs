/*!
    When the tongue goes from one vowel to the next across the consonants between them, as a language's speakers' was seen to
    (languages/crossings.json, written by vtl-speech `crossings` from an articulograph's record): how long after the first
    vowel's end it is half way, and in what time constant it goes, each by how long that vowel and the consonants last; and to each
    glide and liquid, which has a shape of its own, by a law of its own. A language nobody was measured in keeps the reader's own
    rule (languages/rules-2.4.json `vowels`), which is German's. Sounds side by side go as they were heard to (resonances.rs `Moves`). */
use crate::corpora::Label;
use crate::inventory::{language_file, phone, Kind, Manner};
use crate::laws::{distances, nearest_sums, Terms};
use crate::v24::gestural::time_to_step_response_value_s;
use crate::varieties;
use musebots_registry::arithmetic::{HALF, PAIR, TRIPLE};
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;
use std::sync::OnceLock;

/// The label a segment's crossing is given to the engine by (`Crossing::label`).
pub const CROSSES: &str = "crosses";

/// A time (s) by the vowel's and the consonants' lengths.
#[derive(Clone, Copy, Debug, Default, Deserialize, PartialEq, Serialize)]
#[serde(deny_unknown_fields)]
pub struct Sum {
    pub s: f64,
    pub per_consonant: f64,
    pub per_vowel: f64,
}

impl Sum {
    pub fn at(&self, vowel_s: f64, consonants_s: f64) -> f64 {
        self.s + self.per_consonant * consonants_s + self.per_vowel * vowel_s
    }
}

/// `half_s`: How long after the first vowel's end the tongue is half way. `tau_s`: Its movement's time constant.
#[derive(Clone, Copy, Debug, Default, Deserialize, PartialEq, Serialize)]
#[serde(deny_unknown_fields)]
pub struct Crossing {
    pub half_s: Sum,
    pub tau_s: Sum,
}

impl Crossing {
    pub fn label(&self) -> (String, String) {
        let told = [self.half_s, self.tau_s].map(|sum| format!("{},{},{}", sum.s, sum.per_consonant, sum.per_vowel));
        (CROSSES.into(), told.join(","))
    }

    pub fn of(label: &str) -> Option<Crossing> {
        let read: Vec<f64> = label.split(',').map(|x| x.parse().ok()).collect::<Option<_>>()?;
        let sum = |k: usize| read.get(k * TRIPLE..(k + 1) * TRIPLE).map(|x| Sum { s: x[0], per_consonant: x[1], per_vowel: x[2] });
        Some(Crossing { half_s: sum(0)?, tau_s: sum(1)? })
    }
}

/** How a crossing is read off the record: the least way that is one (cm), a coil's place being known to a tenth of it or so; the shares of
it whose times give its time constant; and the least time told apart (s), the record's own step. */
#[derive(Clone, Copy, Debug, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Read {
    pub least_way_cm: f64,
    pub shares: [f64; PAIR],
    pub least_s: f64,
}

/// A law, how many crossings it was found from, and how far half of them lie from it (s).
#[derive(Clone, Copy, Debug, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct Found {
    pub crossings: usize,
    pub off_s: [f64; PAIR],
    pub crossing: Crossing,
}

/// A language's: whose record, the law to a vowel, and to each glide and liquid.
#[derive(Clone, Debug, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct Measured {
    pub corpus: String,
    pub vowels: Found,
    pub glides: BTreeMap<String, Found>,
}

impl Measured {
    pub fn to(&self, sound: &str) -> &Crossing {
        &self.glides.get(sound).unwrap_or(&self.vowels).crossing
    }
}

#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
struct File {
    #[allow(dead_code)]
    about: String,
    #[allow(dead_code)]
    replicate: serde_json::Value,
    read: Read,
    languages: BTreeMap<String, Measured>,
}

fn file() -> &'static File {
    static FILE: OnceLock<File> = OnceLock::new();
    FILE.get_or_init(|| serde_json::from_str(&language_file("crossings.json", include_str!("../languages/crossings.json"))).unwrap_or_else(|e| panic!("languages/crossings.json: {e}")))
}

pub fn read() -> &'static Read {
    &file().read
}

/// The crossings of the variety a tag asks for, or of the nearest it takes from.
pub fn of(tag: &str) -> Option<&'static Measured> {
    varieties::found(&file().languages, tag)
}

/// A coil's places (cm), one every `every_s` from `from_s`, by the sound's clock.
pub struct Coil {
    pub from_s: f64,
    pub every_s: f64,
    pub at: Vec<[f64; PAIR]>,
}

/// One crossing seen: the glide or liquid it goes to (none, a vowel), how long the vowel before it and the consonants last, when after that vowel's end the tongue is half way, and its time constant (s).
#[derive(Clone, Debug)]
pub struct Seen {
    pub glide: Option<String>,
    pub vowel_s: f64,
    pub consonants_s: f64,
    pub half_s: f64,
    pub tau_s: f64,
}

fn vowel(label: &Label) -> bool {
    phone(&label.phone).is_some_and(|p| matches!(p.kind, Kind::Vowel | Kind::Diphthong))
}

fn glide(label: &Label) -> bool {
    phone(&label.phone).is_some_and(|p| p.kind == Kind::Glide || matches!(p.manner, Some(Manner::Lateral | Manner::Approximant)))
}

fn consonant(label: &Label) -> bool {
    phone(&label.phone).is_some_and(|p| p.kind == Kind::Consonant) && !glide(label)
}

impl Read {
    /** A coil's crossings in a sentence: its way from where it is at the middle of a vowel to where it is at the middle of the
    next vowel, glide or liquid, and when it has first gone each share of it. */
    pub fn seen(&self, labels: &[Label], coil: &Coil) -> Vec<Seen> {
        let middle = |l: &Label| (((l.begin_s + l.end_s) * HALF - coil.from_s) / coil.every_s).round().max(0.0) as usize;
        let mut out = Vec::new();
        for (k, first) in labels.iter().enumerate().filter(|(_, l)| vowel(l)) {
            let between = labels[k + 1..].iter().take_while(|l| consonant(l)).count();
            let Some(next) = labels.get(k + 1 + between).filter(|l| between > 0 && (vowel(l) || glide(l))) else { continue };
            let Some(path) = coil.at.get(middle(first)..=middle(next)) else { continue };
            let (from, to) = (path[0], path[path.len() - 1]);
            let way: [f64; PAIR] = std::array::from_fn(|z| to[z] - from[z]);
            let whole = way.iter().map(|x| x * x).sum::<f64>();
            if whole.sqrt().is_nan() || whole.sqrt() < self.least_way_cm {
                continue;
            }
            let gone = |share: f64| path.iter().position(|at| (0..PAIR).map(|z| (at[z] - from[z]) * way[z]).sum::<f64>() >= share * whole).map(|n| coil.from_s + (middle(first) + n) as f64 * coil.every_s);
            let (Some(half), Some(early), Some(late)) = (gone(HALF), gone(self.shares[0]), gone(self.shares[1])) else { continue };
            let taus = self.shares.map(|share| time_to_step_response_value_s(share, 1.0));
            out.push(Seen { glide: glide(next).then(|| next.phone.clone()), vowel_s: first.end_s - first.begin_s, consonants_s: next.begin_s - first.end_s, half_s: half - first.end_s, tau_s: (late - early) / (taus[1] - taus[0]) });
        }
        out
    }

    /// The crossing nearest all that were seen, and how far half of them lie from it.
    pub fn fitted(&self, seen: &[&Seen]) -> Option<Found> {
        let terms: Vec<Terms> = seen.iter().map(|x| [1.0, x.consonants_s, x.vowel_s].into_iter().enumerate().collect()).collect();
        let near = |of: fn(&Seen) -> f64| {
            let said: Vec<f64> = seen.iter().map(|x| of(x)).collect();
            let (x, _) = nearest_sums(&terms, &said, &[0.0; TRIPLE], self.least_s)?;
            let mut off = distances(&terms, &said, &x);
            off.sort_by(f64::total_cmp);
            Some((Sum { s: x[0], per_consonant: x[1], per_vowel: x[2] }, off[off.len() / PAIR]))
        };
        let ((half_s, half_off), (tau_s, tau_off)) = (near(|x| x.half_s)?, near(|x| x.tau_s)?);
        Some(Found { crossings: seen.len(), off_s: [half_off, tau_off], crossing: Crossing { half_s, tau_s } })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const EVERY_S: f64 = 0.01;

    /// A tongue standing at one place, then gone in `tau_s` to another, half way at `half_s`.
    fn going(half_s: f64, tau_s: f64, lasts_s: f64) -> Coil {
        let begins = half_s - time_to_step_response_value_s(HALF, tau_s);
        let share = |t: f64| (0..200).map(|n| n as f64 / 200.0).find(|&share| time_to_step_response_value_s(share, tau_s) >= t).unwrap_or(1.0);
        Coil { from_s: 0.0, every_s: EVERY_S, at: (0..(lasts_s / EVERY_S) as usize).map(|n| n as f64 * EVERY_S - begins).map(|t| if t <= 0.0 { 0.0 } else { share(t) }).map(|x| [x, -x]).collect() }
    }

    fn said(sounds: &[(&str, f64)]) -> Vec<Label> {
        let mut at = 0.0;
        sounds.iter().map(|(phone, s)| { at += s; Label { phone: phone.to_string(), begin_s: at - s, end_s: at } }).collect()
    }

    /// A tongue's way is read as it went, to a vowel or to a glide, and only across consonants: not across a glide, a liquid or a pause.
    #[test]
    fn a_crossing_is_read_as_the_tongue_went() {
        let labels = said(&[("a", 0.2), ("t", 0.1), ("i", 0.2)]);
        let seen = read().seen(&labels, &going(0.25, 0.015, 0.5));
        assert_eq!(seen.len(), 1);
        assert!((seen[0].half_s - 0.05).abs() <= EVERY_S && (seen[0].tau_s - 0.015).abs() < 0.004, "{seen:?}");
        let ahead = Coil { from_s: 0.03, ..going(0.25, 0.015, 0.5) };
        assert!((read().seen(&labels, &ahead)[0].half_s - 0.08).abs() <= EVERY_S);
        let to_glide = said(&[("a", 0.2), ("t", 0.1), ("w", 0.2), ("i", 0.2)]);
        assert_eq!(read().seen(&to_glide, &going(0.25, 0.015, 0.5)).iter().map(|x| x.glide.as_deref()).collect::<Vec<_>>(), [Some("w")]);
        for between in ["l", "w", ""] {
            assert!(read().seen(&said(&[("a", 0.2), (between, 0.1), ("i", 0.2)]), &going(0.25, 0.015, 0.5)).is_empty(), "{between}");
        }
    }

    /// The law found is the one the crossings were made by, and reads back from a segment's label.
    #[test]
    fn the_law_is_found_and_told() {
        let law = Crossing { half_s: Sum { s: 0.03, per_consonant: 0.5, per_vowel: -0.35 }, tau_s: Sum { s: 0.009, per_consonant: 0.03, per_vowel: 0.03 } };
        let seen: Vec<Seen> = (0..60).map(|k| (0.05 + 0.01 * (k % 7) as f64, 0.04 + 0.01 * (k % 11) as f64)).map(|(vowel_s, consonants_s)| Seen { glide: None, vowel_s, consonants_s, half_s: law.half_s.at(vowel_s, consonants_s), tau_s: law.tau_s.at(vowel_s, consonants_s) }).collect();
        let Found { crossing: found, off_s: off, .. } = read().fitted(&seen.iter().collect::<Vec<_>>()).unwrap();
        for (a, b) in [(found.half_s, law.half_s), (found.tau_s, law.tau_s)] {
            assert!((a.s - b.s).abs() < 1e-6 && (a.per_consonant - b.per_consonant).abs() < 1e-4 && (a.per_vowel - b.per_vowel).abs() < 1e-4, "{found:?}");
        }
        assert!(off.iter().all(|s| *s < 1e-6));
        assert_eq!(Crossing::of(&law.label().1), Some(law));
    }
}
