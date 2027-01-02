/*!
    How a mouth stands when nothing is said (languages/postures.json): at rest before and after all speech, and between
    phrases as its language has it. Each is a whole shape of the tract, made of the body's own: a posture's shares say how
    far each part goes between two places the body's sounds already take it. */
use crate::varieties::found;
use crate::inventory::language_file;
use crate::v24::tract::{VocalTract, JA, LD, NUM_PARAMS, VO};
use serde::Deserialize;
use std::collections::BTreeMap;
use std::sync::OnceLock;

/// The shapes a tongue at rest lies between: at the roof of the mouth, and low.
const ROOF: &str = "tt-alveolar-closure(i)";
const LOW: &str = "a";

/// The language whose pauses are taken where a language's own were not measured.
const MEASURED: &str = "en";

/// A posture, each part's share of its own way.
#[derive(Clone, Copy, Debug, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct Posture {
    pub lips: f64,
    pub jaw: f64,
    pub tongue: f64,
    pub port: f64,
}

#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
struct File {
    #[allow(dead_code)]
    about: String,
    #[allow(dead_code)]
    sources: BTreeMap<String, String>,
    rest: Posture,
    pauses: BTreeMap<String, Posture>,
}

fn file() -> &'static File {
    static FILE: OnceLock<File> = OnceLock::new();
    FILE.get_or_init(|| serde_json::from_str(&language_file("postures.json", include_str!("../languages/postures.json"))).unwrap_or_else(|e| panic!("languages/postures.json: {e}")))
}

impl Posture {
    /// Its shape on a body; none on one without the shapes it is made of.
    pub fn shape(&self, tract: &VocalTract) -> Option<[f64; NUM_PARAMS]> {
        let (roof, low) = (tract.shape(ROOF)?, tract.shape(LOW)?);
        let over = |k: usize, most: fn(f64, f64) -> f64, none: f64| tract.shapes.iter().map(|(_, shape)| shape[k]).fold(none, most);
        let between = |from: f64, to: f64, share: f64| from + share * (to - from);
        let mut shape: [f64; NUM_PARAMS] = std::array::from_fn(|k| between(roof[k], low[k], self.tongue));
        shape[LD] = between(0.0, over(LD, f64::max, 0.0), self.lips);
        shape[JA] = between(over(JA, f64::max, f64::NEG_INFINITY), over(JA, f64::min, f64::INFINITY), self.jaw);
        shape[VO] = between(tract.param[VO].neutral, tract.param[VO].max, self.port);
        Some(std::array::from_fn(|k| shape[k].clamp(tract.param[k].min, tract.param[k].max)))
    }
}

/// How a language's speakers hold their mouths between phrases.
pub fn pauses(tag: &str) -> &'static Posture {
    let all = &file().pauses;
    found(all, tag).or_else(|| found(all, MEASURED)).expect("languages/postures.json: a language measured")
}

/// A body's shapes when nothing is said.
#[derive(Clone, Copy, Debug)]
pub struct Unspoken {
    pub rest: [f64; NUM_PARAMS],
    pub pause: [f64; NUM_PARAMS],
}

impl Unspoken {
    /// A body's, holding its mouth so between phrases, or as in the language measured; none on one without the shapes they are made of.
    pub fn of(tract: &VocalTract, pause: Option<&Posture>) -> Option<Unspoken> {
        Some(Unspoken { rest: file().rest.shape(tract)?, pause: pause.unwrap_or_else(|| pauses(MEASURED)).shape(tract)? })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::v24::tract::{TCY, TTY};

    /** At rest the lips meet, the tongue is at the roof of the mouth and the nose is the way open; between phrases the mouth
    stands open and the tongue off the roof, lower than at rest and higher than for [a]. */
    #[test]
    fn a_mouth_at_rest_is_shut_and_breathes_through_the_nose() {
        let Some(speaker) = crate::parting::tests::jd2() else { return };
        let mut tract = speaker.tract.clone();
        let Unspoken { rest, pause } = Unspoken::of(&tract, Some(pauses("en-gb-scotland"))).unwrap();
        let low = tract.shape(LOW).unwrap();
        let mut least = |shape: &[f64; NUM_PARAMS]| {
            tract.calculate(shape);
            let tube = tract.tube();
            (tube.area_cm2.iter().copied().fold(f64::INFINITY, f64::min), tube.velum_opening_cm2)
        };
        let ((shut, port), (open, ajar)) = (least(&rest), least(&pause));
        assert!(shut < 0.05 && port > 1.0, "{shut} {port}");
        assert!(open > 0.3 && ajar > 0.1 && ajar < port, "{open} {ajar}");
        assert!([TCY, TTY].iter().all(|&k| rest[k] > pause[k] && pause[k] > low[k]));
        assert_eq!(Unspoken::of(&tract, Some(pauses("fi"))).unwrap().pause, pause);
    }
}
