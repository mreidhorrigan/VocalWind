//! Left and right commands on one thyroid framework.
use musebots_registry::arithmetic::{HALF, PAIR, QUADRUPLE, TWO};
use serde::Deserialize;

type Pair = [Option<f64>; PAIR];

/** Entries are left, right. A missing or null activity follows the
performed gesture. Load is added inertia as a fraction of each side's
existing mass. It does not change pressure, rest geometry or modulus. */
#[derive(Clone, Copy, Debug, Default, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct Bilateral {
    ct: Pair,
    ta: Pair,
    lca: Pair,
    pca: Pair,
    load: [f64; PAIR],
}

impl Bilateral {
    pub fn read(text: &str) -> Result<Self, String> {
        let b: Self = serde_json::from_str(text).map_err(|e| format!("bilateral: {e}"))?;
        let activities = [b.ct, b.ta, b.lca, b.pca].into_iter().flatten().flatten();
        if !activities.chain(b.load).all(|v| (0.0..=1.0).contains(&v)) {
            return Err("bilateral activities and added mass fractions must lie between zero and one".into());
        }
        Ok(b)
    }

    /** Equal moment arms on a shared framework. Side-specific TA
    stress remains in the tissue even at the same mean shortening. */
    pub(super) fn mean(&self, base: [f64; QUADRUPLE]) -> [f64; QUADRUPLE] {
        let sides = [self.ct, self.ta, self.lca, self.pca];
        std::array::from_fn(|k| {
            let [a, b] = sides[k].map(|v| v.unwrap_or(base[k]));
            HALF * (a + b)
        })
    }

    pub(super) fn commands(&self) -> bool {
        [self.ct, self.ta, self.lca, self.pca].into_iter().flatten().any(|v| v.is_some())
    }

    /** Reconstruct a side following the gesture from the prescribed
    side and the common mean already used for paced shortening. */
    pub(super) fn tissue(&self, ta: f64) -> [[f64; PAIR]; PAIR] {
        let other = |a: f64| (TWO * ta - a).clamp(0., 1.);
        let activity = match self.ta {
            [None, None] => [ta; PAIR],
            [Some(a), None] => [a, other(a)],
            [None, Some(b)] => [other(b), b],
            [Some(a), Some(b)] => [a, b],
        };
        std::array::from_fn(|k| [activity[k], 1. + self.load[k]])
    }
}

#[test]
fn one_side_tracks_a_moving_command() {
    let b = Bilateral::read(r#"{"ta":[0.6,null],"ct":[0.3,0.5],"load":[0,0.15]}"#).unwrap();
    for moving in [0., 0.1, 0.35, 1.] {
        let [ct, ta, lca, pca] = b.mean([0.2, moving, 0.7, 0.1]);
        assert_eq!([ct, lca, pca], [0.4, 0.7, 0.1]);
        let [a, [v, mass]] = b.tissue(ta);
        assert_eq!(a, [0.6, 1.]);
        assert!((moving - v).abs() < 1e-12 && mass == 1.15);
    }
    assert!(Bilateral::read(r#"{"ta":[-0.2,1]}"#).is_err());
    assert!(Bilateral::read(r#"{"load":[1.1,0]}"#).is_err());
}
