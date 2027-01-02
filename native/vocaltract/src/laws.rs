/*!
    A measured quantity as a sum of what it depends on -- a sound's own and what each thing about its place adds -- found
    from a recorded speaker's tokens: how long a sound is (timing.rs, by its logarithm), and what each third of it is
    (`ThirdsLaw`), how high and how loud a vowel stands (accents.rs), how much of a fricative is voiced (timing.rs). The sums nearest the tokens in all, each token told by its distance and not its square, so that a label
    misplaced or a sound misheard weighs no more than any other: weighted least squares, each token weighed by one over its
    distance from the last solution, solved again until it stands. */
use crate::cholesky::cholesky_solve;
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, BTreeSet};
use std::ops::Neg;
use musebots_registry::arithmetic::{THREE, TRIPLE};

/// A token's terms: each an unknown's place and by how much it counts.
pub type Terms = Vec<(usize, f64)>;

/// How many times the squares are solved, each token weighed by its distance from the last solution.
const PASSES: usize = 30;
/// How little a step of `likeliest_odds` moves every unknown when it has come to its summit.
const SETTLED: f64 = 1e-6;
/// The weight a place's unknown is held at none with, a token's a whole unit from its sum: one that never varies in what was read stays there.
pub const RESTS_TOKENS: f64 = 1.0;

/// How far each token lies from its sum.
pub fn distances(terms: &[Terms], said: &[f64], x: &[f64]) -> Vec<f64> {
    terms.iter().zip(said).map(|(at, y)| (y - at.iter().map(|&(k, by)| by * x[k]).sum::<f64>()).abs()).collect()
}

/**
    The unknowns whose sums lie nearest `said`, a token each of `terms`, and how far the tokens lie from them in the mean:
    as many as `rests` has, each held at none by its weight there. `least`: the least distance told apart. None where the
    tokens do not decide an unknown nothing holds. */
pub fn nearest_sums(terms: &[Terms], said: &[f64], rests: &[f64], least: f64) -> Option<(Vec<f64>, f64)> {
    let unknowns = rests.len();
    let mut weights = vec![1.0; terms.len()];
    let mut x = Vec::new();
    for _ in 0..PASSES {
        let (mut a, mut b) = (vec![0.0; unknowns * unknowns], vec![0.0; unknowns]);
        for ((at, y), w) in terms.iter().zip(said).zip(&weights) {
            for &(i, by) in at {
                b[i] += w * by * y;
                for &(j, also) in at {
                    a[i * unknowns + j] += w * by * also;
                }
            }
        }
        for (k, held) in rests.iter().enumerate() {
            a[k * unknowns + k] += held;
        }
        x = cholesky_solve(&mut a, &b, unknowns)?;
        weights = distances(terms, said, &x).iter().map(|d| 1.0 / d.max(least)).collect();
    }
    let far = distances(terms, said, &x);
    Some((x, far.iter().sum::<f64>() / far.len().max(1) as f64))
}

/**
    The unknowns that make what was so or not so, one of `so` for each of `terms`, the likeliest: each token's sum the
    logarithm of its odds, each unknown held at none by its weight in `rests`. Their likelihood has one summit, which
    Newton's steps climb to. None where the tokens do not decide an unknown nothing holds. */
pub fn likeliest_odds(terms: &[Terms], so: &[bool], rests: &[f64]) -> Option<Vec<f64>> {
    let unknowns = rests.len();
    let mut x = vec![0.0; unknowns];
    for _ in 0..PASSES {
        let (mut a, mut b) = (vec![0.0; unknowns * unknowns], vec![0.0; unknowns]);
        for (at, so) in terms.iter().zip(so) {
            let chance = (-at.iter().map(|&(k, by)| by * x[k]).sum::<f64>()).exp().ln_1p().neg().exp();
            let (short, moves) = (f64::from(u8::from(*so)) - chance, chance * (1.0 - chance));
            for &(i, by) in at {
                b[i] += by * short;
                for &(j, also) in at {
                    a[i * unknowns + j] += moves * by * also;
                }
            }
        }
        for (k, held) in rests.iter().enumerate() {
            b[k] -= held * x[k];
            a[k * unknowns + k] += held;
        }
        let step = cholesky_solve(&mut a, &b, unknowns)?;
        x.iter_mut().zip(&step).for_each(|(x, step)| *x += step);
        if step.iter().all(|step| step.abs() < SETTLED) {
            break;
        }
    }
    Some(x)
}

/// What is measured of a sound in each third of it.
pub type Thirds = [f64; TRIPLE];

/// The fewest tokens of a sound its own is taken from.
pub const LEAST_SAID: usize = 20;

/// One measured sound: which, each place it stood in by how much it counts, and what each third of it was, none where nothing was heard.
#[derive(Clone, Copy, Debug)]
pub struct Said<'a, P> {
    pub sound: &'a str,
    pub places: &'a [(P, f64)],
    pub thirds: [Option<f64>; TRIPLE],
}

/**
    A speaker's law of what each third of a sound is: `own` each sound's in no place, `places` what each place adds;
    `spread` how far the sounds measured lie from it in the mean, and `moves` how far they lie from nothing. */
#[derive(Clone, Debug, Deserialize, Serialize)]
#[serde(deny_unknown_fields, bound(serialize = "P: Ord + Serialize", deserialize = "P: Ord + Deserialize<'de>"))]
pub struct ThirdsLaw<P> {
    pub spread: f64,
    pub moves: f64,
    pub own: BTreeMap<String, Thirds>,
    pub places: BTreeMap<P, Thirds>,
}

impl<P> Default for ThirdsLaw<P> {
    fn default() -> ThirdsLaw<P> {
        ThirdsLaw { spread: 0.0, moves: 0.0, own: BTreeMap::new(), places: BTreeMap::new() }
    }
}

fn weighted(values: &[(f64, Thirds)]) -> Thirds {
    let total: f64 = values.iter().map(|(w, _)| w).sum();
    std::array::from_fn(|third| values.iter().map(|(w, x)| w * x[third]).sum::<f64>() / total)
}

fn mixed<P, K: Clone + Ord>(laws: &[(f64, &ThirdsLaw<P>)], of: impl Fn(&ThirdsLaw<P>) -> &BTreeMap<K, Thirds>) -> BTreeMap<K, Thirds> {
    let keys: BTreeSet<K> = laws.iter().flat_map(|(_, law)| of(law).keys().cloned()).collect();
    keys.into_iter().map(|key| (key.clone(), weighted(&laws.iter().filter_map(|(w, law)| of(law).get(&key).map(|x| (*w, *x))).collect::<Vec<_>>()))).collect()
}

impl<P: Copy + Ord> ThirdsLaw<P> {
    /// The law of these tokens; `least`: the least distance from it told apart.
    pub fn fitted(tokens: &[Said<P>], least: f64) -> Result<ThirdsLaw<P>, String> {
        let mut counts: BTreeMap<&str, usize> = BTreeMap::new();
        tokens.iter().for_each(|t| *counts.entry(t.sound).or_default() += 1);
        let sounds: BTreeMap<&str, usize> = counts.iter().filter(|(_, n)| **n >= LEAST_SAID).enumerate().map(|(k, (name, _))| (*name, k)).collect();
        let met: BTreeSet<P> = tokens.iter().flat_map(|t| t.places.iter().map(|p| p.0)).collect();
        let at: BTreeMap<P, usize> = met.into_iter().enumerate().map(|(k, place)| (place, sounds.len() + k)).collect();
        let mut out = ThirdsLaw { own: sounds.keys().map(|p| (p.to_string(), [0.0; TRIPLE])).collect(), places: at.keys().map(|p| (*p, [0.0; TRIPLE])).collect(), ..ThirdsLaw::default() };
        for third in 0..TRIPLE {
            let heard = tokens.iter().filter_map(|t| Some((sounds.get(t.sound)?, t.places, t.thirds[third]?)));
            let (terms, said): (Vec<Terms>, Vec<f64>) = heard.map(|(&own, places, x)| (std::iter::once((own, 1.0)).chain(places.iter().map(|(p, by)| (at[p], *by))).collect(), x)).unzip();
            let (x, spread) = nearest_sums(&terms, &said, &[vec![0.0; sounds.len()], vec![RESTS_TOKENS; at.len()]].concat(), least).ok_or("no law: too few sounds measured")?;
            sounds.iter().for_each(|(p, &k)| out.own.get_mut(*p).expect("a sound met")[third] = x[k]);
            at.iter().for_each(|(p, &k)| out.places.get_mut(p).expect("a place met")[third] = x[k]);
            out.spread += spread / THREE;
            out.moves += said.iter().map(|x| x.abs()).sum::<f64>() / (THREE * said.len().max(1) as f64);
        }
        Ok(out)
    }

    /// How much of what the speaker does the law tells: by a speaker's own measure, not by how lively they are.
    pub fn tells(&self) -> f64 {
        (self.moves / self.spread).powi(2)
    }

    /// How many times as far as this law the speaker goes: what the law tells and what it leaves over lie at right angles.
    pub fn livelier(&self) -> f64 {
        self.moves / (self.moves.powi(2) - self.spread.powi(2)).max(f64::MIN_POSITIVE).sqrt()
    }

    /// What this law gives a sound in these places, in each third of it: the sound's own, or the mean of all of them for one never heard and for none.
    pub fn at(&self, sound: Option<&str>, places: &[(P, f64)]) -> Thirds {
        let own = sound.and_then(|p| self.own.get(p).copied()).unwrap_or_else(|| weighted(&self.own.values().map(|x| (1.0, *x)).collect::<Vec<_>>()));
        let added = |third: usize| places.iter().filter_map(|(place, by)| self.places.get(place).map(|x| by * x[third])).sum::<f64>();
        std::array::from_fn(|third| own[third] + added(third))
    }

    /// The law between several, weighed: each number their weighted mean, over those who have it.
    pub fn between(laws: &[(f64, &ThirdsLaw<P>)]) -> ThirdsLaw<P> {
        let total: f64 = laws.iter().map(|(w, _)| w).sum();
        let mean = |of: fn(&ThirdsLaw<P>) -> f64| laws.iter().map(|(w, law)| w * of(law)).sum::<f64>() / total;
        ThirdsLaw { spread: mean(|l| l.spread), moves: mean(|l| l.moves), own: mixed(laws, |law| &law.own), places: mixed(laws, |law| &law.places) }
    }
}

/// The middle of some measured values, 0 of none.
pub fn median(mut values: Vec<f64>) -> f64 {
    values.sort_by(f64::total_cmp);
    values.get(values.len() / 2).copied().unwrap_or(0.0)
}

#[cfg(test)]
mod tests {
    use super::*;

    /** Sums made are found again though a fifth of the tokens are far off, and an unknown no token has stays at none. */
    #[test]
    fn sums_are_found_among_tokens_misheard() {
        let (own, adds, slope) = ([3.0, -1.0], 2.0, 0.5);
        let mut terms: Vec<Terms> = Vec::new();
        let mut said = Vec::new();
        for i in 0..200 {
            let (sound, there, way) = (i % 2, i % 3 == 0, (i % 7) as f64);
            let mut at = vec![(sound, 1.0), (3, way)];
            at.extend(there.then_some((2, 1.0)));
            terms.push(at);
            said.push(own[sound] + if there { adds } else { 0.0 } + slope * way + if i % 5 == 0 { 30.0 } else { 0.0 });
        }
        let (x, _) = nearest_sums(&terms, &said, &[0.0, 0.0, RESTS_TOKENS, RESTS_TOKENS, RESTS_TOKENS], 1e-3).unwrap();
        for (found, made) in x.iter().zip([own[0], own[1], adds, slope, 0.0]) {
            assert!((found - made).abs() < 0.02, "{x:?}");
        }
        assert_eq!(median(vec![3.0, 1.0, 2.0]), 2.0);
    }
}
