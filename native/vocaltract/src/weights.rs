/*!
    How much each of a body's vowels, glides and laterals counts against another as its tract goes from one to the next
    (v24/weighed.rs; research/VOCALWIND_LANGUAGES.md, "English"), found on the body itself.

    A tract half way between two shapes by its parameters is seldom half way by its resonances. From an [ɑ] to a [w] they
    are half way there with three quarters of the lips' way gone; back from it, with a quarter: what is narrow is heard as
    long as it is nearly so. Yet people's resonances are half way at one time after a sound begins, whichever two they lie
    between (resonances.rs `Moves`). Between shapes that count a and b the tract stands b/(a + b) of the way when its
    approach is half way; so the odds of the share at which two shapes' resonances are half way are the ratio of what they
    count, and each shape counts what lies nearest that against all of the shapes it is read with (languages/carry.json
    `weights`). */
use crate::carry::{self, WeightSettings};
use crate::children::OCTAVE_CENTS;
use crate::inventory::{inventory, Kind};
use crate::resonances::Three;
use crate::environment::anywhere;
use crate::segments::{said_shape, shape_said};
use crate::cholesky::cholesky_solve;
use crate::still::Still;
use crate::v24::tract::{VocalTract, NUM_PARAMS};
use std::collections::{BTreeMap, BTreeSet};
use musebots_registry::arithmetic::{HALF, PAIR, TRIPLE};

/// The weight all shapes are held to an even count with, a pair's one: a shape read against none stays at it.
const HELD_EVEN: f64 = 1e-3;

/// A shape and its first three resonances still (cents over 1 Hz).
struct Sound {
    shape: [f64; NUM_PARAMS],
    cents: Three,
}

/// A tract and the network it is read on.
struct On {
    tract: VocalTract,
    still: Still,
}

impl On {
    fn new(tract: &VocalTract) -> On {
        On { still: Still::new(tract, &[]), tract: tract.clone() }
    }

    fn cents(&mut self, shape: &[f64; NUM_PARAMS]) -> Option<Three> {
        self.tract.calculate(shape);
        self.still.forget();
        let found = self.still.resonances(&self.tract.tube(), TRIPLE);
        (found.len() == TRIPLE).then(|| std::array::from_fn(|k| OCTAVE_CENTS * found[k].log2()))
    }

    /// The share of the way from one shape to another at which its resonances have gone half of theirs, along the line between the two ends'; none for two that sound nearly alike.
    fn half_way(&mut self, from: &Sound, to: &Sound, s: &WeightSettings) -> Option<f64> {
        let way: Three = std::array::from_fn(|k| to.cents[k] - from.cents[k]);
        let far: f64 = way.iter().map(|w| w * w).sum();
        if far.sqrt() < s.apart_cents {
            return None;
        }
        let mut gone = |share: f64| {
            let there = self.cents(&std::array::from_fn(|k| from.shape[k] + share * (to.shape[k] - from.shape[k])))?;
            Some((0..TRIPLE).map(|k| (there[k] - from.cents[k]) * way[k]).sum::<f64>() / far)
        };
        let (mut low, mut high) = ((0.0, 0.0), (1.0, 1.0));
        for _ in 0..s.halvings {
            let share = (low.0 + high.0) / 2.0;
            let at = (share, gone(share)?);
            *(if at.1 < HALF { &mut low } else { &mut high }) = at;
        }
        let share = low.0 + (high.0 - low.0) * (HALF - low.1) / (high.1 - low.1);
        Some(share.clamp(s.least_share, 1.0 - s.least_share))
    }
}

/// The shapes of a body's that its vowel tier goes between: its vowels', its diphthongs' and its glides', and those it says its language's sounds with.
fn gone_between(tract: &VocalTract) -> BTreeSet<String> {
    let of = |(name, p): (&String, &crate::inventory::Phone)| {
        let own = p.vowel_shape().map(str::to_string).into_iter().chain(p.shapes.iter().flatten().cloned().filter(|_| p.kind == Kind::Diphthong));
        own.chain((1..=PAIR).map(|which| said_shape(name, which))).collect::<Vec<_>>()
    };
    let placed = tract.shapes.iter().map(|(name, _)| name).filter(|name| anywhere(name) != **name && shape_said(name) != name.as_str()).cloned();
    inventory().phones.iter().flat_map(of).filter(|name| tract.shape(name).is_some()).chain(placed).collect()
}

/// What each of a body's shapes counts, by name; their logs' mean none.
pub fn found(tract: &VocalTract) -> Result<BTreeMap<String, f64>, String> {
    let s = &carry::settings().weights;
    let names: Vec<String> = gone_between(tract).into_iter().collect();
    let threads = crate::pieces::workers(std::thread::available_parallelism().map_or(1, |n| (n.get() / 2).max(1)).min(names.len().max(1)));
    let shared = |each: &(dyn Fn(&mut On, usize) -> Vec<(usize, usize, f64)> + Sync)| -> Vec<(usize, usize, f64)> {
        std::thread::scope(|scope| {
            let of = |first: usize| (first..names.len()).step_by(threads);
            let workers: Vec<_> = (0..threads).map(|first| scope.spawn(move || { let mut on = On::new(tract); of(first).flat_map(|i| each(&mut on, i)).collect::<Vec<_>>() })).collect();
            workers.into_iter().flat_map(|w| w.join().expect("a body's weights")).collect()
        })
    };
    let shape = |i: usize| tract.shape(&names[i]).expect("a shape of the body's");
    let read = shared(&|on, i| on.cents(&shape(i)).map_or_else(Vec::new, |cents| (0..TRIPLE).map(|k| (i, k, cents[k])).collect()));
    let mut sounds: BTreeMap<usize, Sound> = BTreeMap::new();
    for (i, k, cents) in read {
        sounds.entry(i).or_insert_with(|| Sound { shape: shape(i), cents: [0.0; TRIPLE] }).cents[k] = cents;
    }
    let against: Vec<usize> = s.against.iter().filter_map(|name| names.iter().position(|n| n == name)).filter(|i| sounds.contains_key(i)).collect();
    if against.is_empty() {
        return Err(format!("no shape of the body's to weigh its sounds against ({})", s.against.join(", ")));
    }
    let halves = shared(&|on, i| {
        let Some(sound) = sounds.get(&i) else { return Vec::new() };
        against.iter().filter(|&&j| j != i).filter_map(|&j| Some((i, j, on.half_way(sound, &sounds[&j], s)?))).collect()
    });
    let n = names.len();
    let (mut a, mut b) = (vec![0.0; n * n], vec![0.0; n]);
    for (i, j, share) in halves {
        let odds = (share / (1.0 - share)).ln();
        for (p, q, way) in [(i, j, -1.0), (j, i, 1.0)] {
            a[p * n + p] += 1.0;
            a[p * n + q] -= 1.0;
            b[p] += way * odds;
        }
    }
    (0..n).for_each(|i| a[i * n + i] += HELD_EVEN);
    let ln = cholesky_solve(&mut a, &b, n).ok_or("a body's weights are not decided")?;
    let mean = ln.iter().sum::<f64>() / n as f64;
    Ok(names.into_iter().zip(ln).map(|(name, x)| (name, (x - mean).exp())).collect())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::v24::speaker::Speaker;

    /** On a measured speaker, lips nearly shut count for more than an open tract; and any two sounds neither of which was
        read against the other are half way nearer the share their weights give than half. */
    #[test]
    fn a_narrow_sound_counts_for_more_than_an_open_one() {
        let file = crate::blend::Voices::read(&crate::blend::voices_file()).unwrap().file(&crate::blend::synthesis_home(), "JD2").unwrap();
        if !std::path::Path::new(&file).exists() {
            eprintln!("skipped: JD2's file is not on this machine");
            return;
        }
        let tract = VocalTract { mended: true, ..Speaker::read(&file).unwrap().tract };
        let weights = found(&tract).unwrap();
        assert!(weights.values().all(|w| *w > 0.0 && w.is_finite()));
        assert!(weights["u"] > 1.5 * weights["a"] && weights["i"] > weights["E"], "{weights:?}");
        let s = &carry::settings().weights;
        let mut on = On::new(&tract);
        let unread: Vec<String> = gone_between(&tract).into_iter().filter(|name| !s.against.contains(name)).collect();
        let sounds: Vec<Sound> = unread.iter().map(|name| tract.shape(name).unwrap()).map(|shape| Sound { shape, cents: on.cents(&shape).unwrap() }).collect();
        let (mut off, mut even, mut count) = (0.0, 0.0, 0.0);
        for i in 0..unread.len() {
            for j in i + 1..unread.len() {
                let Some(share) = on.half_way(&sounds[i], &sounds[j], s) else { continue };
                let (a, b) = (weights[&unread[i]], weights[&unread[j]]);
                off += (share - b / (a + b)).abs();
                even += (share - 0.5).abs();
                count += 1.0;
            }
        }
        assert!(count >= 5.0 && off < 0.6 * even, "{} against {}, over {count}", off / count, even / count);
    }
}
