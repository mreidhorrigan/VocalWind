/*!
    Exact arithmetic factors in equations and layouts. The untyped equations and
    the dimensioned quantities take the same identities and square-root exponent
    from registry/physics/units.json. Physical parameters, conversion factors and
    tuning choices belong to their respective registry entries.
*/
include!(concat!(env!("OUT_DIR"), "/arithmetic.rs"));

/** Largest integer through which binary64 represents every integer exactly. */
pub const MAX_SAFE: i64 = (1i64 << f64::MANTISSA_DIGITS) - 1;
pub const TWO: f64 = ONE + ONE;
pub const THREE: f64 = TWO + ONE;
pub const FOUR: f64 = TWO * TWO;
pub const FIVE: f64 = FOUR + ONE;
pub const SIX: f64 = TWO * THREE;
pub const EIGHT: f64 = TWO * FOUR;
pub const SIXTEEN: f64 = FOUR * FOUR;
pub const QUARTER: f64 = HALF * HALF;

pub const PAIR: usize = TWO as usize;
pub const TRIPLE: usize = THREE as usize;
pub const QUADRUPLE: usize = FOUR as usize;
pub const COMPLEX_PARTS: usize = PAIR;
pub type ComplexPair = [f64; COMPLEX_PARTS];

/** Lagrange's weights at `at` on the places `node` gives, one in each of `out`: the polynomial through a value at every
    place is, there, the values by these weights added. */
pub fn lagrange(at: f64, node: impl Fn(usize) -> f64, out: &mut [f64]) {
    let count = out.len();
    for (j, weight) in out.iter_mut().enumerate() {
        *weight = (0..count).filter(|i| *i != j).fold(1.0, |product, i| product * ((at - node(i)) / (node(j) - node(i))));
    }
}

/// Median of a nonempty sample. The input is partitioned, never copied or fully sorted.
pub fn median(values: &mut [f64]) -> Option<f64> {
    if values.is_empty() {
        return None;
    }
    let (low, middle, high) = values.select_nth_unstable_by(values.len() / PAIR, f64::total_cmp);
    if low.len() == high.len() {
        Some(*middle)
    } else {
        Some((low.iter().copied().max_by(f64::total_cmp)? + *middle) / TWO)
    }
}

/**
    The reference pairwise sum uses eight accumulators per leaf block.
    Mapping here keeps sums of squares in exactly the same reduction order. */
pub fn pairwise(values: &[f64], map: impl Fn(f64) -> f64 + Copy) -> f64 {
    const LANES: usize = EIGHT as usize;
    const { assert!(crate::computing::SUM_BLOCK >= LANES) };
    let n = values.len();
    if n < LANES {
        return values.iter().fold(0.0, |sum, &x| sum + map(x));
    }
    if n > crate::computing::SUM_BLOCK {
        let mid = (n / PAIR) / LANES * LANES;
        return pairwise(&values[..mid], map) + pairwise(&values[mid..], map);
    }
    let mut sums: [f64; LANES] = std::array::from_fn(|i| map(values[i]));
    let mut chunks = values[LANES..].chunks_exact(LANES);
    for chunk in chunks.by_ref() {
        for (sum, &x) in sums.iter_mut().zip(chunk) {
            *sum += map(x);
        }
    }
    let [a, b, c, d, e, f, g, h] = sums;
    let sum = ((a + b) + (c + d)) + ((e + f) + (g + h));
    chunks.remainder().iter().fold(sum, |acc, &x| acc + map(x))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_cubic_is_read_whole_between_uneven_places_and_on_one_of_them() {
        let places = [-1.5, 0.0, 0.4, 2.0];
        let cubic = |x: f64| 0.3 * x * x * x - 1.1 * x * x + 0.7 * x - 2.0;
        let mut weights = [0.0; 4];
        for at in [-2.0, -0.3, 0.4, 1.1] {
            lagrange(at, |j| places[j], &mut weights);
            let read: f64 = weights.iter().zip(&places).map(|(w, x)| w * cubic(*x)).sum();
            assert!((read - cubic(at)).abs() < 1e-12, "{at}: {read}");
        }
        lagrange(0.4, |j| places[j], &mut weights);
        assert_eq!(weights, [0.0, 0.0, 1.0, 0.0]);
    }

    #[test]
    fn selection_matches_a_full_sort() {
        let mut random = 123;
        assert_eq!(median(&mut []), None);
        for n in 1..=501 {
            let mut values: Vec<_> = (0..n).map(|_| (crate::random::xorshift32(&mut random) % 59) as f64).collect();
            let found = median(&mut values).unwrap();
            values.sort_by(f64::total_cmp);
            assert_eq!(found, (values[n / 2] + values[(n - 1) / 2]) / 2.);
        }
    }
}
