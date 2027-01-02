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

/** Where what `read` gives rises through nought, between a place where it is under it and one where it is not, each with what
    it gives there: by false position, what an end kept twice running gives halved (Illinois's), until the two stand within
    `near` of each other, then where the line between them has it. */
pub fn crossing(ends: [[f64; PAIR]; PAIR], near: f64, read: impl Fn(f64) -> f64) -> f64 {
    let Ok(result) = try_crossing(ends, near, |v| Ok::<_, std::convert::Infallible>(read(v)));
    result
}

/** As crossing, for fields that can fail to resolve at an intermediate point. */
pub fn try_crossing<E>(mut ends: [[f64; PAIR]; PAIR], near: f64, mut read: impl FnMut(f64) -> Result<f64, E>) -> Result<f64, E> {
    let line = |[low, high]: [[f64; PAIR]; PAIR]| low[0] - low[1] * (high[0] - low[0]) / (high[1] - low[1]);
    let mut last = None;
    for _ in 0..f64::MANTISSA_DIGITS {
        let at = line(ends);
        if (ends[1][0] - ends[0][0]).abs() <= near || ends[1][1] == 0.0 {
            return Ok(at);
        }
        let given = read(at)?;
        let side = usize::from(given >= 0.0);
        ends[side] = [at, given];
        if last.replace(side) == Some(side) {
            ends[1 - side][1] *= HALF;
        }
    }
    Ok(line(ends))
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

/** Solve a square nonsingular system by elimination with row
pivoting. Each member of sides is one entire right hand side in
row order. The magnitude used to select a pivot is independent
of any derivatives carried by the scalar. */
pub fn eliminate<T>(
    mut a: Vec<Vec<T>>,
    mut sides: Vec<Vec<T>>,
    magnitude: impl Fn(T) -> f64,
    reciprocal: impl Fn(T) -> T,
) -> Vec<Vec<T>>
where
    T: Copy + std::ops::Sub<Output = T> + std::ops::Mul<Output = T> + std::ops::Div<Output = T>,
{
    let n = a.len();
    for k in 0..n {
        let best = (k..n).max_by(|&i, &j| magnitude(a[i][k]).total_cmp(&magnitude(a[j][k]))).unwrap();
        a.swap(k, best);
        sides.iter_mut().for_each(|b| b.swap(k, best));
        let pivot = reciprocal(a[k][k]);
        for i in k + 1..n {
            let scale = a[i][k] * pivot;
            for j in k + 1..n {
                a[i][j] = a[i][j] - scale * a[k][j];
            }
            sides.iter_mut().for_each(|b| b[i] = b[i] - scale * b[k]);
        }
    }
    for b in &mut sides {
        for i in (0..n).rev() {
            for j in i + 1..n {
                b[i] = b[i] - a[i][j] * b[j];
            }
            b[i] = b[i] / a[i][i];
        }
    }
    sides
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn pivoting_swaps_every_drive() {
        let a = vec![vec![0., 2.], vec![4., 1.]];
        let driven = vec![vec![2., 1.], vec![0., 4.]];
        let solution = eliminate(a, driven, f64::abs, f64::recip);
        assert_eq!(solution, [vec![0., 1.], vec![1., 0.]]);
    }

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

    /** A bent line's crossing is closed on in a handful of readings, whichever way its places run, and one it is given on at once. */
    #[test]
    fn a_crossing_is_closed_on_in_a_few_readings() {
        for bend in [0.0, 0.4, -0.3, 2.5] {
            for (way, root) in [(1.0, 0.123), (-1.0, 0.777), (1.0, 0.9999)] {
                let count = std::cell::Cell::new(0);
                let read = |x: f64| {
                    count.set(count.get() + 1);
                    let by = way * (x - root);
                    by * (1.0 + bend * by.abs())
                };
                let ends = if way > 0.0 { [0.0, 1.0] } else { [1.0, 0.0] };
                let at = crossing(ends.map(|x| [x, read(x)]), 1e-9, read);
                assert!((at - root).abs() <= 1e-9 && count.get() <= 14, "{bend} {way} {root}: {at} in {}", count.get());
            }
        }
        assert_eq!(crossing([[0.0, -1.0], [1.0, 0.0]], 1e-9, |_| unreachable!()), 1.0);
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
