/*!
The discrete Fourier transform, written once for every crate that takes a spectrum or returns from one: a complex
radix-2 transform in place, with no dependency. */

use crate::arithmetic::{HALF, TWO};
use std::f64::consts::TAU;
const ROTATIONS: usize = crate::computing::FOURIER_ROTATIONS;
const _: () = assert!(ROTATIONS.is_power_of_two());
const RADIX: usize = TWO as usize;

/** Unnormalised DFT power at each multiple of a known fundamental.
Goertzel's recurrence visits the frame once for all partials. Independent
accumulators permit SIMD without changing the summation order within a bin.
Multiples at or beyond Nyquist have no independent bin. */
pub struct PartialPowers {
    coefficient: Vec<f64>,
    last: Vec<f64>,
    previous: Vec<f64>,
}

impl PartialPowers {
    pub fn new(rate: f64, hz: f64, count: usize) -> Self {
        let coefficient = (1..=count)
            .map(|n| hz * n as f64)
            .take_while(|&f| f < rate * HALF)
            .map(|f| TWO * (TAU * f / rate).cos())
            .collect();
        Self { coefficient, last: vec![0.0; count], previous: vec![0.0; count] }
    }

    pub fn measure(&mut self, samples: &[f64]) -> &[f64] {
        let coefficient = &self.coefficient;
        let (mut last, mut previous) = (&mut self.last, &mut self.previous);
        last.fill(0.0);
        previous.fill(0.0);
        for &sample in samples {
            for ((z, y), c) in previous.iter_mut().zip(last.iter()).zip(coefficient.iter()) {
                *z = sample + c * y - *z;
            }
            std::mem::swap(&mut previous, &mut last);
        }
        for ((a, b), c) in last.iter_mut().zip(previous.iter()).zip(coefficient.iter()) {
            *a = (*a * *a + b * b - c * *a * b).max(0.0);
        }
        last
    }
}

/** Hann taper. Use the frame length as period for a periodic window or
the distance between endpoints for a symmetric one. */
pub fn hann(at: usize, period: usize) -> f64 {
    HALF - HALF * (TAU * at as f64 / period as f64).cos()
}

/** Signed offset and curvature of the parabola through three adjacent
samples or bins. A flat line has no preferred offset. */
pub fn vertex(left: f64, at: f64, right: f64) -> (f64, f64) {
    let bend = left - (at + at) + right;
    let offset = if bend != 0.0 { HALF * (left - right) / bend } else { 0.0 };
    (offset, bend)
}

pub fn peak_offset(values: &[f64], peak: usize) -> f64 {
    if peak == 0 || peak >= values.len().saturating_sub(1) {
        return 0.0;
    }
    let (offset, bend) = vertex(values[peak - 1], values[peak], values[peak + 1]);
    if bend < 0.0 {
        offset
    } else {
        0.0
    }
}

/** One permutation and table of roots for all powers of two in a repeated analysis. A forward and an inverse plan use
exactly the same rotations as a one-off transform. Neither path allocates while transforming. */
#[derive(Clone, Debug)]
pub struct Plan {
    n: usize,
    inverse: bool,
    swaps: Vec<(usize, usize)>,
    roots: Vec<(f64, f64)>,
}
impl Plan {
    pub fn new(n: usize, inverse: bool) -> Self {
        assert!(n.is_power_of_two(), "a transform's length is a power of two");
        let mut swaps = Vec::with_capacity(n / RADIX);
        swaps.extend(permutation(n));
        Self { n, inverse, swaps, roots: (0..n / RADIX).map(|k| rotation(inverse, n, k)).collect() }
    }
    pub fn transform(&self, re: &mut [f64], im: &mut [f64]) {
        assert_eq!(re.len(), self.n);
        apply::<0>(re, im, self.swaps.iter().copied(), self.inverse, |size, k| self.roots[k * (self.n / size)])
    }

    /** The opposite direction uses the conjugate roots of this same plan. */
    pub fn reverse(&self, re: &mut [f64], im: &mut [f64]) {
        self.opposite(re, im, !self.inverse)
    }

    /** Both directions unscaled for DSP kernels that supply their own gain. */
    pub fn reverse_unscaled(&self, re: &mut [f64], im: &mut [f64]) {
        self.opposite(re, im, false)
    }

    fn opposite(&self, re: &mut [f64], im: &mut [f64], normalize: bool) {
        assert_eq!(re.len(), self.n);
        apply::<0>(re, im, self.swaps.iter().copied(), normalize, |size, k| {
            let (r, i) = self.roots[k * (self.n / size)];
            (r, -i)
        })
    }
}
fn rotation(inverse: bool, size: usize, k: usize) -> (f64, f64) {
    let turn = if inverse { TAU } else { -TAU };
    let angle = turn * k as f64 / size as f64;
    (angle.cos(), angle.sin())
}

/** The transform of `re` + j `im` in place, their length a power of two: forward with exp(-j 2 pi k n / N), or
(`inverse`) back with exp(+j 2 pi k n / N) and the division by N. Each stage's rotation is computed once from its
angle, never accumulated, so that its rounding does not grow with the length. */
pub fn transform(re: &mut [f64], im: &mut [f64], inverse: bool) {
    apply::<ROTATIONS>(re, im, permutation(re.len()), inverse, |size, k| rotation(inverse, size, k))
}

fn permutation(n: usize) -> impl Iterator<Item = (usize, usize)> {
    let skip = n.leading_zeros() + 1;
    (1..n).filter_map(move |i| {
        let j = i.reverse_bits() >> skip;
        (i < j).then_some((i, j))
    })
}

/** The same stages for plans and one-off transforms. The first rotation is unity. A plan handles
each half-block contiguously. Without a plan, stage one tile of rotations
at a time, reusing it in every block without heap storage. */
fn apply<const CAPACITY: usize>(
    re: &mut [f64],
    im: &mut [f64],
    swaps: impl Iterator<Item = (usize, usize)>,
    normalize: bool,
    root: impl Fn(usize, usize) -> (f64, f64),
) {
    let n = re.len();
    assert!(n.is_power_of_two() && im.len() == n, "a transform's length is a power of two");
    for (i, j) in swaps {
        re.swap(i, j);
        im.swap(i, j);
    }
    for (r, i) in re.chunks_exact_mut(RADIX).zip(im.chunks_exact_mut(RADIX)) {
        let (x, y) = (r[1], i[1]);
        r[1] = r[0] - x;
        i[1] = i[0] - y;
        r[0] += x;
        i[0] += y;
    }
    let mut tile = [(0., 0.); CAPACITY];
    let mut size = RADIX * RADIX;
    while size <= n {
        let half = size / RADIX;
        let width = if CAPACITY == 0 { half } else { half.min(CAPACITY) };
        let mut first = 0;
        while first < half {
            for (j, coefficient) in tile.iter_mut().take(width).enumerate() {
                *coefficient = root(size, first + j);
            }
            for (r, i) in re.chunks_exact_mut(size).zip(im.chunks_exact_mut(size)) {
                let (ra, rb) = r.split_at_mut(half);
                let (ia, ib) = i.split_at_mut(half);
                for k in first..first + width {
                    let (wr, wi) = if CAPACITY == 0 { root(size, k) } else { tile[k - first] };
                    let (tr, ti) = (rb[k] * wr - ib[k] * wi, rb[k] * wi + ib[k] * wr);
                    rb[k] = ra[k] - tr;
                    ib[k] = ia[k] - ti;
                    ra[k] += tr;
                    ia[k] += ti;
                }
            }
            first += width;
        }
        size <<= 1;
    }
    if normalize {
        let scale = 1.0 / n as f64;
        for (r, i) in re.iter_mut().zip(im.iter_mut()) {
            *r *= scale;
            *i *= scale;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::{transform, PartialPowers, HALF, TAU};

    #[test]
    fn partial_powers_follow_the_complex_dft_including_short_irregular_frames() {
        for n in [1, 20, 63, 256] {
            let signal: Vec<_> = (0..n).map(|i| (i as f64).cos()).collect();
            let (rate, hz) = (44100., 1378.125);
            let mut bins = PartialPowers::new(rate, hz, 20);
            bins.measure(&[1., -1., 0.]);
            for (i, power) in bins.measure(&signal).iter().enumerate() {
                let f = hz * (i + 1) as f64;
                if f >= rate * HALF {
                    assert_eq!(*power, 0.0);
                } else {
                    let w = TAU * f / rate;
                    let (mut re, mut im) = (0.0, 0.0);
                    for (j, v) in signal.iter().enumerate() {
                        let (s, c) = (j as f64 * w).sin_cos();
                        re += v * c;
                        im -= v * s;
                    }
                    let expected = re * re + im * im;
                    assert!((*power - expected).abs() < 1e-10 * expected.max(1.0));
                }
            }
        }
    }

    #[test]
    fn the_plan_is_bit_identical_for_complex_input_in_both_directions() {
        for pow in 0..=13 {
            let n = 1 << pow;
            let mut re: Vec<_> = (0..n).map(|k| (k as f64 * 1.337).cos()).collect();
            let mut im: Vec<_> = (0..n).map(|k| (k as f64 * 0.91).sin()).collect();
            let (mut r, mut i) = (re.clone(), im.clone());
            for inverse in [false, true] {
                transform(&mut re, &mut im, inverse);
                let plan = super::Plan::new(n, inverse);
                plan.transform(&mut r, &mut i);
                let (mut backward, mut phase) = (r.clone(), i.clone());
                plan.reverse(&mut backward, &mut phase);
                let (mut expected_r, mut expected_i) = (re.clone(), im.clone());
                transform(&mut expected_r, &mut expected_i, !inverse);
                assert_eq!(backward, expected_r);
                assert_eq!(phase, expected_i);
                assert_eq!(r, re);
                assert_eq!(i, im);
            }
        }
    }

    #[test]
    fn a_transform_and_its_inverse_return_the_signal() {
        let n = 64;
        let signal: Vec<f64> = (0..n).map(|k| ((k * k) as f64 * 0.37).sin()).collect();
        let (mut re, mut im) = (signal.clone(), vec![0.0; n]);
        transform(&mut re, &mut im, false);
        let direct: f64 = (0..n).map(|k| signal[k] * (2.0 * std::f64::consts::PI * 5.0 * k as f64 / n as f64).cos()).sum();
        assert!((re[5] - direct).abs() < 1e-12);
        transform(&mut re, &mut im, true);
        assert!(re.iter().zip(&signal).all(|(a, b)| (a - b).abs() < 1e-13) && im.iter().all(|v| v.abs() < 1e-13));
    }
}
