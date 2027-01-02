/*!
The discrete Fourier transform, written once for every crate that takes a spectrum or returns from one: a complex
radix-2 transform in place and exact period grids by chirp convolution. */

#[cfg(any(test, feature = "periods"))]
pub mod lags;
#[cfg(any(test, feature = "periods"))]
pub mod harmonics;
#[cfg(any(test, feature = "periods"))]
pub mod period;
use crate::arithmetic::{HALF, PAIR, TWO};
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

#[inline]
fn resonate(sample: f64, coefficient: f64, last: f64, previous: f64) -> f64 {
    sample + coefficient * last - previous
}

/** Frequency of the partial nearest a reference from the phase advance
between two Hann windows. Both Goertzel sums have the same length, so
the final rotation cancels. The hop sets the unambiguous tuning range. */
pub fn partial_frequency(x: &[f64], rate: f64, near: f64, length: usize, hop: usize) -> f64 {
    assert!(length > 0 && hop > 0 && length <= x.len() && hop <= x.len() - length);
    let angle = TAU * near / rate;
    let (sine, cosine) = angle.sin_cos();
    let coefficient = TWO * cosine;
    let mut last = [0.0; PAIR];
    let mut previous = last;
    for (i, (&a, &b)) in x[..length].iter().zip(&x[hop..]).enumerate() {
        let weight = hann(i, length);
        for (j, value) in [a, b].into_iter().enumerate() {
            let current = resonate(weight * value, coefficient, last[j], previous[j]);
            previous[j] = last[j];
            last[j] = current;
        }
    }
    let phase = |j: usize| (sine * previous[j]).atan2(last[j] - cosine * previous[j]);
    let turn = phase(1) - phase(0) - angle * hop as f64;
    near + (turn - TAU * (turn / TAU).round()) * rate / (TAU * hop as f64)
}

impl PartialPowers {
    pub fn new(rate: f64, hz: f64, count: usize) -> Self {
        let below = (1..=count).map(|n| hz * n as f64).take_while(|&f| f < rate * HALF);
        let mut bins = Self::at(rate, below);
        bins.last.resize(count, 0.0);
        bins.previous.resize(count, 0.0);
        bins
    }

    /** The same recurrence on an arbitrary grid. Return one power per requested frequency,
    in order. Like a direct transform, frequencies beyond Nyquist alias. */
    pub fn at(rate: f64, frequencies: impl IntoIterator<Item = f64>) -> Self {
        let coefficient: Vec<_> = frequencies.into_iter().map(|f| TWO * (TAU * f / rate).cos()).collect();
        let count = coefficient.len();
        Self { coefficient, last: vec![0.0; count], previous: vec![0.0; count] }
    }

    pub fn measure(&mut self, samples: &[f64]) -> &[f64] {
        let coefficient = &self.coefficient;
        let (mut last, mut previous) = (&mut self.last, &mut self.previous);
        last.fill(0.0);
        previous.fill(0.0);
        for &sample in samples {
            for ((z, y), c) in previous.iter_mut().zip(last.iter()).zip(coefficient.iter()) {
                *z = resonate(sample, *c, *y, *z);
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

/** Contiguous rotations in butterfly order. At a half width h the
roots are [h, 2h). Each smaller stage reuses every other rotation of
the next one. The table fits in the space formerly used for roots
and permutation pairs on 64-bit hosts. */
#[derive(Clone, Debug)]
pub struct Plan {
    n: usize,
    inverse: bool,
    roots: Vec<(f64, f64)>,
}

impl Plan {
    pub fn new(n: usize, inverse: bool) -> Self {
        assert!(n.is_power_of_two(), "a transform's length is a power of two");
        let mut roots = Vec::new();
        if n > RADIX {
            let half = n / RADIX;
            roots.resize(n, (0.0, 0.0));
            for (k, value) in roots[half..].iter_mut().enumerate() {
                *value = rotation(false, n, k);
            }
            for j in (RADIX..half).rev() { roots[j] = roots[j * RADIX]; }
        }
        Self { n, inverse, roots }
    }

    pub fn transform(&self, re: &mut [f64], im: &mut [f64]) {
        self.run(re, im, self.inverse, self.inverse)
    }

    /** Real input occupying at most the first half of a transform.
    Bit reversal puts the right-hand zeros in the odd locations.
    Complete the first two stages as the input is read. No copy,
    swap pass or full buffer of imaginary zeros is needed. */
    pub fn padded(&self, input: &[f64], re: &mut [f64], im: &mut [f64]) {
        let n = self.n;
        assert!(input.len() <= n / RADIX && re.len() == n && im.len() == n);
        if n < FIRST {
            re[..input.len()].copy_from_slice(input);
            re[input.len()..].fill(0.0);
            im.fill(0.0);
            return self.transform(re, im);
        }
        let skip = n.leading_zeros() + 1;
        let groups = re.as_chunks_mut::<FIRST>().0.iter_mut().zip(im.as_chunks_mut::<FIRST>().0);
        for (j, (r, i)) in groups.enumerate() {
            let first = (j.reverse_bits() >> skip) / FIRST;
            let at = |index| input.get(index).copied().unwrap_or_default();
            *r = [at(first), 0.0, at(first + n / FIRST), 0.0];
            *i = [0.0; FIRST];
            begin(r, i, self.inverse);
        }
        finish::<0>(re, im, self.inverse, self.inverse, &self.roots);
    }

    /** The opposite direction uses the conjugate roots of this same plan. */
    pub fn reverse(&self, re: &mut [f64], im: &mut [f64]) {
        self.run(re, im, !self.inverse, !self.inverse)
    }

    /** Both directions unscaled for DSP kernels that supply their own gain. */
    pub fn reverse_unscaled(&self, re: &mut [f64], im: &mut [f64]) {
        self.run(re, im, !self.inverse, false)
    }

    fn run(&self, re: &mut [f64], im: &mut [f64], inverse: bool, normalize: bool) {
        assert_eq!(re.len(), self.n);
        apply::<0>(re, im, inverse, normalize, &self.roots)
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
    apply::<ROTATIONS>(re, im, inverse, inverse, &[])
}

type Bin = (f64, f64);

/** Supply the exact two original rotations, including their rounded
real parts at the quarter turn. Fusing stages changes memory traffic
but leaves every complex multiply and sum in the original order. */
#[inline]
fn butterfly(a: Bin, b: Bin, (wr, wi): Bin, inverse: bool) -> (Bin, Bin) {
    let wi = if inverse { -wi } else { wi };
    let (tr, ti) = (b.0 * wr - b.1 * wi, b.0 * wi + b.1 * wr);
    ((a.0 + tr, a.1 + ti), (a.0 - tr, a.1 - ti))
}

#[inline]
fn two_stages(re: &mut [f64], im: &mut [f64], half: usize, table: &[Bin], inverse: bool) {
    let (middle, size) = (RADIX * half, RADIX * RADIX * half);
    let first = &table[half..middle];
    let (second, third) = table[middle..size].split_at(half);
    fn groups(x: &mut [f64], half: usize) -> (&mut [f64], &mut [f64], &mut [f64], &mut [f64]) {
        let (top, bottom) = x.split_at_mut(half * RADIX);
        let (a, b) = top.split_at_mut(half);
        let (c, d) = bottom.split_at_mut(half);
        (a, b, c, d)
    }
    for (r, i) in re.chunks_exact_mut(size).zip(im.chunks_exact_mut(size)) {
        let (ra, rb, rc, rd) = groups(r, half);
        let (ia, ib, ic, id) = groups(i, half);
        for k in 0..half {
            let (a, b) = butterfly((ra[k], ia[k]), (rb[k], ib[k]), first[k], inverse);
            let (c, d) = butterfly((rc[k], ic[k]), (rd[k], id[k]), first[k], inverse);
            ((ra[k], ia[k]), (rc[k], ic[k])) = butterfly(a, c, second[k], inverse);
            ((rb[k], ib[k]), (rd[k], id[k])) = butterfly(b, d, third[k], inverse);
        }
    }
}

#[inline]
fn stage(re: &mut [f64], im: &mut [f64], half: usize, first: usize, roots: &[(f64, f64)], inverse: bool) {
    let size = RADIX * half;
    for (r, i) in re.chunks_exact_mut(size).zip(im.chunks_exact_mut(size)) {
        let (ra, rb) = r.split_at_mut(half);
        let (ia, ib) = i.split_at_mut(half);
        let a = ra[first..].iter_mut().zip(ia[first..].iter_mut());
        let b = rb[first..].iter_mut().zip(ib[first..].iter_mut());
        for (((x, y), (u, v)), &(wr, wi)) in a.zip(b).zip(roots) {
            ((*x, *y), (*u, *v)) = butterfly((*x, *y), (*u, *v), (wr, wi), inverse);
        }
    }
}

const FIRST: usize = RADIX * RADIX;

#[inline]
fn begin(r: &mut [f64; FIRST], i: &mut [f64; FIRST], inverse: bool) {
    let rotations = [rotation(false, FIRST, 0), rotation(false, FIRST, 1)];
    let [a, b, c, d] = *r;
    let [e, f, g, h] = *i;
    ((r[0], i[0]), (r[RADIX], i[RADIX])) =
        butterfly((a + b, e + f), (c + d, g + h), rotations[0], inverse);
    ((r[1], i[1]), (r[RADIX + 1], i[RADIX + 1])) =
        butterfly((a - b, e - f), (c - d, g - h), rotations[1], inverse);
}

/** A single transform fills one tile of rotations on the stack.
A plan supplies a full stage at once. Neither transform allocates. */
fn apply<const CAPACITY: usize>(re: &mut [f64], im: &mut [f64], inverse: bool,
    normalize: bool, table: &[(f64, f64)]) {
    let n = re.len();
    assert!(n.is_power_of_two() && im.len() == n, "a transform's length is a power of two");
    let skip = n.leading_zeros() + 1;
    for i in 1..n {
        let j = i.reverse_bits() >> skip;
        if i < j { re.swap(i, j); im.swap(i, j); }
    }
    if n == RADIX {
        (re[0], re[1]) = (re[0] + re[1], re[0] - re[1]);
        (im[0], im[1]) = (im[0] + im[1], im[0] - im[1]);
    }
    for (r, i) in re.as_chunks_mut::<FIRST>().0.iter_mut().zip(im.as_chunks_mut::<FIRST>().0) {
        begin(r, i, inverse);
    }
    finish::<CAPACITY>(re, im, inverse, normalize, table);
}

#[inline]
fn finish<const CAPACITY: usize>(re: &mut [f64], im: &mut [f64], inverse: bool,
    normalize: bool, table: &[Bin]) {
    let n = re.len();
    let mut tile = [(0., 0.); CAPACITY];
    let mut half = FIRST;
    while half < n {
        let size = RADIX * half;
        if CAPACITY == 0 && size < n {
            two_stages(re, im, half, table, inverse);
            half = size * RADIX;
            continue;
        }
        if CAPACITY == 0 {
            stage(re, im, half, 0, &table[half..size], inverse);
        } else {
            let width = half.min(CAPACITY);
            for first in (0..half).step_by(width) {
                for (j, coefficient) in tile[..width].iter_mut().enumerate() {
                    *coefficient = rotation(false, size, first + j);
                }
                stage(re, im, half, first, &tile[..width], inverse);
            }
        }
        half = size;
    }
    if normalize {
        let scale = 1.0 / n as f64;
        for (r, i) in re.iter_mut().zip(im.iter_mut()) {
            *r *= scale;
            *i *= scale;
        }
    }
}

/** A full DFT on the requested frequency grid. A bowed period need
not have a power-of-two number of samples. Zero-padding the period
itself would put the harmonics between bins. Bluestein's identity
2jk = j² + k² - (j-k)² pads just the convolution of two chirps. */
#[derive(Clone, Debug)]
pub struct PeriodicPlan {
    n: usize,
    samples: usize,
    bins: usize,
    fft: Plan,
    chirp: Vec<(f64, f64)>,
    kernel_re: Vec<f64>,
    kernel_im: Vec<f64>,
}

impl PeriodicPlan {
    pub fn new(n: usize) -> Self { Self::grid(n, n, n) }

    /** With p input samples and q outputs the chirp index k−j
    runs only from 1−p through q−1. The requested DFT period
    fixes the rotations independently of this convolution size. */
    fn grid(n: usize, samples: usize, bins: usize) -> Self {
        assert!(samples > 0 && samples <= n && bins > 0 && bins <= n);
        let support = samples + (bins - 1);
        let m = if n.is_power_of_two() && support > n / RADIX { n } else { support.next_power_of_two() };
        let fft = Plan::new(m, false);
        let (mut chirp, mut kernel_re, mut kernel_im) = (Vec::new(), Vec::new(), Vec::new());
        if m != n {
            let span = samples.max(bins);
            chirp.reserve_exact(span);
            kernel_re.resize(m, 0.0);
            kernel_im.resize(m, 0.0);
            let mut phase = 0;
            for j in 0..span {
                let (r, i) = rotation(false, RADIX * n, phase);
                chirp.push((r, i));
                if j < bins {
                    kernel_re[j] = r;
                    kernel_im[j] = -i;
                }
                if j > 0 && j < samples {
                    kernel_re[m - j] = r;
                    kernel_im[m - j] = -i;
                }
                phase = (phase + RADIX * j + 1) % (RADIX * n);
            }
            fft.transform(&mut kernel_re, &mut kernel_im);
        }
        Self { n, samples, bins, fft, chirp, kernel_re, kernel_im }
    }

    /// Allocate the samples once, including space for the convolution.
    pub fn buffer(&self) -> Vec<f64> {
        let mut v = Vec::with_capacity(self.fft.n);
        v.resize(self.samples, 0.0);
        v
    }

    /// The forward sum is unscaled. The inverse includes division by the period.
    pub fn transform(&self, re: &mut Vec<f64>, im: &mut Vec<f64>, inverse: bool) {
        assert_eq!((re.len(), im.len()), (self.samples, self.samples));
        if self.chirp.is_empty() {
            re.resize(self.n, 0.0);
            im.resize(self.n, 0.0);
            if inverse { self.fft.reverse(re, im); } else { self.fft.transform(re, im); }
            re.truncate(self.bins);
            im.truncate(self.bins);
            return;
        }
        for ((x, y), &(r, i)) in re.iter_mut().zip(im.iter_mut()).zip(&self.chirp) {
            let b = if inverse { -*y } else { *y };
            (*x, *y) = (*x * r - b * i, *x * i + b * r);
        }
        re.resize(self.fft.n, 0.0);
        im.resize(self.fft.n, 0.0);
        self.fft.transform(re, im);
        for ((x, y), (&r, &i)) in re.iter_mut().zip(im.iter_mut()).zip(self.kernel_re.iter().zip(&self.kernel_im)) {
            (*x, *y) = (*x * r - *y * i, *x * i + *y * r);
        }
        self.fft.reverse(re, im);
        re.truncate(self.bins);
        im.truncate(self.bins);
        let scale = if inverse { 1.0 / self.n as f64 } else { 1.0 };
        let imag = if inverse { -scale } else { scale };
        for ((x, y), &(r, i)) in re.iter_mut().zip(im.iter_mut()).zip(&self.chirp) {
            (*x, *y) = ((*x * r - *y * i) * scale, (*x * i + *y * r) * imag);
        }
    }
}

/** The first nonnegative powers of a real frame padded on the
right. A narrow pitch search can request just the bins it inspects.
The transform length still sets the distance between bins. */
pub struct LowBins {
    plan: PeriodicPlan,
    re: Vec<f64>,
    im: Vec<f64>,
}

impl LowBins {
    pub fn new(samples: usize, period: usize, bins: usize) -> Self {
        assert!(bins <= period / RADIX + 1);
        let plan = PeriodicPlan::grid(period, samples, bins);
        Self { re: plan.buffer(), im: plan.buffer(), plan }
    }

    pub fn measure(&mut self, signal: &[f64]) -> &[f64] {
        assert_eq!(signal.len(), self.plan.samples);
        self.re.clear();
        self.re.extend_from_slice(signal);
        self.im.clear();
        self.im.resize(signal.len(), 0.0);
        self.plan.transform(&mut self.re, &mut self.im, false);
        for (a, b) in self.re.iter_mut().zip(&self.im) { *a = *a * *a + *b * *b; }
        &self.re
    }
}

#[cfg(test)]
mod tests {
    use super::{hann, partial_frequency, transform, PartialPowers, HALF, TAU};

    #[test]
    fn a_padded_real_prefix_preserves_every_bit_in_either_direction() {
        for pow in 0..=12 {
            let n: usize = 1 << pow;
            for inverse in [false, true] {
                let plan = super::Plan::new(n, inverse);
                let (mut r, mut i) = (vec![f64::NAN; n], vec![f64::NAN; n]);
                for used in [0, 1.min(n / 2), n / 3, n / 2] {
                    let (mut re, mut im) = (vec![0.0_f64; n], vec![0.0_f64; n]);
                    for (j, v) in re[..used].iter_mut().enumerate() { *v = -(j as f64).sin(); }
                    plan.padded(&re[..used], &mut r, &mut i);
                    plan.transform(&mut re, &mut im);
                    for (a, b) in re.iter().chain(&im).zip(r.iter().chain(&i)) {
                        assert_eq!(a.to_bits(), b.to_bits(), "length {n}, prefix {used}");
                    }
                }
            }
        }
    }

    #[test]
    fn low_bins_keep_the_original_spacing_when_the_convolution_gets_shorter() {
        for (used, n, bins) in [(1,1,1), (1,19,1), (3,9,5), (15,16,9), (11,128,17),
            (13,13,4), (21,161,57), (877,7016,71), (9216,73728,824)] {
            let mut low = super::LowBins::new(used, n, bins);
            if used == 9216 { assert_eq!(low.plan.fft.n, 16384); }
            let full = super::PeriodicPlan::new(n);
            let (mut r, mut im) = (full.buffer(), full.buffer());
            for shift in [0.2, -0.3] {
                r.fill(0.0);
                im.fill(0.0);
                for (j, x) in r[..used].iter_mut().enumerate() { *x = (j as f64 * shift).cos(); }
                let read = low.measure(&r[..used]);
                full.transform(&mut r, &mut im, false);
                for (j, &v) in read.iter().enumerate() {
                    let reference = r[j] * r[j] + im[j] * im[j];
                    assert!((v - reference).abs() <= 1e-10 * reference.max(1.0), "{used} {n} {j} {reference} {v}");
                }
            }
        }
    }

    #[test]
    fn arbitrary_periods_keep_the_exact_grid_and_invert() {
        for n in [1, 2, 3, 4, 7, 12, 64, 101, 219, 301, 677, 1049] {
            let plan = super::PeriodicPlan::new(n);
            let (mut re, mut im) = (plan.buffer(), plan.buffer());
            for j in 0..n {
                (re[j], im[j]) = ((j as f64).sin(), ((j * j) as f64).cos());
            }
            let (a, b) = (re.clone(), im.clone());
            plan.transform(&mut re, &mut im, false);
            for k in 0..n {
                let (mut x, mut y) = (0.0, 0.0);
                for j in 0..n {
                    let (r, i) = super::rotation(false, n, j * k % n);
                    x += r * a[j] - i * b[j];
                    y += r * b[j] + i * a[j];
                }
                assert!((x - re[k]).hypot(y - im[k]) < 1e-11, "{n} bin {k}");
            }
            plan.transform(&mut re, &mut im, true);
            for j in 0..n {
                assert!((a[j] - re[j]).hypot(b[j] - im[j]) < 1e-12);
            }
        }
    }

    #[test]
    fn irregular_frequencies_keep_their_order_and_follow_the_direct_sum() {
        let rate = 48000.;
        let hz = [440.1, 77.31, 12987.4, 440.1, 26190.5];
        let mut bins = PartialPowers::at(rate, hz);
        for n in [0, 511, 24000] {
            let signal: Vec<_> = (0..n).map(|i| super::hann(i, n) * (TAU * hz[1] * i as f64 / rate).cos()).collect();
            let powers = bins.measure(&signal);
            assert_eq!(powers.len(), hz.len());
            for (f, &power) in hz.into_iter().zip(powers) {
                let (mut re, mut im) = (0., 0.);
                for (j, v) in signal.iter().enumerate() {
                    let (s, c) = (TAU * f * j as f64 / rate).sin_cos();
                    re += v * c;
                    im -= v * s;
                }
                let expected = re * re + im * im;
                assert!((power - expected).abs() < 1e-9 * expected.max(1.0));
            }
        }
    }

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
    fn two_hann_phases_cancel_the_common_rotation() {
        let rate = 48_000.;
        for (hz, delta) in [(27.5, 0.07), (91.1, -0.22), (440.0, 0.4), (2310.3, -0.71)] {
            let x: Vec<_> = (0..27319).map(|n| {
                let a = TAU * (hz + delta) * n as f64 / rate;
                a.sin() + 0.12 * (a * 1.99 + 0.3).cos()
            }).collect();
            for (length, hop) in [(x.len() / 2, x.len() / 4), (x.len() * 2 / 3, x.len() / 3)] {
                let direct = |start: usize| {
                    let (mut re, mut im) = (0.0, 0.0);
                    for i in 0..length {
                        let value = hann(i, length) * x[start + i];
                        let (s, c) = (TAU * hz * (start + i) as f64 / rate).sin_cos();
                        re += value * c;
                        im -= value * s;
                    }
                    im.atan2(re)
                };
                let change = direct(hop) - direct(0);
                let expected = hz + (change - TAU * (change / TAU).round()) * rate / (TAU * hop as f64);
                let actual = partial_frequency(&x, rate, hz, length, hop);
                assert!((expected - actual).abs() < 1e-9, "{hz} Hz, {expected} and {actual}");
                assert!((actual - hz - delta).abs() < 0.01);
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
