/*!
    Kaiser-windowed sinc filters and the ordered reductions used by the
    OpenWInD maker and NESS. Preserve the reference evaluation order. */
use crate::arithmetic::{FOUR, HALF, PAIR, TWO};
use crate::computing::{HALF_TAPS_PER_RATIO, I0_A, I0_B, I0_BOUNDARY, KAISER_BETA};

fn chbevl(x: f64, coefficients: &[f64]) -> f64 {
    let (mut b0, mut b1, mut b2) = (coefficients[0], 0.0, 0.0);
    for c in &coefficients[1..] {
        (b0, b1, b2) = (x * b0 - b1 + c, b0, b1);
    }
    HALF * (b0 - b2)
}

/// Modified Bessel function of order zero, using the two Cephes expansions.
pub fn i0(x: f64) -> f64 {
    let x = x.abs();
    if x <= I0_BOUNDARY {
        x.exp() * chbevl(x / (I0_BOUNDARY / FOUR) - TWO, &I0_A)
    } else {
        x.exp() * chbevl(FOUR * I0_BOUNDARY / x - TWO, &I0_B) / x.sqrt()
    }
}

pub fn np_sum(values: &[f64]) -> f64 {
    crate::arithmetic::pairwise(values, |x| x)
}

/// The filter design's reduction starts with the first term outside the pairwise tree.
pub fn numpy_sum(values: &[f64]) -> f64 {
    values
        .split_first()
        .map_or(0.0, |(first, rest)| first + np_sum(rest))
}

/// A low-pass filter with cutoff in units of Nyquist and unity gain at DC.
pub fn firwin_kaiser(numtaps: usize, cutoff: f64, beta: f64) -> Vec<f64> {
    let mut taps = vec![0.0; numtaps];
    fir_into(&mut taps, cutoff, beta);
    taps
}

fn fir_into(h: &mut [f64], cutoff: f64, beta: f64) {
    if h.len() <= 1 {
        h.fill(1.0);
        return;
    }
    let half = HALF * (h.len() as f64 - 1.0);
    let denominator = i0(beta);
    for (k, tap) in h.iter_mut().enumerate() {
        let m = k as f64 - half;
        let argument = std::f64::consts::PI * (cutoff * m);
        let sinc = if argument == 0.0 {
            1.0
        } else {
            argument.sin() / argument
        };
        let r = m / half;
        *tap = cutoff * sinc * (i0(beta * (1.0 - r * r).sqrt()) / denominator);
    }
    let gain = numpy_sum(h);
    for v in h {
        *v /= gain;
    }
}

/// Filter for an integer decimation factor as in resample_poly.
pub fn design_decimator(taps: &mut Vec<f64>, ratio: usize) -> Option<()> {
    if ratio == 0 {
        return None;
    }
    let len = ratio
        .checked_mul(PAIR * HALF_TAPS_PER_RATIO)?
        .checked_add(1)?;
    taps.try_reserve_exact(len.saturating_sub(taps.len()))
        .ok()?;
    taps.resize(len, 0.0);
    fir_into(taps, 1.0 / ratio as f64, KAISER_BETA);
    Some(())
}

pub fn decimation_filter(ratio: usize) -> Vec<f64> {
    let mut taps = Vec::new();
    design_decimator(&mut taps, ratio).expect("valid decimation factor");
    taps
}

/**
    Convolution at a single input index, with zero extension at either end.
    Evaluate taps in ascending order even for the two partial edge frames. */
#[inline]
pub fn filtered(input: &[f64], taps: &[f64], at: usize) -> f64 {
    let stop = at.saturating_add(1);
    let skip = stop.saturating_sub(input.len());
    let end = stop.min(taps.len());
    if end <= skip {
        return 0.0;
    }
    let data = &input[stop - end..stop - skip];
    taps[skip..end]
        .iter()
        .zip(data.iter().rev())
        .fold(0.0, |sum, (tap, sample)| sum + tap * sample)
}

#[cfg(test)]
mod convolution {
    use super::*;

    #[test]
    fn both_partial_ends_and_all_intermediate_phases() {
        let input: Vec<_> = (0..1000).map(|i| (i as f64).sin()).collect();
        for n in [0, 1, 9, 10, 130, 1000] {
            let input = &input[..n];
            let taps = decimation_filter(7);
            for at in 0..n + taps.len() + 1 {
                let expected = taps.iter().enumerate().fold(0.0, |sum, (j, h)| {
                    let x = at
                        .checked_sub(j)
                        .and_then(|i| input.get(i))
                        .copied()
                        .unwrap_or_default();
                    sum + h * x
                });
                assert_eq!(filtered(input, &taps, at), expected);
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn reference_filter_and_series() {
        assert_eq!(i0(0.0), 1.0);
        assert!((i0(5.0) - 27.239871823604442).abs() < 1e-12);
        assert!((i0(-10.0) - 2815.716628466254).abs() < 1e-10);
        assert_eq!(numpy_sum(&[1.0, 2.0, 3.0]), 6.0);
        for ratio in [1, 2, 4, 8, 17, 32] {
            let taps = decimation_filter(ratio);
            assert!((taps.iter().sum::<f64>() - 1.0).abs() < 1e-15);
            assert_eq!(taps.len(), 20 * ratio + 1);
            assert_eq!(
                taps[10 * ratio],
                taps.iter().copied().fold(f64::MIN, f64::max)
            );
            assert!(taps.iter().eq(taps.iter().rev()));
        }
    }
}
