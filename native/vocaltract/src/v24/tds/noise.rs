/*! The current passive singer's tongue sources and the experimental
single-reed jet use the same level law, smoothing and spectrum. Input
in CGS, output in decipascals. */
use super::{
    second_order_lowpass, Mt19937, NormalDistribution, AUDIO_SAMPLING_RATE_HZ,
    MAX_CONSTRICTION_AREA, NOISE_CUTOFF_BOUNDS_HZ, NOISE_CUTOFF_FREQ, NOISE_FILTER_GAIN,
    NOISE_REFERENCE_HZ, TAPER_START_AREA,
};
use std::f64::consts::PI;

const NOISE_BUFFER_MASK: i32 = 7;

/**
`silent`: Its buffers already zero (it has been off since): not zeroed again.

`designed_for`: The low-pass last designed, and what for (its order, and its cutoff over the rate, as bits): designed again only
when either changes -- the same function of the same numbers. */
#[derive(Clone, Copy, Debug, Default)]
pub(super) struct NoiseSource {
    pub(super) is_first_order: bool,
    pub(super) cutoff_freq: f64,
    pub(super) target_amp_1khz: f64,
    pub(super) current_amp_1khz: f64,
    pub(super) input: [f64; 8],
    pub(super) output: [f64; 8],
    pub(super) sample: f64,
    pub(super) silent: bool,
    pub(super) designed_for: Option<(bool, u64)>,
    pub(super) coeffs: ([f64; 3], [f64; 3], usize),
}

impl NoiseSource {
    pub(super) fn reset(&mut self) {
        *self = NoiseSource {
            cutoff_freq: 1.0,
            silent: true,
            ..NoiseSource::default()
        };
    }
}

/**
A noise source's draws' standard deviation (a normal distribution's of 1/sqrt 12, kept within +-1), as 2.4 writes
it; what 2.4 keeps of the filtered draw is NOISE_FILTER_GAIN (acoustics/tract.json "tds"). */
fn noise_draw_sd() -> f64 {
    1.0 / 12f64.sqrt()
}

/**
What follows from the rate alone, each as the step wrote it (made again when the rate is set): the flows' smoothing
for the noise (a 500 Hz first-order low-pass), a noise source's rise over 3 ms, and its draws' scale (the root of the
rate over 48 kHz). */
#[derive(Clone, Copy, Debug, Default)]
pub(super) struct PerRate {
    pub(super) noise_filter_coeff: f64,
    pub(super) noise_rise: f64,
    pub(super) noise_scale: f64,
}

impl PerRate {
    pub(super) fn new(rate: f64, dt: f64, rise_s: f64) -> PerRate {
        let time_constant_samples = rise_s * rate;
        PerRate {
            noise_filter_coeff: (-2.0 * PI * NOISE_CUTOFF_FREQ * dt).exp(),
            noise_rise: (-1.0 / time_constant_samples).exp(),
            noise_scale: (rate / AUDIO_SAMPLING_RATE_HZ as f64).sqrt(),
        }
    }
}

/// The mouth's constriction fades as its area reaches the limit for keeping a jet.
pub(super) fn taper(mut gain: f64, area: f64) -> f64 {
    if area >= MAX_CONSTRICTION_AREA {
        return 0.;
    }
    if area >= TAPER_START_AREA {
        gain *= 1.0 - (area - TAPER_START_AREA) / (MAX_CONSTRICTION_AREA - TAPER_START_AREA);
    }
    gain
}

#[test]
fn a_strike_fades_before_its_constriction_goes() {
    let gain = -17.22;
    assert_eq!(taper(gain, TAPER_START_AREA), gain);
    assert_eq!(taper(gain, MAX_CONSTRICTION_AREA), 0.0);
    assert_eq!(taper(gain, MAX_CONSTRICTION_AREA + f64::EPSILON), 0.0);
    let near = taper(gain, 0.999960709);
    assert!(near < 0.0 && near.abs() < 0.01);
}

/** PassiveModel's ordinary constriction law. */
pub(super) fn jet_level(gain: f64, velocity: f64, area: f64) -> f64 {
    taper(gain, area) * velocity * velocity * velocity * area.sqrt()
}

/**
A noise source's next sample: its amplitude rising toward its target over 3 ms (on its square root), falling at
once; off below its threshold; else a Gaussian draw (sd 1/sqrt 12, within +-1) through a second-order Butterworth
low-pass at its cutoff, its gain keeping the radiated noise's level whatever the cutoff, and (2.4) six tenths of it.
Stepped faster than 48 kHz, its draws are scaled by the root of the rate's ratio, so that its density in the band
heard stays 2.4's (white noise's spread over the wider band). */
pub(super) fn noise_sample(
    s: &mut NoiseSource,
    threshold: f64,
    dt: f64,
    per_rate: &PerRate,
    position: i32,
    rng: &mut Mt19937,
) {
    if s.target_amp_1khz > s.current_amp_1khz {
        let f = per_rate.noise_rise;
        let sqrt_target = s.target_amp_1khz.sqrt();
        let mut sqrt_current = s.current_amp_1khz.sqrt();
        sqrt_current = (1.0 - f) * sqrt_target + f * sqrt_current;
        s.current_amp_1khz = sqrt_current * sqrt_current;
    } else {
        s.current_amp_1khz = s.target_amp_1khz;
    }
    if s.current_amp_1khz < threshold {
        s.current_amp_1khz = 0.0;
        if !s.silent {
            s.input = [0.0; 8];
            s.output = [0.0; 8];
            s.sample = 0.0;
            s.silent = true;
        }
        return;
    }
    s.silent = false;
    let key = (s.is_first_order, (s.cutoff_freq * dt).to_bits());
    if s.designed_for != Some(key) {
        s.coeffs = if s.is_first_order {
            let x = (-2.0 * PI * (s.cutoff_freq * dt)).exp();
            ([1.0 - x, 0.0, 0.0], [1.0, x, 0.0], 1)
        } else {
            let (a0, a1, a2, b1, b2) = second_order_lowpass(s.cutoff_freq * dt, 1.0 / 2f64.sqrt());
            ([a0, a1, a2], [1.0, b1, b2], 2)
        };
        s.designed_for = Some(key);
    }
    let (a, b, order) = s.coeffs;
    let mut filter_gain = s.current_amp_1khz;
    if s.cutoff_freq < NOISE_CUTOFF_BOUNDS_HZ[0] {
        s.cutoff_freq = NOISE_CUTOFF_BOUNDS_HZ[0];
    }
    let factor = NOISE_REFERENCE_HZ / s.cutoff_freq;
    filter_gain *= factor * factor.sqrt();
    filter_gain *= NOISE_FILTER_GAIN;
    let mut normal = NormalDistribution::new(noise_draw_sd());
    let mut input;
    loop {
        input = normal.sample(rng);
        if !(input < -1.0 || input > 1.0) {
            break;
        }
    }
    s.input[(position & NOISE_BUFFER_MASK) as usize] = input;
    let mut sum = a[0] * input;
    for k in 1..=order {
        let at = (position.wrapping_sub(k as i32) & NOISE_BUFFER_MASK) as usize;
        sum += a[k] * s.input[at];
        sum += b[k] * s.output[at];
    }
    s.output[(position & NOISE_BUFFER_MASK) as usize] = sum;
    s.sample = sum * filter_gain * per_rate.noise_scale;
}
