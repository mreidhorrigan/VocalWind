/*
    VocalTractLab 2.4's voice-quality estimator (VoiceQualityEstimator.cpp): where a voice stands from breathy through
    modal to tense, read from its sound as J. Kane & C. Gobl's "peak slope" (2011, "Identifying regions of non-modal
    phonation using features of the wavelet transform", Interspeech 2011, 177-180, doi:10.21437/interspeech.2011-76) --
    the sound filtered by one wavelet at each of six octaves from 250 Hz to 8 kHz, each filter's greatest value in every
    10 ms, and the slope of a line through the five lowest octaves' greatest values over 70 ms, in decibels an octave.
    The measure VocalTractLab's own authors hold a voice quality to, and a second witness beside the cycle-by-cycle
    reading (research/voice-listening/cycles.mjs) for the line from closed to breathy (research/
    VOCALWIND_DEEPER_MODELS.md, 1.8 and 5; the owner, 20 November 2026: "including the addition of the remaining VTL
    features"). Each expression in the C++'s order. Its numbers: acoustics/tract.json `voiceQuality`. */
use super::constants::{AUDIO_SAMPLING_RATE_HZ, PI};

include!(concat!(env!("OUT_DIR"), "/tract-v24-voice-quality.rs"));

/**
    Its six filters, and each one's length over the mother wavelet's: the mother's band (8 kHz) first, then down by
    octaves to 250 Hz. */
pub const BANDS: usize = 6;
pub const LENGTH_FACTORS: [usize; BANDS] = [1, 2, 4, 8, 16, 32];
/// Where the band of 250 Hz, the lowest, stands among them.
const BAND_250: usize = 5;
/// An amplitude's decibels: twenty times its logarithm.
const DECIBELS_OF_AN_AMPLITUDE: f64 = 20.0;

/// The greatest value of each filter within one slice of the sound, the mother's band first.
pub type Slice = [f64; BANDS];

/**
    `time_step_s`: The time between two of the values `finish` gives (s).

    `wavelets`: The six wavelets, the mother's first. */
#[derive(Clone, Debug)]
pub struct VoiceQualityEstimator {
    pub time_step_s: f64,
    pub wavelets: [Vec<f64>; BANDS],
    pub slices: Vec<Slice>,
    signal: Vec<f64>,
    first_roi_slice: i64,
    num_roi_slices: i64,
    next_slice: i64,
}

impl Default for VoiceQualityEstimator {
    fn default() -> Self {
        VoiceQualityEstimator {
            time_step_s: VOICE_QUALITY_SLICE_S,
            wavelets: LENGTH_FACTORS.map(wavelet),
            slices: Vec::new(),
            signal: Vec::new(),
            first_roi_slice: 0,
            num_roi_slices: 0,
            next_slice: 0,
        }
    }
}

/**
    A symmetrical wavelet `length_factor` times the mother's length (calcWavelet): a cosine at the mother's frequency
    under a Gaussian, stretched. */
fn wavelet(length_factor: usize) -> Vec<f64> {
    let rate = AUDIO_SAMPLING_RATE_HZ as f64;
    let period_length_s = length_factor as f64 / VOICE_QUALITY_MOTHER_HZ;
    let wavelet_length_s = VOICE_QUALITY_PERIODS as f64 * period_length_s;
    let n = (rate * wavelet_length_s) as i64;
    let tau_s = 0.5 / VOICE_QUALITY_MOTHER_HZ;
    (0..n)
        .map(|i| {
            let mut t_s = (-n / 2 + i) as f64 / rate;
            t_s /= length_factor as f64;
            -(2.0 * PI * VOICE_QUALITY_MOTHER_HZ * t_s).cos() * (-t_s * t_s / (2.0 * tau_s * tau_s)).exp()
        })
        .collect()
}

impl VoiceQualityEstimator {
    /**
        The estimate begun on a sound of 16-bit samples at the engine's rate and the part of it asked (init): its
        slices laid, the part's slices and those either side of it to be read. */
    pub fn init(&mut self, signal: &[i16], first_roi_sample: usize, num_roi_samples: usize) {
        let rate = AUDIO_SAMPLING_RATE_HZ as f64;
        let either_side = VOICE_QUALITY_SLICES_EITHER_SIDE as i64;
        let count = ((signal.len() as f64 / rate) / VOICE_QUALITY_SLICE_S) as usize;
        self.slices = vec![[0.0; BANDS]; count];
        self.first_roi_slice = ((first_roi_sample as f64 / rate) / VOICE_QUALITY_SLICE_S) as i64;
        let last_roi_slice = (((first_roi_sample + num_roi_samples) as f64 / rate) / VOICE_QUALITY_SLICE_S) as i64;
        self.first_roi_slice -= either_side;
        if self.first_roi_slice < 0 {
            self.first_roi_slice = 0;
        }
        self.num_roi_slices = last_roi_slice + either_side - self.first_roi_slice + 1;
        if self.first_roi_slice + self.num_roi_slices > count as i64 {
            self.num_roi_slices = count as i64 - self.first_roi_slice;
        }
        self.next_slice = self.first_roi_slice;
        self.signal = signal.iter().map(|&x| x as f64).collect();
    }

    /// The next slice read (processChunk, a slice a call): true once every slice of the part asked has been.
    pub fn process_chunk(&mut self) -> bool {
        if self.next_slice < self.slices.len() as i64 && self.next_slice < self.first_roi_slice + self.num_roi_slices {
            self.calc_slice_peaks(self.next_slice);
            self.next_slice += 1;
            false
        } else {
            true
        }
    }

    /// The peak slope every `time_step_s` from the sound's beginning (finish), once its slices are read.
    pub fn finish(&self) -> Vec<f64> {
        let count = (self.signal.len() as f64 / (AUDIO_SAMPLING_RATE_HZ as f64 * self.time_step_s)) as usize;
        (0..count).map(|i| self.calc_peak_slope(i as f64 * self.time_step_s)).collect()
    }

    /// The whole of it: a sound's part read, and its peak slopes.
    pub fn estimate(signal: &[i16], first_roi_sample: usize, num_roi_samples: usize) -> Vec<f64> {
        let mut e = VoiceQualityEstimator::default();
        e.init(signal, first_roi_sample, num_roi_samples);
        while !e.process_chunk() {}
        e.finish()
    }

    /**
        The peak slope about a time (calcPeakSlope): each band's greatest value over the slice there and those either
        side, in decibels, and the slope of the line of least squares through the five lowest bands', a band a step. */
    // (the five lowest bands, from 250 Hz up: the mother's is left out, as the C++ leaves it)
    pub fn calc_peak_slope(&self, center_time_s: f64) -> f64 {
        let either_side = VOICE_QUALITY_SLICES_EITHER_SIDE as i64;
        let center = (center_time_s / VOICE_QUALITY_SLICE_S) as i64;
        let mut first = center - either_side;
        let mut last = center + either_side;
        if first < 0 {
            first = 0;
        }
        if last >= self.slices.len() as i64 {
            last = self.slices.len() as i64 - 1;
        }
        let mut frame = [0.0; BANDS];
        let mut i = first;
        while i <= last {
            let s = &self.slices[i as usize];
            for b in 0..BANDS {
                if s[b] > frame[b] {
                    frame[b] = s[b];
                }
            }
            i += 1;
        }
        let x: [f64; VOICE_QUALITY_POINTS] = std::array::from_fn(|k| k as f64);
        let mut y: [f64; VOICE_QUALITY_POINTS] = std::array::from_fn(|k| frame[BAND_250 - k]);
        for v in y.iter_mut() {
            if *v < VOICE_QUALITY_EPSILON {
                *v = VOICE_QUALITY_EPSILON;
            }
            *v = DECIBELS_OF_AN_AMPLITUDE * v.log10();
        }
        let points = VOICE_QUALITY_POINTS as f64;
        let (mut mean_x, mut mean_y) = (0.0, 0.0);
        for k in 0..VOICE_QUALITY_POINTS {
            mean_x += x[k];
            mean_y += y[k];
        }
        mean_x /= points;
        mean_y /= points;
        let (mut numerator, mut denominator) = (0.0, 0.0);
        for k in 0..VOICE_QUALITY_POINTS {
            numerator += x[k] * y[k];
            denominator += x[k] * x[k];
        }
        numerator -= points * mean_x * mean_y;
        denominator -= points * mean_x * mean_x;
        if denominator.abs() > VOICE_QUALITY_EPSILON {
            numerator / denominator
        } else {
            0.0
        }
    }

    /// Each filter's greatest value within one slice (calcSlicePeaks).
    fn calc_slice_peaks(&mut self, slice_index: i64) {
        if slice_index < 0 || slice_index >= self.slices.len() as i64 {
            return;
        }
        let rate = AUDIO_SAMPLING_RATE_HZ as f64;
        let start_time_s = VOICE_QUALITY_SLICE_S * slice_index as f64;
        let end_time_s = VOICE_QUALITY_SLICE_S * (slice_index + 1) as f64;
        let first_sample = (start_time_s * rate) as i64;
        let last_sample = (end_time_s * rate) as i64 - 1;
        let mut peaks = [0.0; BANDS];
        let mut i = first_sample;
        while i <= last_sample {
            for (b, peak) in peaks.iter_mut().enumerate() {
                let d = self.filtered_sample(i, b);
                if d > *peak {
                    *peak = d;
                }
            }
            i += 1;
        }
        self.slices[slice_index as usize] = peaks;
    }

    /**
        The sound filtered by a band's wavelet at a sample (getFilteredSample): nothing where the wavelet would reach
        past either end of the sound. */
    fn filtered_sample(&self, pos: i64, band: usize) -> f64 {
        let wavelet = &self.wavelets[band];
        let n = wavelet.len() as i64;
        let start = pos - n / 2;
        if start < 0 || start + n > self.signal.len() as i64 {
            return 0.0;
        }
        let mut sum = 0.0;
        for (i, w) in wavelet.iter().enumerate() {
            sum += self.signal[start as usize + i] * w;
        }
        sum
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /**
        A tone whose upper partials fall away fast reads a steeper fall than a train of sharp pulses, whose partials
        stay strong: the measure's sense, a dull voice under a sharp one. */
    #[test]
    fn a_dull_voice_reads_under_a_sharp_one() {
        let rate = AUDIO_SAMPLING_RATE_HZ as usize;
        let period = rate / 120;
        let dull: Vec<i16> = (0..rate / 2).map(|n| (8000.0 * (2.0 * PI * (n % period) as f64 / period as f64).sin()) as i16).collect();
        let sharp: Vec<i16> = (0..rate / 2).map(|n| if n % period == 0 { 8000 } else { 0 }).collect();
        let middle = |v: Vec<f64>| v[v.len() / 2];
        let (d, s) = (middle(VoiceQualityEstimator::estimate(&dull, 0, dull.len())), middle(VoiceQualityEstimator::estimate(&sharp, 0, sharp.len())));
        assert!(d < s, "a sine's slope {d} dB an octave against a pulse train's {s}");
    }
}
