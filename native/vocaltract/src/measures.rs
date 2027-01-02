/*!
    A spoken utterance read as the phonetics literature measures speech, one way for a recorded speaker and for the
    engine's own (research/VOCALWIND_SPEAKING.md): its sound brought to 16 kHz (the band every speaker here was recorded
    in), then, by its segments,
      - its pitch (VocalTractLab's own estimator, src/yin.rs, every 10 ms): the median, the 5th to 95th centiles' span
        and the standard deviation in semitones, the median steepness of its rises and of its falls (semitones a second,
        each stretch that keeps one direction for `F0_STRETCH_LEAST_S` and moves `F0_STRETCH_LEAST_ST`), the slope of
        the line through it (declination) and where its last tenth of a second ends against its median;
      - its time, from the segments alone: nuclei a second of speech without its pauses (articulation rate), the pauses
        within it, the vowels' share of it (%V: Ramus, Nespor & Mehler 1999, doi:10.1016/S0010-0277(99)00058-X), the
        variation coefficients of its vocalic and consonantal intervals (Dellwo 2006; White & Mattys 2007,
        doi:10.1016/j.wocn.2007.02.003) and its vocalic intervals' normalized pairwise variability (Grabe & Low 2002);
      - its spectrum over its voiced vowels (32 ms Hann frames): the level, the band from 1 to 5 kHz against the band
        under 1 kHz (alpha: Sundberg & Nordenberg 2006, doi:10.1121/1.2208451), the strongest level under 2 kHz against
        the strongest from 2 to 5 kHz (Hammarberg et al. 1980, doi:10.3109/00016488009131746), the slope of its level
        by octave from `SLOPE_FROM_HZ` to `SLOPE_TO_HZ`, and the cepstral peak's prominence (Hillenbrand, Cleveland &
        Erickson 1994, doi:10.1044/jshr.3704.769), and what lies between its harmonics against them, from 1 to 2, 2 to
        4 and 4 to 8 kHz (each frame four of its periods long, read at each harmonic and midway to the next);
      - each vowel: its length, its level, its pitch and its first two resonances at its middle (linear prediction's
        roots, the median of three frames), and where `low`, its first harmonic over its second;
      - each fricative: its noise's balance, the mean frequency weighed by power (Kienast & Sendlmeier 2000, ISCA ITRW
        on Speech and Emotion, 92-97), over its middle;
      - each sound as it goes: its level in each of `BANDS_HZ` over each third of it, against the utterance's vowels'
        (`courses`).
    Nothing here is fitted, and no measure is kept that is not read the same way on both sides. */
use crate::fitting::fft;
use crate::heading::{is_read, Heard};
use crate::inventory::{phone, Manner};
use crate::environment::unstressed;
use crate::segments::is_nucleus;
use crate::yin::{Yin, TIME_STEP_S as F0_STEP_S};
use serde::Serialize;
use std::f64::consts::PI;
use musebots_registry::arithmetic::{median, HALF, PAIR, SIX, THREE, TRIPLE, TWO};
use musebots_registry::computing::{EPSILON, FINE_EPSILON};
use musebots_registry::pitch::{mel, mel_hz, semitone_ratio};
use musebots_registry::units::{DB_AMPLITUDE, DB_PER_BEL, DECADE, PERCENT, SEMITONES_PER_OCTAVE};

/// The rate every utterance is read at (Hz): the recorded corpus's own (EmoDB, 16 kHz).
pub const READ_RATE: f64 = 16000.0;
/**
    The low-pass before a faster sound is thinned to it: its taps, its Kaiser window's shape and its corner as a share
    of the read rate's half (flat to 7.2 kHz, some 90 dB down from 8). */
const THIN_TAPS: usize = 255;
const THIN_KAISER_BETA: f64 = 9.0;
const THIN_CORNER: f64 = 0.95;
/// A 16-bit file's full scale, the unit VocalTractLab's estimator reads a signal in.
const FULL_SCALE_16: f64 = 32768.0;
/**
    The level every utterance is brought to before its pitch is sought (dB under full scale, the root mean square of
    its spoken stretch), so that the estimator's threshold of voicing, a level, falls alike on every recording's gain. */
const PITCH_READ_LEVEL_DB: f64 = -23.0;
/// The spectrum's window in samples at the read rate (32 ms), hopped one estimator frame.
const SPECTRUM_WINDOW: usize = 512;
/// The fewest pitches a course is read from; and how many steps apart two are where what is between them is unvoiced.
const LEAST_PITCHES: usize = 5;
const F0_GAP_STEPS: f64 = 1.5;
/// A stretch of pitch counts as a rise or a fall where it keeps its direction this long and moves this far.
const F0_STRETCH_LEAST_S: f64 = 0.03;
const F0_STRETCH_LEAST_ST: f64 = 0.5;
/// How many times each third of a sound is asked whether it is voiced.
const VOICING_READ: usize = 8;
/// The pitch's last stretch read against its median (s).
const F0_FINAL_S: f64 = 0.1;
/// The spectrum's bands (Hz): alpha's two, Hammarberg's two, and the slope's span in third octaves.
const ALPHA_LOW_HZ: (f64, f64) = (50.0, 1000.0);
const ALPHA_HIGH_HZ: (f64, f64) = (1000.0, 5000.0);
const HAMMARBERG_SPLIT_HZ: f64 = 2000.0;
const HAMMARBERG_TOP_HZ: f64 = 5000.0;
const SLOPE_FROM_HZ: f64 = 100.0;
const SLOPE_TO_HZ: f64 = 5000.0;
/**
    The cepstrum's transform (samples), the pitches its peak is sought between (Hz) and the quefrency its line is laid
    from (s). */
const CEPSTRUM_SIZE: usize = 1024;
const CEPSTRUM_F0_HZ: (f64, f64) = (60.0, 400.0);
const CEPSTRUM_LINE_FROM_S: f64 = 0.001;
/**
    Linear prediction for the resonances: its order at the read rate (two poles a kHz of band, and two), its window
    (s), its pre-emphasis, where in a vowel its three frames stand, and which roots count (Hz). */
const LPC_ORDER: usize = 18;
const LPC_WINDOW_S: f64 = 0.025;
const LPC_PREEMPHASIS: f64 = 0.97;
const LPC_AT: [f64; 3] = [0.4, 0.5, 0.6];
/// Where a sound's beginning and its end are read, as shares of its length (a diphthong's two targets: Hillenbrand et al. 1995).
const ENDS_AT: [f64; 2] = [0.2, 0.8];
const FORMANT_FROM_HZ: f64 = 150.0;
pub const FORMANT_TO_HZ: f64 = 5000.0;
const FORMANT_WIDEST_HZ: f64 = 500.0;
/// Where the roots are first looked for: on a circle a little within the unit's, turned (rad) so that none begins on the real axis.
const ROOTS_BEGIN_AT: f64 = 0.9;
const ROOTS_BEGIN_TURNED: f64 = 0.4;
/// R. W. Hamming's window: its mean, and how far its cosine takes it from there.
const HAMMING: (f64, f64) = (0.54, 0.46);
/// The root finder's passes and the change under which it has settled.
const ROOT_PASSES: usize = 400;
const ROOT_SETTLED: f64 = 1e-12;
/// A harmonic sought within this share of the pitch about its place, in a window this long (s), padded to this size.
const HARMONIC_WITHIN: f64 = 0.15;
/// Duration of the short-time harmonic measurements at the read rate.
pub const HARMONIC_WINDOW_S: f64 = 0.04;
const HARMONIC_SIZE: usize = 4096;
/// A fricative's noise read over this middle share of it, in frames this long (s) hopped half, between these (Hz).
const FRICATIVE_MIDDLE: f64 = 0.6;
const FRICATIVE_FRAME_S: f64 = 0.02;
const FRICATIVE_BAND_HZ: (f64, f64) = (500.0, 8000.0);
/// The level's span: the centiles of its frames' levels over the speech.
const SPAN_CENTILES: (f64, f64) = (0.05, 0.95);
/**
    What lies between a voice's harmonics: each voiced vowel frame read over this many of its periods under a Hann
    window -- whose first nulls then fall midway between harmonics, so that a steady voice leaves nothing there -- at
    each harmonic and midway to the next, by these bands (Hz). */
const BETWEEN_PERIODS: f64 = 4.0;
const BETWEEN_BANDS_HZ: [(f64, f64); 3] = [(1000.0, 2000.0), (2000.0, 4000.0), (4000.0, 8000.0)];
/// A Hann window passes this share of a steady sound's power.
const HANN_POWER: f64 = 0.375;
/// The bands a sound's course is read in (Hz, each to the next), and its frames (s), one of them every `COURSE_HOP_S`.
pub const BANDS_HZ: [f64; 9] = [50.0, 300.0, 700.0, 1200.0, 2000.0, 3000.0, 4500.0, 6000.0, 8000.0];
const COURSE_FRAME_S: f64 = 0.016;
const COURSE_HOP_S: f64 = 0.004;
/**
    A consonant's break in the voice (`breaks`): the bands its voice and its burst are read in (Hz), the windows they are
    read through and the step (s), the spectrum's size; how far under the voiced sounds beside it the voice is gone (dB)
    and how long it is there to be back (s), longer than the thump a closure is let go with, whose window's length and
    its own are 20 ms; how far a burst stands over its closure, how far under the vowels' own hiss a closure counts as silence (dB); and, where no
    burst is found, the share of the sound from which the voice's return is sought. Between two of its pulses the voice
    goes on (`voice`): they are at most so many times its pitch's cycle apart. Ours: held against the voice onset
    times of 180 talkers (E. Chodroff & C. Wilson 2017, "Structure in talker-specific phonetic realization", Journal of
    Phonetics 61, 30-47, doi:10.1016/j.wocn.2017.01.001, their table 6). */
const VOICE_HZ: (f64, f64) = (60.0, 400.0);
pub const VOICE_WINDOW_S: f64 = 0.01;
pub const VOICE_DROP_DB: f64 = 10.0;
const VOICE_LASTS_S: f64 = 0.025;
/// How far under the vowel's a voice behind a shut mouth may lie and be a voice's (`breaks`).
const BAR_WITHIN_DB: f64 = 20.0;
const BURST_HZ: (f64, f64) = (2000.0, 8000.0);
const BURST_WINDOW_S: f64 = 0.004;
const BURST_DB: f64 = 10.0;
const CLOSED_DB: f64 = 45.0;
pub const BREAK_HOP_S: f64 = 0.001;
const BREAK_FROM: f64 = 0.3;
const CYCLE_LONGER: f64 = 1.25;
const BREAK_SPECTRUM: usize = 256;
/**
    The breath behind a phrase's last voiceless sound (`halved`): the band its noise is heard in, over the voice's own and
    under what the mouth hisses (Hz), and its window (s); how far the noise falls as the pressure behind it halves (dB),
    its power going as the pressure's cube (v24/tds/noise.rs `jet_level`); where after a burst it is read, and how long
    about a hiss's middle, and how far past the sound's end it is followed (s); and how far it must stand over the quietest
    the sentence is, by centile, to be told from the room (dB). */
const BREATH_HZ: (f64, f64) = (400.0, 1500.0);
const BREATH_WINDOW_S: f64 = 0.01;
const HALF_BREATH_DB: f64 = 9.0;
const AFTER_BURST_S: (f64, f64) = (0.01, 0.025);
const ABOUT_MIDDLE_S: f64 = 0.01;
const BREATH_WITHIN_S: f64 = 0.14;
const BREATH_CENTILE: f64 = 0.03;
const BREATH_CLEAR_DB: f64 = 4.0;
/**
    A silence (`silences`): how far under the vowels' level its frames lie (dB), how long each (s), and the least it lasts:
    between CMU ARCTIC's pauses, half of whose frames lie 38 to 56 dB under, and its [f] and [T], half of whose lie 18 to
    27 under and which are never so quiet so long. Ours, by those. */
const QUIET_DB: f64 = 33.0;
const QUIET_FRAME_S: f64 = 0.01;
const QUIET_LEAST_S: f64 = 0.05;
/**
    Where one sound gives way to the next (`crossings`): the bands their spectra are compared in, evenly apart in mel between
    these (Hz), the windows they are read through and the step (s), the spectrum's size, how far under the loudest frame a
    level is no more than silence (dB); how much of a sound's middle is its own spectrum (s, either side); and how far apart
    two sounds' spectra lie, their bands' mean (dB), for a crossing between them to say anything. Ours. */
const CROSS_BANDS: usize = 21;
const CROSS_HZ: (f64, f64) = (80.0, 7800.0);
const CROSS_WINDOW_S: f64 = 0.012;
pub const CROSS_HOP_S: f64 = 0.002;
const CROSS_SPECTRUM: usize = 512;
const CROSS_FLOOR_DB: f64 = 60.0;
const CROSS_MIDDLE_S: f64 = 0.004;
const CROSS_APART_DB: f64 = 3.0;
/// The open vowels, whose first two harmonics lie clear of their first resonance.
const LOW_VOWELS: [&str; 4] = ["a", "a:", "A", "{"];
/// A segment counts as inside the speech within this of its end (s), against rounding.
const EDGE_S: f64 = 1e-9;
/// The least power a level is taken of (full scale squared), against a logarithm of nothing.
const LEAST_POWER: f64 = 1e-20;

/// What a segment is to its syllable.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Part {
    Nucleus,
    Consonant,
    Pause,
}

/**
    A stretch of an utterance (s): its phone, what it is to its syllable, a nucleus's `stress` (0 none, 1 primary, 2
    secondary, as the reader has it); `fricative` where its noise's balance is read, `low` an open vowel, whose first two
    harmonics are. */
#[derive(Clone, Debug, PartialEq)]
pub struct Segment {
    pub begin_s: f64,
    pub end_s: f64,
    pub phone: String,
    pub part: Part,
    pub stress: u8,
    pub fricative: bool,
    pub low: bool,
}

impl Segment {
    /// A phone of the reader's (languages/phones.json; "" a pause) from `begin_s` to `end_s`.
    pub fn of(name: &str, stress: u8, begin_s: f64, end_s: f64) -> Segment {
        let part = if name.is_empty() { Part::Pause } else if is_nucleus(name) { Part::Nucleus } else { Part::Consonant };
        let fricative = phone(name).is_some_and(|p| p.manner == Some(Manner::Fricative) && p.voiced == Some(false));
        Segment { begin_s, end_s, phone: name.into(), part, stress, fricative, low: LOW_VOWELS.contains(&name) }
    }
}

/// A sound's level in each band over each third of it, against its utterance's vowels' (dB).
pub type Course = [[f64; BANDS_HZ.len() - 1]; TRIPLE];

#[derive(Clone, Debug, Serialize)]
pub struct Pitch {
    pub voiced_share: f64,
    pub median_hz: f64,
    pub median_st: f64,
    pub span_st: f64,
    pub sd_st: Option<f64>,
    pub rise_st_s: Option<f64>,
    pub fall_st_s: Option<f64>,
    pub declination_st_s: Option<f64>,
    pub final_st: Option<f64>,
}

#[derive(Clone, Debug, Default, Serialize)]
pub struct Timing {
    pub speech_s: f64,
    pub pause_s: f64,
    pub pauses: usize,
    pub nuclei: usize,
    pub rate: Option<f64>,
    pub vowel_share: Option<f64>,
    pub varco_v: Option<f64>,
    pub varco_c: Option<f64>,
    pub npvi_v: Option<f64>,
}

#[derive(Clone, Debug, Serialize)]
pub struct Spectrum {
    pub level_db: f64,
    pub level_span_db: f64,
    pub alpha_db: f64,
    pub hammarberg_db: f64,
    pub slope_db_oct: f64,
    pub cpp_db: Option<f64>,
    pub between_db: [Option<f64>; TRIPLE],
}

/// `last`: the last nucleus before a pause or the end.
#[derive(Clone, Debug, Serialize)]
pub struct Vowel {
    pub phone: String,
    pub stress: u8,
    pub begin_s: f64,
    pub seconds: f64,
    pub level_db: f64,
    pub f0_hz: Option<f64>,
    pub f1_hz: Option<f64>,
    pub f2_hz: Option<f64>,
    pub h1h2_db: Option<f64>,
    pub last: bool,
}

#[derive(Clone, Debug, Serialize)]
pub struct Fricative {
    pub phone: String,
    pub seconds: f64,
    pub balance_hz: f64,
    pub level_db: f64,
}

/// An utterance's measures; none of its pitch or its spectrum where too little of it is voiced.
#[derive(Clone, Debug, Serialize)]
pub struct Measured {
    pub seconds: f64,
    pub pitch: Option<Pitch>,
    pub timing: Timing,
    pub spectrum: Option<Spectrum>,
    pub vowels: Vec<Vowel>,
    pub fricatives: Vec<Fricative>,
}

/// The power spectrum of `frame` under a Hann window, padded to `size`: bins 0 to size/2.
pub fn power_spectrum(frame: &[f64], size: usize) -> Vec<f64> {
    let n = frame.len();
    let mut re = vec![0.0; size];
    let mut im = vec![0.0; size];
    for (i, x) in frame.iter().enumerate() {
        re[i] = x * HALF * (1.0 - (2.0 * PI * i as f64 / (n - 1) as f64).cos());
    }
    fft(&mut re, &mut im);
    (0..=size / 2).map(|k| re[k] * re[k] + im[k] * im[k]).collect()
}

fn bessel_i0(x: f64) -> f64 {
    let (mut sum, mut term, mut k) = (1.0, 1.0, 1.0);
    while term > FINE_EPSILON * sum {
        term *= (x / (TWO * k)) * (x / (TWO * k));
        sum += term;
        k += 1.0;
    }
    sum
}

/**
    `signal` at `rate` brought to the read rate: as it is where it is there already, else low-passed and thinned by
    their whole ratio. */
pub fn thinned(signal: &[f64], rate: f64) -> Result<Vec<f64>, String> {
    let ratio = rate / READ_RATE;
    if (ratio - 1.0).abs() < EPSILON {
        return Ok(signal.to_vec());
    }
    if (ratio - ratio.round()).abs() > EPSILON || ratio < 1.0 {
        return Err(format!("a sound at {rate} Hz: {READ_RATE} Hz or a whole multiple of it is read"));
    }
    let m = ratio.round() as usize;
    let half = (THIN_TAPS - 1) as f64 / 2.0;
    let corner = THIN_CORNER / (TWO * m as f64);
    let taps: Vec<f64> = (0..THIN_TAPS)
        .map(|i| {
            let t = i as f64 - half;
            let sinc = if t == 0.0 { TWO * corner } else { (2.0 * PI * corner * t).sin() / (PI * t) };
            let w = bessel_i0(THIN_KAISER_BETA * (1.0 - (t / half) * (t / half)).max(0.0).sqrt()) / bessel_i0(THIN_KAISER_BETA);
            sinc * w
        })
        .collect();
    let n = signal.len() / m;
    Ok((0..n)
        .map(|k| {
            let centre = (k * m) as i64;
            let mut sum = 0.0;
            for (i, h) in taps.iter().enumerate() {
                let at = centre + i as i64 - half as i64;
                if at >= 0 && (at as usize) < signal.len() {
                    sum += h * signal[at as usize];
                }
            }
            sum
        })
        .collect())
}

pub fn centile(sorted: &[f64], share: f64) -> f64 {
    let at = share * (sorted.len() - 1) as f64;
    let (low, r) = (at.floor() as usize, at - at.floor());
    sorted[low] + r * (sorted[(low + 1).min(sorted.len() - 1)] - sorted[low])
}

fn mean(values: &[f64]) -> Option<f64> {
    if values.is_empty() {
        None
    } else {
        Some(values.iter().sum::<f64>() / values.len() as f64)
    }
}

fn deviation(values: &[f64]) -> Option<f64> {
    let m = mean(values)?;
    if values.len() < PAIR {
        return None;
    }
    Some((values.iter().map(|x| (x - m) * (x - m)).sum::<f64>() / (values.len() - 1) as f64).sqrt())
}

fn semitones(hz: f64) -> f64 {
    SEMITONES_PER_OCTAVE * hz.log2()
}

pub(crate) fn decibels(power: f64) -> f64 {
    DB_PER_BEL * power.max(LEAST_POWER).log10()
}

type Complex = musebots_registry::complex::Complex<false, false>;

/// The roots of z^n + a[1] z^(n-1) + ... + a[n], all found together (Durand and Kerner's iteration).
fn roots(a: &[f64]) -> Vec<Complex> {
    let n = a.len() - 1;
    let mut z: Vec<Complex> = (0..n).map(|k| {
        let angle = 2.0 * PI * k as f64 / n as f64 + ROOTS_BEGIN_TURNED;
        Complex::new(ROOTS_BEGIN_AT * angle.cos(), ROOTS_BEGIN_AT * angle.sin())
    }).collect();
    for _ in 0..ROOT_PASSES {
        let mut moved: f64 = 0.0;
        for i in 0..n {
            let mut value = Complex::new(1.0, 0.0);
            for &c in &a[1..] {
                value = value * z[i];
                value.re += c;
            }
            let mut denominator = Complex::new(1.0, 0.0);
            for j in 0..n {
                if j != i {
                    denominator = denominator * (z[i] - z[j]);
                }
            }
            let step = value / denominator;
            z[i] = z[i] - step;
            moved = moved.max(step.abs());
        }
        if moved < ROOT_SETTLED {
            break;
        }
    }
    z
}

/// A resonance as linear prediction reads it: where it is and how wide (Hz).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Peak {
    pub hz: f64,
    pub width_hz: f64,
}

/**
    A frame's resonances by linear prediction (the autocorrelation method, Levinson and Durbin's recursion): the roots
    within the band that are narrow enough, lowest first. */
pub fn resonances(signal: &[f64], centre: usize) -> Vec<Peak> {
    let n = (LPC_WINDOW_S * READ_RATE) as usize;
    if centre < n / 2 + 1 || centre + n / 2 >= signal.len() {
        return Vec::new();
    }
    let from = centre - n / 2;
    let frame: Vec<f64> = (0..n)
        .map(|i| (signal[from + i] - LPC_PREEMPHASIS * signal[from + i - 1]) * (HAMMING.0 - HAMMING.1 * (2.0 * PI * i as f64 / (n - 1) as f64).cos()))
        .collect();
    let r: Vec<f64> = (0..=LPC_ORDER).map(|lag| (0..n - lag).map(|i| frame[i] * frame[i + lag]).sum()).collect();
    if r[0] <= 0.0 {
        return Vec::new();
    }
    let mut a = vec![0.0; LPC_ORDER + 1];
    a[0] = 1.0;
    let mut error = r[0];
    for i in 1..=LPC_ORDER {
        let mut k = r[i];
        for j in 1..i {
            k += a[j] * r[i - j];
        }
        k = -k / error;
        let previous = a.clone();
        for j in 1..i {
            a[j] = previous[j] + k * previous[i - j];
        }
        a[i] = k;
        error *= 1.0 - k * k;
        if error <= 0.0 {
            return Vec::new();
        }
    }
    let mut found: Vec<Peak> = roots(&a)
        .iter()
        .filter(|z| z.im > 0.0)
        .filter_map(|z| {
            let hz = z.im.atan2(z.re) * READ_RATE / (2.0 * PI);
            let width_hz = -(READ_RATE / PI) * z.abs().ln();
            (hz > FORMANT_FROM_HZ && hz < FORMANT_TO_HZ && width_hz < FORMANT_WIDEST_HZ).then_some(Peak { hz, width_hz })
        })
        .collect();
    found.sort_by(|x, y| x.hz.total_cmp(&y.hz));
    found
}

/// A harmonic's level (dB) near `hz` in `spectrum` (of `HARMONIC_SIZE`): the strongest bin within its span.
pub fn harmonic_db(spectrum: &[f64], hz: f64, f0: f64) -> f64 {
    let bin = |f: f64| (f * HARMONIC_SIZE as f64 / READ_RATE).round() as usize;
    let (low, high) = (bin(hz - HARMONIC_WITHIN * f0).max(1), bin(hz + HARMONIC_WITHIN * f0).min(spectrum.len() - 1));
    decibels(spectrum[low..=high].iter().cloned().fold(0.0, f64::max))
}

/// The rises and falls of a run of voiced frames (s, semitones): the line through three frames' medians, cut where it turns.
fn stretches(run: &[(f64, f64)], rises: &mut Vec<f64>, falls: &mut Vec<f64>) {
    if run.len() < TRIPLE {
        return;
    }
    let smooth: Vec<(f64, f64)> = (0..run.len()).map(|i| (run[i].0, median(&mut [run[i.saturating_sub(1)].1, run[i].1, run[(i + 1).min(run.len() - 1)].1]).unwrap())).collect();
    let (mut from, mut direction) = (0, 0.0);
    for i in 1..=smooth.len() {
        let d = if i < smooth.len() { (smooth[i].1 - smooth[i - 1].1).signum() } else { 0.0 };
        if i == smooth.len() || (d != 0.0 && direction != 0.0 && d != direction) {
            let (time, moved) = (smooth[i - 1].0 - smooth[from].0, smooth[i - 1].1 - smooth[from].1);
            if time >= F0_STRETCH_LEAST_S && moved.abs() >= F0_STRETCH_LEAST_ST {
                if moved > 0.0 { rises.push(moved / time) } else { falls.push(-moved / time) }
            }
            from = i - 1;
            direction = d;
        } else if d != 0.0 {
            direction = d;
        }
    }
}

/// The slope of the least-squares line through these points; none where they stand at one place.
fn slope(points: impl Iterator<Item = (f64, f64)> + Clone) -> Option<f64> {
    let (n, sx, sy) = points.clone().fold((0.0, 0.0, 0.0), |s, (x, y)| (s.0 + 1.0, s.1 + x, s.2 + y));
    let (mx, my) = (sx / n, sy / n);
    let (sxy, sxx) = points.fold((0.0, 0.0), |s, (x, y)| (s.0 + (x - mx) * (y - my), s.1 + (x - mx) * (x - mx)));
    (sxx > 0.0).then(|| sxy / sxx)
}

/**
    Measure pitch and count its rises and falls over the half-open interval
    [begin, end). Count the estimator's frame centres on both sides of the
    voicing fraction so that cuts between centres cannot exceed unity.
    Pauses inside the interval count toward its length only. */
pub fn pitch_course(f0: &[f64], begin: f64, end: f64, spoken: impl Fn(f64) -> bool) -> Option<(Pitch, usize, usize)> {
    let frames = f0.iter().enumerate().map(|(i, hz)| (i as f64 * F0_STEP_S, *hz))
        .filter(|(t, _)| *t >= begin && *t < end);
    let mut count = 0;
    let voiced: Vec<_> = frames.inspect(|_| count += 1).filter(|(t, hz)| *hz > 0. && spoken(*t)).collect();
    let mut st: Vec<f64> = voiced.iter().map(|(_, hz)| semitones(*hz)).collect();
    if st.len() < LEAST_PITCHES {
        return None;
    }
    let middle = median(&mut st.clone())?;
    let (mut rises, mut falls) = (Vec::new(), Vec::new());
    let line: Vec<(f64, f64)> = voiced.iter().map(|v| v.0).zip(st.iter().copied()).collect();
    let mut from = 0;
    for k in 1..=line.len() {
        if k == line.len() || line[k].0 - line[k - 1].0 > F0_GAP_STEPS * F0_STEP_S {
            stretches(&line[from..k], &mut rises, &mut falls);
            from = k;
        }
    }
    let last_at = line.last()?.0;
    let mut ending: Vec<f64> = line.iter().filter(|v| v.0 > last_at - F0_FINAL_S).map(|v| v.1).collect();
    let sd_st = deviation(&st);
    st.sort_by(f64::total_cmp);
    Some((Pitch {
        voiced_share: voiced.len() as f64 / count as f64,
        median_hz: semitone_ratio(middle),
        median_st: middle,
        span_st: centile(&st, SPAN_CENTILES.1) - centile(&st, SPAN_CENTILES.0),
        sd_st,
        rise_st_s: median(&mut rises),
        fall_st_s: median(&mut falls),
        declination_st_s: slope(line.iter().copied()),
        final_st: median(&mut ending).map(|x| x - middle),
    }, rises.len(), falls.len()))
}

/// An utterance's time, from its segments: the intervals of vowels and of consonants between its pauses.
fn timing(segments: &[Segment], begin: f64, end: f64) -> Timing {
    let (mut vocalic, mut consonantal): (Vec<Vec<f64>>, Vec<f64>) = (vec![Vec::new()], Vec::new());
    let mut out = Timing::default();
    let mut last = Part::Pause;
    for s in segments.iter().filter(|s| s.begin_s >= begin && s.end_s <= end + EDGE_S) {
        let d = s.end_s - s.begin_s;
        match s.part {
            Part::Pause => {
                out.pauses += 1;
                out.pause_s += d;
                if vocalic.last().is_some_and(|run| !run.is_empty()) {
                    vocalic.push(Vec::new());
                }
            }
            Part::Nucleus => {
                out.nuclei += 1;
                let run = vocalic.last_mut().unwrap();
                match run.last_mut() {
                    Some(interval) if last == Part::Nucleus => *interval += d,
                    _ => run.push(d),
                }
            }
            Part::Consonant => match consonantal.last_mut() {
                Some(interval) if last == Part::Consonant => *interval += d,
                _ => consonantal.push(d),
            },
        }
        last = s.part;
    }
    let vowels: Vec<f64> = vocalic.iter().flatten().copied().collect();
    out.speech_s = end - begin - out.pause_s;
    let (vowel_s, consonant_s) = (vowels.iter().sum::<f64>(), consonantal.iter().sum::<f64>());
    let varco = |v: &[f64]| deviation(v).zip(mean(v)).filter(|(_, m)| *m > 0.0).map(|(sd, m)| PERCENT * sd / m);
    let pairs: Vec<f64> = vocalic.iter().flat_map(|run| run.windows(PAIR).map(|w| (w[0] - w[1]).abs() / (HALF * (w[0] + w[1])))).collect();
    out.rate = (out.speech_s > 0.0).then(|| out.nuclei as f64 / out.speech_s);
    out.vowel_share = (vowel_s + consonant_s > 0.0).then(|| vowel_s / (vowel_s + consonant_s));
    (out.varco_v, out.varco_c, out.npvi_v) = (varco(&vowels), varco(&consonantal), mean(&pairs).map(|x| PERCENT * x));
    out
}

/// What a voice's harmonics hold and what lies midway between them, by band, over one frame's periods, added to `on` and `off`.
fn between(signal: &[f64], centre: usize, hz: f64, on: &mut [f64; TRIPLE], off: &mut [f64; TRIPLE]) {
    let n = ((BETWEEN_PERIODS / hz) * READ_RATE) as usize;
    if n < PAIR || centre < n / 2 || centre + n / 2 > signal.len() {
        return;
    }
    let cycle = &signal[centre - n / 2..centre - n / 2 + n];
    let power_at = |f: f64| -> f64 {
        let w = 2.0 * PI * f / READ_RATE;
        let (mut re, mut im) = (0.0, 0.0);
        for (i, x) in cycle.iter().enumerate() {
            let h = x * HALF * (1.0 - (2.0 * PI * i as f64 / (n - 1) as f64).cos());
            re += h * (w * i as f64).cos();
            im -= h * (w * i as f64).sin();
        }
        re * re + im * im
    };
    let mut k = 1.0;
    while (k + HALF) * hz < BETWEEN_BANDS_HZ[2].1 {
        if let Some(b) = BETWEEN_BANDS_HZ.iter().position(|band| k * hz >= band.0 && k * hz < band.1) {
            on[b] += power_at(k * hz);
            off[b] += power_at((k + HALF) * hz);
        }
        k += 1.0;
    }
}

/// A frame's cepstral peak over the line through its cepstrum (dB).
fn cepstral_peak(frame: &[f64]) -> f64 {
    let wide = power_spectrum(frame, CEPSTRUM_SIZE);
    let mut re: Vec<f64> = (0..CEPSTRUM_SIZE).map(|k| decibels(wide[if k <= CEPSTRUM_SIZE / 2 { k } else { CEPSTRUM_SIZE - k }])).collect();
    let mut im = vec![0.0; CEPSTRUM_SIZE];
    fft(&mut re, &mut im);
    let cepstrum: Vec<f64> = (0..CEPSTRUM_SIZE / 2).map(|k| decibels((re[k] * re[k] + im[k] * im[k]) / (CEPSTRUM_SIZE as f64 * CEPSTRUM_SIZE as f64))).collect();
    let (low, high) = ((READ_RATE / CEPSTRUM_F0_HZ.1) as usize, ((READ_RATE / CEPSTRUM_F0_HZ.0) as usize).min(cepstrum.len() - 1));
    let peak = (low..=high).max_by(|a, b| cepstrum[*a].total_cmp(&cepstrum[*b])).unwrap();
    let from = (CEPSTRUM_LINE_FROM_S * READ_RATE) as usize;
    let line = cepstrum.iter().enumerate().skip(from).map(|(k, y)| (k as f64, *y));
    let n = (cepstrum.len() - from) as f64;
    let (mx, my) = (line.clone().map(|p| p.0).sum::<f64>() / n, line.clone().map(|p| p.1).sum::<f64>() / n);
    cepstrum[peak] - (my + slope(line).unwrap_or(0.0) * (peak as f64 - mx))
}

/// The spectrum over an utterance's voiced vowels, and its level's span over its speech; the slope over each third octave's level.
fn spectrum(signal: &[f64], f0: &[f64], begin: f64, end: f64, part_at: impl Fn(f64) -> Part) -> Option<Spectrum> {
    let bin_hz = READ_RATE / SPECTRUM_WINDOW as f64;
    let mut ltas = vec![0.0; SPECTRUM_WINDOW / 2 + 1];
    let (mut frames, mut levels, mut cpps) = (0usize, Vec::new(), Vec::new());
    let (mut on, mut off) = ([0.0; TRIPLE], [0.0; TRIPLE]);
    for (i, hz) in f0.iter().enumerate() {
        let t = i as f64 * F0_STEP_S;
        let centre = (t * READ_RATE) as usize;
        if t < begin || t >= end || centre < SPECTRUM_WINDOW / 2 || centre + SPECTRUM_WINDOW / 2 > signal.len() || part_at(t) == Part::Pause {
            continue;
        }
        let frame = &signal[centre - SPECTRUM_WINDOW / 2..centre + SPECTRUM_WINDOW / 2];
        levels.push(decibels(power(frame)));
        if part_at(t) != Part::Nucleus || *hz <= 0.0 {
            continue;
        }
        for (sum, p) in ltas.iter_mut().zip(power_spectrum(frame, SPECTRUM_WINDOW)) {
            *sum += p;
        }
        frames += 1;
        between(signal, centre, *hz, &mut on, &mut off);
        cpps.push(cepstral_peak(frame));
    }
    if frames == 0 {
        return None;
    }
    let within = |from: f64, to: f64| ltas.iter().enumerate().filter(move |(k, _)| *k as f64 * bin_hz >= from && (*k as f64) * bin_hz < to).map(|(_, p)| *p);
    let band = |from: f64, to: f64| -> f64 { within(from, to).sum() };
    let strongest = |from: f64, to: f64| -> f64 { within(from, to).fold(0.0, f64::max) };
    let mut thirds = Vec::new();
    let mut centre = SLOPE_FROM_HZ;
    while centre <= SLOPE_TO_HZ {
        let power = band(centre * 2f64.powf(-1.0 / SIX), centre * 2f64.powf(1.0 / SIX));
        if power > 0.0 {
            thirds.push((centre.log2(), decibels(power / frames as f64)));
        }
        centre *= 2f64.powf(1.0 / THREE);
    }
    levels.sort_by(f64::total_cmp);
    let of = |b: usize| (on[b] > 0.0).then(|| decibels(off[b]) - decibels(on[b]));
    Some(Spectrum {
        level_db: decibels(ltas.iter().sum::<f64>() * TWO / (frames as f64 * SPECTRUM_WINDOW as f64 * SPECTRUM_WINDOW as f64 * HANN_POWER)),
        level_span_db: centile(&levels, SPAN_CENTILES.1) - centile(&levels, SPAN_CENTILES.0),
        alpha_db: decibels(band(ALPHA_HIGH_HZ.0, ALPHA_HIGH_HZ.1)) - decibels(band(ALPHA_LOW_HZ.0, ALPHA_LOW_HZ.1)),
        hammarberg_db: decibels(strongest(0.0, HAMMARBERG_SPLIT_HZ)) - decibels(strongest(HAMMARBERG_SPLIT_HZ, HAMMARBERG_TOP_HZ)),
        slope_db_oct: slope(thirds.iter().copied()).unwrap_or(0.0),
        cpp_db: mean(&cpps),
        between_db: std::array::from_fn(of),
    })
}

/// A segment's first `N` resonances: each the medians of those read at `shares` of its length, none where none was.
fn resonances_of<const N: usize>(signal: &[f64], s: &Segment, shares: &[f64]) -> [Option<Peak>; N] {
    let mut read: [Vec<Peak>; N] = std::array::from_fn(|_| Vec::new());
    for share in shares {
        let found = resonances(signal, ((s.begin_s + share * (s.end_s - s.begin_s)) * READ_RATE) as usize);
        if found.len() >= N {
            read.iter_mut().zip(found).for_each(|(list, peak)| list.push(peak));
        }
    }
    let middle = |list: &[Peak], of: fn(&Peak) -> f64| median(&mut list.iter().map(of).collect::<Vec<f64>>());
    read.map(|list| Some(Peak { hz: middle(&list, |p| p.hz)?, width_hz: middle(&list, |p| p.width_hz)? }))
}

/// A sound's first three resonances near its beginning, about its middle and near its end; none where fewer were read.
pub type Resonances = [Option<[Peak; TRIPLE]>; TRIPLE];

/// Each segment's resonances (none for a pause).
pub fn formants(sound: &[f64], rate: f64, segments: &[Segment]) -> Result<Vec<Resonances>, String> {
    let signal = thinned(sound, rate)?;
    let read = |s: &Segment, shares: &[f64]| match resonances_of::<TRIPLE>(&signal, s, shares) {
        [Some(f1), Some(f2), Some(f3)] if s.part != Part::Pause => Some([f1, f2, f3]),
        _ => None,
    };
    Ok(segments.iter().map(|s| [read(s, &ENDS_AT[..1]), read(s, &LPC_AT), read(s, &ENDS_AT[1..])]).collect())
}

/// How often a sentence's resonances are read (s), no nearer than that to a sound's ends; and how far under its loudest frame one is too soft to be read (dB).
const HEADING_READ_S: f64 = 0.005;
const HEADING_QUIET_DB: f64 = 40.0;

/// A sentence as where its resonances are heading is found from it (heading.rs).
pub fn resonating(sound: &[f64], rate: f64, segments: &[Segment]) -> Result<Heard, String> {
    let signal = thinned(sound, rate)?;
    let (mut heard, mut levels, mut at_s) = (Heard::default(), Vec::new(), None);
    for s in segments {
        if at_s.is_some_and(|at| s.begin_s > at) {
            heard.sounds.push((at_s.unwrap_or_default(), String::new()));
        }
        let soft = s.stress == 0 && matches!(s.part, Part::Nucleus);
        heard.sounds.push((s.begin_s, if soft { unstressed(&s.phone) } else { s.phone.clone() }));
        at_s = Some(s.end_s);
        let reads = if is_read(&s.phone) { ((s.end_s - s.begin_s) / HEADING_READ_S).ceil() as usize } else { 0 };
        for t in (1..reads).map(|k| s.begin_s + k as f64 * HEADING_READ_S) {
            let centre = (t * READ_RATE) as usize;
            if let [f1, f2, f3, ..] = resonances(&signal, centre)[..] {
                let half = (HALF * LPC_WINDOW_S * READ_RATE) as usize;
                levels.push(decibels(power(&signal[centre - half..centre + half])));
                heard.frames.push((t, heard.sounds.len() - 1, [f1, f2, f3].map(|p| p.hz)));
            }
        }
    }
    heard.sounds.extend(at_s.map(|at| (at, String::new())));
    let least = levels.iter().copied().fold(f64::NEG_INFINITY, f64::max) - HEADING_QUIET_DB;
    let mut loud = levels.iter().map(|db| *db >= least);
    heard.frames.retain(|_| loud.next().unwrap_or(false));
    Ok(heard)
}

fn vowel(signal: &[f64], f0: &[f64], s: &Segment, last: bool) -> Vowel {
    let d = s.end_s - s.begin_s;
    let [f1_hz, f2_hz] = resonances_of(signal, s, &LPC_AT).map(|p| p.map(|p| p.hz));
    let middle = s.begin_s + HALF * d;
    let hz = f0.get((middle / F0_STEP_S).round() as usize).copied().unwrap_or(0.0);
    let (n, centre) = ((HARMONIC_WINDOW_S * READ_RATE) as usize, (middle * READ_RATE) as usize);
    let read = s.low && hz > 0.0 && centre >= n / 2 && centre + n / 2 <= signal.len();
    let h1h2_db = read.then(|| {
        let spectrum = power_spectrum(&signal[centre - n / 2..centre + n / 2], HARMONIC_SIZE);
        harmonic_db(&spectrum, hz, hz) - harmonic_db(&spectrum, TWO * hz, hz)
    });
    let at = |t: f64| ((t * READ_RATE) as usize).min(signal.len());
    Vowel { phone: s.phone.clone(), stress: s.stress, begin_s: s.begin_s, seconds: d, level_db: decibels(power(&signal[at(s.begin_s)..at(s.end_s)])), f0_hz: (hz > 0.0).then_some(hz), f1_hz, f2_hz, h1h2_db, last }
}

fn fricative(signal: &[f64], s: &Segment) -> Option<Fricative> {
    let d = s.end_s - s.begin_s;
    let n = (FRICATIVE_FRAME_S * READ_RATE) as usize;
    let edge = HALF * (1.0 - FRICATIVE_MIDDLE) * d;
    let (mut at, to) = (((s.begin_s + edge) * READ_RATE) as usize, (((s.end_s - edge) * READ_RATE) as usize).min(signal.len()));
    let size = n.next_power_of_two();
    let mut sum = vec![0.0; size / 2 + 1];
    let mut count = 0;
    while at + n <= to {
        for (total, p) in sum.iter_mut().zip(power_spectrum(&signal[at..at + n], size)) {
            *total += p;
        }
        count += 1;
        at += n / 2;
    }
    let hz = READ_RATE / size as f64;
    let (weighed, total) = sum.iter().enumerate().map(|(k, p)| (k as f64 * hz, p)).filter(|(f, _)| *f >= FRICATIVE_BAND_HZ.0 && *f < FRICATIVE_BAND_HZ.1).fold((0.0, 0.0), |s, (f, p)| (s.0 + f * p, s.1 + p));
    (total > 0.0).then(|| Fricative { phone: s.phone.clone(), seconds: d, balance_hz: weighed / total, level_db: decibels(total * TWO / (count as f64 * size as f64 * n as f64 * HANN_POWER)) })
}

/// A signal's mean square.
pub(crate) fn power(signal: &[f64]) -> f64 {
    signal.iter().map(|x| x * x).sum::<f64>() / signal.len().max(1) as f64
}

/// An utterance's pitch every `F0_STEP_S` (Hz, nought where it is not voiced), its speech between `begin` and `end` (s) brought to one level.
pub fn pitched(signal: &[f64], begin: f64, end: f64) -> Vec<f64> {
    let at = |t: f64| ((t * READ_RATE) as usize).min(signal.len());
    let gain = DECADE.powf(PITCH_READ_LEVEL_DB / DB_AMPLITUDE) / power(&signal[at(begin)..at(end)]).max(LEAST_POWER).sqrt();
    Yin::new(READ_RATE).f0(&signal.iter().map(|x| x * gain * FULL_SCALE_16).collect::<Vec<f64>>())
}

/// Where an utterance's speech begins and ends (s).
fn spoken(segments: &[Segment]) -> Option<(f64, f64)> {
    let mut spoken = segments.iter().filter(|s| s.part != Part::Pause);
    let first = spoken.next()?;
    Some((first.begin_s, spoken.next_back().unwrap_or(first).end_s))
}

/// Where an utterance is silent (s), each stretch from its beginning to its end: every frame of `QUIET_FRAME_S` `QUIET_DB` or more under its vowels' level, for `QUIET_LEAST_S` or longer.
pub fn silences(sound: &[f64], rate: f64, segments: &[Segment]) -> Result<Vec<(f64, f64)>, String> {
    let signal = thinned(sound, rate)?;
    let at = |t: f64| ((t * READ_RATE) as usize).min(signal.len());
    let vowels: Vec<f64> = segments.iter().filter(|s| s.part == Part::Nucleus && at(s.end_s) > at(s.begin_s)).map(|s| decibels(power(&signal[at(s.begin_s)..at(s.end_s)]))).collect();
    let most = mean(&vowels).ok_or("no vowel in its segments")? - QUIET_DB;
    let quiet: Vec<bool> = signal.chunks_exact((QUIET_FRAME_S * READ_RATE) as usize).map(|frame| decibels(power(frame)) <= most).collect();
    let mut out = Vec::new();
    let mut from = None;
    for (i, is) in quiet.iter().copied().chain([false]).enumerate() {
        match (is, from) {
            (true, None) => from = Some(i),
            (false, Some(begun)) => {
                out.extend(((i - begun) as f64 * QUIET_FRAME_S > QUIET_LEAST_S - EDGE_S).then_some((begun as f64 * QUIET_FRAME_S, i as f64 * QUIET_FRAME_S)));
                from = None;
            }
            _ => {}
        }
    }
    Ok(out)
}

/// A segment's pitch and its level in each third of it: semitones from the utterance's median pitch, none of a third that is not voiced; decibels from its vowels' median level.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Accented {
    pub st: [Option<f64>; TRIPLE],
    pub db: [Option<f64>; TRIPLE],
}

/// Each segment's pitch, the median of its voiced frames in each third, and its level there.
pub fn accents(sound: &[f64], rate: f64, segments: &[Segment]) -> Result<Vec<Accented>, String> {
    let signal = thinned(sound, rate)?;
    let (begin, end) = spoken(segments).ok_or("no speech in its segments")?;
    let f0 = pitched(&signal, begin, end);
    let frame = |t: f64| ((t / F0_STEP_S).round() as usize).min(f0.len());
    let voiced = |from: f64, to: f64| f0[frame(from)..frame(to)].iter().filter(|hz| **hz > 0.0).map(|hz| semitones(*hz)).collect::<Vec<f64>>();
    let at = |t: f64| ((t * READ_RATE) as usize).min(signal.len());
    let level = |from: f64, to: f64| (at(to) > at(from)).then(|| decibels(power(&signal[at(from)..at(to)])));
    let middle_st = median(&mut voiced(begin, end)).ok_or("nothing voiced")?;
    let middle_db = median(&mut segments.iter().filter(|s| s.part == Part::Nucleus).filter_map(|s| level(s.begin_s, s.end_s)).collect::<Vec<_>>()).ok_or("no vowel")?;
    Ok(segments
        .iter()
        .map(|s| {
            let third = (s.end_s - s.begin_s) / THREE;
            let from = |k: usize| s.begin_s + third * k as f64;
            Accented {
                st: std::array::from_fn(|k| median(&mut voiced(from(k), (from(k) + third).max(from(k) + F0_STEP_S))).map(|st| st - middle_st)),
                db: std::array::from_fn(|k| level(from(k), from(k) + third).map(|db| db - middle_db)),
            }
        })
        .collect())
}

/// A sound's pitch (st re 1 Hz) between each two of `times` (s), as a vowel's third's is taken to be (`accents`), its speech from the first to the last; none where it is not voiced.
pub fn pitches(sound: &[f64], rate: f64, times: &[f64]) -> Result<Vec<Option<f64>>, String> {
    let signal = thinned(sound, rate)?;
    let (Some(begin), Some(end)) = (times.first(), times.last()) else { return Ok(Vec::new()) };
    let f0 = pitched(&signal, *begin, *end);
    let frame = |t: f64| ((t / F0_STEP_S).round() as usize).min(f0.len());
    let voiced = |from: f64, to: f64| f0[frame(from)..frame(to).max(frame(from))].iter().filter(|hz| **hz > 0.0).map(|hz| semitones(*hz)).collect::<Vec<f64>>();
    Ok(times.windows(PAIR).map(|w| median(&mut voiced(w[0], w[1]))).collect())
}

/// How loud a sound is between two times (dB), as a vowel's third is taken to be (`accents`).
pub fn loudness(sound: &[f64], rate: f64, (from, until): (f64, f64)) -> Result<f64, String> {
    let signal = thinned(sound, rate)?;
    let at = |t: f64| ((t * READ_RATE).max(0.0) as usize).min(signal.len());
    Ok(decibels(power(&signal[at(from)..at(until)])))
}

/// How much of each third of each segment is voiced (0 to 1).
pub fn voicing(sound: &[f64], rate: f64, segments: &[Segment]) -> Result<Vec<[f64; TRIPLE]>, String> {
    let signal = thinned(sound, rate)?;
    let (begin, end) = spoken(segments).ok_or("no speech in its segments")?;
    let f0 = pitched(&signal, begin, end);
    let voiced = |t: f64| f0.get((t / F0_STEP_S).round() as usize).is_some_and(|hz| *hz > 0.0);
    Ok(segments
        .iter()
        .map(|s| {
            let third = (s.end_s - s.begin_s) / THREE;
            std::array::from_fn(|k| {
                let at = |i: usize| s.begin_s + third * (k as f64 + (i as f64 + HALF) / VOICING_READ as f64);
                (0..VOICING_READ).filter(|&i| voiced(at(i))).count() as f64 / VOICING_READ as f64
            })
        })
        .collect())
}

/**
    An utterance's measures: its sound (full scale 1, at `rate`: the read rate or a whole multiple of it) by its segments,
    in order. Its pitch is sought with its speech at one level, so that the estimator's threshold falls alike on all. */
pub fn measured(sound: &[f64], rate: f64, segments: &[Segment]) -> Result<Measured, String> {
    let signal = thinned(sound, rate)?;
    let (begin, end) = spoken(segments).ok_or("no speech in its segments")?;
    let f0 = pitched(&signal, begin, end);
    let part_at = |t: f64| segments.iter().find(|s| t >= s.begin_s && t < s.end_s).map_or(Part::Pause, |s| s.part);
    let pitch = pitch_course(&f0, begin, end, |t| part_at(t) != Part::Pause).map(|p| p.0);
    let long = || segments.iter().enumerate().filter(|(_, s)| s.end_s > s.begin_s);
    let last = |k: usize| !segments[k + 1..].iter().take_while(|n| n.part != Part::Pause).any(|n| n.part == Part::Nucleus);
    Ok(Measured {
        seconds: signal.len() as f64 / READ_RATE,
        pitch,
        timing: timing(segments, begin, end),
        spectrum: spectrum(&signal, &f0, begin, end, part_at),
        vowels: long().filter(|(_, s)| s.part == Part::Nucleus).map(|(k, s)| vowel(&signal, &f0, s, last(k))).collect(),
        fricatives: long().filter(|(_, s)| s.part != Part::Nucleus && s.fricative).filter_map(|(_, s)| fricative(&signal, s)).collect(),
    })
}

/**
    How a consonant, or a pause, breaks the voice, each from its segment's beginning (s): where the voice stops (none where
    it was not on), where a plosive's closure is let go (none where no burst stands clear of a closure), and where the voice
    is back (none where nothing voiced follows, and none of a pause). And of a voiceless one that ends a phrase, how long
    after its end the breath behind it has fallen by half (`halved`). */
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Break {
    pub stops_s: Option<f64>,
    pub release_s: Option<f64>,
    pub starts_s: Option<f64>,
    pub breath_s: Option<f64>,
}

/// A signal's level (dB) between `band`'s ends (Hz) every `hop_s`, in Hann windows of `window_s` about each instant.
fn level(signal: &[f64], band: (f64, f64), window_s: f64, hop_s: f64) -> Vec<f64> {
    let (n, size) = ((window_s * READ_RATE) as usize, BREAK_SPECTRUM);
    let bins = (band.0 * size as f64 / READ_RATE).ceil() as usize..=((band.1 * size as f64 / READ_RATE) as usize).min(size / 2);
    (0..(signal.len() as f64 / (hop_s * READ_RATE)) as usize)
        .map(|i| {
            let from = (i as f64 * hop_s * READ_RATE) as isize - (n / 2) as isize;
            let frame: Vec<f64> = (0..n as isize).map(|k| usize::try_from(from + k).ok().and_then(|at| signal.get(at)).copied().unwrap_or(0.0)).collect();
            decibels(power_spectrum(&frame, size)[bins.clone()].iter().sum::<f64>())
        })
        .collect()
}

/**
    The voice's level every `BREAK_HOP_S`: `level` about its pitch, no lower between two of its pulses than at the lower of
    them, a window short enough to say when a voice stops seeing each pulse of a man's apart. Two pulses are its own where
    they lie no more than a cycle apart, as long as the pitch nearest there makes it and `CYCLE_LONGER`; so where it begins
    and ends is left as it was, and what lies further off, a plosive's thump, is no pulse of it. */
fn voice(signal: &[f64]) -> Vec<f64> {
    let low = level(signal, VOICE_HZ, VOICE_WINDOW_S, BREAK_HOP_S);
    let pitch: Vec<(f64, f64)> = pitched(signal, 0.0, signal.len() as f64 / READ_RATE).into_iter().enumerate().filter(|(_, hz)| *hz > 0.0).map(|(k, hz)| (k as f64 * F0_STEP_S, hz)).collect();
    let half = |i: usize| {
        let t = i as f64 * BREAK_HOP_S;
        let next = pitch.partition_point(|(at, _)| *at < t);
        let near = pitch[next.saturating_sub(1)..(next + 1).min(pitch.len())].iter().min_by(|a, b| (a.0 - t).abs().total_cmp(&(b.0 - t).abs()));
        (HALF * CYCLE_LONGER / near.map_or(VOICE_HZ.0, |(_, hz)| *hz) / BREAK_HOP_S).ceil() as usize
    };
    let halves: Vec<usize> = (0..low.len()).map(half).collect();
    let about = |of: &[f64], pick: fn(f64, f64) -> f64| -> Vec<f64> { (0..of.len()).map(|i| of[i.saturating_sub(halves[i])..(i + halves[i] + 1).min(of.len())].iter().copied().fold(of[i], pick)).collect() };
    about(&about(&low, f64::max), f64::min)
}

/// How many of the voice's levels `VOICE_LASTS_S` takes.
fn lasting() -> usize {
    ((VOICE_LASTS_S / BREAK_HOP_S) as usize).max(1)
}

/// The most the voice holds for `VOICE_LASTS_S` among `within`'s levels -- not a plosive's thump, which it does not -- and from when; its least in a shorter one.
fn held(low: &[f64], within: std::ops::Range<usize>) -> (usize, f64) {
    let from = within.start;
    let some = &low[within];
    let least = |w: &[f64]| w.iter().copied().fold(f64::INFINITY, f64::min);
    some.windows(lasting().min(some.len()).max(1)).enumerate().map(|(i, w)| (from + i, least(w))).fold((from, f64::NEG_INFINITY), |most, x| if x.1 > most.1 { x } else { most })
}

/// The first instant among `low`'s from which it lies within `VOICE_DROP_DB` of `most` and stays there for `VOICE_LASTS_S`.
fn arrived(low: &[f64], within: std::ops::Range<usize>, most: f64) -> Option<usize> {
    within.into_iter().find(|&i| (i..(i + lasting()).min(low.len())).all(|j| low[j] >= most - VOICE_DROP_DB))
}

/// How long after `from` the voice is there (s), heard as `breaks` hears one come back: against the most it holds before `until`; none where nothing sounds.
pub fn voice_begins(sound: &[f64], rate: f64, (from, until): (f64, f64)) -> Result<Option<f64>, String> {
    let low = voice(&thinned(sound, rate)?);
    let at = |t: f64| ((t / BREAK_HOP_S).round().max(0.0) as usize).min(low.len());
    let (_, most) = held(&low, at(from)..at(until));
    Ok(arrived(&low, at(from)..at(until), most).filter(|_| most > decibels(0.0)).map(|i| i as f64 * BREAK_HOP_S - from))
}

/** Frame levels (dBFS) and two cutoffs for an unsegmented call or
breath already at READ_RATE. Reuse the room estimate of halved. Use
the strongest frame as the local reference where there is no vowel.
Neither the pressure nor the airflow direction is inferred here. */
pub fn breath_levels(signal: &[f64]) -> Option<(Vec<f64>, f64, f64)> {
    let frames: Vec<_> = signal.chunks_exact((READ_RATE * F0_STEP_S) as usize)
        .map(|s| decibels(power(s))).collect();
    let top = frames.iter().copied().max_by(f64::total_cmp)?;
    let quiet = (top - QUIET_DB).max(room_level(&frames)? + BREATH_CLEAR_DB);
    Some((frames, quiet, (top - HALF_BREATH_DB).max(quiet)))
}

fn room_level(levels: &[f64]) -> Option<f64> {
    let mut sorted = levels.to_vec();
    sorted.sort_by(f64::total_cmp);
    sorted.get((BREATH_CENTILE * sorted.len() as f64) as usize).copied()
}

/**
    How long after a sound's end the breath behind it, `breath` its noise's level every `BREAK_HOP_S`, has fallen by half for
    good (s): from what it was just after the sound's `burst` (s), or about its middle; none where that is not told from the room. */
fn halved(breath: &[f64], (begin_s, end_s): (f64, f64), burst: Option<f64>) -> Option<f64> {
    let at = |t: f64| ((t / BREAK_HOP_S).round().max(0.0) as usize).min(breath.len());
    let (from, to) = burst.map_or((HALF * (begin_s + end_s) - ABOUT_MIDDLE_S, HALF * (begin_s + end_s) + ABOUT_MIDDLE_S), |b| (b + AFTER_BURST_S.0, b + AFTER_BURST_S.1));
    let powers: Vec<f64> = breath[at(from)..at(to)].iter().map(|db| DECADE.powf(db / DB_PER_BEL)).collect();
    let half = decibels(mean(&powers)?) - HALF_BREATH_DB;
    let room = room_level(breath)?;
    let last = (at(from)..at(end_s + BREATH_WITHIN_S)).rev().find(|&i| breath[i] > half)?;
    (half > room + BREATH_CLEAR_DB).then(|| (last + 1) as f64 * BREAK_HOP_S - end_s)
}

/**
    Each consonant's break in the voice, and each pause's (none for what is no plosive, affricate, fricative, [h],
    glottal stop or pause). The voice is on where its level lies within `VOICE_DROP_DB` of the most it holds in the voiced sounds
    beside, stopped where it stays under that for `VOICE_LASTS_S`, and back only after it was gone. In a voiced plosive or
    affricate before a pause it is held against the most it holds there itself: all that is heard of a voice behind a shut
    mouth comes through the walls, 4 to 13 dB under the vowel's from the first in the four Americans', and it is told from
    none where it lies within `BAR_WITHIN_DB` of that. A closure is let go where the level of what hisses first stands `BURST_DB`
    over its least there. */
pub fn breaks(sound: &[f64], rate: f64, segments: &[Segment]) -> Result<Vec<Option<Break>>, String> {
    let signal = thinned(sound, rate)?;
    let (low, high) = (voice(&signal), level(&signal, BURST_HZ, BURST_WINDOW_S, BREAK_HOP_S));
    let breath = level(&signal, BREATH_HZ, BREATH_WINDOW_S, BREAK_HOP_S);
    let at = |t: f64| ((t / BREAK_HOP_S).round().max(0.0) as usize).min(low.len().saturating_sub(1));
    let within = |s: &Segment| at(s.begin_s)..at(s.end_s) + 1;
    let voiced = |s: &&Segment| s.part == Part::Nucleus || phone(&s.phone).is_some_and(|p| p.voiced != Some(false) && s.phone != "h");
    let hiss = segments.iter().filter(|s| s.part == Part::Nucleus).flat_map(|s| high[within(s)].iter().copied()).fold(f64::NEG_INFINITY, f64::max);
    let broken = |k: usize| {
        let s = &segments[k];
        let manner = phone(&s.phone).and_then(|p| p.manner);
        if s.part != Part::Pause && !matches!(manner, Some(Manner::Plosive | Manner::Affricate | Manner::Fricative | Manner::GlottalFricative | Manner::GlottalStop)) {
            return None;
        }
        let lets_go = matches!(manner, Some(Manner::Plosive | Manner::Affricate));
        let last = segments.get(k + 1).is_none_or(|next| next.part == Part::Pause);
        let stops = k.checked_sub(1).map(|k| &segments[k]).filter(voiced).map(|before| {
            let (beside, shut) = (held(&low, within(before)), held(&low, within(s)));
            let (from, most) = if last && lets_go && voiced(&s) && shut.1 > beside.1 - BAR_WITHIN_DB { shut } else { beside };
            (from..low.len()).find(|&i| (i..(i + lasting()).min(low.len())).all(|j| low[j] < most - VOICE_DROP_DB)).unwrap_or(low.len()) as f64 * BREAK_HOP_S - s.begin_s
        });
        if s.part == Part::Pause {
            return Some(Break { stops_s: stops, ..Break::default() });
        }
        let release = lets_go.then(|| {
            let (first, last) = (at(s.begin_s), at(s.end_s));
            let closed = (first..=last).min_by(|a, b| high[*a].total_cmp(&high[*b]))?;
            let clear = high[closed].max(hiss - CLOSED_DB) + BURST_DB;
            (closed..=last).find(|&i| high[i] >= clear).map(|i| i as f64 * BREAK_HOP_S - s.begin_s)
        });
        let after: Vec<&Segment> = segments[k + 1..].iter().take_while(voiced).take(1 + segments[k + 1..].iter().position(|s| s.part == Part::Nucleus).unwrap_or(0)).collect();
        let starts = after.iter().map(|s| held(&low, within(s)).1).reduce(f64::max).and_then(|loudest| {
            let gone = stops.filter(|t| *t < s.end_s - s.begin_s).unwrap_or(0.0);
            let from = at(s.begin_s + release.flatten().unwrap_or(BREAK_FROM * (s.end_s - s.begin_s)).max(gone));
            arrived(&low, from..at(after.last()?.end_s), loudest).map(|i| i as f64 * BREAK_HOP_S - s.begin_s)
        });
        let ends = last && !voiced(&s) && s.phone != "h";
        let burst = release.flatten().map(|release| s.begin_s + release);
        let breath_s = (ends && lets_go == burst.is_some()).then(|| halved(&breath, (s.begin_s, s.end_s), burst)).flatten();
        Some(Break { stops_s: stops, release_s: release.flatten(), starts_s: starts, breath_s })
    };
    Ok((0..segments.len()).map(broken).collect())
}

/// How loud a sound is in each band of `BANDS_HZ` over each of `spans` (`leveled`).
pub fn banded(sound: &[f64], rate: f64, spans: &[(f64, f64)]) -> Result<Vec<Option<[f64; BANDS_HZ.len() - 1]>>, String> {
    Ok(leveled(sound, rate, spans, &BANDS_HZ)?.into_iter().map(|levels| levels.map(|l| std::array::from_fn(|band| l[band]))).collect())
}

/// How loud a sound is in each band between `edges` (Hz) over each of `spans` (s; dB of full scale); none of one past its end, or of a sound shorter than a frame.
pub fn leveled(sound: &[f64], rate: f64, spans: &[(f64, f64)], edges: &[f64]) -> Result<Vec<Option<Vec<f64>>>, String> {
    let signal = thinned(sound, rate)?;
    let n = (COURSE_FRAME_S * READ_RATE) as usize;
    let size = n.next_power_of_two();
    let of = |(from, until): (f64, f64)| -> Vec<f64> {
        let length = until - from;
        let frames = ((length / COURSE_HOP_S) as usize).max(1);
        let mut sum = vec![0.0; edges.len() - 1];
        for i in 0..frames {
            let centre = ((from + (i as f64 + HALF) / frames as f64 * length) * READ_RATE) as usize;
            let begin = centre.saturating_sub(n / 2).min(signal.len() - n);
            for (bin, p) in power_spectrum(&signal[begin..begin + n], size).iter().enumerate() {
                let hz = bin as f64 * READ_RATE / size as f64;
                if let Some(band) = (0..sum.len()).find(|b| hz >= edges[*b] && hz < edges[b + 1]) {
                    sum[band] += p * TWO / (frames as f64 * size as f64 * n as f64 * HANN_POWER);
                }
            }
        }
        sum.into_iter().map(decibels).collect()
    };
    Ok(spans.iter().map(|s| (s.1 * READ_RATE <= signal.len() as f64 && signal.len() >= n).then(|| of(*s))).collect())
}

/// How loud a sound is over all of `spans` together (s; dB of full scale): the mean power of what lies in them.
pub fn together(sound: &[f64], rate: f64, spans: &[(f64, f64)]) -> Result<f64, String> {
    let signal = thinned(sound, rate)?;
    let at = |t: f64| ((t * READ_RATE) as usize).min(signal.len());
    let squares: Vec<f64> = spans.iter().flat_map(|s| signal[at(s.0)..at(s.1)].iter().map(|x| x * x)).collect();
    Ok(decibels(mean(&squares).unwrap_or(0.0)))
}

/// How loud a sound hisses every `BREAK_HOP_S` (dB), as a burst is heard (`breaks`).
pub fn hissing(sound: &[f64], rate: f64) -> Result<Vec<f64>, String> {
    Ok(level(&thinned(sound, rate)?, BURST_HZ, BURST_WINDOW_S, BREAK_HOP_S))
}

/// Each segment's course (none for a pause, or past the sound's end): its utterance's vowels' level the mean power of its nuclei.
pub fn courses(sound: &[f64], rate: f64, segments: &[Segment]) -> Result<Vec<Option<Course>>, String> {
    let signal = thinned(sound, rate)?;
    let nuclei: Vec<(f64, f64)> = segments.iter().filter(|s| s.part == Part::Nucleus).map(|s| (s.begin_s, s.end_s)).collect();
    let vowels = together(&signal, READ_RATE, &nuclei)?;
    let third = |s: &Segment, k: usize| s.begin_s + k as f64 / THREE * (s.end_s - s.begin_s);
    let thirds: Vec<(f64, f64)> = segments.iter().flat_map(|s| (0..TRIPLE).map(|k| (third(s, k), third(s, k + 1)))).collect();
    let read = banded(&signal, READ_RATE, &thirds)?;
    let course = |(s, three): (&Segment, &[Option<[f64; BANDS_HZ.len() - 1]>])| match three {
        [Some(a), Some(b), Some(c)] if s.part != Part::Pause => Some([*a, *b, *c].map(|third| third.map(|db| db - vowels))),
        _ => None,
    };
    Ok(segments.iter().zip(read.chunks_exact(TRIPLE)).map(course).collect())
}

/// A sound's levels in so many bands evenly apart in mel (dB), `CROSS_HOP_S` after `CROSS_HOP_S` from its beginning.
pub fn band_levels(sound: &[f64], rate: f64) -> Result<Vec<Vec<f64>>, String> {
    let signal = thinned(sound, rate)?;
    let n = (CROSS_WINDOW_S * READ_RATE) as usize;
    let edges: Vec<f64> = (0..CROSS_BANDS + PAIR).map(|k| mel_hz(mel(CROSS_HZ.0) + (mel(CROSS_HZ.1) - mel(CROSS_HZ.0)) * k as f64 / (CROSS_BANDS + 1) as f64)).collect();
    let within = |band: usize, hz: f64| ((hz - edges[band]) / (edges[band + 1] - edges[band])).min((edges[band + PAIR] - hz) / (edges[band + PAIR] - edges[band + 1])).clamp(0.0, 1.0);
    let shares: Vec<Vec<(usize, f64)>> = (0..CROSS_BANDS).map(|band| (0..=CROSS_SPECTRUM / 2).map(|bin| (bin, within(band, bin as f64 * READ_RATE / CROSS_SPECTRUM as f64))).filter(|x| x.1 > 0.0).collect()).collect();
    let mut frames: Vec<Vec<f64>> = (0..(signal.len() as f64 / READ_RATE / CROSS_HOP_S) as usize)
        .map(|i| {
            let from = (i as f64 * CROSS_HOP_S * READ_RATE) as isize - (n / 2) as isize;
            let frame: Vec<f64> = (0..n as isize).map(|k| usize::try_from(from + k).ok().and_then(|at| signal.get(at)).copied().unwrap_or(0.0)).collect();
            let power = power_spectrum(&frame, CROSS_SPECTRUM);
            shares.iter().map(|band| decibels(band.iter().map(|(bin, share)| share * power[*bin]).sum())).collect()
        })
        .collect();
    let floor = frames.iter().flatten().copied().fold(f64::NEG_INFINITY, f64::max) - CROSS_FLOOR_DB;
    frames.iter_mut().flatten().for_each(|db| *db = db.max(floor));
    Ok(frames)
}

/**
    When each of `segments` gives way to the next (s): where the spectrum, on its way from the one's own to the other's,
    is as far from the first as from the second, the instant nearest their boundary; none for the last, and where the two
    are too alike to say. A label's boundary is where a listener or an aligner put it, and lies before it (recorded.rs). */
pub fn crossings(sound: &[f64], rate: f64, segments: &[Segment]) -> Result<Vec<Option<f64>>, String> {
    let frames = band_levels(sound, rate)?;
    let far = |a: &[f64], b: &[f64]| a.iter().zip(b).map(|(x, y)| (x - y).abs()).sum::<f64>() / CROSS_BANDS as f64;
    let middle = |s: &Segment| ((HALF * (s.begin_s + s.end_s) / CROSS_HOP_S).round() as usize).min(frames.len().saturating_sub(1));
    let own = |s: &Segment| -> Vec<f64> {
        let (at, about) = (middle(s), (CROSS_MIDDLE_S / CROSS_HOP_S).round() as usize);
        let some = &frames[at.saturating_sub(about)..(at + about + 1).min(frames.len())];
        (0..CROSS_BANDS).map(|band| some.iter().map(|frame| frame[band]).sum::<f64>() / some.len() as f64).collect()
    };
    let crossing = |a: &Segment, b: &Segment| -> Option<f64> {
        let (first, second) = (own(a), own(b));
        let nearer: Vec<bool> = frames[middle(a)..=middle(b)].iter().map(|frame| far(frame, &first) > far(frame, &second)).collect();
        let at = |t: usize| (middle(a) + t) as f64 * CROSS_HOP_S + HALF * CROSS_HOP_S;
        let turns = nearer.windows(PAIR).enumerate().filter(|(_, two)| !two[0] && two[1]).map(|(t, _)| at(t));
        turns.min_by(|x, y| (x - a.end_s).abs().total_cmp(&(y - a.end_s).abs())).filter(|_| far(&first, &second) >= CROSS_APART_DB)
    };
    Ok((0..segments.len()).map(|k| segments.get(k + 1).filter(|next| !frames.is_empty() && middle(next) >= middle(&segments[k])).and_then(|next| crossing(&segments[k], next))).collect())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn pitch_course_counts_only_centres_inside_fractional_cuts() {
        let mut f0 = [220.; 10];
        let read = |frames: &[f64]| pitch_course(frames, 0.009, 0.071, |_| true).unwrap();
        let (all, rises, falls) = read(&f0);
        assert_eq!(all.voiced_share, 1.);
        assert_eq!((rises, falls), (0, 0));
        f0[1] = 0.;
        assert_eq!(read(&f0).0.voiced_share, 6. / 7.);
        let (some, ..) = pitch_course(&f0, F0_STEP_S, 8. * F0_STEP_S, |s| s != 2. * F0_STEP_S).unwrap();
        assert_eq!(some.voiced_share, 5. / 7.);
        assert!(pitch_course(&f0, 0.001, 0.002, |_| true).is_none());
    }

    /// A made utterance's rate and pitch (Hz), its vowels' harmonics, and the band its hiss lies in (Hz).
    const RATE: f64 = 16000.0;
    const PITCH_HZ: f64 = 150.0;
    const LOW_HZ: f64 = 85.0;
    const PULSE_HZ: f64 = 220.0;
    const PULSE_S: f64 = 0.0015;
    const HARMONICS: usize = 20;
    const HISS_HZ: (f64, f64) = (3000.0, 6000.0);
    const TONES: usize = 64;

    /// Vowels as harmonics falling 6 dB an octave, a hiss as tones drawn from its band, silences: s each.
    fn made(parts: &[(&str, f64)]) -> Vec<f64> {
        let (mut out, mut phase, mut seed): (Vec<f64>, f64, u64) = (Vec::new(), 0.0, 1);
        let mut drawn = || {
            seed = (seed * 1103515245 + 12345) % 2147483648;
            seed as f64 / 2147483648.0
        };
        let tones: Vec<(f64, f64)> = (0..TONES).map(|_| (HISS_HZ.0 + drawn() * (HISS_HZ.1 - HISS_HZ.0), 2.0 * PI * drawn())).collect();
        for (kind, seconds) in parts {
            for _ in 0..(seconds * RATE).round() as usize {
                let t = out.len() as f64 / RATE;
                out.push(match *kind {
                    "vowel" => {
                        phase += 2.0 * PI * PITCH_HZ / RATE;
                        0.2 * (1..=HARMONICS).map(|h| (h as f64 * phase).sin() / h as f64).sum::<f64>()
                    }
                    "pulsed" => {
                        phase = (phase + LOW_HZ / RATE).fract();
                        let since = phase / LOW_HZ;
                        0.6 * (-since / PULSE_S).exp() * (2.0 * PI * PULSE_HZ * since).sin()
                    }
                    "thump" => 1.5 * (2.0 * PI * PULSE_HZ * t).sin(),
                    "hiss" => 0.05 * tones.iter().map(|(hz, from)| (2.0 * PI * hz * t + from).sin()).sum::<f64>() / (TONES as f64).sqrt(),
                    _ => 0.0,
                });
            }
        }
        out
    }

    fn segment(begin_s: f64, end_s: f64, phone: &str, part: Part, stress: u8) -> Segment {
        Segment { begin_s, end_s, phone: phone.into(), part, stress, fricative: phone == "s", low: phone == "a" && stress > 0 }
    }

    /** Labels put 15 ms before each change of a vowel, a hiss and a silence: each crossing found at the change; none between two alike, nor after the last. */
    #[test]
    fn a_sound_gives_way_where_it_changes() {
        let sound = made(&[("vowel", 0.2), ("hiss", 0.1), ("vowel", 0.2), ("silence", 0.1)]);
        let segments = [segment(0.0, 0.185, "a", Part::Nucleus, 1), segment(0.185, 0.285, "s", Part::Consonant, 0), segment(0.285, 0.39, "a", Part::Nucleus, 1), segment(0.39, 0.485, "a", Part::Nucleus, 0), segment(0.485, 0.6, "t", Part::Consonant, 0)];
        let found = crossings(&sound, RATE, &segments).unwrap();
        let near = |x: Option<f64>, s: f64| x.is_some_and(|x| (x - s).abs() <= CROSS_WINDOW_S / 2.0);
        assert!(near(found[0], 0.2) && near(found[1], 0.3) && found[2].is_none() && near(found[3], 0.5) && found[4].is_none(), "{found:?}");
    }

    /** A low voice's pulses, each apart from the next, are one voice; and the thump a closure is let go with, louder than they are, is none. */
    #[test]
    fn a_low_voice_goes_on_between_its_pulses() {
        let sound = made(&[("silence", 0.1), ("pulsed", 0.2), ("silence", 0.06), ("thump", 0.008), ("silence", 0.052), ("pulsed", 0.2), ("silence", 0.1)]);
        let segments = [segment(0.1, 0.3, "a", Part::Nucleus, 1), segment(0.3, 0.36, "t", Part::Consonant, 0), segment(0.36, 0.62, "a", Part::Nucleus, 0)];
        let found = breaks(&sound, RATE, &segments).unwrap()[1].unwrap();
        let near = |x: Option<f64>, s: f64| x.is_some_and(|x| (x - s).abs() <= VOICE_WINDOW_S);
        assert!(near(found.stops_s, 0.0) && near(found.starts_s, 0.12), "{found:?}");
        assert!(near(voice_begins(&sound, RATE, (0.02, 0.3)).unwrap(), 0.08));
        let late = made(&[("silence", 0.1), ("pulsed", 0.25), ("silence", 0.08), ("pulsed", 0.2), ("silence", 0.1)]);
        let segments = [segment(0.1, 0.3, "a", Part::Nucleus, 1), segment(0.3, 0.4, "t", Part::Consonant, 0), segment(0.4, 0.63, "a", Part::Nucleus, 0)];
        let found = breaks(&late, RATE, &segments).unwrap()[1].unwrap();
        assert!(near(found.stops_s, 0.05) && near(found.starts_s, 0.13), "{found:?}");
    }

    /** Its pitch, its time, its hiss and its harmonics as made; and the same at three times the rate. */
    #[test]
    fn a_made_utterance_is_read_as_it_was_made() {
        let sound = made(&[("silence", 0.1), ("vowel", 0.3), ("hiss", 0.15), ("vowel", 0.2), ("silence", 0.2), ("vowel", 0.4), ("silence", 0.1)]);
        let segments = [segment(0.1, 0.4, "a", Part::Nucleus, 1), segment(0.4, 0.55, "s", Part::Consonant, 0), segment(0.55, 0.75, "a", Part::Nucleus, 0), segment(0.75, 0.95, "", Part::Pause, 0), segment(0.95, 1.35, "a", Part::Nucleus, 0)];
        let read = measured(&sound, RATE, &segments).unwrap();
        let pitch = read.pitch.unwrap();
        assert!((pitch.median_hz / PITCH_HZ - 1.0).abs() < 0.01 && pitch.span_st < 1.0, "{} Hz, {} st", pitch.median_hz, pitch.span_st);
        let t = &read.timing;
        assert_eq!((t.nuclei, t.pauses), (3, 1));
        assert!((t.pause_s - 0.2).abs() < 1e-9 && (t.speech_s - 1.05).abs() < 1e-9 && (t.vowel_share.unwrap() - 0.9 / 1.05).abs() < 1e-9);
        let [hiss] = &read.fricatives[..] else { panic!("one hiss") };
        assert!(hiss.balance_hz > HISS_HZ.0 && hiss.balance_hz < HISS_HZ.1, "{} Hz", hiss.balance_hz);
        assert!((read.vowels[0].h1h2_db.unwrap() - 6.0).abs() < 1.5);
        assert_eq!(read.vowels.iter().map(|v| v.last).collect::<Vec<_>>(), [false, true, true]);
        let fast: Vec<f64> = (0..3 * sound.len()).map(|n| sound[n / 3] + (n % 3) as f64 / 3.0 * (sound[(n / 3 + 1).min(sound.len() - 1)] - sound[n / 3])).collect();
        let again = measured(&fast, 3.0 * RATE, &segments).unwrap().pitch.unwrap();
        assert!((again.median_hz / PITCH_HZ - 1.0).abs() < 0.01, "{} Hz", again.median_hz);
        assert!(measured(&sound, 1.5 * RATE, &segments).is_err() && measured(&sound, RATE, &segments[3..4]).is_err());
        let courses = courses(&sound, RATE, &segments).unwrap();
        let [vowel, hiss] = [courses[0].unwrap()[1], courses[1].unwrap()[1]];
        assert!(courses[3].is_none() && vowel[0] > vowel[2] && vowel[2] > vowel[4], "a vowel falling with the octave: {vowel:?}");
        assert!(hiss[5] > hiss[1] + 20.0 && hiss[5] > vowel[5], "a hiss in its band: {hiss:?}");
    }

    /** A breath held for 40 ms after a sound's end and then falling 1 dB a millisecond has halved 49 ms after it, from what it was after the burst or about a hiss's middle; one no louder than the room is not told. */
    #[test]
    fn a_breath_has_halved_where_its_noise_has_fallen_by_9_db() {
        let at = |t: f64| (t / BREAK_HOP_S).round() as usize;
        let heard = |db: f64| -> Vec<f64> { (0..at(0.6)).map(|i| if i < at(0.2) { -60.0 } else { f64::max(db - (i as f64 - at(0.34) as f64).max(0.0), -60.0) }).collect() };
        for burst in [Some(0.25), None] {
            let halves = halved(&heard(-30.0), (0.2, 0.3), burst).unwrap();
            assert!((halves - 0.049).abs() < 0.0015, "{burst:?}: {halves} s");
            assert!(halved(&heard(-48.0), (0.2, 0.3), burst).is_none());
        }
    }

    /** A voice's end and its return are heard where they were made, and a closure's end where its burst begins; a held one has none. */
    #[test]
    fn a_consonant_s_break_is_heard_where_it_was_made() {
        let sound = made(&[("silence", 0.1), ("vowel", 0.2), ("silence", 0.06), ("hiss", 0.04), ("vowel", 0.2), ("silence", 0.1), ("vowel", 0.2), ("silence", 0.1)]);
        let segments = [segment(0.1, 0.3, "a", Part::Nucleus, 1), segment(0.3, 0.4, "t", Part::Consonant, 0), segment(0.4, 0.6, "a", Part::Nucleus, 0), segment(0.6, 0.7, "t", Part::Consonant, 0), segment(0.7, 0.9, "a", Part::Nucleus, 0), segment(0.9, 1.0, "", Part::Pause, 0)];
        let found = breaks(&sound, RATE, &segments).unwrap();
        let near = |x: Option<f64>, s: f64| x.is_some_and(|x| (x - s).abs() <= VOICE_WINDOW_S / 2.0);
        assert!(found[0].is_none() && found[2].is_none());
        let first = found[1].unwrap();
        assert!(near(first.stops_s, 0.0) && near(first.release_s, 0.06) && near(first.starts_s, 0.1), "{first:?}");
        let last = found[5].unwrap();
        assert!(near(last.stops_s, 0.0) && last.starts_s.is_none(), "{last:?}");
        assert!(near(voice_begins(&sound, RATE, (0.02, 0.3)).unwrap(), 0.08) && voice_begins(&made(&[("silence", 0.3)]), RATE, (0.0, 0.3)).unwrap().is_none());
    }
}
