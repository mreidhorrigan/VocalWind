/*
    A spoken utterance read as the phonetics literature measures speech, one way for a recorded speaker and for the
    engine's own (the owner, 26 November 2026: "we need credible and diverse speaking voices, including diversity of
    rhythm, emotion, and speaker physiometrics, and the full complexity of parameters that change in speech";
    research/VOCALWIND_SPEAKING.md). Each line of its input is one utterance, as JSON: its sound (`audio`, a 16-bit WAV
    or raw 32-bit floats at `rate`, one channel) and its segments (`segments`: each its begin and end `b`, `e` in s, its
    phone `p`, its kind `k` -- V a syllable's nucleus, C a consonant, P a pause -- and for a vowel its stress `s`, 0 none
    to 3 the sentence's; `fricative` true where its noise's balance is to be read, `low` true for an open vowel whose
    first two harmonics are read). It answers one line of JSON: the sound brought to 16 kHz (the band every speaker here
    was recorded in), then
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
      - each vowel: its length, its pitch and its first two resonances at its middle (linear prediction's roots, the
        median of three frames), and where `low`, its first harmonic over its second;
      - each fricative: its noise's balance, the mean frequency weighed by power (Kienast & Sendlmeier 2000, ISCA ITRW
        on Speech and Emotion, 92-97), over its middle.
    Nothing here is fitted, and no measure is kept that is not read the same way on both sides.
      speech_read < jobs.jsonl > read.jsonl */
use musebots_vocaltract::yin::Yin;
use serde_json::{json, Value};
use std::f64::consts::PI;
use std::io::{BufRead, Write};

/// The rate every utterance is read at (Hz): the recorded corpus's own (EmoDB, 16 kHz).
const READ_RATE: f64 = 16000.0;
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
/// The estimator's frame (s), and the spectrum's window (samples at the read rate: 32 ms) hopped a frame.
const F0_STEP_S: f64 = 0.01;
const SPECTRUM_WINDOW: usize = 512;
/// A stretch of pitch counts as a rise or a fall where it keeps its direction this long and moves this far.
const F0_STRETCH_LEAST_S: f64 = 0.03;
const F0_STRETCH_LEAST_ST: f64 = 0.5;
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
const FORMANT_FROM_HZ: f64 = 150.0;
const FORMANT_TO_HZ: f64 = 5000.0;
const FORMANT_WIDEST_HZ: f64 = 500.0;
/// The root finder's passes and the change under which it has settled.
const ROOT_PASSES: usize = 400;
const ROOT_SETTLED: f64 = 1e-12;
/// A harmonic sought within this share of the pitch about its place, in a window this long (s), padded to this size.
const HARMONIC_WITHIN: f64 = 0.15;
const HARMONIC_WINDOW_S: f64 = 0.04;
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
/// A segment counts as inside the speech within this of its end (s), against rounding.
const EDGE_S: f64 = 1e-9;
/// The least power a level is taken of (full scale squared), against a logarithm of nothing.
const LEAST_POWER: f64 = 1e-20;

fn fft(re: &mut [f64], im: &mut [f64]) {
    let n = re.len();
    let mut j = 0;
    for i in 1..n {
        let mut bit = n >> 1;
        while j & bit != 0 {
            j ^= bit;
            bit >>= 1;
        }
        j |= bit;
        if i < j {
            re.swap(i, j);
            im.swap(i, j);
        }
    }
    let mut len = 2;
    while len <= n {
        let ang = -2.0 * PI / len as f64;
        let (wr, wi) = (ang.cos(), ang.sin());
        let mut i = 0;
        while i < n {
            let (mut cr, mut ci) = (1.0, 0.0);
            for k in 0..len / 2 {
                let (ur, ui) = (re[i + k], im[i + k]);
                let (vr, vi) = (re[i + k + len / 2] * cr - im[i + k + len / 2] * ci, re[i + k + len / 2] * ci + im[i + k + len / 2] * cr);
                re[i + k] = ur + vr;
                im[i + k] = ui + vi;
                re[i + k + len / 2] = ur - vr;
                im[i + k + len / 2] = ui - vi;
                let t = cr * wr - ci * wi;
                ci = cr * wi + ci * wr;
                cr = t;
            }
            i += len;
        }
        len <<= 1;
    }
}

/// The power spectrum of `frame` under a Hann window, padded to `size`: bins 0 to size/2.
fn power_spectrum(frame: &[f64], size: usize) -> Vec<f64> {
    let n = frame.len();
    let mut re = vec![0.0; size];
    let mut im = vec![0.0; size];
    for (i, x) in frame.iter().enumerate() {
        re[i] = x * 0.5 * (1.0 - (2.0 * PI * i as f64 / (n - 1) as f64).cos());
    }
    fft(&mut re, &mut im);
    (0..=size / 2).map(|k| re[k] * re[k] + im[k] * im[k]).collect()
}

fn bessel_i0(x: f64) -> f64 {
    let (mut sum, mut term, mut k) = (1.0, 1.0, 1.0);
    while term > 1e-12 * sum {
        term *= (x / (2.0 * k)) * (x / (2.0 * k));
        sum += term;
        k += 1.0;
    }
    sum
}

/**
    `signal` at `rate` brought to the read rate: as it is where it is there already, else low-passed and thinned by
    their whole ratio. */
fn thinned(signal: &[f64], rate: f64) -> Result<Vec<f64>, String> {
    let ratio = rate / READ_RATE;
    if (ratio - 1.0).abs() < 1e-9 {
        return Ok(signal.to_vec());
    }
    if (ratio - ratio.round()).abs() > 1e-9 || ratio < 1.0 {
        return Err(format!("a sound at {rate} Hz: {READ_RATE} Hz or a whole multiple of it is read"));
    }
    let m = ratio.round() as usize;
    let half = (THIN_TAPS - 1) as f64 / 2.0;
    let corner = THIN_CORNER / (2.0 * m as f64);
    let taps: Vec<f64> = (0..THIN_TAPS)
        .map(|i| {
            let t = i as f64 - half;
            let sinc = if t == 0.0 { 2.0 * corner } else { (2.0 * PI * corner * t).sin() / (PI * t) };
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

/// A file's samples, full scale 1, and its rate: a 16-bit WAV's own, or raw 32-bit floats at `rate`.
fn sound(path: &str, format: &str, rate: f64) -> Result<(Vec<f64>, f64), String> {
    let bytes = std::fs::read(path).map_err(|e| format!("{path}: {e}"))?;
    match format {
        "f32" => Ok((bytes.chunks_exact(4).map(|b| f32::from_le_bytes([b[0], b[1], b[2], b[3]]) as f64).collect(), rate)),
        "wav" => {
            if bytes.len() < 12 || &bytes[0..4] != b"RIFF" || &bytes[8..12] != b"WAVE" {
                return Err(format!("{path}: not a WAV file"));
            }
            let (mut at, mut found_rate, mut channels, mut bits) = (12, 0.0, 1usize, 16usize);
            while at + 8 <= bytes.len() {
                let size = u32::from_le_bytes([bytes[at + 4], bytes[at + 5], bytes[at + 6], bytes[at + 7]]) as usize;
                let body = at + 8;
                if &bytes[at..at + 4] == b"fmt " {
                    channels = u16::from_le_bytes([bytes[body + 2], bytes[body + 3]]) as usize;
                    found_rate = u32::from_le_bytes([bytes[body + 4], bytes[body + 5], bytes[body + 6], bytes[body + 7]]) as f64;
                    bits = u16::from_le_bytes([bytes[body + 14], bytes[body + 15]]) as usize;
                } else if &bytes[at..at + 4] == b"data" {
                    if bits != 16 || channels != 1 {
                        return Err(format!("{path}: one channel of 16 bits is read ({channels} of {bits})"));
                    }
                    let end = (body + size).min(bytes.len());
                    return Ok((bytes[body..end].chunks_exact(2).map(|b| i16::from_le_bytes([b[0], b[1]]) as f64 / FULL_SCALE_16).collect(), found_rate));
                }
                at = body + size + (size & 1);
            }
            Err(format!("{path}: no samples"))
        }
        x => Err(format!("format {x}: wav or f32")),
    }
}

fn median(values: &mut [f64]) -> Option<f64> {
    if values.is_empty() {
        return None;
    }
    values.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let n = values.len();
    Some(if n % 2 == 1 { values[n / 2] } else { 0.5 * (values[n / 2 - 1] + values[n / 2]) })
}

fn centile(sorted: &[f64], share: f64) -> f64 {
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
    if values.len() < 2 {
        return None;
    }
    Some((values.iter().map(|x| (x - m) * (x - m)).sum::<f64>() / (values.len() - 1) as f64).sqrt())
}

fn semitones(hz: f64) -> f64 {
    12.0 * hz.log2()
}

fn decibels(power: f64) -> f64 {
    10.0 * power.max(LEAST_POWER).log10()
}

#[derive(Clone, Copy)]
struct Complex(f64, f64);

impl Complex {
    fn mul(self, o: Complex) -> Complex {
        Complex(self.0 * o.0 - self.1 * o.1, self.0 * o.1 + self.1 * o.0)
    }
    fn sub(self, o: Complex) -> Complex {
        Complex(self.0 - o.0, self.1 - o.1)
    }
    fn div(self, o: Complex) -> Complex {
        let d = o.0 * o.0 + o.1 * o.1;
        Complex((self.0 * o.0 + self.1 * o.1) / d, (self.1 * o.0 - self.0 * o.1) / d)
    }
    fn abs(self) -> f64 {
        (self.0 * self.0 + self.1 * self.1).sqrt()
    }
}

/// The roots of z^n + a[1] z^(n-1) + ... + a[n], all found together (Durand and Kerner's iteration).
fn roots(a: &[f64]) -> Vec<Complex> {
    let n = a.len() - 1;
    let mut z: Vec<Complex> = (0..n).map(|k| {
        let angle = 2.0 * PI * k as f64 / n as f64 + 0.4;
        Complex(0.9 * angle.cos(), 0.9 * angle.sin())
    }).collect();
    for _ in 0..ROOT_PASSES {
        let mut moved: f64 = 0.0;
        for i in 0..n {
            let mut value = Complex(1.0, 0.0);
            for &c in &a[1..] {
                value = value.mul(z[i]);
                value.0 += c;
            }
            let mut denominator = Complex(1.0, 0.0);
            for j in 0..n {
                if j != i {
                    denominator = denominator.mul(z[i].sub(z[j]));
                }
            }
            let step = value.div(denominator);
            z[i] = z[i].sub(step);
            moved = moved.max(step.abs());
        }
        if moved < ROOT_SETTLED {
            break;
        }
    }
    z
}

/**
    A frame's resonances by linear prediction (the autocorrelation method, Levinson and Durbin's recursion): the roots
    within the band that are narrow enough, lowest first (Hz). */
fn resonances(signal: &[f64], centre: usize) -> Vec<f64> {
    let n = (LPC_WINDOW_S * READ_RATE) as usize;
    if centre < n / 2 + 1 || centre + n / 2 >= signal.len() {
        return Vec::new();
    }
    let from = centre - n / 2;
    let frame: Vec<f64> = (0..n)
        .map(|i| (signal[from + i] - LPC_PREEMPHASIS * signal[from + i - 1]) * (0.54 - 0.46 * (2.0 * PI * i as f64 / (n - 1) as f64).cos()))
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
    let mut found: Vec<f64> = roots(&a)
        .iter()
        .filter(|z| z.1 > 0.0)
        .filter_map(|z| {
            let hz = z.1.atan2(z.0) * READ_RATE / (2.0 * PI);
            let width = -(READ_RATE / PI) * z.abs().ln();
            (hz > FORMANT_FROM_HZ && hz < FORMANT_TO_HZ && width < FORMANT_WIDEST_HZ).then_some(hz)
        })
        .collect();
    found.sort_by(|x, y| x.partial_cmp(y).unwrap());
    found
}

/// A harmonic's level (dB) near `hz` in `spectrum` (of `HARMONIC_SIZE`): the strongest bin within its span.
fn harmonic_db(spectrum: &[f64], hz: f64, f0: f64) -> f64 {
    let bin = |f: f64| (f * HARMONIC_SIZE as f64 / READ_RATE).round() as usize;
    let (low, high) = (bin(hz - HARMONIC_WITHIN * f0).max(1), bin(hz + HARMONIC_WITHIN * f0).min(spectrum.len() - 1));
    decibels(spectrum[low..=high].iter().cloned().fold(0.0, f64::max))
}

struct Segment {
    b: f64,
    e: f64,
    p: String,
    k: char,
    s: i64,
    fricative: bool,
    low: bool,
}

/*
    Its pitch, every 10 ms.

    (Rises and falls: within each run of voiced frames, the line through three frames' medians, cut where it turns.)

    Its time, from its segments: the intervals of vowels and of consonants between its pauses.

    Its spectrum over its voiced vowels, and its level's span over its speech.

    (What lies between its harmonics: the frame's power at each harmonic, and midway to the next, by band.)

    (The cepstrum of the spectrum's level, its peak over the line through it.)

    (The slope: the level of each third octave against its place in octaves, a least-squares line.)

    (The level is of the frames' own power: both halves of the spectrum, the window's share given back.)

    Each vowel, and each fricative.

    (Whether a pause or the end follows it before another vowel: the last nucleus of its stretch.) */
fn read(job: &Value) -> Result<Value, String> {
    let text = |k: &str| job[k].as_str().ok_or_else(|| format!("{k}: asked for"));
    let (samples, rate) = sound(text("audio")?, text("format")?, job["rate"].as_f64().unwrap_or(0.0))?;
    let signal = thinned(&samples, rate)?;
    let segments: Vec<Segment> = job["segments"]
        .as_array()
        .ok_or("segments: asked for")?
        .iter()
        .map(|s| Segment {
            b: s["b"].as_f64().unwrap_or(0.0),
            e: s["e"].as_f64().unwrap_or(0.0),
            p: s["p"].as_str().unwrap_or("").to_string(),
            k: s["k"].as_str().and_then(|k| k.chars().next()).unwrap_or('P'),
            s: s["s"].as_i64().unwrap_or(0),
            fricative: s["fricative"].as_bool().unwrap_or(false),
            low: s["low"].as_bool().unwrap_or(false),
        })
        .collect();
    let spoken: Vec<&Segment> = segments.iter().filter(|s| s.k != 'P').collect();
    let (Some(first), Some(last)) = (spoken.first(), spoken.last()) else { return Err("no speech in its segments".into()) };
    let (begin, end) = (first.b, last.e);
    let (from, to) = (((begin * READ_RATE) as usize).min(signal.len()), ((end * READ_RATE) as usize).min(signal.len()));
    let power = signal[from..to].iter().map(|x| x * x).sum::<f64>() / (to - from).max(1) as f64;
    let gain = 10f64.powf(PITCH_READ_LEVEL_DB / 20.0) / power.max(LEAST_POWER).sqrt();
    let scaled: Vec<f64> = signal.iter().map(|x| x * gain * FULL_SCALE_16).collect();
    let f0 = Yin::new(READ_RATE).f0(&scaled);
    let kind_at = |t: f64| segments.iter().find(|s| t >= s.b && t < s.e).map(|s| s.k).unwrap_or('P');
    let voiced: Vec<(f64, f64)> = f0.iter().enumerate().map(|(i, hz)| (i as f64 * F0_STEP_S, *hz)).filter(|(t, hz)| *hz > 0.0 && *t >= begin && *t < end && kind_at(*t) != 'P').collect();
    let mut st: Vec<f64> = voiced.iter().map(|(_, hz)| semitones(*hz)).collect();
    let pitch = if st.len() >= 5 {
        let middle = median(&mut st.clone()).unwrap();
        let (mut rises, mut falls) = (Vec::new(), Vec::new());
        let mut run: Vec<(f64, f64)> = Vec::new();
        let mut stretches = |run: &Vec<(f64, f64)>| {
            if run.len() < 3 {
                return;
            }
            let smooth: Vec<(f64, f64)> = (0..run.len()).map(|i| {
                let mut three = [run[i.saturating_sub(1)].1, run[i].1, run[(i + 1).min(run.len() - 1)].1];
                (run[i].0, median(&mut three).unwrap())
            }).collect();
            let mut from = 0;
            let mut direction = 0.0;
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
        };
        for w in 0..voiced.len() {
            if w > 0 && voiced[w].0 - voiced[w - 1].0 > 1.5 * F0_STEP_S {
                stretches(&run);
                run.clear();
            }
            run.push((voiced[w].0, semitones(voiced[w].1)));
        }
        stretches(&run);
        let n = voiced.len() as f64;
        let (mt, ms) = (voiced.iter().map(|v| v.0).sum::<f64>() / n, st.iter().sum::<f64>() / n);
        let (mut sxy, mut sxx) = (0.0, 0.0);
        for (i, v) in voiced.iter().enumerate() {
            sxy += (v.0 - mt) * (st[i] - ms);
            sxx += (v.0 - mt) * (v.0 - mt);
        }
        let last_at = voiced.last().unwrap().0;
        let mut ending: Vec<f64> = voiced.iter().zip(&st).filter(|(v, _)| v.0 > last_at - F0_FINAL_S).map(|(_, s)| *s).collect();
        let sd = deviation(&st);
        st.sort_by(|a, b| a.partial_cmp(b).unwrap());
        json!({
            "voiced_share": n * F0_STEP_S / (end - begin),
            "median_hz": 2f64.powf(middle / 12.0),
            "median_st": middle,
            "span_st": centile(&st, SPAN_CENTILES.1) - centile(&st, SPAN_CENTILES.0),
            "sd_st": sd,
            "rise_st_s": median(&mut rises),
            "fall_st_s": median(&mut falls),
            "rises": rises.len(),
            "falls": falls.len(),
            "declination_st_s": if sxx > 0.0 { Some(sxy / sxx) } else { None },
            "final_st": median(&mut ending).map(|x| x - middle),
        })
    } else {
        Value::Null
    };
    let (mut vocalic, mut consonantal): (Vec<Vec<f64>>, Vec<f64>) = (vec![Vec::new()], Vec::new());
    let (mut pauses, mut pause_s, mut nuclei) = (0, 0.0, 0);
    let mut last_kind = 'P';
    for s in segments.iter().filter(|s| s.b >= begin && s.e <= end + EDGE_S) {
        let d = s.e - s.b;
        match s.k {
            'P' => {
                pauses += 1;
                pause_s += d;
                if !vocalic.last().unwrap().is_empty() {
                    vocalic.push(Vec::new());
                }
            }
            'V' => {
                nuclei += 1;
                if last_kind == 'V' {
                    *vocalic.last_mut().unwrap().last_mut().unwrap() += d;
                } else {
                    vocalic.last_mut().unwrap().push(d);
                }
            }
            _ => {
                if last_kind == 'C' {
                    *consonantal.last_mut().unwrap() += d;
                } else {
                    consonantal.push(d);
                }
            }
        }
        last_kind = if s.k == 'V' || s.k == 'P' { s.k } else { 'C' };
    }
    let all_vocalic: Vec<f64> = vocalic.iter().flatten().cloned().collect();
    let speech_s = end - begin - pause_s;
    let (vowel_s, consonant_s) = (all_vocalic.iter().sum::<f64>(), consonantal.iter().sum::<f64>());
    let varco = |v: &[f64]| match (deviation(v), mean(v)) {
        (Some(sd), Some(m)) if m > 0.0 => Some(100.0 * sd / m),
        _ => None,
    };
    let pairs: Vec<f64> = vocalic.iter().flat_map(|run| run.windows(2).map(|w| (w[0] - w[1]).abs() / (0.5 * (w[0] + w[1]))).collect::<Vec<f64>>()).collect();
    let timing = json!({
        "speech_s": speech_s, "pause_s": pause_s, "pauses": pauses, "nuclei": nuclei,
        "rate": if speech_s > 0.0 { Some(nuclei as f64 / speech_s) } else { None },
        "vowel_share": if vowel_s + consonant_s > 0.0 { Some(vowel_s / (vowel_s + consonant_s)) } else { None },
        "varco_v": varco(&all_vocalic), "varco_c": varco(&consonantal),
        "npvi_v": mean(&pairs).map(|x| 100.0 * x),
    });
    let bin_hz = READ_RATE / SPECTRUM_WINDOW as f64;
    let mut ltas = vec![0.0; SPECTRUM_WINDOW / 2 + 1];
    let (mut frames, mut levels, mut cpps) = (0usize, Vec::new(), Vec::new());
    let (mut on, mut off) = ([0.0; 3], [0.0; 3]);
    for (i, hz) in f0.iter().enumerate() {
        let t = i as f64 * F0_STEP_S;
        let centre = (t * READ_RATE) as usize;
        if t < begin || t >= end || centre < SPECTRUM_WINDOW / 2 || centre + SPECTRUM_WINDOW / 2 > signal.len() {
            continue;
        }
        let kind = kind_at(t);
        if kind == 'P' {
            continue;
        }
        let frame = &signal[centre - SPECTRUM_WINDOW / 2..centre + SPECTRUM_WINDOW / 2];
        levels.push(decibels(frame.iter().map(|x| x * x).sum::<f64>() / SPECTRUM_WINDOW as f64));
        if kind != 'V' || *hz <= 0.0 {
            continue;
        }
        let spectrum = power_spectrum(frame, SPECTRUM_WINDOW);
        for (k, p) in spectrum.iter().enumerate() {
            ltas[k] += p;
        }
        frames += 1;
        let n = ((BETWEEN_PERIODS / *hz) * READ_RATE) as usize;
        if n >= 2 && centre >= n / 2 && centre + n / 2 <= signal.len() {
            let cycle = &signal[centre - n / 2..centre - n / 2 + n];
            let power_at = |f: f64| -> f64 {
                let w = 2.0 * PI * f / READ_RATE;
                let (mut re, mut im) = (0.0, 0.0);
                for (i, x) in cycle.iter().enumerate() {
                    let h = x * 0.5 * (1.0 - (2.0 * PI * i as f64 / (n - 1) as f64).cos());
                    re += h * (w * i as f64).cos();
                    im -= h * (w * i as f64).sin();
                }
                re * re + im * im
            };
            let mut k = 1.0;
            while (k + 0.5) * *hz < BETWEEN_BANDS_HZ[2].1 {
                if let Some(b) = BETWEEN_BANDS_HZ.iter().position(|band| k * *hz >= band.0 && k * *hz < band.1) {
                    on[b] += power_at(k * *hz);
                    off[b] += power_at((k + 0.5) * *hz);
                }
                k += 1.0;
            }
        }
        let wide = power_spectrum(frame, CEPSTRUM_SIZE);
        let mut re: Vec<f64> = (0..CEPSTRUM_SIZE).map(|k| decibels(wide[if k <= CEPSTRUM_SIZE / 2 { k } else { CEPSTRUM_SIZE - k }])).collect();
        let mut im = vec![0.0; CEPSTRUM_SIZE];
        fft(&mut re, &mut im);
        let cepstrum: Vec<f64> = (0..CEPSTRUM_SIZE / 2).map(|k| decibels((re[k] * re[k] + im[k] * im[k]) / (CEPSTRUM_SIZE as f64 * CEPSTRUM_SIZE as f64))).collect();
        let (low, high) = ((READ_RATE / CEPSTRUM_F0_HZ.1) as usize, ((READ_RATE / CEPSTRUM_F0_HZ.0) as usize).min(cepstrum.len() - 1));
        let peak = (low..=high).max_by(|a, b| cepstrum[*a].partial_cmp(&cepstrum[*b]).unwrap()).unwrap();
        let from = (CEPSTRUM_LINE_FROM_S * READ_RATE) as usize;
        let n = (cepstrum.len() - from) as f64;
        let (mx, my) = ((from..cepstrum.len()).map(|k| k as f64).sum::<f64>() / n, cepstrum[from..].iter().sum::<f64>() / n);
        let (mut sxy, mut sxx) = (0.0, 0.0);
        for k in from..cepstrum.len() {
            sxy += (k as f64 - mx) * (cepstrum[k] - my);
            sxx += (k as f64 - mx) * (k as f64 - mx);
        }
        cpps.push(cepstrum[peak] - (my + sxy / sxx * (peak as f64 - mx)));
    }
    let band = |from: f64, to: f64| -> f64 { ltas.iter().enumerate().filter(|(k, _)| *k as f64 * bin_hz >= from && (*k as f64) * bin_hz < to).map(|(_, p)| *p).sum() };
    let strongest = |from: f64, to: f64| -> f64 { ltas.iter().enumerate().filter(|(k, _)| *k as f64 * bin_hz >= from && (*k as f64) * bin_hz < to).map(|(_, p)| *p).fold(0.0, f64::max) };
    let spectrum = if frames > 0 {
        let (mut xs, mut ys) = (Vec::new(), Vec::new());
        let mut centre = SLOPE_FROM_HZ;
        while centre <= SLOPE_TO_HZ {
            let (low, high) = (centre * 2f64.powf(-1.0 / 6.0), centre * 2f64.powf(1.0 / 6.0));
            let power = band(low, high);
            if power > 0.0 {
                xs.push(centre.log2());
                ys.push(decibels(power / frames as f64));
            }
            centre *= 2f64.powf(1.0 / 3.0);
        }
        let (mx, my) = (mean(&xs).unwrap(), mean(&ys).unwrap());
        let (sxy, sxx) = xs.iter().zip(&ys).fold((0.0, 0.0), |acc, (x, y)| (acc.0 + (x - mx) * (y - my), acc.1 + (x - mx) * (x - mx)));
        levels.sort_by(|a, b| a.partial_cmp(b).unwrap());
        let power = ltas.iter().sum::<f64>() * 2.0 / (frames as f64 * SPECTRUM_WINDOW as f64 * SPECTRUM_WINDOW as f64 * HANN_POWER);
        let between: Vec<Option<f64>> = (0..BETWEEN_BANDS_HZ.len()).map(|b| if on[b] > 0.0 { Some(decibels(off[b]) - decibels(on[b])) } else { None }).collect();
        json!({
            "frames": frames,
            "level_db": decibels(power),
            "level_span_db": centile(&levels, SPAN_CENTILES.1) - centile(&levels, SPAN_CENTILES.0),
            "alpha_db": decibels(band(ALPHA_HIGH_HZ.0, ALPHA_HIGH_HZ.1)) - decibels(band(ALPHA_LOW_HZ.0, ALPHA_LOW_HZ.1)),
            "hammarberg_db": decibels(strongest(0.0, HAMMARBERG_SPLIT_HZ)) - decibels(strongest(HAMMARBERG_SPLIT_HZ, HAMMARBERG_TOP_HZ)),
            "slope_db_oct": sxy / sxx,
            "cpp_db": mean(&cpps),
            "between_db": between,
        })
    } else {
        Value::Null
    };
    let mut vowels = Vec::new();
    let mut fricatives = Vec::new();
    for (index, s) in segments.iter().enumerate() {
        let d = s.e - s.b;
        if s.k == 'V' && d > 0.0 {
            let mut firsts = Vec::new();
            let mut seconds = Vec::new();
            for share in LPC_AT {
                let found = resonances(&signal, ((s.b + share * d) * READ_RATE) as usize);
                if found.len() >= 2 {
                    firsts.push(found[0]);
                    seconds.push(found[1]);
                }
            }
            let middle = s.b + 0.5 * d;
            let hz = f0.get((middle / F0_STEP_S).round() as usize).cloned().unwrap_or(0.0);
            let mut harmonics = Value::Null;
            let n = (HARMONIC_WINDOW_S * READ_RATE) as usize;
            let centre = (middle * READ_RATE) as usize;
            if s.low && hz > 0.0 && centre >= n / 2 && centre + n / 2 <= signal.len() {
                let spectrum = power_spectrum(&signal[centre - n / 2..centre + n / 2], HARMONIC_SIZE);
                harmonics = json!(harmonic_db(&spectrum, hz, hz) - harmonic_db(&spectrum, 2.0 * hz, hz));
            }
            let last = !segments[index + 1..].iter().take_while(|n| n.k != 'P').any(|n| n.k == 'V');
            vowels.push(json!({"p": s.p, "s": s.s, "d": d, "b": s.b, "f0": if hz > 0.0 { Some(hz) } else { None }, "f1": median(&mut firsts), "f2": median(&mut seconds), "h1h2": harmonics, "last": last}));
        } else if s.fricative && d > 0.0 {
            let n = (FRICATIVE_FRAME_S * READ_RATE) as usize;
            let (from, to) = (s.b + 0.5 * (1.0 - FRICATIVE_MIDDLE) * d, s.e - 0.5 * (1.0 - FRICATIVE_MIDDLE) * d);
            let size = n.next_power_of_two();
            let mut sum = vec![0.0; size / 2 + 1];
            let mut at = (from * READ_RATE) as usize;
            let mut count = 0;
            while at + n <= ((to * READ_RATE) as usize).min(signal.len()) {
                for (k, p) in power_spectrum(&signal[at..at + n], size).iter().enumerate() {
                    sum[k] += p;
                }
                count += 1;
                at += n / 2;
            }
            if count > 0 {
                let hz = READ_RATE / size as f64;
                let (mut weighed, mut total) = (0.0, 0.0);
                for (k, p) in sum.iter().enumerate() {
                    let f = k as f64 * hz;
                    if f >= FRICATIVE_BAND_HZ.0 && f < FRICATIVE_BAND_HZ.1 {
                        weighed += f * p;
                        total += p;
                    }
                }
                if total > 0.0 {
                    fricatives.push(json!({"p": s.p, "d": d, "balance_hz": weighed / total, "level_db": decibels(total * 2.0 / (count as f64 * size as f64 * n as f64 * HANN_POWER))}));
                }
            }
        }
    }
    Ok(json!({"id": job["id"], "seconds": signal.len() as f64 / READ_RATE, "pitch": pitch, "timing": timing, "spectrum": spectrum, "vowels": vowels, "fricatives": fricatives}))
}

fn main() {
    let stdin = std::io::stdin();
    let mut out = std::io::stdout().lock();
    for line in stdin.lock().lines() {
        let line = line.expect("a line");
        if line.trim().is_empty() {
            continue;
        }
        let answer = serde_json::from_str::<Value>(&line).map_err(|e| e.to_string()).and_then(|job| read(&job).map_err(|e| format!("{}: {e}", job["id"])));
        match answer {
            Ok(v) => writeln!(out, "{v}").unwrap(),
            Err(e) => writeln!(out, "{}", json!({"error": e})).unwrap(),
        }
    }
}
