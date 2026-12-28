/*
    VocalTractLab 2.4's tract in frequency as a transmission line (TlModel.cpp): each tube section a two-port of lumped
    elements (or, asked, a lossy line's own wave), their products along each branch -- the airways with the glottis and
    the pharynx, the mouth, the nose with its four sinuses beside it, the piriform fossa beside the pharynx -- and from them
    the impedances looking either way from a section, the transfer from a flow or a pressure put into a section to the
    flows the lips and the nostrils radiate, the radiation's characteristic at a microphone, an impulse response, and the
    formants as 2.4 reads them off the transfer. A second opinion on the engine's own network in frequency
    (src/v24/passive/frequency.rs), and what the synthesizer's frequency side and the vowel on the Liljencrants-Fant pulse
    are built on (research/VOCALTRACTLAB_PORT_LEDGER.md, rows 1 to 3). Each expression in the C++'s order; its complex
    arithmetic std::complex<double>'s as 2.4's build computes it here (ComplexValue); the two helpers of Dsp.cpp it uses
    with it (complex_fft, generate_negative_frequencies). Its numbers: acoustics/tract.json `tlModel`. */
use super::constants::{AC_EXPONENT, AC_FREQUENCY_HZ, AC_R0, AIR_VISCOSITY_CGS, AMBIENT_DENSITY_CGS, AUDIO_SAMPLING_RATE_HZ, DC_EXPONENT, DC_R0, REF_AREA_CM2, SOUND_VELOCITY_CGS, WALL_DAMPING_PER_UNIT_AREA_CGS, WALL_MASS_PER_UNIT_AREA_CGS, WALL_STIFFNESS_PER_UNIT_AREA_CGS};
use super::tube::{self, Section, Tube, NUM_SECTIONS};
// (the C++'s M_PI)
use std::f64::consts::PI;
use std::ops::{Add, AddAssign, Div, Mul, MulAssign, Neg};

include!(concat!(env!("OUT_DIR"), "/tract-v24-tl-model.rs"));

/// The pressure source's place past the last oral section (getPressureSourceTF's section -1).
pub const PAST_THE_LIPS: i32 = -1;

// ---- std::complex<double> as 2.4's build computes it -----------------------------------------------------------------

/**
    std::complex<double> as clang compiles 2.4 here (-ffp-contract=off, libc++): a product as written, unfused; a
    quotient as the compiler's runtime divides (compiler-rt's __divdc3): the divisor scaled by its larger part's binary
    exponent, its three sums of products each fused, the quotient scaled back -- the form this machine's runtime gave for
    every one of 200,000 random quotients over twelve decades, and held so by the parity's own quotients
    (examples/v24_tl_model_parity.rs). Where both parts of a product or a quotient come out NaN, C's recovery of an
    infinity is not ported: the model's least area and least frequency keep every value it reckons finite. */
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct ComplexValue {
    pub re: f64,
    pub im: f64,
}

impl ComplexValue {
    pub const ZERO: ComplexValue = ComplexValue { re: 0.0, im: 0.0 };
    pub const ONE: ComplexValue = ComplexValue { re: 1.0, im: 0.0 };

    pub const fn new(re: f64, im: f64) -> ComplexValue {
        ComplexValue { re, im }
    }

    /// ComplexSignal::getMagnitude's: the root of the sum of the squares (not hypot).
    pub fn magnitude(self) -> f64 {
        (self.re * self.re + self.im * self.im).sqrt()
    }

    /// libc++'s sqrt: the modulus's root at half the argument, in polar form, its guards for infinities with it.
    pub fn sqrt(self) -> ComplexValue {
        let (x, y) = (self.re, self.im);
        if y.is_infinite() {
            return ComplexValue::new(f64::INFINITY, y);
        }
        if x.is_infinite() {
            if x > 0.0 {
                return ComplexValue::new(x, if y.is_nan() { y } else { 0.0f64.copysign(y) });
            }
            return ComplexValue::new(if y.is_nan() { y } else { 0.0 }, x.copysign(y));
        }
        polar(x.hypot(y).sqrt(), y.atan2(x) / 2.0)
    }

    /// libc++'s sinh, its guards with it.
    pub fn sinh(self) -> ComplexValue {
        let (x, y) = (self.re, self.im);
        if x.is_infinite() && !y.is_finite() {
            return ComplexValue::new(x, f64::NAN);
        }
        if x == 0.0 && !y.is_finite() {
            return ComplexValue::new(x, f64::NAN);
        }
        if y == 0.0 && !x.is_finite() {
            return self;
        }
        ComplexValue::new(x.sinh() * y.cos(), x.cosh() * y.sin())
    }

    /// libc++'s cosh, its guards with it.
    pub fn cosh(self) -> ComplexValue {
        let (x, y) = (self.re, self.im);
        if x.is_infinite() && !y.is_finite() {
            return ComplexValue::new(x.abs(), f64::NAN);
        }
        if x == 0.0 && !y.is_finite() {
            return ComplexValue::new(f64::NAN, x);
        }
        if x == 0.0 && y == 0.0 {
            return ComplexValue::new(1.0, y);
        }
        if y == 0.0 && !x.is_finite() {
            return ComplexValue::new(x.abs(), y);
        }
        ComplexValue::new(x.cosh() * y.cos(), x.sinh() * y.sin())
    }
}

/// libc++'s polar, its guards with it.
fn polar(rho: f64, theta: f64) -> ComplexValue {
    if rho.is_nan() || rho.is_sign_negative() {
        return ComplexValue::new(f64::NAN, f64::NAN);
    }
    if theta.is_nan() {
        if rho.is_infinite() {
            return ComplexValue::new(rho, theta);
        }
        return ComplexValue::new(theta, theta);
    }
    if theta.is_infinite() {
        if rho.is_infinite() {
            return ComplexValue::new(rho, f64::NAN);
        }
        return ComplexValue::new(f64::NAN, f64::NAN);
    }
    let mut x = rho * theta.cos();
    if x.is_nan() {
        x = 0.0;
    }
    let mut y = rho * theta.sin();
    if y.is_nan() {
        y = 0.0;
    }
    ComplexValue::new(x, y)
}

/// C's logb: x's binary exponent, exactly; -infinity for 0, x's magnitude for an infinity or NaN.
// (a subnormal: its mantissa's leading bit's place, below 2^-1022)
fn logb(x: f64) -> f64 {
    if x == 0.0 {
        return f64::NEG_INFINITY;
    }
    if !x.is_finite() {
        return x.abs();
    }
    let bits = x.to_bits();
    let exponent = ((bits >> 52) & 0x7ff) as i32;
    if exponent == 0 {
        return (-1011 - (bits & ((1u64 << 52) - 1)).leading_zeros() as i32) as f64;
    }
    (exponent - 1023) as f64
}

/// C's scalbn, x times 2^n rounded once (musl's steps, which keep a subnormal result from being rounded twice).
// (2^-1022 times 2^53)
fn scalbn(x: f64, mut n: i32) -> f64 {
    let mut y = x;
    if n > 1023 {
        y *= f64::from_bits(0x7fe << 52);
        n -= 1023;
        if n > 1023 {
            y *= f64::from_bits(0x7fe << 52);
            n -= 1023;
            n = n.min(1023);
        }
    } else if n < -1022 {
        let down = f64::from_bits((1 + 53) << 52);
        y *= down;
        n += 1022 - 53;
        if n < -1022 {
            y *= down;
            n += 1022 - 53;
            n = n.max(-1022);
        }
    }
    y * f64::from_bits(((0x3ff + n) as u64) << 52)
}

impl Add for ComplexValue {
    type Output = ComplexValue;
    fn add(self, w: ComplexValue) -> ComplexValue {
        ComplexValue::new(self.re + w.re, self.im + w.im)
    }
}

impl AddAssign for ComplexValue {
    fn add_assign(&mut self, w: ComplexValue) {
        self.re += w.re;
        self.im += w.im;
    }
}

impl Neg for ComplexValue {
    type Output = ComplexValue;
    fn neg(self) -> ComplexValue {
        ComplexValue::new(-self.re, -self.im)
    }
}

impl Mul for ComplexValue {
    type Output = ComplexValue;
    fn mul(self, w: ComplexValue) -> ComplexValue {
        ComplexValue::new(self.re * w.re - self.im * w.im, self.re * w.im + self.im * w.re)
    }
}

impl Div for ComplexValue {
    type Output = ComplexValue;
    fn div(self, w: ComplexValue) -> ComplexValue {
        let (a, b) = (self.re, self.im);
        let (mut c, mut d) = (w.re, w.im);
        let mut ilogbw = 0;
        let logbw = logb(c.abs().max(d.abs()));
        if logbw.is_finite() {
            ilogbw = logbw as i32;
            c = scalbn(c, -ilogbw);
            d = scalbn(d, -ilogbw);
        }
        let denom = c.mul_add(c, d * d);
        ComplexValue::new(scalbn(a.mul_add(c, b * d) / denom, -ilogbw), scalbn(b.mul_add(c, -(a * d)) / denom, -ilogbw))
    }
}

/// A real times a complex (libc++: each part times the real).
impl Mul<ComplexValue> for f64 {
    type Output = ComplexValue;
    fn mul(self, z: ComplexValue) -> ComplexValue {
        ComplexValue::new(z.re * self, z.im * self)
    }
}

/// A complex over a real (libc++: each part over the real).
impl Div<f64> for ComplexValue {
    type Output = ComplexValue;
    fn div(self, y: f64) -> ComplexValue {
        ComplexValue::new(self.re / y, self.im / y)
    }
}

/// A real over a complex (libc++: the real as a complex, divided).
impl Div<ComplexValue> for f64 {
    type Output = ComplexValue;
    fn div(self, z: ComplexValue) -> ComplexValue {
        ComplexValue::new(self, 0.0) / z
    }
}

/// A real plus a complex (libc++: the real added to the real part).
impl Add<ComplexValue> for f64 {
    type Output = ComplexValue;
    fn add(self, z: ComplexValue) -> ComplexValue {
        ComplexValue::new(z.re + self, z.im)
    }
}

// ---- Matrix2x2.cpp ---------------------------------------------------------------------------------------------------

/// A two-port's matrix: (P_in, U_in) = (A B; C D) (P_out, U_out). All zeros as the C++ makes one.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Matrix2x2 {
    pub a: ComplexValue,
    pub b: ComplexValue,
    pub c: ComplexValue,
    pub d: ComplexValue,
}

impl Matrix2x2 {
    pub const UNIT: Matrix2x2 = Matrix2x2 { a: ComplexValue::ONE, b: ComplexValue::ZERO, c: ComplexValue::ZERO, d: ComplexValue::ONE };

    /**
        Matrix2x2::invert: A and D swapped, B and C negated -- the inverse of a two-port whose determinant is one, as every
        section's and coupling's here is (a sinus's is not, and is never inverted). */
    pub fn invert(&mut self) {
        std::mem::swap(&mut self.a, &mut self.d);
        self.b = -self.b;
        self.c = -self.c;
    }
}

impl MulAssign for Matrix2x2 {
    fn mul_assign(&mut self, x: Matrix2x2) {
        let a = self.a * x.a + self.b * x.c;
        let b = self.a * x.b + self.b * x.d;
        let c = self.c * x.a + self.d * x.c;
        let d = self.c * x.b + self.d * x.d;
        *self = Matrix2x2 { a, b, c, d };
    }
}

// ---- Dsp.cpp's helpers -----------------------------------------------------------------------------------------------

/// generateNegativeFrequencies: the lines above half the length the complex conjugates of those below it.
pub fn generate_negative_frequencies(s: &mut [ComplexValue]) {
    let n = s.len();
    for i in n / 2 + 1..n {
        s[i] = ComplexValue::new(s[n - i].re, -s[n - i].im);
    }
}

/**
    complexFFT: the transform in place of the signal's first 2^length_exponent values, radix 2 with its twiddle stepped
    by recurrence, over the length where asked. */
// (bit reordering)
pub fn complex_fft(s: &mut [ComplexValue], length_exponent: u32, normalize: bool) {
    let n = 1usize << length_exponent;
    assert!(s.len() >= n, "complex_fft: a signal of {} values for 2^{length_exponent}", s.len());
    let (nm1, nd2) = (n - 1, n / 2);
    let mut j = nd2;
    for i in 1..=n.saturating_sub(2) {
        if i < j {
            s.swap(i, j);
        }
        let mut k = nd2;
        while k <= j {
            j -= k;
            k /= 2;
        }
        j += k;
    }
    for l in 1..=length_exponent {
        let le = 1usize << l;
        let le2 = le / 2;
        let (mut ur, mut ui) = (1.0, 0.0);
        let sr = (PI / le2 as f64).cos();
        let si = -(PI / le2 as f64).sin();
        for j in 1..=le2 {
            let mut i = j - 1;
            while i <= nm1 {
                let ip = i + le2;
                let tr = s[ip].re * ur - s[ip].im * ui;
                let ti = s[ip].re * ui + s[ip].im * ur;
                s[ip].re = s[i].re - tr;
                s[ip].im = s[i].im - ti;
                s[i].re += tr;
                s[i].im += ti;
                i += le;
            }
            let tr = ur;
            ur = tr * sr - ui * si;
            ui = tr * si + ui * sr;
        }
    }
    if normalize {
        for v in &mut s[..n] {
            v.re /= n as f64;
            v.im /= n as f64;
        }
    }
}

/// complexIFFT: the forward transform of the conjugate, conjugated.
pub fn complex_ifft(s: &mut [ComplexValue], length_exponent: u32, normalize: bool) {
    let n = 1usize << length_exponent;
    for v in &mut s[..n] {
        v.im = -v.im;
    }
    complex_fft(s, length_exponent, normalize);
    for v in &mut s[..n] {
        v.im = -v.im;
    }
}

// ---- TlModel.cpp -----------------------------------------------------------------------------------------------------

/**
    The radiation's impedance at the lips and the nostrils (RadiationType).

    `PistonInSphere`: A piston in a sphere (Wakita, Fant).

    `PistonInWall`: A piston in an infinite wall.

    `Parallel`: A resistance and an inertance in parallel, a piston's in a wall at its low frequencies (2.4's own). */
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum RadiationType {
    NoRadiation,
    PistonInSphere,
    PistonInWall,
    Parallel,
}

/**
    What a spectrum is of (SpectrumType).

    `InputImpedance`: Looking into the section toward the lips (and the nostrils), from its left end.

    `OutputImpedance`: Looking into the section toward the lungs, from its right end.

    `FlowSourceTf`: The flows radiated over a flow put into the middle of the section.

    `PressureSourceTf`: The flows radiated over a pressure put in just before the section (PAST_THE_LIPS: after the last oral one).

    `RadiationCharacteristic`: The pressure at the microphone over the flow radiated. */
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SpectrumType {
    InputImpedance,
    OutputImpedance,
    FlowSourceTf,
    PressureSourceTf,
    RadiationCharacteristic,
}

/// The acoustic simulation's options (Options), as the C++ begins them by default.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Options {
    pub radiation: RadiationType,
    pub viscous_loss_for_flow: bool,
    pub soft_walls: bool,
    pub inner_length_corrections: bool,
    pub lumped_elements: bool,
    pub paranasal_sinuses: bool,
    pub piriform_fossa: bool,
}

impl Default for Options {
    fn default() -> Self {
        Options { radiation: RadiationType::Parallel, viscous_loss_for_flow: true, soft_walls: true, lumped_elements: true, inner_length_corrections: false, paranasal_sinuses: true, piriform_fossa: true }
    }
}

/**
    The formants getFormants reads off the transfer from the pharynx's first section, with its three judgments.

    `friction_noise`: The spectrum shows a critical constriction's friction.

    `closure`: The tract is closed.

    `nasal`: The nasal port is open. */
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Formants {
    pub frequencies_hz: Vec<f64>,
    pub bandwidths_hz: Vec<f64>,
    pub friction_noise: bool,
    pub closure: bool,
    pub nasal: bool,
}

/// A peak getFormants reads off a spectrum's magnitude: where it is, how wide at -3 dB, and how high.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Peak {
    pub frequency_hz: f64,
    pub bandwidth_hz: f64,
    pub amplitude: f64,
}

/**
    getFormants' reading of a magnitude spectrum on lines `f0` apart, as the C++ reads it: between `first_sample` and
    `last_sample`, each local maximum of at least TL_FORMANT_LEAST_PEAK that falls a decibel on each side before it rises
    again, at most `max_peaks` of them, placed by a parabola through its three lines and its bandwidth read where the
    magnitude falls to -3 dB (from both sides where it can, else twice one side's, else the fallback). The formants' own
    reading, and any other magnitude's read the same way (examples/tl_model_apart.rs reads the engine's by it). */
/*
    (a local maximum?)

    (parabolic interpolation)

    (a decibel's drop to each side before any rise?)

    (the bandwidth, at -3 dB) */
pub fn read_peaks(magnitude: &[f64], f0: f64, first_sample: usize, last_sample: usize, max_peaks: usize) -> Vec<Peak> {
    let mut peaks = Vec::new();
    let (mut left_bw_freq, mut right_bw_freq) = (0.0, 0.0);
    for i in first_sample..last_sample {
        let (a0, a1, a2) = (magnitude[i - 1], magnitude[i], magnitude[i + 1]);
        if a1 >= a0 && a1 > a2 && a1 >= TL_FORMANT_LEAST_PEAK && peaks.len() < max_peaks {
            let frequency = f0 * (i as f64 + 0.5 * (a2 - a0) / (2.0 * a1 - a0 - a2));
            let amplitude = a1 + (a2 - a0) * (a2 - a0) / (8.0 * (2.0 * a1 - a0 - a2));
            let curr_height = magnitude[i];
            let mut threshold = curr_height * TL_FORMANT_PEAK_DROP;
            let mut k = i - 1;
            while k > first_sample && magnitude[k] <= curr_height && magnitude[k] > threshold {
                k -= 1;
            }
            let left_ok = magnitude[k] <= threshold;
            k = i + 1;
            while k < last_sample && magnitude[k] <= curr_height && magnitude[k] > threshold {
                k += 1;
            }
            let right_ok = magnitude[k] <= threshold;
            if left_ok && right_ok {
                let (mut left_ok, mut right_ok) = (false, false);
                threshold = curr_height * TL_FORMANT_BANDWIDTH_DROP;
                k = i - 1;
                while k > first_sample && magnitude[k] <= curr_height && magnitude[k] > threshold {
                    k -= 1;
                }
                if magnitude[k] <= threshold {
                    left_ok = true;
                    let mut den = magnitude[k + 1] - magnitude[k];
                    if den < TL_FORMANT_EPSILON {
                        den = TL_FORMANT_EPSILON;
                    }
                    let t = (threshold - magnitude[k]) / den;
                    left_bw_freq = (k as f64 + t) * f0;
                }
                k = i + 1;
                while k < last_sample && magnitude[k] <= curr_height && magnitude[k] > threshold {
                    k += 1;
                }
                if magnitude[k] <= threshold {
                    right_ok = true;
                    let mut den = magnitude[k] - magnitude[k - 1];
                    if den > -TL_FORMANT_EPSILON {
                        den = -TL_FORMANT_EPSILON;
                    }
                    let t = (threshold - magnitude[k - 1]) / den;
                    right_bw_freq = ((k - 1) as f64 + t) * f0;
                }
                let bandwidth_hz = if right_ok && left_ok {
                    right_bw_freq - left_bw_freq
                } else if left_ok {
                    2.0 * (frequency - left_bw_freq)
                } else if right_ok {
                    2.0 * (right_bw_freq - frequency)
                } else {
                    TL_FORMANT_FALLBACK_BANDWIDTH_HZ
                };
                peaks.push(Peak { frequency_hz: frequency, bandwidth_hz, amplitude });
            }
        }
    }
    peaks
}

/**
    The tract in frequency: its options and tube, and what it has reckoned for them on its present grid of lines.

    `matrix_product`: The product of the sections' matrices along each branch, from its first section to each, at each line:
    [section * TL_MOST_LINES + line]. Unit matrices to begin with, as the C++ begins them.

    `f0`: The lines' spacing (Hz) and how many are reckoned. (The C++'s first grid, 20 Hz to 8 kHz, is never used: the
    first spectrum lays its own.) */
pub struct TlModel {
    pub options: Options,
    pub tube: Tube,
    prev_options: Options,
    prev_tube: Tube,
    matrix_product: Vec<Matrix2x2>,
    reset_calculations: bool,
    f0: f64,
    num_freq: usize,
    lung_pressure_dpa: f64,
    discrete_omega: Vec<f64>,
    mouth_radiation_impedance: Vec<ComplexValue>,
    nose_radiation_impedance: Vec<ComplexValue>,
    lung_termination_impedance: Vec<ComplexValue>,
    radiation_characteristic: Vec<ComplexValue>,
}

impl Default for TlModel {
    fn default() -> Self {
        TlModel::new()
    }
}

/// Whether a section (the C++'s int) is within a branch's sections.
fn within(section: i32, first: usize, last: usize) -> bool {
    section >= first as i32 && section <= last as i32
}

/// The C++'s static factors: a section's inertance per length over its area, and its compliance's.
const LS_FACTOR: f64 = AMBIENT_DENSITY_CGS;
fn cp_factor() -> f64 {
    1.0 / (AMBIENT_DENSITY_CGS * SOUND_VELOCITY_CGS * SOUND_VELOCITY_CGS)
}

impl TlModel {
    pub fn new() -> TlModel {
        let options = Options::default();
        let tube = Tube::new();
        TlModel {
            options,
            prev_options: options,
            prev_tube: tube.clone(),
            tube,
            matrix_product: vec![Matrix2x2::UNIT; NUM_SECTIONS * TL_MOST_LINES],
            reset_calculations: true,
            f0: 0.0,
            num_freq: 0,
            lung_pressure_dpa: 0.0,
            discrete_omega: vec![0.0; TL_MOST_LINES],
            mouth_radiation_impedance: vec![ComplexValue::ZERO; TL_MOST_LINES],
            nose_radiation_impedance: vec![ComplexValue::ZERO; TL_MOST_LINES],
            lung_termination_impedance: vec![ComplexValue::ZERO; TL_MOST_LINES],
            radiation_characteristic: vec![ComplexValue::ZERO; TL_MOST_LINES],
        }
    }

    fn product(&self, section: usize, line: usize) -> Matrix2x2 {
        self.matrix_product[section * TL_MOST_LINES + line]
    }

    /// getImpulseResponseWindow: half a cosine's cycle, from one at the first sample to nothing at the last.
    pub fn impulse_response_window(length: usize) -> Vec<f64> {
        (0..length).map(|i| 0.5 - 0.5 * (PI + (PI * i as f64) / (length - 1) as f64).cos()).collect()
    }

    /**
        getImpulseResponse: the transfer from a flow in the pharynx's first section to the pressure at the microphone,
        2^length_exponent samples of it, windowed. */
    pub fn impulse_response(&mut self, length_exponent: u32) -> Vec<f64> {
        let signal_length = 1usize << length_exponent;
        let mut flow_source_tf = self.spectrum(SpectrumType::FlowSourceTf, signal_length, tube::FIRST_PHARYNX_SECTION as i32);
        let radiation_spectrum = self.spectrum(SpectrumType::RadiationCharacteristic, signal_length, 0);
        for (f, r) in flow_source_tf.iter_mut().zip(&radiation_spectrum) {
            *f = *f * *r;
        }
        complex_ifft(&mut flow_source_tf, length_exponent, true);
        let window = Self::impulse_response_window(signal_length);
        flow_source_tf.iter().zip(&window).map(|(f, w)| f.re * w).collect()
    }

    /**
        getSpectrum: a spectrum `spectrum_length` lines long (the negative frequencies with them) of the kind asked, at
        `section`; its lines up to the cutoff reckoned, those above it the least value. The lines are laid again, and
        every product reckoned again, when the grid, the options or the tube has changed. */
    pub fn spectrum(&mut self, kind: SpectrumType, spectrum_length: usize, section: i32) -> Vec<ComplexValue> {
        assert!(spectrum_length >= 4, "a spectrum of {spectrum_length} lines");
        let new_f0 = AUDIO_SAMPLING_RATE_HZ as f64 / spectrum_length as f64;
        let mut new_num_freq = (TL_CUTOFF_HZ / new_f0) as usize;
        if new_num_freq > TL_MOST_LINES {
            new_num_freq = TL_MOST_LINES;
        }
        if new_num_freq >= spectrum_length / 2 {
            new_num_freq = spectrum_length / 2 - 1;
        }
        if new_f0 != self.f0 || new_num_freq != self.num_freq {
            self.reset_calculations = true;
        }
        self.f0 = new_f0;
        self.num_freq = new_num_freq;
        if self.options != self.prev_options || !self.tube.same_as(&self.prev_tube) {
            self.reset_calculations = true;
        }
        if self.reset_calculations {
            self.prepare_calculations();
        }
        let mut spectrum = vec![ComplexValue::ZERO; spectrum_length];
        for (i, v) in spectrum.iter_mut().enumerate().take(self.num_freq) {
            *v = match kind {
                SpectrumType::InputImpedance => self.input_impedance(i, section),
                SpectrumType::OutputImpedance => self.output_impedance(i, section),
                SpectrumType::PressureSourceTf => self.pressure_source_tf(i, section),
                SpectrumType::FlowSourceTf => self.flow_source_tf(i, section),
                SpectrumType::RadiationCharacteristic => self.radiation_characteristic[i],
            };
        }
        for v in &mut spectrum[self.num_freq..=spectrum_length / 2] {
            *v = ComplexValue::new(TL_ABOVE_CUTOFF, 0.0);
        }
        generate_negative_frequencies(&mut spectrum);
        spectrum
    }

    /// getMostConstrictedSection: the narrowest of the pharynx's and the mouth's sections, the last of equals.
    pub fn most_constricted_section(&self) -> usize {
        let mut k = tube::FIRST_PHARYNX_SECTION;
        for i in tube::FIRST_PHARYNX_SECTION + 1..=tube::LAST_MOUTH_SECTION {
            if self.tube.section[i].area_cm2 <= self.tube.section[k].area_cm2 {
                k = i;
            }
        }
        k
    }

    /**
        getMeanFlow: the flow (cm3/s) the lungs' pressure drives through the glottis and the narrowest constriction,
        Bernoulli's drops at both and nothing else; and the pressure kept. */
    pub fn mean_flow(&mut self, lung_pressure_dpa: f64) -> f64 {
        let mut a_g = self.tube.section[tube::LOWER_GLOTTIS_SECTION].area_cm2;
        let mut a_c = self.tube.section[self.most_constricted_section()].area_cm2;
        if a_g < TL_LEAST_AREA_CM2 {
            a_g = TL_LEAST_AREA_CM2;
        }
        if a_c < TL_LEAST_AREA_CM2 {
            a_c = TL_LEAST_AREA_CM2;
        }
        self.set_lung_pressure(lung_pressure_dpa);
        (2.0 * lung_pressure_dpa / (AMBIENT_DENSITY_CGS * (1.0 / (a_g * a_g) + 1.0 / (a_c * a_c)))).sqrt()
    }

    /// setLungPressure.
    pub fn set_lung_pressure(&mut self, lung_pressure_dpa: f64) {
        if lung_pressure_dpa != self.lung_pressure_dpa {
            self.reset_calculations = true;
        }
        self.lung_pressure_dpa = lung_pressure_dpa;
    }

    /**
        getFormants: the peaks of the transfer from a flow in the pharynx's first section, between its lowest and
        highest frequencies, that stand a decibel clear on each side, at most `max_formants`, each placed by a parabola
        through its three lines and its bandwidth read at -3 dB; whether the tract is closed (fewer than two of the first
        three peaking at 0 dB below 4 kHz); whether it makes friction (the Reynolds number at its narrowest with the
        glottis open for a fricative); whether it is nasal (its port open). */
    /*
        (a closure?)

        (friction at a critical constriction, the glottis opened for a fricative?)

        (the nasal port open?) */
    pub fn formants(&mut self, max_formants: usize) -> Formants {
        let spectrum_length = 1usize << TL_FORMANTS_LENGTH_EXPONENT;
        let s = self.spectrum(SpectrumType::FlowSourceTf, spectrum_length, tube::FIRST_PHARYNX_SECTION as i32);
        let magnitude: Vec<f64> = s.iter().map(|v| v.magnitude()).collect();
        let f0 = AUDIO_SAMPLING_RATE_HZ as f64 / spectrum_length as f64;
        let first_sample = (TL_FORMANTS_LOWEST_HZ / f0) as usize;
        let last_sample = (TL_FORMANTS_HIGHEST_HZ / f0) as usize;
        let peaks = read_peaks(&magnitude, f0, first_sample, last_sample, max_formants);
        let mut out = Formants { frequencies_hz: peaks.iter().map(|p| p.frequency_hz).collect(), bandwidths_hz: peaks.iter().map(|p| p.bandwidth_hz).collect(), ..Formants::default() };
        let peaking = peaks.iter().take(TL_CLOSURE_FORMANTS).filter(|p| p.amplitude >= TL_CLOSURE_LEAST_PEAK && p.frequency_hz < TL_CLOSURE_BELOW_HZ).count();
        out.closure = peaking < TL_CLOSURE_FEWEST;
        let old_glottal_area0 = self.tube.section[tube::LOWER_GLOTTIS_SECTION].area_cm2;
        let old_glottal_area1 = self.tube.section[tube::LOWER_GLOTTIS_SECTION + 1].area_cm2;
        self.tube.section[tube::LOWER_GLOTTIS_SECTION].area_cm2 = TL_FRICATIVE_GLOTTIS_CM2;
        self.tube.section[tube::LOWER_GLOTTIS_SECTION + 1].area_cm2 = TL_FRICATIVE_GLOTTIS_CM2;
        let mean_flow = self.mean_flow(TL_FRICATIVE_PRESSURE_DPA);
        let mut a_c = self.tube.section[self.most_constricted_section()].area_cm2;
        if a_c < TL_LEAST_AREA_CM2 {
            a_c = TL_LEAST_AREA_CM2;
        }
        let diameter = 2.0 * (a_c / PI).sqrt();
        let velocity = mean_flow / a_c;
        let re = velocity * diameter * AMBIENT_DENSITY_CGS / AIR_VISCOSITY_CGS;
        out.friction_noise = re * re - TL_FRICTION_CRITICAL_REYNOLDS * TL_FRICTION_CRITICAL_REYNOLDS > TL_FRICTION_THRESHOLD;
        self.tube.section[tube::LOWER_GLOTTIS_SECTION].area_cm2 = old_glottal_area0;
        self.tube.section[tube::UPPER_GLOTTIS_SECTION].area_cm2 = old_glottal_area1;
        out.nasal = self.tube.section[tube::FIRST_NOSE_SECTION].area_cm2 > TL_NASAL_PORT_CM2;
        out
    }

    /// getCircumference: a circle's of the area.
    pub fn circumference(area: f64) -> f64 {
        2.0 * (area * PI).sqrt()
    }

    /**
        prepareCalculations: at every line of the grid, the radiation's impedances and characteristic, and each branch's
        products of its sections' matrices -- the fossa's, beside the pharynx; the airways', the glottis's and the
        pharynx's, the fossa coupled where the C++ couples it; the mouth's; the nose's, each sinus coupled at its section --
        with Sondhi's inner length corrections between sections where asked. (The C++ reckons the mean flow here too, and
        uses it nowhere.) */
    /*
        (the piriform fossa's input impedance)

        (the airways, the glottis and the pharynx)

        (the mouth)

        (the nose, its sinuses coupled) */
    fn prepare_calculations(&mut self) {
        self.prev_options = self.options;
        self.prev_tube = self.tube.clone();
        self.reset_calculations = false;
        if self.num_freq > TL_MOST_LINES {
            self.num_freq = TL_MOST_LINES;
        }
        for i in 0..self.num_freq {
            let omega = 2.0 * PI * self.f0 * i as f64;
            self.discrete_omega[i] = omega;
            self.mouth_radiation_impedance[i] = self.radiation_impedance(omega, self.tube.section[tube::LAST_MOUTH_SECTION].area_cm2);
            self.nose_radiation_impedance[i] = self.radiation_impedance(omega, self.tube.section[tube::LAST_NOSE_SECTION].area_cm2);
            self.lung_termination_impedance[i] = ComplexValue::ZERO;
            self.radiation_characteristic[i] = Self::radiation_characteristic_at(omega);
        }
        let at = |section: usize, line: usize| section * TL_MOST_LINES + line;
        let pockets = self.tube.fossae().ducts();
        for i in 0..self.num_freq {
            let omega = self.discrete_omega[i];
            let mut beside = Vec::with_capacity(pockets.len());
            for pocket in &pockets {
                let mut k = Matrix2x2::UNIT;
                for s in pocket.clone() {
                    k *= self.section_matrix(omega, s);
                    self.matrix_product[at(s, i)] = k;
                }
                beside.push(1.0 / (k.a / k.c));
            }
            let mut k = Matrix2x2::UNIT;
            for s in tube::FIRST_TRACHEA_SECTION..=tube::LAST_PHARYNX_SECTION {
                if s > tube::FIRST_PHARYNX_SECTION && s <= tube::LAST_MOUTH_SECTION && self.options.inner_length_corrections {
                    let mut m = Matrix2x2::UNIT;
                    m.b = self.junction_impedance(omega, self.tube.section[s - 1].area_cm2, self.tube.section[s].area_cm2);
                    k *= m;
                }
                k *= self.section_matrix(omega, s);
                self.matrix_product[at(s, i)] = k;
                if s == tube::FIRST_PHARYNX_SECTION + tube::FOSSA_COUPLING_SECTION && self.options.piriform_fossa {
                    for &admittance in &beside {
                        let mut m = Matrix2x2::UNIT;
                        m.c = admittance;
                        k *= m;
                    }
                }
            }
            k = Matrix2x2::UNIT;
            for s in tube::FIRST_MOUTH_SECTION..=tube::LAST_MOUTH_SECTION {
                if s > tube::FIRST_PHARYNX_SECTION && s <= tube::LAST_MOUTH_SECTION && self.options.inner_length_corrections {
                    let mut m = Matrix2x2::UNIT;
                    m.b = self.junction_impedance(omega, self.tube.section[s - 1].area_cm2, self.tube.section[s].area_cm2);
                    k *= m;
                }
                k *= self.section_matrix(omega, s);
                self.matrix_product[at(s, i)] = k;
            }
            k = Matrix2x2::UNIT;
            for s in tube::FIRST_NOSE_SECTION..=tube::LAST_NOSE_SECTION {
                k *= self.section_matrix(omega, s);
                self.matrix_product[at(s, i)] = k;
                if self.options.paranasal_sinuses {
                    for (m, &coupling) in tube::SINUS_COUPLING_SECTION.iter().enumerate() {
                        if s == tube::FIRST_NOSE_SECTION + coupling {
                            let mut sinus = self.section_matrix(omega, tube::FIRST_SINUS_SECTION + m);
                            let input_impedance = sinus.a / sinus.c;
                            sinus = Matrix2x2::UNIT;
                            sinus.c = 1.0 / input_impedance;
                            k *= sinus;
                        }
                    }
                }
            }
        }
    }

    /// getRadiationCharacteristic: the pressure at the microphone over the flow radiated, a point source's.
    fn radiation_characteristic_at(omega: f64) -> ComplexValue {
        let h = ComplexValue::new(0.0, (AMBIENT_DENSITY_CGS * omega) / (4.0 * PI * TL_MICROPHONE_CM));
        let angle = (omega * TL_MICROPHONE_CM) / SOUND_VELOCITY_CGS;
        let (re, im) = (angle.cos(), -angle.sin());
        h * ComplexValue::new(re, im)
    }

    /**
        getRadiationImpedance: the radiating end's, by the option asked. The coefficients are the pistons' own: a
        piston's end correction 8/(3 pi) of its radius, its resistance 128/(9 pi^2) of rho c over its area. */
    fn radiation_impedance(&self, mut omega: f64, mut radiation_area_cm2: f64) -> ComplexValue {
        let mut radiation_impedance = ComplexValue::ZERO;
        if omega < TL_LEAST_OMEGA_RAD_S {
            omega = TL_LEAST_OMEGA_RAD_S;
        }
        if radiation_area_cm2 < TL_LEAST_AREA_CM2 {
            radiation_area_cm2 = TL_LEAST_AREA_CM2;
        }
        match self.options.radiation {
            RadiationType::PistonInWall => {
                let a = (radiation_area_cm2 / PI).sqrt();
                let k = omega / SOUND_VELOCITY_CGS;
                let ka = k * a;
                let analog_impedance = (AMBIENT_DENSITY_CGS * SOUND_VELOCITY_CGS) / radiation_area_cm2;
                radiation_impedance = analog_impedance * ComplexValue::new(0.5 * ka * ka, (8.0 * ka) / (3.0 * PI));
            }
            RadiationType::PistonInSphere => {
                let freq = omega / (2.0 * PI);
                let k = if freq < TL_SPHERE_KNEE_HZ { (TL_SPHERE_RISE * freq) / TL_SPHERE_KNEE_HZ + 1.0 } else { TL_SPHERE_MOST };
                let r0 = (AMBIENT_DENSITY_CGS * omega * omega * k) / (4.0 * PI * SOUND_VELOCITY_CGS);
                let l0 = (8.0 * AMBIENT_DENSITY_CGS) / (3.0 * PI * (PI * radiation_area_cm2).sqrt());
                radiation_impedance = ComplexValue::new(r0, omega * l0);
            }
            RadiationType::Parallel => {
                let z1 = ComplexValue::new((128.0 * AMBIENT_DENSITY_CGS * SOUND_VELOCITY_CGS) / (9.0 * PI * PI * radiation_area_cm2), 0.0);
                let z2 = ComplexValue::new(0.0, (omega * 8.0 * AMBIENT_DENSITY_CGS) / (3.0 * PI * (PI * radiation_area_cm2).sqrt()));
                radiation_impedance = (z1 * z2) / (z1 + z2);
            }
            RadiationType::NoRadiation => {}
        }
        radiation_impedance
    }

    /**
        getLumpedSectionImpedances: a section's T-network, half its inertance and losses in each series arm (Za), its
        compliance and, where asked, its walls in the shunt (Zb); its losses the greater of the flow's and the sound's
        resistance where the flow's are asked, the sound's alone otherwise. */
    /*
        (the resistance per length times half the length)

        (from admittance to impedance) */
    fn lumped_section_impedances(&self, mut omega: f64, ts: &Section) -> (ComplexValue, ComplexValue) {
        if omega < TL_LEAST_OMEGA_RAD_S {
            omega = TL_LEAST_OMEGA_RAD_S;
        }
        let mut area = ts.area_cm2;
        if area < TL_LEAST_AREA_CM2 {
            area = TL_LEAST_AREA_CM2;
        }
        let circ = Self::circumference(area);
        let length = ts.length_cm;
        let ls = LS_FACTOR * (0.5 * length) / area;
        let cp = cp_factor() * length * area;
        let dc_resistance = DC_R0 * (REF_AREA_CM2 / area).powf(DC_EXPONENT);
        let ac_resistance = AC_R0 * (REF_AREA_CM2 / area).powf(AC_EXPONENT) * AC_FREQUENCY_HZ.sqrt();
        let mut rs = ac_resistance;
        if dc_resistance > ac_resistance && self.options.viscous_loss_for_flow {
            rs = dc_resistance;
        }
        rs *= 0.5 * length;
        let za = ComplexValue::new(rs, omega * ls);
        let mut zb = ComplexValue::new(0.0, omega * cp);
        if self.options.soft_walls {
            zb += 1.0 / (ComplexValue::new(WALL_DAMPING_PER_UNIT_AREA_CGS, omega * WALL_MASS_PER_UNIT_AREA_CGS - WALL_STIFFNESS_PER_UNIT_AREA_CGS / omega) / (length * circ));
        }
        zb = 1.0 / zb;
        (za, zb)
    }

    /**
        getSectionMatrix: a section's two-port -- a sinus as a Helmholtz resonator, its neck's losses damped as 2.4's
        time-domain model damps them; any other section of lumped elements, or, where asked, the lossy line's own wave. */
    /*
        (1 over the sum of the conductances)

        (per length)

        (the impedance in series and the admittance in shunt, per length) */
    fn section_matrix(&self, mut omega: f64, section: usize) -> Matrix2x2 {
        let ts = &self.tube.section[section];
        let mut m = Matrix2x2::default();
        if omega < TL_LEAST_OMEGA_RAD_S {
            omega = TL_LEAST_OMEGA_RAD_S;
        }
        let mut area = ts.area_cm2;
        if area < TL_LEAST_AREA_CM2 {
            area = TL_LEAST_AREA_CM2;
        }
        let circ = Self::circumference(area);
        let length = ts.length_cm;
        if (tube::FIRST_SINUS_SECTION..=tube::LAST_SINUS_SECTION).contains(&section) {
            let inner_surface = 4.0 * PI * ((3.0 * ts.volume_cm3) / (4.0 * PI)).powf(2.0 / 3.0);
            let rs = TL_SINUS_DAMPING * (8.0 * AIR_VISCOSITY_CGS * PI * length) / (area * area);
            let ls = LS_FACTOR * length / area;
            let cp = cp_factor() * ts.volume_cm3;
            let gp = inner_surface / TL_SINUS_SURFACE_PER_CONDUCTANCE;
            let za = ComplexValue::new(rs, omega * ls);
            let zb = 1.0 / ComplexValue::new(gp, omega * cp);
            m.d = ComplexValue::new(-1.0, 0.0);
            m.b = -zb;
            m.c = 1.0 / zb;
            m.a = 1.0 + za / zb;
        } else if self.options.lumped_elements {
            let (za, zb) = self.lumped_section_impedances(omega, ts);
            m.a = 1.0 + (za / zb);
            m.d = m.a;
            m.b = (za * za) / zb + 2.0 * za;
            m.c = 1.0 / zb;
        } else {
            let ls = LS_FACTOR / area;
            let cp = cp_factor() * area;
            let dc_resistance = DC_R0 * (REF_AREA_CM2 / area).powf(DC_EXPONENT);
            let ac_resistance = AC_R0 * (REF_AREA_CM2 / area).powf(AC_EXPONENT) * AC_FREQUENCY_HZ.sqrt();
            let mut rs = ac_resistance;
            if dc_resistance > ac_resistance && self.options.viscous_loss_for_flow {
                rs = dc_resistance;
            }
            let z = ComplexValue::new(rs, omega * ls);
            let mut y = ComplexValue::new(0.0, omega * cp);
            if self.options.soft_walls {
                y += 1.0 / (ComplexValue::new(WALL_DAMPING_PER_UNIT_AREA_CGS, omega * WALL_MASS_PER_UNIT_AREA_CGS - WALL_STIFFNESS_PER_UNIT_AREA_CGS / omega) / circ);
            }
            let z0 = (z / y).sqrt();
            let gamma = (z * y).sqrt();
            m.a = (length * gamma).cosh();
            m.d = m.a;
            let sinh = (length * gamma).sinh();
            m.b = sinh * z0;
            m.c = sinh / z0;
        }
        m
    }

    /**
        getJunctionImpedance: Sondhi's (1983) inner length correction between two sections, an inertance from the
        narrower's radius and the ratio of the two. */
    // (the radii of the wider and the narrower)
    fn junction_impedance(&self, omega: f64, mut a1_cm2: f64, mut a2_cm2: f64) -> ComplexValue {
        if a1_cm2 < TL_LEAST_AREA_CM2 {
            a1_cm2 = TL_LEAST_AREA_CM2;
        }
        if a2_cm2 < TL_LEAST_AREA_CM2 {
            a2_cm2 = TL_LEAST_AREA_CM2;
        }
        let (a, b) = if a1_cm2 > a2_cm2 { ((a1_cm2 / PI).sqrt(), (a2_cm2 / PI).sqrt()) } else { ((a2_cm2 / PI).sqrt(), (a1_cm2 / PI).sqrt()) };
        let h = 1.0 - b / a;
        ComplexValue::new(0.0, omega * 8.0 * AMBIENT_DENSITY_CGS * h / (3.0 * PI * PI * b))
    }

    /// The line a getter reads: the first, at no frequency, read at the second.
    fn line(freq_index: usize) -> usize {
        if freq_index == 0 {
            1
        } else {
            freq_index
        }
    }

    /**
        getInputImpedance: looking into the section toward the lips and the nostrils, its branch's load carried back
        through the sections between. */
    fn input_impedance(&self, freq_index: usize, section: i32) -> ComplexValue {
        let f = Self::line(freq_index);
        let mut m = Matrix2x2::default();
        let mut load_impedance = ComplexValue::ZERO;
        if within(section, tube::FIRST_TRACHEA_SECTION, tube::LAST_PHARYNX_SECTION) {
            let nose_input_impedance = self.input_impedance(f, tube::FIRST_NOSE_SECTION as i32);
            let mouth_input_impedance = self.input_impedance(f, tube::FIRST_MOUTH_SECTION as i32);
            load_impedance = (nose_input_impedance * mouth_input_impedance) / (nose_input_impedance + mouth_input_impedance);
            m = Matrix2x2::UNIT;
            if section > tube::FIRST_TRACHEA_SECTION as i32 {
                m = self.product(section as usize - 1, f);
                m.invert();
            }
            m *= self.product(tube::LAST_PHARYNX_SECTION, f);
        } else if within(section, tube::FIRST_MOUTH_SECTION, tube::LAST_MOUTH_SECTION) {
            load_impedance = self.mouth_radiation_impedance[f];
            m = Matrix2x2::UNIT;
            if section > tube::FIRST_MOUTH_SECTION as i32 {
                m = self.product(section as usize - 1, f);
                m.invert();
            }
            m *= self.product(tube::LAST_MOUTH_SECTION, f);
        } else if within(section, tube::FIRST_NOSE_SECTION, tube::LAST_NOSE_SECTION) {
            load_impedance = self.nose_radiation_impedance[f];
            m = Matrix2x2::UNIT;
            if section > tube::FIRST_NOSE_SECTION as i32 {
                m = self.product(section as usize - 1, f);
                m.invert();
            }
            m *= self.product(tube::LAST_NOSE_SECTION, f);
        }
        (m.a * load_impedance + m.b) / (m.c * load_impedance + m.d)
    }

    /// getOutputImpedance: looking into the section toward the lungs, the other upper branch coupled at the velum.
    /*
        (the nose's coupling)

        (the mouth's coupling) */
    fn output_impedance(&self, freq_index: usize, section: i32) -> ComplexValue {
        let lung_impedance = self.lung_termination_impedance[freq_index];
        let f = Self::line(freq_index);
        let mut m = Matrix2x2::default();
        if within(section, tube::FIRST_TRACHEA_SECTION, tube::LAST_PHARYNX_SECTION) {
            m = self.product(section as usize, f);
        } else if within(section, tube::FIRST_MOUTH_SECTION, tube::LAST_MOUTH_SECTION) {
            m = self.product(tube::LAST_PHARYNX_SECTION, f);
            let mut k = Matrix2x2::UNIT;
            k.c = 1.0 / self.input_impedance(f, tube::FIRST_NOSE_SECTION as i32);
            m *= k;
            m *= self.product(section as usize, f);
        } else if within(section, tube::FIRST_NOSE_SECTION, tube::LAST_NOSE_SECTION) {
            m = self.product(tube::LAST_PHARYNX_SECTION, f);
            let mut k = Matrix2x2::UNIT;
            k.c = 1.0 / self.input_impedance(f, tube::FIRST_MOUTH_SECTION as i32);
            m *= k;
            m *= self.product(section as usize, f);
        }
        (lung_impedance * m.d + m.b) / (m.a + lung_impedance * m.c)
    }

    /**
        getPressureSourceTF: the flows radiated at the lips and at the nostrils over a pressure put in just before the
        section (PAST_THE_LIPS: after the last oral section). */
    /*
        (looking right, and left)

        (from the section to the pharynx's end)

        (to the lips, the nose coupled)

        (to the nostrils, the mouth coupled)

        (from the section to the lips)

        (from the section back to the velum, the airways coupled there, and through the nose) */
    fn pressure_source_tf(&self, freq_index: usize, section: i32) -> ComplexValue {
        let f = Self::line(freq_index);
        let mut result = ComplexValue::ZERO;
        if within(section, tube::FIRST_TRACHEA_SECTION, tube::LAST_PHARYNX_SECTION) {
            result = ComplexValue::ZERO;
            let input_impedance = self.input_impedance(f, section);
            let output_impedance = if section == tube::FIRST_TRACHEA_SECTION as i32 { self.lung_termination_impedance[f] } else { self.output_impedance(f, section - 1) };
            let factor = 1.0 / (output_impedance + input_impedance);
            let mut m = Matrix2x2::UNIT;
            if section > tube::FIRST_TRACHEA_SECTION as i32 {
                m = self.product(section as usize - 1, f);
            }
            m.invert();
            m *= self.product(tube::LAST_PHARYNX_SECTION, f);
            let pharynx_matrix = m;
            let mut k = pharynx_matrix;
            m = Matrix2x2::UNIT;
            m.c = 1.0 / self.input_impedance(f, tube::FIRST_NOSE_SECTION as i32);
            k *= m;
            k *= self.product(tube::LAST_MOUTH_SECTION, f);
            result += factor / (k.c * self.mouth_radiation_impedance[f] + k.d);
            k = pharynx_matrix;
            m = Matrix2x2::UNIT;
            m.c = 1.0 / self.input_impedance(f, tube::FIRST_MOUTH_SECTION as i32);
            k *= m;
            k *= self.product(tube::LAST_NOSE_SECTION, f);
            result += factor / (k.c * self.nose_radiation_impedance[f] + k.d);
        } else if within(section, tube::FIRST_MOUTH_SECTION, tube::LAST_MOUTH_SECTION) || section == PAST_THE_LIPS {
            result = ComplexValue::ZERO;
            let input_impedance = if section == PAST_THE_LIPS { self.mouth_radiation_impedance[f] } else { self.input_impedance(f, section) };
            let output_impedance = if section == PAST_THE_LIPS {
                self.output_impedance(f, tube::LAST_MOUTH_SECTION as i32)
            } else if section == tube::FIRST_MOUTH_SECTION as i32 {
                let za = self.output_impedance(f, tube::LAST_PHARYNX_SECTION as i32);
                let zb = self.input_impedance(f, tube::FIRST_NOSE_SECTION as i32);
                (za * zb) / (za + zb)
            } else {
                self.output_impedance(f, section - 1)
            };
            let factor = 1.0 / (output_impedance + input_impedance);
            let mut m = if section == PAST_THE_LIPS {
                Matrix2x2::UNIT
            } else if section > tube::FIRST_MOUTH_SECTION as i32 {
                let mut m = self.product(section as usize - 1, f);
                m.invert();
                m *= self.product(tube::LAST_MOUTH_SECTION, f);
                m
            } else {
                self.product(tube::LAST_MOUTH_SECTION, f)
            };
            result += factor / (m.c * self.mouth_radiation_impedance[f] + m.d);
            m = Matrix2x2::UNIT;
            if section == PAST_THE_LIPS {
                m = self.product(tube::LAST_MOUTH_SECTION, f);
            } else if section > tube::FIRST_MOUTH_SECTION as i32 {
                m = self.product(section as usize - 1, f);
            }
            m.invert();
            let mut k = Matrix2x2::UNIT;
            k.c = 1.0 / self.output_impedance(f, tube::LAST_PHARYNX_SECTION as i32);
            m *= k;
            m *= self.product(tube::LAST_NOSE_SECTION, f);
            result += factor / (m.c * self.nose_radiation_impedance[f] + m.d);
        }
        result
    }

    /**
        getFlowSourceTF: the flows radiated at the lips and at the nostrils over a flow put into the middle of the
        section, its own T-network's shunt the source's impedance; from the nose's first section, the nose alone as if
        closed behind. */
    /*
        (looking right, and left)

        (the section's own arms in series either side, its shunt the source's)

        (from the section to the pharynx's end)

        (to the lips, the nose coupled)

        (to the nostrils, the mouth coupled)

        (from the section to the lips)

        (from the section back to the velum, the airways coupled there, and through the nose) */
    fn flow_source_tf(&self, freq_index: usize, section: i32) -> ComplexValue {
        let f = Self::line(freq_index);
        if section == tube::FIRST_NOSE_SECTION as i32 {
            let k = self.product(tube::LAST_NOSE_SECTION, f);
            return 1.0 / (k.c * self.nose_radiation_impedance[f] + k.d);
        }
        let mut result = ComplexValue::ZERO;
        if within(section, tube::FIRST_TRACHEA_SECTION, tube::LAST_PHARYNX_SECTION) {
            result = ComplexValue::ZERO;
            let mut input_impedance = if section == tube::LAST_PHARYNX_SECTION as i32 {
                let za = self.input_impedance(f, tube::FIRST_MOUTH_SECTION as i32);
                let zb = self.input_impedance(f, tube::FIRST_NOSE_SECTION as i32);
                (za * zb) / (za + zb)
            } else {
                self.input_impedance(f, section + 1)
            };
            let mut output_impedance = if section == tube::FIRST_TRACHEA_SECTION as i32 { self.lung_termination_impedance[f] } else { self.output_impedance(f, section - 1) };
            let (za, zb) = self.lumped_section_impedances(self.discrete_omega[f], &self.tube.section[section as usize]);
            input_impedance += za;
            output_impedance += za;
            let source_impedance = zb;
            let mut factor = (source_impedance * output_impedance) / (source_impedance + output_impedance);
            factor = factor / (input_impedance + factor);
            let mut m = self.product(section as usize, f);
            m.invert();
            m *= self.product(tube::LAST_PHARYNX_SECTION, f);
            let mut pharynx_matrix = Matrix2x2::UNIT;
            pharynx_matrix.b = za;
            pharynx_matrix *= m;
            let mut k = pharynx_matrix;
            m = Matrix2x2::UNIT;
            m.c = 1.0 / self.input_impedance(f, tube::FIRST_NOSE_SECTION as i32);
            k *= m;
            k *= self.product(tube::LAST_MOUTH_SECTION, f);
            result += factor / (k.c * self.mouth_radiation_impedance[f] + k.d);
            k = pharynx_matrix;
            m = Matrix2x2::UNIT;
            m.c = 1.0 / self.input_impedance(f, tube::FIRST_MOUTH_SECTION as i32);
            k *= m;
            k *= self.product(tube::LAST_NOSE_SECTION, f);
            result += factor / (k.c * self.nose_radiation_impedance[f] + k.d);
        } else if within(section, tube::FIRST_MOUTH_SECTION, tube::LAST_MOUTH_SECTION) {
            result = ComplexValue::ZERO;
            let mut input_impedance = if section == tube::LAST_MOUTH_SECTION as i32 { self.mouth_radiation_impedance[f] } else { self.input_impedance(f, section + 1) };
            let mut output_impedance = if section == tube::FIRST_MOUTH_SECTION as i32 {
                let za = self.output_impedance(f, tube::LAST_PHARYNX_SECTION as i32);
                let zb = self.input_impedance(f, tube::FIRST_NOSE_SECTION as i32);
                (za * zb) / (za + zb)
            } else {
                self.output_impedance(f, section - 1)
            };
            let (za, zb) = self.lumped_section_impedances(self.discrete_omega[f], &self.tube.section[section as usize]);
            input_impedance += za;
            output_impedance += za;
            let source_impedance = zb;
            let mut factor = (source_impedance * output_impedance) / (source_impedance + output_impedance);
            factor = factor / (input_impedance + factor);
            let mut m = self.product(section as usize, f);
            m.invert();
            m *= self.product(tube::LAST_MOUTH_SECTION, f);
            let mut k = Matrix2x2::UNIT;
            k.b = za;
            k *= m;
            result += factor / (k.c * self.mouth_radiation_impedance[f] + k.d);
            m = self.product(section as usize, f);
            m.invert();
            k = Matrix2x2::UNIT;
            k.c = 1.0 / self.output_impedance(f, tube::LAST_PHARYNX_SECTION as i32);
            m *= k;
            m *= self.product(tube::LAST_NOSE_SECTION, f);
            k = Matrix2x2::UNIT;
            k.b = za;
            k *= m;
            result += factor / (k.c * self.nose_radiation_impedance[f] + k.d);
        }
        result
    }
}
