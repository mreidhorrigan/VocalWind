/*
    VocalTractLab 2.4's synthesizer, its frequency side (Synthesizer.cpp: calcSubglottalImpedance,
    calcSupraglottalImpedance, calcTransferFunction, gesturalScoreToTransferFunctions), as synth.rs is its time side: the
    impedance the closed glottis sees below it and above it and the tract's transfer from it to the flows radiated, each
    read in time on the acoustics (TdsModel) -- the acoustics at rest, the glottis's two sections at the least area, a
    flow put in for one sample, 32,768 samples read and transformed -- and a gestural score's transfers, one a
    millisecond, reckoned in frequency (TlModel) and written as 2.4 writes them. Ported value for value
    (research/VOCALTRACTLAB_PORT_LEDGER.md, row 2; test/audio/vocaltract.test.mjs, the synthesizer's frequency side). */
use super::gestural::{params_at, GesturalScore};
use super::glottis::Glottis2025;
use super::tds::{Radiated, TdsModel};
use super::tl_model::{complex_fft, ComplexValue, SpectrumType, TlModel};
use super::tract::VocalTract;
use super::tube::{Tube, FIRST_PHARYNX_SECTION, LAST_TRACHEA_SECTION};
use std::io::{self, Write};

include!(concat!(env!("OUT_DIR"), "/tract-v24-synth-frequency.rs"));

/// An impulse response, sample by sample, and its spectrum scaled (the C++'s `impulseResponse` and `spectrum`).
pub struct Response {
    pub impulse: Vec<f64>,
    pub spectrum: Vec<ComplexValue>,
}

/**
    Each of the three: the acoustics at rest, their own tube taken back with its glottis closed, `pulse_cm3_s` put in at
    `section` for the first sample, `read` after each step (from the acoustics, or the flows the step radiated), the
    samples transformed (normalized) and the spectrum scaled. */
fn respond(tds: &mut TdsModel, section: usize, pulse_cm3_s: f64, read: impl Fn(&TdsModel, Radiated) -> f64, scale: f64) -> Response {
    tds.reset_motion();
    let mut tube = Tube::new();
    tds.get_tube(&mut tube);
    tube.reset_glottis_sections(0.0);
    tds.set_tube(&tube, false);
    let mut impulse = vec![0.0; SYNTH_IMPULSE_RESPONSE_LENGTH];
    for (i, sample) in impulse.iter_mut().enumerate() {
        let flow_source_cm3_s = if i == 0 { pulse_cm3_s } else { 0.0 };
        tds.set_flow_source(flow_source_cm3_s, section as i32);
        tds.set_pressure_source(0.0, -1);
        let radiated = tds.proceed_time_step();
        *sample = read(tds, radiated);
    }
    let mut spectrum: Vec<ComplexValue> = impulse.iter().map(|&x| ComplexValue::new(x, 0.0)).collect();
    complex_fft(&mut spectrum, SYNTH_IMPULSE_RESPONSE_EXPONENT as u32, true);
    for v in spectrum.iter_mut() {
        v.re *= scale;
        v.im *= scale;
    }
    Response { impulse, spectrum }
}

/// calcSubglottalImpedance: a flow put upward into the trachea's last section, the pressure read there.
pub fn subglottal_impedance(tds: &mut TdsModel) -> Response {
    respond(tds, LAST_TRACHEA_SECTION, -SYNTH_FLOW_PULSE_CM3_S, |t, _| t.section_pressure(LAST_TRACHEA_SECTION), SYNTH_IMPEDANCE_SCALE)
}

/// calcSupraglottalImpedance: a flow put downward into the pharynx's first section, the pressure read there.
pub fn supraglottal_impedance(tds: &mut TdsModel) -> Response {
    respond(tds, FIRST_PHARYNX_SECTION, SYNTH_FLOW_PULSE_CM3_S, |t, _| t.section_pressure(FIRST_PHARYNX_SECTION), SYNTH_IMPEDANCE_SCALE)
}

/**
    calcTransferFunction: a flow put downward into the pharynx's first section, the flows radiated read -- the mouth's,
    the nostrils' and the skin's together. */
pub fn transfer_function(tds: &mut TdsModel) -> Response {
    respond(tds, FIRST_PHARYNX_SECTION, SYNTH_FLOW_PULSE_CM3_S, |_, radiated| radiated.total, SYNTH_TRANSFER_SCALE)
}

/**
    gesturalScoreToTransferFunctions: the score's transfer from a flow into the pharynx's first section to the flows
    radiated, the glottis closed, every millisecond of it -- its curves read there, the tract laid, its tube given to
    `model` -- each 8,192 lines over 48 kHz written as 2.4 writes it, its magnitudes on one line and its phases (rad)
    on the next, five significant digits each, after 2.4's own header. The tract and `model`'s tube left as found, as
    2.4 leaves them (its parameters laid again). 2.4's dots of progress are not written. */
pub fn gestural_score_to_transfer_functions(score: &GesturalScore, vt: &mut VocalTract, glottis: &Glottis2025, model: &mut TlModel, out: &mut impl Write) -> io::Result<()> {
    let frames = (score.duration_s() * SYNTH_TRANSFERS_RATE_HZ as f64) as i64;
    let old: Vec<f64> = vt.param.iter().map(|p| p.x).collect();
    let curves = score.curves(vt, glottis);
    writeln!(
        out,
        "# This file contains {frames} volume velocity transfer functions between the glottis and the lips for the closed-glottis condition obtained from a gestural score. There is one transfer function for every millisecond of the gestural score. Each transfer function has 8192 samples that represent the frequencies from 0 to 48000 Hz. The samples 0 ... 4095 (= 0 ... 24000 Hz) represent the positive frequencies, and the remaining samples the negative frequencies (mirror image of the positive frequency part). The frequency resolution of the transfer functions is hence 48000/8192 = 5.86 Hz. There are two text lines per transfer function: The first line contains the magnitude samples and the second line contains the phase samples in rad."
    )?;
    let mut line = String::new();
    for frame in 0..frames.max(0) {
        let time_s = frame as f64 / SYNTH_TRANSFERS_RATE_HZ as f64;
        let (tract, _) = params_at(&curves, time_s);
        vt.calculate(&tract);
        model.tube.set_from_tract(&vt.tube());
        model.tube.reset_glottis_sections(0.0);
        let s = model.spectrum(SpectrumType::FlowSourceTf, SYNTH_TRANSFERS_LINES, FIRST_PHARYNX_SECTION as i32);
        for part in [ComplexValue::magnitude as fn(ComplexValue) -> f64, |v: ComplexValue| v.im.atan2(v.re)] {
            line.clear();
            for v in &s {
                line.push_str(&format_g(part(*v), SYNTH_TRANSFERS_DIGITS));
                line.push(' ');
            }
            writeln!(out, "{line}")?;
        }
    }
    vt.calculate(&old);
    model.tube.set_from_tract(&vt.tube());
    model.tube.reset_glottis_sections(0.0);
    Ok(())
}

/**
    A number as C's printf writes it under %.{digits}g, as a C++ stream writes a double at setprecision(digits): that
    many significant digits, in fixed notation where the exponent, once rounded, is from -4 to below their count, else
    in scientific with at least two of the exponent's; the zeros that end a fraction dropped, and its point with them. */
pub fn format_g(x: f64, digits: usize) -> String {
    const LEAST_FIXED_EXPONENT: i32 = -4;
    if x.is_nan() {
        return if x.is_sign_negative() { "-nan" } else { "nan" }.to_string();
    }
    if x.is_infinite() {
        return if x < 0.0 { "-inf" } else { "inf" }.to_string();
    }
    let digits = digits.max(1);
    let scientific = format!("{:.*e}", digits - 1, x);
    let (mantissa, exponent) = scientific.split_once('e').expect("an exponent");
    let exponent: i32 = exponent.parse().expect("a whole exponent");
    let trimmed = |s: &str| if s.contains('.') { s.trim_end_matches('0').trim_end_matches('.').to_string() } else { s.to_string() };
    if exponent < LEAST_FIXED_EXPONENT || exponent >= digits as i32 {
        format!("{}e{}{:02}", trimmed(mantissa), if exponent < 0 { '-' } else { '+' }, exponent.abs())
    } else {
        trimmed(&format!("{:.*}", (digits as i32 - 1 - exponent) as usize, x))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// %g's cases, as this machine's printf writes them at five digits.
    #[test]
    fn numbers_written_as_printf_writes_them() {
        for (x, said) in [
            (0.0, "0"),
            (-0.0, "-0"),
            (1.0, "1"),
            (3.141592653589793, "3.1416"),
            (-1.5707963267948966, "-1.5708"),
            (12345.6, "12346"),
            (99999.5, "1e+05"),
            (123456.0, "1.2346e+05"),
            (0.0001, "0.0001"),
            (0.000099999, "9.9999e-05"),
            (1e-9, "1e-09"),
            (0.00123456, "0.0012346"),
            (9.99996, "10"),
            (2.5e-300, "2.5e-300"),
        ] {
            assert_eq!(format_g(x, 5), said, "{x:e}");
        }
    }
}
