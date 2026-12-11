/*
    The parity check's port side for VocalTractLab 2.4's tract in frequency (src/v24/tl_model.rs): what
    reference/v24_tl_model_parity.cpp writes -- complex quotients and products; on four tubes under eleven sets of
    options the impedances, the sources' transfers and the radiation's characteristic; under 2.4's own a long spectrum,
    an impulse response, the formants, the mean flow and the narrowest section; the window -- made by the port, in the
    same order, every value held to the C++'s bit for bit.
      cargo run --release --example v24_tl_model_parity -- JD2.speaker values.f64 */
use musebots_vocaltract::v24::tl_model::{ComplexValue, Options, RadiationType, SpectrumType, TlModel, PAST_THE_LIPS};
use musebots_vocaltract::v24::tract::{VocalTract, NUM_PARAMS, VO};
use musebots_vocaltract::v24::tube::{self, Tube};
use musebots_vocaltract::xml;

/**
    The harness's own, as reference/v24_tl_model_parity.cpp has them: its stream of operands (a linear congruential
    generator's, its high bits taken: a 53-bit mantissa from 27 bits of one draw and 26 of the next, so that a product
    of two rounds and a fused product shows; its power of two, from -30 to 9, from a third), how many pairs it draws,
    the shapes and their velum (-1: the shape's own), the lines of a spectrum, the long spectrum's, the impulse
    response's length, the formants asked, the mean flow's pressure, the window's length. */
const SEED: u32 = 20261122;
const LCG_MULTIPLIER: u32 = 1103515245;
const LCG_INCREMENT: u32 = 12345;
const HIGH_SHIFT: u32 = 5;
const LOW_SHIFT: u32 = 6;
const LOW_BITS: i32 = 26;
const MANTISSA_BITS: i32 = 52;
const EXPONENT_SHIFT: u32 = 16;
const EXPONENTS: u32 = 40;
const LEAST_EXPONENT: i32 = -30;
const PAIRS: usize = 1000;
const SHAPES: [(&str, f64); 3] = [("a", -1.0), ("i", -1.0), ("u", 0.5)];
const LINES: usize = 512;
const LONG: usize = 32768;
const RESPONSE_EXPONENT: u32 = 10;
const MAX_FORMANTS: usize = 10;
const MEAN_FLOW_DPA: f64 = 8000.0;
const WINDOW: usize = 64;
/**
    Sections within the branches it asks at: the pharynx's eleventh, the one past the fossa's coupling, the mouth's
    seventeenth, the nose's tenth. */
const WITHIN_PHARYNX: usize = 10;
const PAST_THE_FOSSA: usize = 5;
const WITHIN_MOUTH: usize = 16;
const WITHIN_NOSE: usize = 9;

/// The C++'s values, read in order, and how many of the port's are the same to the bit; the first that is not.
struct Check {
    reference: Vec<f64>,
    at: usize,
    same: usize,
    first: Option<(String, f64, f64)>,
}

impl Check {
    fn put(&mut self, ours: f64, what: impl Fn() -> String) {
        let theirs = self.reference[self.at];
        if ours.to_bits() == theirs.to_bits() {
            self.same += 1;
        } else if self.first.is_none() {
            self.first = Some((what(), ours, theirs));
        }
        self.at += 1;
    }

    fn spectrum(&mut self, s: &[ComplexValue], what: &dyn Fn() -> String) {
        for (i, v) in s.iter().enumerate() {
            self.put(v.re, || format!("{}, line {i}, real", what()));
            self.put(v.im, || format!("{}, line {i}, imaginary", what()));
        }
    }
}

fn variants() -> Vec<(&'static str, Options)> {
    let own = Options::default();
    vec![
        ("2.4's own options", own),
        ("no radiation", Options { radiation: RadiationType::NoRadiation, ..own }),
        ("a piston in a sphere", Options { radiation: RadiationType::PistonInSphere, ..own }),
        ("a piston in a wall", Options { radiation: RadiationType::PistonInWall, ..own }),
        ("lines, not lumped", Options { lumped_elements: false, ..own }),
        ("inner length corrections", Options { inner_length_corrections: true, ..own }),
        ("hard walls", Options { soft_walls: false, ..own }),
        ("no viscous loss for flow", Options { viscous_loss_for_flow: false, ..own }),
        ("no sinuses", Options { paranasal_sinuses: false, ..own }),
        ("no fossa", Options { piriform_fossa: false, ..own }),
        ("lines, hard walls, no viscous loss", Options { lumped_elements: false, soft_walls: false, viscous_loss_for_flow: false, ..own }),
    ]
}

fn asks() -> Vec<(SpectrumType, i32)> {
    use SpectrumType::*;
    let at = |s: usize| s as i32;
    vec![
        (InputImpedance, at(tube::FIRST_TRACHEA_SECTION)),
        (InputImpedance, at(tube::FIRST_PHARYNX_SECTION)),
        (InputImpedance, at(tube::FIRST_PHARYNX_SECTION + WITHIN_PHARYNX)),
        (InputImpedance, at(tube::FIRST_MOUTH_SECTION)),
        (InputImpedance, at(tube::FIRST_MOUTH_SECTION + WITHIN_MOUTH)),
        (InputImpedance, at(tube::LAST_MOUTH_SECTION)),
        (InputImpedance, at(tube::FIRST_NOSE_SECTION)),
        (InputImpedance, at(tube::FIRST_NOSE_SECTION + WITHIN_NOSE)),
        (OutputImpedance, at(tube::FIRST_TRACHEA_SECTION)),
        (OutputImpedance, at(tube::LAST_PHARYNX_SECTION)),
        (OutputImpedance, at(tube::FIRST_MOUTH_SECTION + WITHIN_MOUTH)),
        (OutputImpedance, at(tube::LAST_MOUTH_SECTION)),
        (OutputImpedance, at(tube::FIRST_NOSE_SECTION + WITHIN_NOSE)),
        (OutputImpedance, at(tube::LAST_NOSE_SECTION)),
        (FlowSourceTf, at(tube::FIRST_TRACHEA_SECTION)),
        (FlowSourceTf, at(tube::FIRST_PHARYNX_SECTION)),
        (FlowSourceTf, at(tube::LAST_PHARYNX_SECTION)),
        (FlowSourceTf, at(tube::FIRST_MOUTH_SECTION)),
        (FlowSourceTf, at(tube::FIRST_MOUTH_SECTION + WITHIN_MOUTH)),
        (FlowSourceTf, at(tube::LAST_MOUTH_SECTION)),
        (FlowSourceTf, at(tube::FIRST_NOSE_SECTION)),
        (PressureSourceTf, at(tube::FIRST_TRACHEA_SECTION)),
        (PressureSourceTf, at(tube::FIRST_PHARYNX_SECTION + PAST_THE_FOSSA)),
        (PressureSourceTf, at(tube::FIRST_MOUTH_SECTION)),
        (PressureSourceTf, at(tube::FIRST_MOUTH_SECTION + WITHIN_MOUTH)),
        (PressureSourceTf, PAST_THE_LIPS),
        (RadiationCharacteristic, 0),
    ]
}

// (a power of two from its bits: exact, as ldexp is)
fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    assert!(args.len() == 2, "usage: v24_tl_model_parity speaker values.f64");
    let root = xml::parse(&std::fs::read_to_string(&args[0]).expect("speaker")).expect("a speaker file");
    let mut vt = VocalTract::from_xml(root.child("vocal_tract_model").expect("vocal tract")).expect("anatomy");
    let reference: Vec<f64> = std::fs::read(&args[1]).expect("the C++'s values").chunks_exact(8).map(|b| f64::from_le_bytes(b.try_into().unwrap())).collect();
    let mut check = Check { reference, at: 0, same: 0, first: None };

    let mut seed = SEED;
    let mut draw = || {
        seed = seed.wrapping_mul(LCG_MULTIPLIER).wrapping_add(LCG_INCREMENT);
        seed
    };
    let two_to = |n: i32| f64::from_bits(((1023 + n) as u64) << 52);
    let mut operand = || {
        let high = draw() >> HIGH_SHIFT;
        let low = draw() >> LOW_SHIFT;
        let exponent = ((draw() >> EXPONENT_SHIFT) % EXPONENTS) as i32 + LEAST_EXPONENT;
        let mantissa = high as f64 * two_to(LOW_BITS) + low as f64 - two_to(MANTISSA_BITS);
        mantissa * two_to(exponent - MANTISSA_BITS)
    };
    for k in 0..PAIRS {
        let a = operand();
        let b = operand();
        let c = operand();
        let d = operand();
        let (z, w) = (ComplexValue::new(a, b), ComplexValue::new(c, d));
        let (q, p) = (z / w, z * w);
        check.put(q.re, || format!("pair {k}'s quotient, real ({a:e}, {b:e}) / ({c:e}, {d:e})"));
        check.put(q.im, || format!("pair {k}'s quotient, imaginary ({a:e}, {b:e}) / ({c:e}, {d:e})"));
        check.put(p.re, || format!("pair {k}'s product, real"));
        check.put(p.im, || format!("pair {k}'s product, imaginary"));
    }

    let mut tubes: Vec<(String, Tube)> = Vec::new();
    for (shape, velum) in SHAPES {
        let mut p: [f64; NUM_PARAMS] = vt.shape(shape).expect("a shape");
        if velum > -1.0 {
            p[VO] = velum;
        }
        vt.calculate(&p);
        let mut t = Tube::new();
        t.set_from_tract(&vt.tube());
        t.reset_glottis_sections(0.0);
        tubes.push((format!("/{shape}/"), t));
    }
    tubes.push(("the still tube".to_string(), Tube::new()));

    let (variants, asks) = (variants(), asks());
    for (name, t) in &tubes {
        for (variant, options) in &variants {
            let mut model = TlModel::new();
            model.tube = t.clone();
            model.options = *options;
            for &(kind, section) in &asks {
                let s = model.spectrum(kind, LINES, section);
                check.spectrum(&s, &|| format!("{name}, {variant}, {kind:?} at section {section}"));
            }
        }
    }

    for (name, t) in &tubes {
        let mut model = TlModel::new();
        model.tube = t.clone();
        let s = model.spectrum(SpectrumType::FlowSourceTf, LONG, tube::FIRST_PHARYNX_SECTION as i32);
        check.spectrum(&s, &|| format!("{name}, the long spectrum"));
        for (i, v) in model.impulse_response(RESPONSE_EXPONENT).iter().enumerate() {
            check.put(*v, || format!("{name}, the impulse response, sample {i}"));
        }
        let f = model.formants(MAX_FORMANTS);
        check.put(f.frequencies_hz.len() as f64, || format!("{name}, the formants' count"));
        for i in 0..MAX_FORMANTS {
            check.put(f.frequencies_hz.get(i).copied().unwrap_or(0.0), || format!("{name}, formant {i}'s frequency"));
        }
        for i in 0..MAX_FORMANTS {
            check.put(f.bandwidths_hz.get(i).copied().unwrap_or(0.0), || format!("{name}, formant {i}'s bandwidth"));
        }
        let said = |b: bool| if b { 1.0 } else { 0.0 };
        check.put(said(f.friction_noise), || format!("{name}, friction"));
        check.put(said(f.closure), || format!("{name}, closure"));
        check.put(said(f.nasal), || format!("{name}, nasal"));
        check.put(model.mean_flow(MEAN_FLOW_DPA), || format!("{name}, the mean flow"));
        check.put(model.most_constricted_section() as f64, || format!("{name}, the narrowest section"));
    }

    for (i, v) in TlModel::impulse_response_window(WINDOW).iter().enumerate() {
        check.put(*v, || format!("the window, sample {i}"));
    }

    assert_eq!(check.at, check.reference.len(), "the C++ wrote {} values, the port {}", check.reference.len(), check.at);
    println!("v24_tl_model_parity: {} of {} values identical", check.same, check.at);
    if let Some((what, ours, theirs)) = check.first {
        println!("v24_tl_model_parity: first difference at {what}: {ours:e} against the C++'s {theirs:e}");
        std::process::exit(1);
    }
}
