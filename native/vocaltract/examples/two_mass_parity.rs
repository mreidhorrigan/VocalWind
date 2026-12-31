/*
    The parity check's port side for VocalTractLab's classical two-mass model (src/v24/two_mass.rs): the port stepped
    alone through the rule reference/two_mass_parity.cpp steps the C++ through -- its controls swept, the pressures about
    its folds from its own two sections -- and each step's fifteen values (the eleven derived, the tube data's two
    lengths and two areas) held to the C++'s bit for bit.
      cargo run --release --example two_mass_parity -- states.f64 */
use musebots_vocaltract::v24::constants::PI;
use musebots_vocaltract::v24::two_mass::{TwoMass, ARY_AREA, CRITICAL_WIDTH, DAMPING_FACTOR, FREQUENCY, PRESSURE, REST_DISP_1, REST_DISP_2};

/**
    The harness's own, as reference/two_mass_parity.cpp has them: its steps, its rate (Hz), the air's density it takes
    (g/cm3), the least area it lets a section be for its flow (cm2), the critical width of its second pass (cm), the
    values a step writes, and its sweeps' ends. */
const STEPS: usize = 24000;
const RATE_HZ: f64 = 48000.0;
const RHO: f64 = 0.00114;
const LEAST_AREA_CM2: f64 = 0.0001;
const SECOND_PASS_CRITICAL_WIDTH_CM: f64 = 0.02;
const RECORD: usize = 15;
const F0_HZ: (f64, f64) = (90.0, 210.0);
const LUNGS_DPA: f64 = 8000.0;
const REST_CM: (f64, f64) = (-0.02, 0.07);
const ARY_CM2: (f64, f64) = (-0.1, 0.2);
const DAMPING: (f64, f64) = (0.5, 1.5);
const ABOVE_SHARE: f64 = 0.2;
const ABOVE_HZ: f64 = 730.0;

// (how far the masses swung, so that a parity of folds that never moved is not taken for one)
fn main() {
    let path = std::env::args().nth(1).expect("usage: two_mass_parity states.f64");
    if compare(&path).is_err() { std::process::exit(1); }
}

pub(crate) fn compare(path: &str) -> Result<(usize, f64), ()> {
    let reference: Vec<f64> = std::fs::read(&path).expect("the C++'s states").chunks_exact(8).map(|b| f64::from_le_bytes(b.try_into().unwrap())).collect();
    assert_eq!(reference.len(), 2 * STEPS * RECORD, "the C++'s states: two passes of {STEPS} steps, {RECORD} values each");
    let dt = 1.0 / RATE_HZ;
    let (mut same, mut first) = (0usize, None);
    for pass in 0..2 {
        let mut g = TwoMass::default();
        if pass == 1 {
            g.statics[CRITICAL_WIDTH] = SECOND_PASS_CRITICAL_WIDTH_CM;
        }
        g.reset_motion();
        for n in 0..STEPS {
            let x = n as f64 / STEPS as f64;
            let t = n as f64 * dt;
            g.control[FREQUENCY] = F0_HZ.0 + F0_HZ.1 * x;
            g.control[PRESSURE] = LUNGS_DPA * (PI * x).sin();
            g.control[REST_DISP_1] = REST_CM.0 + REST_CM.1 * x;
            g.control[REST_DISP_2] = REST_CM.0 + REST_CM.1 * x * x;
            g.control[ARY_AREA] = ARY_CM2.0 + ARY_CM2.1 * x;
            g.control[DAMPING_FACTOR] = DAMPING.0 + DAMPING.1 * x;
            let d = g.geometry();
            let (length, area) = g.tube_data();
            let a1 = if area[0] < LEAST_AREA_CM2 { LEAST_AREA_CM2 } else { area[0] };
            let a2 = if area[1] < LEAST_AREA_CM2 { LEAST_AREA_CM2 } else { area[1] };
            let narrower = if a1 < a2 { a1 } else { a2 };
            let below = g.control[PRESSURE];
            let above = ABOVE_SHARE * below * (2.0 * PI * ABOVE_HZ * t).sin();
            let drop = below - above;
            let flow = if drop > 0.0 { narrower * (2.0 * drop / RHO).sqrt() } else { 0.0 };
            let speed = flow / a1;
            let pressure = [below, below - 0.5 * RHO * speed * speed, above, above];
            let record = [d.relative[0], d.relative[1], d.absolute[0], d.absolute[1], d.cord_length, d.thickness[0], d.thickness[1], d.areas[0], d.areas[1], d.chink_width, d.tension, length[0], length[1], area[0], area[1]];
            let at = (pass * STEPS + n) * RECORD;
            for (k, v) in record.iter().enumerate() {
                if v.to_bits() == reference[at + k].to_bits() {
                    same += 1;
                } else if first.is_none() {
                    first = Some((pass, n, k, *v, reference[at + k]));
                }
            }
            g.step(dt, &pressure);
        }
    }
    let total = reference.len();
    let swing = reference.chunks_exact(RECORD).map(|r| r[0].abs()).fold(0.0f64, f64::max);
    println!("two_mass_parity: {same} of {total} values identical; the lower mass swung to {swing:.4} cm");
    if let Some((pass, n, k, ours, theirs)) = first {
        println!("two_mass_parity: first difference in pass {pass}, step {n}, value {k}: {ours:e} against the C++'s {theirs:e}");
        return Err(());
    }
    Ok((total, swing))
}
