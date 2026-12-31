/*
    The parity check's port side for VocalTractLab 2.4's Liljencrants-Fant pulse (src/v24/lf_pulse.rs): the pulses
    reference/v24_lf_pulse_parity.cpp writes -- the flow and its derivative over a grid of open quotients, speed quotients
    and tilts -- made by the port, every sample held to the C++'s bit for bit.
      cargo run --release --example v24_lf_pulse_parity -- pulses.f64 */
use musebots_vocaltract::v24::lf_pulse::LfPulse;

/// The harness's own, as reference/v24_lf_pulse_parity.cpp has them: a period's samples and its grid.
const SAMPLES: usize = 480;
const OPEN_QUOTIENTS: [f64; 4] = [0.3, 0.5, 0.7, 0.95];
const SPEED_QUOTIENTS: [f64; 4] = [1.0, 2.0, 3.0, 4.0];
const TILTS: [f64; 4] = [0.0, 0.02, 0.1, 0.2];
/// The flow and its derivative.
const KINDS: usize = 2;

fn main() {
    let path = std::env::args().nth(1).expect("usage: v24_lf_pulse_parity pulses.f64");
    if compare(&path).is_err() { std::process::exit(1); }
}

pub(crate) fn compare(path: &str) -> Result<usize, ()> {
    let reference: Vec<f64> = std::fs::read(&path).expect("the C++'s pulses").chunks_exact(8).map(|b| f64::from_le_bytes(b.try_into().unwrap())).collect();
    let pulses = OPEN_QUOTIENTS.len() * SPEED_QUOTIENTS.len() * TILTS.len() * KINDS;
    assert_eq!(reference.len(), pulses * SAMPLES, "the C++'s pulses: {pulses} of {SAMPLES} samples");
    let (mut same, mut first, mut at) = (0usize, None, 0usize);
    for oq in OPEN_QUOTIENTS {
        for sq in SPEED_QUOTIENTS {
            for tl in TILTS {
                let p = LfPulse { oq, sq, tl, ..LfPulse::default() };
                for derivative in [false, true] {
                    for (i, v) in p.pulse(SAMPLES, derivative).iter().enumerate() {
                        if v.to_bits() == reference[at + i].to_bits() {
                            same += 1;
                        } else if first.is_none() {
                            first = Some((oq, sq, tl, derivative, i, *v, reference[at + i]));
                        }
                    }
                    at += SAMPLES;
                }
            }
        }
    }
    let largest = reference.iter().fold(0.0f64, |a, v| a.max(v.abs()));
    println!("v24_lf_pulse_parity: {same} of {} samples identical; the largest {largest:.1}", reference.len());
    if let Some((oq, sq, tl, derivative, i, ours, theirs)) = first {
        println!("v24_lf_pulse_parity: first difference at OQ {oq}, SQ {sq}, TL {tl}, derivative {derivative}, sample {i}: {ours:e} against the C++'s {theirs:e}");
        return Err(());
    }
    Ok(reference.len())
}
