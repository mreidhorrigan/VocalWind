/*
    The parity check's port side for VocalTractLab 2.4's voice-quality estimator (src/v24/voice_quality.rs): the sound
    reference/v24_voice_quality_parity.cpp makes, of whole numbers alone, read by the port, and every slice's six peaks
    and every peak slope held to the C++'s bit for bit.
      cargo run --release --example v24_voice_quality_parity -- values.f64 */
use musebots_vocaltract::v24::voice_quality::{VoiceQualityEstimator, BANDS};

/**
    The harness's own, as reference/v24_voice_quality_parity.cpp has them: its sound's samples and its period's, its
    three parts, its counting generator's multiplier, increment and seed and how its noise is taken from it, and each
    part's wave -- the triangle's slope and middle; the sawtooth's slope, middle and its noise's share; the pulse's
    height and its noise's share. */
const SAMPLES: usize = 48000;
const PERIOD: i32 = 400;
const PARTS: usize = 3;
const MULTIPLIER: u32 = 1664525;
const INCREMENT: u32 = 1013904223;
const SEED: u32 = 12345;
const NOISE_SHIFT: u32 = 22;
const NOISE_MIDDLE: i32 = 512;
const TRIANGLE: (i32, i32) = (20, 2000);
const SAWTOOTH: (i32, i32, i32) = (30, 6000, 4);
const PULSE: (i32, i32) = (12000, 16);

fn main() {
    let path = std::env::args().nth(1).expect("usage: v24_voice_quality_parity values.f64");
    if compare(&path).is_err() { std::process::exit(1); }
}

pub(crate) fn compare(path: &str) -> Result<(usize, f64, f64), ()> {
    let reference: Vec<f64> = std::fs::read(&path).expect("the C++'s values").chunks_exact(8).map(|b| f64::from_le_bytes(b.try_into().unwrap())).collect();
    let mut state = SEED;
    let signal: Vec<i16> = (0..SAMPLES)
        .map(|n| {
            let phase = n as i32 % PERIOD;
            let part = PARTS * n / SAMPLES;
            state = state.wrapping_mul(MULTIPLIER).wrapping_add(INCREMENT);
            let noise = (state >> NOISE_SHIFT) as i32 - NOISE_MIDDLE;
            let v = match part {
                0 => (if phase < PERIOD / 2 { phase } else { PERIOD - phase }) * TRIANGLE.0 - TRIANGLE.1 + noise,
                1 => phase * SAWTOOTH.0 - SAWTOOTH.1 + noise / SAWTOOTH.2,
                _ => (if phase == 0 { PULSE.0 } else { 0 }) + noise / PULSE.1,
            };
            v as i16
        })
        .collect();
    let mut e = VoiceQualityEstimator::default();
    e.init(&signal, 0, SAMPLES);
    while !e.process_chunk() {}
    let slopes = e.finish();
    let ours: Vec<f64> = e.slices.iter().flat_map(|s| s.iter().copied()).chain(slopes.iter().copied()).collect();
    assert_eq!(ours.len(), reference.len(), "the C++'s values: {} slices of {BANDS} peaks and {} slopes", e.slices.len(), slopes.len());
    let same = ours.iter().zip(&reference).filter(|(a, b)| a.to_bits() == b.to_bits()).count();
    let third = slopes.len() / PARTS;
    let middle = |k: usize| slopes[k * third + third / 2];
    println!("v24_voice_quality_parity: {same} of {} values identical; the peak slope {:.2}, {:.2} and {:.2} dB an octave in its three parts", ours.len(), middle(0), middle(1), middle(2));
    if let Some(k) = ours.iter().zip(&reference).position(|(a, b)| a.to_bits() != b.to_bits()) {
        println!("v24_voice_quality_parity: first difference at value {k}: {:e} against the C++'s {:e}", ours[k], reference[k]);
        return Err(());
    }
    Ok((ours.len(), middle(0), middle(2)))
}
