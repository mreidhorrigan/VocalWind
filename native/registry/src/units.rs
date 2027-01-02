//! Numeric conversions generated from physics/units.json. The registry view
//! exports the compiled values for browser and worklet use.
include!(concat!(env!("OUT_DIR"), "/scales.rs"));

/// Multiply amplitude by this ratio to apply the specified gain in dB.
pub fn db_gain<N: crate::real::Real>(db: N) -> N {
    N::cst(DECADE).powf(db / DB_AMPLITUDE)
}

/// The octave's pitch classes by name, from C, a sharp written '#'.
pub const PITCH_NAMES: [&str; SEMITONES_PER_OCTAVE as usize] = ["C", "C#", "D", "D#", "E", "F", "F#", "G", "G#", "A", "A#", "B"];

/// A MIDI note's name, its octave as scientific pitch notation counts it: C4 60, A#3 58, its sharps '#'.
pub fn pitch_name(midi: i64) -> String {
    let octave = SEMITONES_PER_OCTAVE as i64;
    let middle = MIDI_MIDDLE_C as i64;
    format!("{}{}", PITCH_NAMES[midi.rem_euclid(octave) as usize], (midi - middle).div_euclid(octave) + MIDDLE_C_OCTAVE as i64)
}

/** Nearest decimal at the stated precision, with ties to even.
Formatting before conversion preserves rounding at decimal boundaries. */
pub fn rounded(x: f64, digits: usize) -> f64 {
    if !x.is_finite() {
        return x;
    }
    format!("{x:.digits$}").parse().unwrap_or(x)
}
