// The pitch equations (registry/physics/equations.json `midi-hz` and `hz-midi`), the one Rust implementation every
// engine takes; each operation as registry/equations.js and public/shared/pitch-course.js compute it, so that both
// languages give the same bits. A4 is the registry's (physics/constants.json `a4`, ISO 16), taken at this crate's build.
use crate::own::A4;

/// MIDI's number for A4; the semitones of an octave, and the cents (units.rs, as public/shared/units.js names them).
pub use crate::units::{CENTS_PER_OCTAVE, MIDI_A4 as A4_MIDI, SEMITONES_PER_OCTAVE};
use crate::units::{DECADE, MEL_CORNER_HZ, MEL_PER_DECADE};

/// Frequency ratio of a possibly fractional number of semitones.
pub fn semitone_ratio(steps: f64) -> f64 {
    crate::units::OCTAVE_RATIO.powf(steps / SEMITONES_PER_OCTAVE)
}

/// Frequency ratio of a pitch interval measured in cents.
pub fn cents_ratio(cents: f64) -> f64 {
    crate::units::OCTAVE_RATIO.powf(cents / CENTS_PER_OCTAVE)
}

/// A MIDI number's frequency (Hz), A4 at `a4` (Hz).
pub fn midi_hz_at(midi: f64, a4: f64) -> f64 {
    a4 * semitone_ratio(midi - A4_MIDI)
}

/// A frequency's (Hz) MIDI number, A4 at `a4` (Hz).
pub fn hz_midi_at(hz: f64, a4: f64) -> f64 {
    A4_MIDI + SEMITONES_PER_OCTAVE * (hz / a4).log2()
}

/// A frequency ratio in cents (the registry's ratio-cents; public/shared/pitch-course.js ratioCents).
pub fn ratio_cents(ratio: f64) -> f64 {
    CENTS_PER_OCTAVE * ratio.log2()
}

/// A frequency (Hz) on the mel scale (the registry's hz-mel).
pub fn mel(hz: f64) -> f64 {
    MEL_PER_DECADE * (1.0 + hz / MEL_CORNER_HZ).log10()
}

/// The frequency (Hz) of a place on the mel scale (the registry's mel-hz).
pub fn mel_hz(mel: f64) -> f64 {
    MEL_CORNER_HZ * (DECADE.powf(mel / MEL_PER_DECADE) - 1.0)
}

/// A MIDI number's frequency (Hz), at the registry's A4.
pub fn midi_hz(midi: f64) -> f64 {
    midi_hz_at(midi, A4)
}

/// A frequency's (Hz) MIDI number, at the registry's A4.
pub fn hz_midi(hz: f64) -> f64 {
    hz_midi_at(hz, A4)
}
