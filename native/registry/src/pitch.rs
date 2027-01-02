/*! The pitch equations (registry/physics/equations.json `midi-hz` and `hz-midi`), the one implementation every engine
takes. A4 is the registry's (physics/constants.json `a4`, ISO 16), taken at this crate's build. */
use crate::own::A4;
use crate::real::Real;

/// MIDI's number for A4; the semitones of an octave, and the cents (units.rs, as public/shared/units.js names them).
pub use crate::units::{CENTS_PER_OCTAVE, MIDI_A4 as A4_MIDI, SEMITONES_PER_OCTAVE};
use crate::units::{DECADE, MEL_CORNER_HZ, MEL_PER_DECADE};

/// Frequency ratio of a possibly fractional number of semitones.
pub fn semitone_ratio<N: Real>(steps: N) -> N {
    N::cst(crate::units::OCTAVE_RATIO).powf(steps / SEMITONES_PER_OCTAVE)
}

/// Frequency ratio of a pitch interval measured in cents.
pub fn cents_ratio<N: Real>(cents: N) -> N {
    N::cst(crate::units::OCTAVE_RATIO).powf(cents / CENTS_PER_OCTAVE)
}

/// A MIDI number's frequency (Hz), A4 at `a4` (Hz).
pub fn midi_hz_at<N: Real>(midi: N, a4: N) -> N {
    a4 * semitone_ratio(midi - A4_MIDI)
}

/// A frequency's (Hz) MIDI number, A4 at `a4` (Hz).
pub fn hz_midi_at<N: Real>(hz: N, a4: N) -> N {
    (hz / a4).log2() * SEMITONES_PER_OCTAVE + A4_MIDI
}

/// A frequency ratio in cents (the registry's ratio-cents; public/shared/pitch-course.js ratioCents).
pub fn ratio_cents<N: Real>(ratio: N) -> N {
    ratio.log2() * CENTS_PER_OCTAVE
}

/// A frequency (Hz) on the mel scale (the registry's hz-mel).
pub fn mel<N: Real>(hz: N) -> N {
    (hz / MEL_CORNER_HZ + 1.0).log10() * MEL_PER_DECADE
}

/// The frequency (Hz) of a place on the mel scale (the registry's mel-hz).
pub fn mel_hz<N: Real>(mel: N) -> N {
    (N::cst(DECADE).powf(mel / MEL_PER_DECADE) - 1.0) * MEL_CORNER_HZ
}

/// A MIDI number's frequency (Hz), at the registry's A4.
pub fn midi_hz(midi: f64) -> f64 {
    midi_hz_at(midi, A4)
}

/// A frequency's (Hz) MIDI number, at the registry's A4.
pub fn hz_midi(hz: f64) -> f64 {
    hz_midi_at(hz, A4)
}
