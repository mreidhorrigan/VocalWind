/*! MIDI 1.0, UMP, MIDI 2.0 and MPE. See registry/method/midi.json for
the wire assignments shared with public/shared/midi-format.js. */

pub mod wire {
    include!(concat!(env!("OUT_DIR"), "/midi.rs"));
}

use crate::arithmetic::{HALF, PAIR};
use wire::{midi1, midi2, mpe, ump};

pub const DATA_VALUES: usize = midi1::DATA_VALUES as usize;
pub const DATA_MAX: f64 = midi1::DATA_MAX as f64;
pub const DATA_CENTER: f64 = midi1::DATA_CENTER as f64;
pub const DATA14_MAX: f64 = midi1::DATA14_MAX as f64;
pub const BEND_CENTER: f64 = midi1::BEND_CENTER as f64;
pub const NOTES: usize = midi1::NOTES as usize;
pub const CHANNELS: usize = midi1::CHANNELS as usize;
pub const CHANNEL_MASK: u8 = midi1::CHANNEL_MASK as u8;
pub const CHANNEL_VOICE_STATUS: std::ops::Range<u8> = midi1::NOTE_OFF as u8..midi1::SYSEX as u8;
pub const VOICE_BYTES: usize = midi1::MESSAGE_BYTES as usize;
pub type VoiceBytes = [u8; VOICE_BYTES];
pub const MSB_LSB: usize = PAIR;
pub use midi1::DATA_BITS;

pub const GROUPS: usize = ump::GROUPS as usize;
pub const MPE_BEND: f64 = mpe::MEMBER_BEND_RANGE as f64;
pub const MANAGER_BEND: f64 = mpe::MANAGER_BEND_RANGE as f64;
pub const MIN_ZONE: u16 = mpe::MIN_CHANNELS as u16;
pub use mpe::PROFILE as MPE_PROFILE;

pub const DATA32_CENTER: f64 = midi2::CONTROLLER_CENTER as f64;
pub const DATA32_MAX: f64 = midi2::CONTROLLER_MAX as f64;
pub const DATA16_CENTER: u32 = i16::MAX as u32 + 1;
pub const DATA16_MAX: f64 = midi2::VELOCITY_MAX as f64;
pub const SEMITONE_7_9: f64 = midi2::PITCH_79_SCALE as f64;
pub const PITCH_ROUNDING: f64 = HALF / SEMITONE_7_9;
pub const SEMITONE_7_25: f64 = midi2::PITCH_725_SEMITONE as f64;
pub const STATUS_SHIFT: u32 = CHANNELS.trailing_zeros();
pub const TOP_DATA: u32 = u32::BITS - DATA_BITS;
pub const NEXT_DATA: u32 = TOP_DATA - DATA_BITS;

pub use midi2::{
    per_note_bend_sensitivity::INDEX as RPN_NOTE_BEND, DETACH, PITCH_725 as NOTE_PITCH, PITCH_79 as PITCH_ATTRIBUTE, RESET,
};
pub use mpe::CONFIGURATION_RPN as RPN_MPE;
pub use ump::MIDI2_VOICE as VOICE;
pub use wire::cc::{
    ALL_NOTES_OFF as NOTES_OFF, ALL_SOUND_OFF as SOUND_OFF, ATTACK_TIME as ATTACK, BANK_LSB, BRIGHTNESS, DATA_ENTRY_LSB,
    DATA_ENTRY_MSB, DECAY_TIME as DECAY, EXPRESSION, NRPN_LSB, NRPN_MSB, PAN, RELEASE_TIME as RELEASE, RPN_LSB, RPN_MSB,
    SUSTAIN, TIMBRE, VIBRATO_DELAY, VIBRATO_DEPTH, VIBRATO_RATE, VOLUME,
};
pub use wire::rpn::{COARSE_TUNING as RPN_COARSE, FINE_TUNING as RPN_FINE, PITCH_BEND as RPN_BEND};

const _: () = assert!(CHANNELS == GROUPS && NOTES == DATA_VALUES && DATA_VALUES == 1 << DATA_BITS);
const _: () = assert!(ump::WORDS.len() == GROUPS && ump::MIDI2_VOICE < GROUPS as u32);

/**
    The optional player controls in the Musebots MIDI-CI controller list.
    Use the advertised map for the channel before sending a gesture. */
pub mod feedback {
    pub use super::wire::feedback::*;
    pub const TITLE: &str = "feedback";
    pub const AMOUNT: &str = "feedbackDepth";
    pub const PAIR_TITLE: &str = "multiphonic";
    pub const METHODS: &[(u32, &str)] = &[
        (OFF, "off"),
        (PI, "pi"),
        (LEARNING, "learning"),
        (LINEAR, "linear"),
        (NONLINEAR, "nonlinear"),
        (RECOVER, "recover"),
        (MULTIPHONIC, PAIR_TITLE),
    ];

    #[derive(Clone, Copy, Debug, PartialEq, Eq)]
    pub struct Request {
        pub method: u32,
        pub depth: u32,
    }

    impl Default for Request {
        fn default() -> Self {
            Self { method: OFF, depth: u32::MAX }
        }
    }

    impl Request {
        pub fn control(&mut self, index: u32, data: u32) -> bool {
            match index {
                METHOD if METHODS.iter().any(|&(id, _)| id == data) => self.method = data,
                DEPTH => self.depth = data,
                _ => return false,
            }
            true
        }
    }
}

/// Check the ASCII subtag structure shared by Lyric Language and voice discovery.
pub fn language_tag(tag: &str) -> bool {
    tag.as_bytes().first().is_some_and(u8::is_ascii_alphabetic)
        && tag.split('-').all(|part| !part.is_empty() && part.bytes().all(|c| c.is_ascii_alphanumeric()))
}

#[cfg(all(test, feature = "files"))]
mod tests {
    use super::*;

    #[test]
    fn compiled_aliases_equal_the_standalone_midi_tables() {
        let area: serde_json::Value = serde_json::from_str(include_str!("../../../registry/method/midi.json")).unwrap();
        let settings = &area["methods"]["midi-format"]["settings"];
        let table = &settings["MIDI1"]["value"];
        for (name, value) in [
            ("DATA_VALUES", DATA_VALUES as f64),
            ("DATA_MAX", DATA_MAX),
            ("DATA_CENTER", DATA_CENTER),
            ("DATA14_MAX", DATA14_MAX),
            ("BEND_CENTER", BEND_CENTER),
            ("NOTES", NOTES as f64),
            ("CHANNELS", CHANNELS as f64),
        ] {
            assert_eq!(table[name].as_f64(), Some(value), "{name}");
        }
        assert_eq!(settings["MPE"]["value"]["PROFILE"], serde_json::json!(MPE_PROFILE));
        assert_eq!(settings["UMP"]["value"]["WORDS"], serde_json::json!(ump::WORDS));
        assert_eq!(settings["MIDI2"]["value"]["PER_NOTE_BEND_SENSITIVITY"]["index"], RPN_NOTE_BEND);
    }
}
