/*!
    RIFF WAVE, RF64 and BW64. The plug-in and the auditor read slices.
    Browser input stays in the host. Only fixed-size fields and blocks of
    samples being converted cross the WebAssembly boundary.

    Layouts follow Microsoft WAVEFORMATEXTENSIBLE (mmreg.h) and EBU Tech 3306. */
use crate::arithmetic::PAIR;
pub use crate::computing::{
    WAVE_CANONICAL_BYTES as CANONICAL_BYTES, WAVE_EXTENSIBLE as EXTENSIBLE, WAVE_FLOAT as FLOAT, WAVE_PCM as PCM,
    WAVE_PLAIN_BYTES as PLAIN_BYTES,
};
use std::mem::size_of;
pub mod mono;
mod read;
mod write;
pub use read::{scan, Description, Input, Recording};
pub use write::{Layout, Mode};

const WORD: usize = size_of::<u16>();
const DWORD: usize = size_of::<u32>();
const WIDE: usize = size_of::<u64>();
const HEAD: usize = DWORD + DWORD;
const PREFIX: usize = HEAD + DWORD;
const FMT_EX: usize = PLAIN_BYTES + WORD;
const FMT_EXTENDED: usize = FMT_EX + WORD + DWORD + size_of::<u128>();
const DS_BYTES: usize = WIDE + WIDE + WIDE + DWORD;
const GUID_TAIL: &[u8; size_of::<u128>() - WORD] = b"\x00\x00\x00\x00\x10\x00\x80\x00\x00\xaa\x00\x38\x9b\x71";
pub type Id = [u8; DWORD];

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Error {
    pub code: &'static str,
    pub message: &'static str,
}
impl Error {
    pub const fn invalid(message: &'static str) -> Self {
        Self { code: "invalid", message }
    }
    const fn unsupported(message: &'static str) -> Self {
        Self { code: "unsupported-format", message }
    }
}
impl std::fmt::Display for Error {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(self.message)
    }
}
impl std::error::Error for Error {}
impl From<Error> for String {
    fn from(error: Error) -> Self {
        error.message.into()
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Encoding {
    tag: u16,
    width: usize,
}
fn full_scale(width: usize) -> f64 {
    (1_u64 << (width * u8::BITS as usize - 1)) as f64
}

impl Encoding {
    pub const FLOAT32: Self = Self { tag: FLOAT, width: size_of::<f32>() };
    pub const FLOAT64: Self = Self { tag: FLOAT, width: size_of::<f64>() };
    pub const PCM24: Self = Self { tag: PCM, width: DWORD - 1 };
    pub const PCM16: Self = Self { tag: PCM, width: WORD };

    pub fn new(tag: u16, width: usize) -> Result<Self, Error> {
        let encoding = Self { tag, width };
        if tag == PCM && (1..=WIDE).contains(&width) || encoding == Self::FLOAT32 || encoding == Self::FLOAT64 {
            Ok(encoding)
        } else {
            Err(Error::unsupported("Unsupported WAVE sample encoding"))
        }
    }
    pub fn tag(self) -> u16 {
        self.tag
    }
    pub fn width(self) -> usize {
        self.width
    }
    pub fn unit(self) -> f64 {
        if self.tag == FLOAT {
            1.
        } else {
            1. / full_scale(self.width)
        }
    }
    pub fn bits(self) -> u16 {
        (self.width * u8::BITS as usize) as u16
    }

    /**
        Playback and export use integer PCM through 32 bits. The auditor
        can also inspect wider integer containers, as it does for AIFF. */
    pub fn playable(self) -> Result<Self, Error> {
        if self.tag == PCM && self.width > DWORD {
            Err(Error::unsupported("WAVE integer playback supports up to 32 bits"))
        } else {
            Ok(self)
        }
    }

    /// A container is left-justified even if its valid depth is smaller.
    #[inline]
    fn value(self, bytes: &[u8]) -> f64 {
        match self {
            Self::FLOAT32 => f32::from_le_bytes(bytes.try_into().unwrap()) as f64,
            Self::FLOAT64 => f64::from_le_bytes(bytes.try_into().unwrap()),
            Self { width: 1, .. } => {
                let midpoint = -f64::from(i8::MIN);
                (f64::from(bytes[0]) - midpoint) / midpoint
            }
            Self::PCM16 => f64::from(i16::from_le_bytes(bytes.try_into().unwrap())) * Self::PCM16.unit(),
            Self::PCM24 => {
                let mut b = [0; DWORD];
                b[1..].copy_from_slice(bytes);
                f64::from(i32::from_le_bytes(b)) / -f64::from(i32::MIN)
            }
            Self { width: DWORD, .. } => {
                f64::from(i32::from_le_bytes(bytes.try_into().unwrap())) / -f64::from(i32::MIN)
            }
            _ => signed(bytes, true),
        }
    }
    pub fn samples(self, bytes: &[u8]) -> impl ExactSizeIterator<Item = f64> + '_ {
        bytes.chunks_exact(self.width).map(move |sample| self.value(sample))
    }

    /**
        The renderer rounds half steps toward positive infinity. Noise is
        optional, in units of an integer step, in interleaved sample order. */
    pub fn encode(self, values: &[f64], noise: Option<&[f64]>, out: &mut [u8]) -> Result<(), Error> {
        self.playable()?;
        if Some(out.len()) != values.len().checked_mul(self.width) || noise.is_some_and(|n| n.len() != values.len()) {
            return Err(Error::invalid("WAVE block and sample lengths disagree"));
        }
        fn integers<const N: usize>(values: &[f64], noise: Option<&[f64]>, out: &mut [u8]) {
            let scale = full_scale(N);
            for (i, (v, bytes)) in values.iter().zip(out.chunks_exact_mut(N)).enumerate() {
                let scaled = if v.is_finite() { *v * scale } else { 0. } + noise.map_or(0., |n| n[i]);
                let floor = scaled.floor();
                let rounded = if scaled - floor >= crate::arithmetic::HALF { floor + 1. } else { floor };
                let q = rounded.clamp(-scale, scale - 1.) as i32;
                if N == 1 {
                    bytes[0] = (q - i32::from(i8::MIN)) as u8
                } else {
                    bytes.copy_from_slice(&q.to_le_bytes()[..N])
                }
            }
        }
        match self {
            Self::FLOAT32 => {
                for (v, out) in values.iter().zip(out.chunks_exact_mut(DWORD)) {
                    out.copy_from_slice(&if v.is_finite() { *v as f32 } else { 0. }.to_le_bytes());
                }
            }
            Self::FLOAT64 => {
                for (v, out) in values.iter().zip(out.chunks_exact_mut(WIDE)) {
                    out.copy_from_slice(&if v.is_finite() { *v } else { 0. }.to_le_bytes());
                }
            }
            Self { width: 1, .. } => integers::<1>(values, noise, out),
            Self::PCM16 => integers::<WORD>(values, noise, out),
            Self::PCM24 => integers::<{ DWORD - 1 }>(values, noise, out),
            _ => integers::<DWORD>(values, noise, out),
        }
        Ok(())
    }
}

/// Signed linear PCM of any whole width up to 64 bits, normalized to [-1,1).
pub fn signed(bytes: &[u8], little: bool) -> f64 {
    let mut word = [0; WIDE];
    if little {
        word[WIDE - bytes.len()..].copy_from_slice(bytes)
    } else {
        word[..bytes.len()].copy_from_slice(bytes)
    }
    let signed = if little { i64::from_le_bytes(word) } else { i64::from_be_bytes(word) };
    signed as f64 / -(i64::MIN as f64)
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Format {
    pub rate: u32,
    pub channels: u16,
    pub encoding: Encoding,
    pub depth: u16,
    pub channel_mask: Option<u32>,
}
impl Format {
    pub fn new(rate: u32, channels: u16, encoding: Encoding) -> Result<Self, Error> {
        if rate == 0 || channels == 0 {
            return Err(Error::invalid("WAVE needs a nonzero rate and channel count"));
        }
        let fmt = Self { rate, channels, encoding, depth: encoding.bits(), channel_mask: None };
        if fmt.block() > u16::MAX as usize {
            return Err(Error::invalid("Channels do not fit the WAVE block alignment"));
        }
        Ok(fmt)
    }
    pub fn block(self) -> usize {
        usize::from(self.channels) * self.encoding.width
    }
}

#[cfg(test)]
mod tests;
