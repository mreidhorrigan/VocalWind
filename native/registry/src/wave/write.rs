use super::*;
use crate::computing::{WAVE_MONO_MASK, WAVE_STEREO_MASK};

#[derive(Clone, Copy, PartialEq, Eq)]
pub enum Mode {
    Canonical,
    Stream,
    Extensible,
}

/* The streamed layout reserves a ds64 body from the beginning. The
header and data stay at fixed offsets when a recording grows past RIFF.
Extra chunks are host-owned and precede the data header. */
pub struct Layout {
    pub format: Format,
    pub header_bytes: u64,
    pub data_bytes: u64,
    pub file_bytes: u64,
    pub fmt_size: usize,
    pub fact: bool,
    pub rf64: bool,
    frames: u64,
    mode: Mode,
}
impl Layout {
    pub fn new(
        fmt: Format,
        frames: u64,
        mode: Mode,
        extras: u64,
        riff_limit: u32,
        force_rf64: bool,
    ) -> Result<Self, Error> {
        let invalid = Error::invalid("WAVE size exceeds the container limit");
        let format = Format::new(fmt.rate, fmt.channels, fmt.encoding.playable()?)?;
        let block = format.block() as u64;
        if block * u64::from(format.rate) > u32::MAX.into() {
            return Err(Error::invalid("WAVE byte rate exceeds 32 bits"));
        }
        let data_bytes = frames.checked_mul(block).ok_or(invalid)?;
        let stream = mode != Mode::Canonical;
        if !stream && (extras != 0 || force_rf64) {
            return Err(Error::invalid("A canonical WAVE header cannot hold extra chunks"));
        }
        let fact = stream && format.encoding.tag == FLOAT;
        let fmt_size = if mode == Mode::Extensible {
            FMT_EXTENDED
        } else if fact {
            FMT_EX
        } else {
            PLAIN_BYTES
        };
        let fixed = PREFIX
            + HEAD
            + fmt_size
            + HEAD
            + if stream { HEAD + DS_BYTES } else { 0 }
            + if fact { HEAD + DWORD } else { 0 };
        let header_bytes = (fixed as u64).checked_add(extras).ok_or(invalid)?;
        let pad = if stream { data_bytes & 1 } else { 0 };
        let file_bytes = header_bytes.checked_add(data_bytes).and_then(|v| v.checked_add(pad)).ok_or(invalid)?;
        let rf64 = force_rf64 || file_bytes - HEAD as u64 > u64::from(riff_limit);
        if rf64 && !stream {
            return Err(invalid);
        }
        Ok(Self { format, header_bytes, data_bytes, file_bytes, fmt_size, fact, rf64, frames, mode })
    }

    pub fn canonical(rate: u32, channels: u16, encoding: Encoding, frames: usize) -> Result<Self, Error> {
        Self::new(Format::new(rate, channels, encoding)?, frames as u64, Mode::Canonical, 0, u32::MAX, false)
    }

    /**
        Prefix up to the first extra chunk followed by the data header.
        Insert padded extra chunks at the returned offset. */
    pub fn header(&self, channel_mask: Option<u32>) -> (Vec<u8>, usize) {
        let format = self.format;
        let extended = self.mode == Mode::Extensible;
        let tag = format.encoding.tag;
        let depth = format.encoding.bits();
        let block = format.block() as u16;
        let mut out = Vec::with_capacity(PREFIX + HEAD + DS_BYTES + HEAD + FMT_EXTENDED + HEAD + DWORD + HEAD);
        let riff_size = self.file_bytes - HEAD as u64;
        let size = |n: u64| if self.rf64 { u32::MAX } else { n as u32 };
        out.extend_from_slice(if self.rf64 { b"RF64" } else { b"RIFF" });
        out.extend(size(riff_size).to_le_bytes());
        out.extend_from_slice(b"WAVE");
        if self.mode != Mode::Canonical {
            out.extend_from_slice(if self.rf64 { b"ds64" } else { b"JUNK" });
            out.extend((DS_BYTES as u32).to_le_bytes());
            if self.rf64 {
                out.extend(riff_size.to_le_bytes());
                out.extend(self.data_bytes.to_le_bytes());
                out.extend(self.frames.to_le_bytes());
                out.extend(0_u32.to_le_bytes());
            } else {
                out.resize(out.len() + DS_BYTES, 0);
            }
        }
        out.extend_from_slice(b"fmt ");
        out.extend((self.fmt_size as u32).to_le_bytes());
        let body = out.len();
        out.extend((if extended { EXTENSIBLE } else { tag }).to_le_bytes());
        out.extend(format.channels.to_le_bytes());
        out.extend(format.rate.to_le_bytes());
        out.extend((format.rate * u32::from(block)).to_le_bytes());
        out.extend(block.to_le_bytes());
        out.extend(depth.to_le_bytes());
        if self.fmt_size > PLAIN_BYTES {
            out.extend(((self.fmt_size - FMT_EX) as u16).to_le_bytes())
        }
        if extended {
            let mask = channel_mask.unwrap_or(match format.channels as usize {
                1 => WAVE_MONO_MASK,
                PAIR => WAVE_STEREO_MASK,
                _ => 0,
            });
            out.extend(depth.to_le_bytes());
            out.extend(mask.to_le_bytes());
            out.extend(tag.to_le_bytes());
            out.extend(GUID_TAIL);
        }
        debug_assert_eq!(out.len() - body, self.fmt_size);
        if self.fact {
            out.extend_from_slice(b"fact");
            out.extend((DWORD as u32).to_le_bytes());
            out.extend(u32::try_from(self.frames).unwrap_or(u32::MAX).to_le_bytes());
        }
        let split = out.len();
        out.extend_from_slice(b"data");
        out.extend(size(self.data_bytes).to_le_bytes());
        debug_assert!(self.mode != Mode::Canonical || out.len() == CANONICAL_BYTES);
        (out, split)
    }
}
