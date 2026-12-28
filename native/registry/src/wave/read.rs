use super::*;
use std::collections::BTreeMap;

/**
    Offsets stay 64-bit even on a 32-bit player. A host can retain the
    metadata as views, without copying the body of a LIST or data chunk. */
pub trait Input {
    fn bytes(&self) -> u64;
    fn field<const N: usize>(&self, at: u64) -> Option<[u8; N]>;
    fn chunk(&self, _id: Id, _at: u64, _bytes: u64) {}
    fn large(&self, _size: u64, _data: u64, _frames: u64) {}
    fn entry(&self, _id: Id, _bytes: u64) {}
}
impl Input for [u8] {
    fn bytes(&self) -> u64 {
        self.len() as u64
    }
    fn field<const N: usize>(&self, at: u64) -> Option<[u8; N]> {
        self.get(usize::try_from(at).ok()?..)?.get(..N)?.try_into().ok()
    }
}
#[derive(Clone, Copy, Debug)]
pub struct Description {
    pub container: Id,
    pub format: Format,
    pub data: u64,
    pub length: u64,
    pub truncated: bool,
}
impl Description {
    pub fn frames(self) -> u64 {
        self.length / self.format.block() as u64
    }
}

pub struct Recording<'a> {
    pub info: Description,
    data: &'a [u8],
}
impl<'a> Recording<'a> {
    pub fn read(bytes: &'a [u8]) -> Result<Self, Error> {
        let info = scan(bytes)?;
        let start = info.data as usize;
        let data = &bytes[start..start + info.length as usize];
        Ok(Self { info, data })
    }
    pub fn frames(&self) -> impl ExactSizeIterator<Item = &[u8]> {
        self.data.chunks_exact(self.info.format.block())
    }
    pub fn mono(&self) -> Vec<f64> {
        let fmt = self.info.format;
        self.frames().map(|frame| fmt.encoding.samples(frame).sum::<f64>() / f64::from(fmt.channels)).collect()
    }
    pub fn channels(&self) -> Vec<Vec<f32>> {
        let fmt = self.info.format;
        let frames = self.frames();
        let mut channels: Vec<_> = (0..fmt.channels).map(|_| Vec::with_capacity(frames.len())).collect();
        for frame in frames {
            for (channel, x) in channels.iter_mut().zip(fmt.encoding.samples(frame)) {
                channel.push(x as f32);
            }
        }
        channels
    }
}

fn parse_format<I: Input + ?Sized>(source: &I, body: u64, size: u64) -> Result<Format, Error> {
    let short = Error::invalid("WAVE format chunk is too short");
    if size < PLAIN_BYTES as u64 {
        return Err(short);
    }
    let mut at = body;
    let mut next = |n: usize| {
        let offset = at;
        at += n as u64;
        offset
    };
    let mut tag = u16::from_le_bytes(source.field(next(WORD)).ok_or(short)?);
    let channels = u16::from_le_bytes(source.field(next(WORD)).ok_or(short)?);
    let rate = u32::from_le_bytes(source.field(next(DWORD)).ok_or(short)?);
    next(DWORD);
    let align = u16::from_le_bytes(source.field(next(WORD)).ok_or(short)?);
    let depth = u16::from_le_bytes(source.field(next(WORD)).ok_or(short)?);
    let mut mask = None;
    if tag == EXTENSIBLE {
        if size < FMT_EXTENDED as u64 {
            return Err(short);
        }
        next(WORD + WORD);
        mask = Some(u32::from_le_bytes(source.field(next(DWORD)).ok_or(short)?));
        tag = u16::from_le_bytes(source.field(next(WORD)).ok_or(short)?);
        if source.field(next(GUID_TAIL.len())).as_ref() != Some(GUID_TAIL) {
            return Err(Error::unsupported("Unsupported WAVE subformat GUID"));
        }
    }
    let width = if channels != 0 && align != 0 && align % channels == 0 {
        align / channels
    } else {
        depth.div_ceil(u8::BITS as u16)
    };
    let mut fmt = Format::new(rate, channels, Encoding::new(tag, width.into())?)?;
    fmt.depth = depth;
    fmt.channel_mask = mask;
    Ok(fmt)
}

fn fourcc<I: Input + ?Sized>(source: &I, at: u64) -> Option<Id> {
    source.field::<DWORD>(at).filter(|id| id.iter().all(|v| (b' '..=b'~').contains(v)))
}

/* A few writers omit a final pad byte between chunks. Prefer a recognized
padded tag if the pad itself happens to be printable. */
fn padded<I: Input + ?Sized>(source: &I, at: u64, size: u64) -> u64 {
    if size & 1 == 0 {
        return at;
    }
    if fourcc(source, at).is_none() {
        return at + 1;
    }
    match fourcc(source, at + 1).as_ref() {
        Some(
            b"fmt " | b"data" | b"fact" | b"ds64" | b"JUNK" | b"junk" | b"PAD " | b"FLLR" | b"LIST" | b"bext" | b"iXML"
            | b"axml" | b"cue " | b"smpl" | b"inst" | b"acid" | b"PEAK" | b"chna" | b"cart" | b"umid" | b"id3 "
            | b"ID3 ",
        ) => at + 1,
        _ => at,
    }
}

pub fn scan<I: Input + ?Sized>(source: &I) -> Result<Description, Error> {
    let missing = Error { code: "not-wav", message: "Missing RIFF, RF64 or BW64 WAVE header" };
    let short = Error::invalid("Incomplete WAVE chunk");
    let len = source.bytes();
    if len < PREFIX as u64 {
        return Err(missing);
    }
    let container = source.field(0).ok_or(missing)?;
    if matches!(&container, b"RIFX" | b"FFIR") {
        return Err(Error::unsupported("Big-endian WAVE files are unsupported"));
    }
    if !matches!(&container, b"RIFF" | b"RF64" | b"BW64") || source.field(HEAD as u64) != Some(*b"WAVE") {
        return Err(missing);
    }
    let mut at = PREFIX as u64;
    let (mut fmt, mut data, mut large_data) = (None, None, None);
    let mut table = BTreeMap::new();
    while len.saturating_sub(at) >= HEAD as u64 {
        let head = source.field::<HEAD>(at).ok_or(short)?;
        let id: Id = head[..DWORD].try_into().unwrap();
        let declared = u32::from_le_bytes(head[DWORD..].try_into().unwrap());
        let body = at + HEAD as u64;
        let available = len - body;
        if &id == b"ds64" {
            let bytes = available.min(u64::from(declared));
            if bytes < DS_BYTES as u64 {
                return Err(Error::invalid("Short ds64 chunk"));
            }
            let mut pos = body;
            let mut read_size = || {
                let value = u64::from_le_bytes(source.field(pos).ok_or(short)?);
                pos += WIDE as u64;
                Ok::<_, Error>(value)
            };
            let (size, audio, frames) = (read_size()?, read_size()?, read_size()?);
            large_data = Some(audio);
            source.large(size, audio, frames);
            table.clear();
            let entries = u32::from_le_bytes(source.field(pos).ok_or(short)?);
            pos += DWORD as u64;
            if u64::from(entries) > (bytes - DS_BYTES as u64) / (DWORD + WIDE) as u64 {
                return Err(Error::invalid("Incomplete ds64 size table"));
            }
            for _ in 0..entries {
                let chunk = source.field(pos).ok_or(short)?;
                let n = u64::from_le_bytes(source.field(pos + DWORD as u64).ok_or(short)?);
                table.insert(chunk, n);
                source.entry(chunk, n);
                pos += (DWORD + WIDE) as u64;
            }
        }
        let audio = &id == b"data";
        let size = if declared != u32::MAX {
            u64::from(declared)
        } else if audio {
            large_data.unwrap_or(available)
        } else {
            table.get(&id).copied().unwrap_or(u64::from(declared))
        };
        if !audio && size > available {
            break;
        }
        let actual = size.min(available);
        source.chunk(id, at, actual);
        if audio && data.is_none() {
            data = Some((body, actual, size > available))
        }
        if &id == b"fmt " && fmt.is_none() {
            fmt = Some(parse_format(source, body, size)?)
        }
        if actual >= available {
            break;
        }
        at = padded(source, body + actual, actual);
    }
    let format = fmt.ok_or(Error { code: "no-fmt", message: "WAVE file has no fmt chunk" })?;
    let (data, length, truncated) = data.ok_or(Error { code: "no-data", message: "WAVE file has no data chunk" })?;
    Ok(Description { container, format, data, length, truncated })
}
