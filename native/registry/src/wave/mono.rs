/*! Files for the wind and voice commands. Accept just the mono IEEE
    float layout they exchange. Field parsing lives in the common reader. */
use super::{Encoding, Layout, Recording, CANONICAL_BYTES};
pub const SAMPLE_BYTES: u16 = std::mem::size_of::<f32>() as u16;

pub fn samples(bytes: &[u8]) -> Result<(Vec<f32>, u32), String> {
    samples_as(bytes)
}

/** Decode straight into the precision used by the consumer. */
pub fn samples_as<T: From<f32>>(bytes: &[u8]) -> Result<(Vec<T>, u32), String> {
    let recording = Recording::read(bytes)?;
    let info = recording.info;
    let fmt = info.format;
    if info.container != *b"RIFF"
        || info.data != CANONICAL_BYTES as u64
        || fmt.channels != 1
        || fmt.encoding != Encoding::FLOAT32
        || fmt.depth != fmt.encoding.bits()
    {
        return Err("expected a canonical mono WAVE of single precision samples".into());
    }
    if info.truncated || info.length % u64::from(SAMPLE_BYTES) != 0 {
        return Err("incomplete WAVE samples".into());
    }
    let samples = recording.frames().map(|frame| T::from(f32::from_le_bytes(frame.try_into().unwrap()))).collect();
    Ok((samples, fmt.rate))
}

pub fn wav(samples: &[f32], rate: u32) -> Result<Vec<u8>, String> {
    let layout = Layout::canonical(rate, 1, Encoding::FLOAT32, samples.len())?;
    let (mut out, _) = layout.header(None);
    out.reserve_exact(layout.data_bytes as usize);
    for (at, x) in samples.iter().enumerate() {
        if !x.is_finite() {
            return Err(format!("a sample not finite, at {at}"));
        }
        out.extend(x.to_le_bytes());
    }
    Ok(out)
}
