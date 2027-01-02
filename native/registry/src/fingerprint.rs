/*! FNV-1a for repeatable seeds and cache keys. Callers specify the input
units since the legacy byte and UTF-16 keys differ outside ASCII. */

use crate::own::{FNV64_OFFSET, FNV64_PRIME, FNV_OFFSET, FNV_PRIME};

pub fn fnv32<T: Into<u32>>(units: impl IntoIterator<Item = T>) -> u32 {
    units.into_iter().fold(FNV_OFFSET as u32, |h, c| {
        (h ^ c.into()).wrapping_mul(FNV_PRIME as u32)
    })
}

pub const START: u64 = {
    let [hi, lo] = FNV64_OFFSET;
    ((hi as u64) << u32::BITS) | lo as u64
};

pub fn fnv64<T: Into<u64>>(start: u64, units: impl IntoIterator<Item = T>) -> u64 {
    units.into_iter().fold(start, |h, c| {
        (h ^ c.into()).wrapping_mul(FNV64_PRIME as u64)
    })
}

/** Preserve the instrument calibration files' UTF-16 code units and
zero-padded hexadecimal spelling. */
pub fn stamp(text: &str) -> String {
    let key = fnv64(START, text.encode_utf16());
    let digits = size_of::<u64>() * crate::arithmetic::PAIR;
    format!("{key:0digits$x}")
}

/** Same local input revision for the optimizer's file set and
recording readers. Replacement, content edits and a restored
modification time all invalidate a saved observation. */
#[cfg(unix)]
pub fn revision(meta: &std::fs::Metadata) -> impl Iterator<Item = u64> {
    use std::os::unix::fs::MetadataExt;
    [
        meta.dev(),
        meta.ino(),
        meta.len(),
        meta.mtime() as u64,
        meta.mtime_nsec() as u64,
        meta.ctime() as u64,
        meta.ctime_nsec() as u64,
    ].into_iter()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn published_vectors_and_successive_blocks() {
        assert_eq!(fnv32(b"hello".iter().copied()), 0x4f9f_2cab);
        assert_eq!(stamp(""), "cbf29ce484222325");
        assert_eq!(stamp("hello"), "a430d84680aabd0b");
        let key = fnv64(START, "hel".bytes());
        assert_eq!(fnv64(key, "lo".bytes()), fnv64(START, "hello".bytes()));
    }
}
