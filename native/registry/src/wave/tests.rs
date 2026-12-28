use super::*;

fn mono() -> Format {
    Format::new(48000, 1, Encoding::FLOAT32).unwrap()
}

#[test]
fn the_same_offsets_serve_short_and_long_recordings() {
    let small = Layout::new(mono(), 1, Mode::Stream, 0, u32::MAX, false).unwrap();
    let frames = 1_u64 << u32::BITS;
    let large = Layout::new(mono(), frames, Mode::Stream, 0, u32::MAX, false).unwrap();
    assert!(large.rf64 && !small.rf64);
    assert_eq!(large.header_bytes, small.header_bytes);
    let (mut bytes, _) = large.header(None);
    bytes.extend(0.25_f32.to_le_bytes());
    let sound = Recording::read(&bytes).unwrap();
    assert!(sound.info.truncated);
    assert_eq!(sound.info.frames(), 1);
    assert_eq!(sound.channels(), vec![vec![0.25]]);
}

#[test]
fn all_playback_formats_have_the_same_frame_layout_in_every_container() {
    for enc in [
        Encoding::new(PCM, 1).unwrap(),
        Encoding::PCM16,
        Encoding::PCM24,
        Encoding::new(PCM, DWORD).unwrap(),
        Encoding::FLOAT32,
        Encoding::FLOAT64,
    ] {
        for mode in [Mode::Canonical, Mode::Stream, Mode::Extensible] {
            let fmt = Format::new(44100, 2, enc).unwrap();
            let plan = Layout::new(fmt, 3, mode, 0, u32::MAX, false).unwrap();
            let (mut bytes, _) = plan.header(None);
            bytes.resize(plan.file_bytes as usize, 0);
            let x = [0.25, -0.25, 0.75, 0.5, -1., f64::NAN];
            enc.encode(&x, None, &mut bytes[plan.header_bytes as usize..]).unwrap();
            let sound = Recording::read(&bytes).unwrap();
            assert_eq!(sound.info.format.encoding, enc);
            assert_eq!(sound.info.data, plan.header_bytes);
            assert_eq!(sound.channels(), vec![vec![0.25, 0.75, -1.], vec![-0.25, 0.5, 0.]]);
            assert_eq!(sound.mono(), vec![0., 0.625, -0.5]);
            assert!(!sound.info.truncated);
            for end in 0..plan.header_bytes as usize {
                assert!(Recording::read(&bytes[..end]).is_err());
            }
        }
    }
}

#[test]
fn signed_half_steps_and_unsigned_midpoints() {
    for width in 1..=DWORD {
        let enc = Encoding::new(PCM, width).unwrap();
        let step = enc.unit();
        let values = [-1.5 * step, -0.5 * step, 0.5 * step, 1.5 * step, f64::INFINITY];
        let mut packed = vec![0; width * values.len()];
        enc.encode(&values, None, &mut packed).unwrap();
        assert_eq!(enc.samples(&packed).collect::<Vec<_>>(), [-step, 0., step, 2. * step, 0.]);
        assert!(enc.encode(&values, Some(&[]), &mut packed).is_err());
    }
}

#[test]
fn invalid_sizes_and_formats_fail_before_reading_samples() {
    assert!(Encoding::new(FLOAT, WORD).is_err());
    assert!(Format::new(48000, u16::MAX, Encoding::FLOAT32).is_err());
    assert!(Layout::new(mono(), u64::MAX, Mode::Stream, 0, u32::MAX, false).is_err());
    assert!(Layout::canonical(48000, 1, Encoding::FLOAT32, u32::MAX as usize).is_err());
    let (mut bytes, _) = Layout::new(mono(), 0, Mode::Extensible, 0, u32::MAX, true).unwrap().header(None);
    let last_count = PREFIX + HEAD + DS_BYTES - 1;
    bytes[last_count] = 1;
    assert!(scan(bytes.as_slice()).is_err());
    bytes[last_count] = 0;
    let fmt_tail = PREFIX + HEAD + DS_BYTES + HEAD + FMT_EXTENDED - 1;
    bytes[fmt_tail] ^= 1;
    assert_eq!(scan(bytes.as_slice()).unwrap_err().code, "unsupported-format");
}
