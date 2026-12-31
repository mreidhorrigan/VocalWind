/*
    Where a voice stands from breathy through modal to tense, read from its sound by VocalTractLab 2.4's own estimator
    (src/v24/voice_quality.rs, held to the C++ value for value): J. Kane & C. Gobl's peak slope, in dB an octave, every
    10 ms of each stretch asked, and their median and quartiles. A second witness beside the cycle-by-cycle reading
    (research/voice-listening/cycles.mjs) for the line from closed to breathy (research/VOCALTRACTLAB_PORT_LEDGER.md, row
    6; research/VOCALWIND_DEEPER_MODELS.md, 1.8); research/voice-listening/peak-slope.mjs asks it.
    Its sound on its standard input: 32-bit floats, little-endian, at the engine's rate, the estimator's (a sound at
    another rate is resampled before it is given: `rate=` must say the engine's). Each stretch is read alone, with what
    the estimator reads either side of it -- its frames' slices and its longest wavelet's half -- its samples laid at
    16 bits as the estimator takes them, its greatest at PEAK_OF_FULL_SCALE of full scale, so that its weakest band read
    stands clear of their rounding whatever the sound's level.
      vtl-quality rate=48000 FROM:TO[,FROM:TO...] < sound.f32        (seconds from the sound's beginning)
    Answers on its standard output: {"rate": R, "slopes": [{"from": S, "to": S, "estimates": N, "median": DB,
    "quartiles": [DB, DB]} | {"from": S, "to": S, "estimates": 0}, ...]}. */
use musebots_vocaltract::v24::constants::AUDIO_SAMPLING_RATE_HZ;
use musebots_vocaltract::v24::voice_quality::{VoiceQualityEstimator, BANDS, VOICE_QUALITY_SLICES_EITHER_SIDE, VOICE_QUALITY_SLICE_S};
use std::io::Read;

/// A stretch's greatest sample laid at this share of 16-bit full scale: under it, so that nothing clips.
const PEAK_OF_FULL_SCALE: f64 = 0.9;
/// The bytes of one sample given.
const SAMPLE_BYTES: usize = 4;
/// The quartiles and the median said, as shares of the estimates sorted.
const LOWER_QUARTILE: f64 = 0.25;
const MEDIAN: f64 = 0.5;
const UPPER_QUARTILE: f64 = 0.75;
/// The places a slope is said to (hundredths of a decibel).
const SAID_TO: f64 = 100.0;

/*
    (what the estimator reads either side of a stretch: its frames' slices, and its longest wavelet's half, which
    must lie within the sound for a slice at the stretch's edge to be read whole -- and a slice more, for rounding)

    (the stretch's own estimates: those whose slice lies within it, every slice of their frames read) */
fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    match read(&args, std::io::stdin().lock()) {
        Ok(answer) => println!("{answer}"),
        Err(code) => std::process::exit(code),
    }
}

pub(crate) fn read(args: &[String], mut input: impl Read) -> Result<serde_json::Value, i32> {
    let usage = "vtl-quality rate=48000 FROM:TO[,FROM:TO...] < sound.f32";
    let rate: i32 = args.iter().find_map(|a| a.strip_prefix("rate=")).ok_or_else(|| {
        eprintln!("{usage}: rate= is asked for (none is assumed)");
        2
    })?.parse().expect("rate=: a whole number of samples a second");
    if rate != AUDIO_SAMPLING_RATE_HZ {
        eprintln!("vtl-quality: the estimator reads a sound at {AUDIO_SAMPLING_RATE_HZ} Hz, the engine's; this one is at {rate} (resample it first)");
        return Err(2);
    }
    let stretches: Vec<(f64, f64)> = args
        .iter()
        .find(|a| !a.starts_with("rate="))
        .ok_or_else(|| {
            eprintln!("{usage}");
            2
        })?
        .split(',')
        .map(|s| {
            let (from, to) = s.split_once(':').expect("a stretch: FROM:TO");
            (from.parse().expect("FROM: seconds"), to.parse().expect("TO: seconds"))
        })
        .collect();
    let mut bytes = Vec::new();
    input.read_to_end(&mut bytes).expect("the sound, on the standard input");
    let sound: Vec<f32> = bytes.chunks_exact(SAMPLE_BYTES).map(|b| f32::from_le_bytes(b.try_into().unwrap())).collect();
    let per_second = AUDIO_SAMPLING_RATE_HZ as f64;
    let longest = VoiceQualityEstimator::default().wavelets[BANDS - 1].len();
    let either_side = ((VOICE_QUALITY_SLICES_EITHER_SIDE + 1) as f64 * VOICE_QUALITY_SLICE_S * per_second) as usize + longest / 2;
    let said = |x: f64| (x * SAID_TO).round() / SAID_TO;
    let slopes: Vec<serde_json::Value> = stretches
        .iter()
        .map(|&(from, to)| {
            let first = ((from * per_second) as usize).min(sound.len());
            let last = ((to * per_second) as usize).min(sound.len());
            let start = first.saturating_sub(either_side);
            let end = (last + either_side).min(sound.len());
            let part = &sound[start..end];
            let greatest = part.iter().fold(0.0_f64, |m, &x| m.max((x as f64).abs()));
            if last <= first || greatest == 0.0 {
                return serde_json::json!({"from": from, "to": to, "estimates": 0});
            }
            let gain = PEAK_OF_FULL_SCALE * i16::MAX as f64 / greatest;
            let samples: Vec<i16> = part.iter().map(|&x| (x as f64 * gain).round() as i16).collect();
            let all = VoiceQualityEstimator::estimate(&samples, first - start, last - first);
            let own_first = (((first - start) as f64 / per_second) / VOICE_QUALITY_SLICE_S).ceil() as usize;
            let own_last = (((last - start) as f64 / per_second) / VOICE_QUALITY_SLICE_S) as usize;
            let mut own: Vec<f64> = all.iter().enumerate().filter(|(i, _)| *i >= own_first && *i < own_last).map(|(_, &s)| s).collect();
            if own.is_empty() {
                return serde_json::json!({"from": from, "to": to, "estimates": 0});
            }
            own.sort_by(|a, b| a.total_cmp(b));
            let at = |q: f64| said(own[((q * own.len() as f64) as usize).min(own.len() - 1)]);
            serde_json::json!({"from": from, "to": to, "estimates": own.len(), "median": at(MEDIAN), "quartiles": [at(LOWER_QUARTILE), at(UPPER_QUARTILE)]})
        })
        .collect();
    Ok(serde_json::json!({"rate": rate, "slopes": slopes}))
}
