/*! Keep an exchange at a single gain. The submitted order, its labels
and its timed text stay separate from the listening files. */
use super::{fs, mono, AUDIO_SAMPLING_RATE_HZ};
use musebots_registry::units::{DB_AMPLITUDE, DECADE};
use std::{collections::BTreeMap, fmt::Write, path::Path};

/** Words on the time line of the sound, including the respiratory lead.
When the reader groups characters or words keep them together. */
pub fn words(reading: &musebots_vocaltract::ssml::Reading, origin_s: f64, phonetic: bool) {
    let mut positions: Vec<_> = reading
        .phones
        .iter()
        .filter_map(|p| Some((p.text?, p.start_s - origin_s, &p.ipa)))
        .collect();
    positions.dedup_by_key(|p| p.0);
    for (i, &(at, time, ipa)) in positions.iter().enumerate() {
        let span = if phonetic { ipa.clone() } else { reading.written_at(at, positions.get(i + 1).map(|p| p.0)) };
        let label = span.split_whitespace().collect::<Vec<_>>().join(" ");
        if !label.is_empty() {
            println!("word\t{time:.5}\t{label}");
        }
    }
}

fn labels(file: &Path) -> Result<Vec<(f64, String)>, String> {
    let input = file.with_extension("txt");
    if !input.exists() {
        return Ok(Vec::new());
    }
    let body = fs::read_to_string(&input).map_err(|e| format!("{}: {e}", input.display()))?;
    let mut words = Vec::new();
    for row in body.lines().filter_map(|s| s.strip_prefix("word\t")) {
        let bad = || format!("invalid timed text in {}: {row}", input.display());
        let (when, label) = row.split_once('\t').ok_or_else(bad)?;
        let at = when
            .parse::<f64>()
            .ok()
            .filter(|s| s.is_finite() && *s >= 0.)
            .ok_or_else(bad)?;
        if label.trim().is_empty() || words.last().is_some_and(|(before, _)| before > &at) {
            return Err(bad());
        }
        words.push((at, label.to_owned()))
    }
    Ok(words)
}

/** A second copy of each blind file with its text, with the same
sample offsets as the join even when the gap rounds to a sample. */
fn titled(clips: &[Clip], gap: usize) -> Result<String, String> {
    let mut offset = 0;
    let mut text = String::new();
    let seconds = |n: usize| n as f64 / f64::from(AUDIO_SAMPLING_RATE_HZ);
    for (i, clip) in clips.iter().enumerate() {
        let added = seconds(offset);
        writeln!(text, "{}\t{added:.5}\t{}", i + 1, clip.title).unwrap();
        for (at, label) in &clip.words {
            if *at > seconds(clip.samples.len()) {
                return Err(format!("word {label} outside {}", clip.title));
            }
            writeln!(text, "\t{:.5}\t{label}", added + at).unwrap();
        }
        text.push('\n');
        offset += clip.samples.len() + gap;
    }
    Ok(text)
}

struct Clip {
    words: Vec<(f64, String)>,
    title: String,
    samples: Vec<f32>,
}

type Tracks = BTreeMap<String, Vec<Clip>>;

fn read(order: &Path) -> Result<Tracks, String> {
    let rows = fs::read_to_string(order).map_err(|e| format!("{}: {e}", order.display()))?;
    let mut tracks = Tracks::new();
    for (index, line) in rows.lines().enumerate() {
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let mut fields = line.split('\t');
        let problem = || {
            format!(
                "row {} needs a track number, raw file and timed text separated by tabs",
                index + 1
            )
        };
        let (Some(track), Some(name), Some(title), None) = (fields.next(), fields.next(), fields.next(), fields.next()) else {
            return Err(problem());
        };
        if track.is_empty() || !track.bytes().all(|c| c.is_ascii_digit()) || title.trim().is_empty() {
            return Err(problem());
        }
        let file = order.parent().unwrap_or(Path::new("")).join(name);
        let bytes = fs::read(&file).map_err(|e| format!("{}: {e}", file.display()))?;
        let (samples, rate) = mono::samples(&bytes)?;
        if rate != AUDIO_SAMPLING_RATE_HZ as u32 || samples.is_empty() || !samples.iter().all(|x| x.is_finite()) {
            return Err(format!("{name}: expected a complete raw mono performance at the engine rate"));
        }
        tracks.entry(track.to_owned()).or_default().push(Clip {
            title: title.to_owned(),
            words: labels(&file)?,
            samples,
        });
    }
    Ok(tracks)
}

fn scale(tracks: &Tracks, db: f64) -> Result<f64, String> {
    let peak = tracks
        .values()
        .flatten()
        .flat_map(|clip| clip.samples.iter())
        .map(|s| s.abs())
        .fold(0., f32::max);
    if tracks.is_empty() || !db.is_finite() || db > 0. {
        return Err("give at least one take and a peak at or below full scale".into());
    }
    if peak == 0. { return Ok(1.); }
    let gain = DECADE.powf(db / DB_AMPLITUDE) / f64::from(peak);
    if gain <= 0. || !gain.is_finite() {
        return Err("invalid peak".into());
    }
    Ok(gain)
}

fn assemble(id: &str, clips: &[Clip], gap: usize, gain: f64, key: &mut String) -> Result<Vec<f32>, String> {
    let mut track = Vec::new();
    let seconds = |samples: usize| samples as f64 / f64::from(AUDIO_SAMPLING_RATE_HZ);
    for (n, clip) in clips.iter().enumerate() {
        if n != 0 {
            track.try_reserve(gap).map_err(|e| e.to_string())?;
            track.resize(track.len() + gap, 0.);
        }
        let from = seconds(track.len());
        track.extend(clip.samples.iter().map(|&x| (f64::from(x) * gain) as f32));
        writeln!(key, "{id}\t{}\t{from:.6}\t{:.6}\t{}", n + 1, seconds(track.len()), clip.title).unwrap();
    }
    Ok(track)
}

/** Each directed compound performance already contains its own pauses.
A gap only separates independent items. Require a fresh destination. */
pub fn join(order: &str, directory: &str, gap: &str, peak: &str) -> Result<(), String> {
    let gap: f64 = gap.parse().map_err(|_| "gap between items in seconds")?;
    if !gap.is_finite() || gap < 0. {
        return Err("give a nonnegative gap".into());
    }
    let gap = (gap * f64::from(AUDIO_SAMPLING_RATE_HZ)).round() as usize;
    let db = peak.parse().map_err(|_| "peak in dBFS")?;
    let tracks = read(Path::new(order))?;
    let gain = scale(&tracks, db)?;
    let directory = Path::new(directory);
    fs::create_dir(directory).map_err(|e| format!("{}: {e}", directory.display()))?;
    let play = directory.join("Listen");
    let texts = directory.join("With text");
    fs::create_dir(&texts).map_err(|e| e.to_string())?;
    fs::create_dir(&play).map_err(|e| e.to_string())?;
    let reached = if gain == 1. && tracks.values().flatten().all(|clip| clip.samples.iter().all(|&v| v == 0.)) { f64::NEG_INFINITY } else { db };
    println!("gain {gain:.12} peak {reached} dBFS gap {gap} samples");
    let mut key = String::from("track\titem\tstart_s\tend_s\ttext\n");
    for (id, clips) in tracks {
        let heard = assemble(&id, &clips, gap, gain, &mut key)?;
        let wav = mono::wav(&heard, AUDIO_SAMPLING_RATE_HZ as u32)?;
        let path = play.join(format!("{id}.wav"));
        fs::write(&path, wav).map_err(|e| e.to_string())?;
        fs::copy(&path, texts.join(format!("{id}.wav"))).map_err(|e| e.to_string())?;
        fs::write(texts.join(format!("{id}.txt")), titled(&clips, gap)?).map_err(|e| e.to_string())?;
        let (check, rate) = mono::samples(&fs::read(&path).map_err(|e| e.to_string())?)?;
        if check != heard || rate != AUDIO_SAMPLING_RATE_HZ as u32 {
            return Err(format!("track {id} failed its WAVE round trip"));
        }
        println!(
            "track {id} items {} samples {} peak {:.8}",
            clips.len(),
            heard.len(),
            heard.iter().map(|v| v.abs()).fold(0., f32::max)
        );
    }
    fs::write(directory.join("Key.tsv"), key).map_err(|e| e.to_string())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn keep_the_time_of_a_wholly_silent_comparison() {
        let take = Clip { title: "pause".into(), words: vec![], samples: vec![0.; 480] };
        let tracks = BTreeMap::from([("01".to_string(), vec![take])]);
        let gain = scale(&tracks, -3.).unwrap();
        assert_eq!(gain, 1.);
        let mut key = String::new();
        assert_eq!(assemble("01", &tracks["01"], 0, gain, &mut key).unwrap(), [0.; 480]);
        assert!(key.contains("0.010000"));
        assert!(scale(&BTreeMap::new(), -3.).is_err());
    }

    #[test]
    fn preserve_the_intake_and_recovery_across_and_within_tracks() {
        let a = Clip {
            title: "a".into(),
            words: vec![],
            samples: vec![0., 0.0002, -0.4, 0.],
        };
        let b = Clip {
            title: "b".into(),
            words: vec![(1. / 48000., "call".to_owned())],
            samples: vec![0.002, 0.],
        };
        let c = Clip {
            title: "c".into(),
            words: vec![],
            samples: vec![0., 0.5],
        };
        let tracks = BTreeMap::from([("01".into(), vec![a, b]), ("02".into(), vec![c])]);
        let gain = scale(&tracks, 0.).unwrap();
        assert_eq!(gain, 2.);
        let mut key = String::new();
        assert_eq!(
            assemble("01", &tracks["01"], 2, gain, &mut key).unwrap(),
            [0., 0.0004, -0.8, 0., 0., 0., 0.004, 0.]
        );
        assert_eq!(assemble("02", &tracks["02"], 2, gain, &mut key).unwrap(), [0., 1.]);
        assert_eq!(key.lines().count(), 3);
        assert!(titled(&tracks["01"], 2).unwrap().contains("0.00015\tcall"));
        assert!(key.contains("01\t2\t0.000125\t"));
        assert!(scale(&tracks, 1.).is_err());
        assert!(scale(&BTreeMap::new(), 0.).is_err());
    }
}
