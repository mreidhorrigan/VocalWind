/*! A blind pass through the saved notes at one level. Read unscaled
engine samples for both listening and measurement. Keep the recognizer's
input and each guess separate from the listening folder. */
use super::{corpora, data, fs, heard, is_nucleus, measures, parting, performed, report, ssml, transcribe, Value, AUDIO_SAMPLING_RATE_HZ, PAIR};
use musebots_registry::wave::mono;
use std::{
    collections::BTreeSet,
    fmt::Write,
    mem::size_of,
    path::{Path, PathBuf},
};

struct Take {
    id: String,
    stem: PathBuf,
    body: String,
    mode: String,
    samples: Vec<f32>,
    signal: Vec<f64>,
    phones: Vec<String>,
    text: String,
}

fn read_samples(bytes: &[u8], seconds: f64) -> Result<Vec<f32>, String> {
    let frames = bytes.chunks_exact(size_of::<f32>());
    if frames.len() == 0
        || !frames.remainder().is_empty()
        || !seconds.is_finite()
        || (frames.len() as f64 - seconds * f64::from(AUDIO_SAMPLING_RATE_HZ)).abs() > 1.
    {
        return Err("truncated or mistimed recording".into());
    }
    frames
        .map(|f| {
            let x = f32::from_le_bytes(f.try_into().unwrap());
            x.is_finite().then_some(x).ok_or_else(|| "nonfinite recording".to_string())
        })
        .collect()
}

fn text_of(rows: &[Value], seconds: f64) -> Result<(Vec<String>, String), String> {
    if rows.is_empty() || rows.len() % (PAIR * PAIR) != 0 {
        return Err("need complete words".into());
    }
    let mut text = String::new();
    let mut phones = Vec::new();
    let mut prior = 0.;
    for word in rows.chunks_exact(PAIR * PAIR) {
        let label = word[0]["ipa"]
            .as_str()
            .filter(|s| !s.is_empty() && !s.contains(['\t', '\n', '\r']))
            .ok_or("missing syllables")?;
        let at = word[0]["start"].as_f64().ok_or("missing onset")?;
        writeln!(text, "{at:.5}\t{label}").unwrap();
        for (k, row) in word.iter().enumerate() {
            let phone = row["sampa"].as_str().filter(|s| !s.is_empty()).ok_or("missing phone")?;
            let start = row["start"].as_f64().ok_or("missing start")?;
            let duration = row["duration"].as_f64().ok_or("missing length")?;
            if row["ipa"] != label
                || start < prior
                || start >= seconds
                || duration <= 0.
                || start + duration > seconds
                || is_nucleus(phone) != (k % PAIR == 1)
            {
                return Err(format!("not a timed CVCV word at {start}"));
            }
            prior = start;
            phones.push(phone.to_string());
        }
    }
    Ok((phones, text))
}

impl Take {
    fn read(parent: &Path, id: &str, source: &str) -> Result<Self, String> {
        let stem = parent.join(source);
        let name = stem.file_name().and_then(|s| s.to_str()).ok_or("missing name")?;
        let (body, mode) = name.split_once('-').ok_or("missing body or manner")?;
        let read = |ending| fs::read(stem.with_extension(ending)).map_err(|e| format!("{source}: {e}"));
        let key: Value = serde_json::from_slice(&read("json")?).map_err(|e| e.to_string())?;
        let rate = f64::from(AUDIO_SAMPLING_RATE_HZ);
        if key["rate"].as_f64() != Some(rate) {
            return Err(format!("{source}: wrong sample rate"));
        }
        let seconds = key["seconds"].as_f64().ok_or("missing duration")?;
        let samples = read_samples(&read("f32")?, seconds)?;
        let signal = measures::thinned(&samples.iter().copied().map(f64::from).collect::<Vec<_>>(), rate)?;
        let (phones, text) = text_of(key["phones"].as_array().ok_or("missing phones")?, seconds)?;
        Ok(Self {
            id: id.to_string(),
            body: body.to_string(),
            mode: mode.to_string(),
            stem,
            samples,
            signal,
            phones,
            text,
        })
    }

    fn recognize(&self, dir: &Path, threads: &str, gain: f64) -> Result<(), String> {
        let opts = performed::contour_options(parting::File::open()?.settings, &data("speaking")?, &data("singing")?, &self.body)?;
        let settings = ssml::Settings::asked(&opts)?;
        let words = transcribe(&dir.join(&self.id), threads, self.signal.iter().map(|s| (s * gain) as f32))?;
        let recognized = heard(&words, &settings)?;
        let labels = recognized.iter().map(String::as_str).collect::<Vec<_>>();
        let expected = self.phones.iter().map(String::as_str).collect::<Vec<_>>();
        println!("recognition {} {} {} {words:?} {labels:?}", self.id, self.body, self.mode);
        report(&expected, &labels, &corpora::beside(&expected, &labels));
        Ok(())
    }
}

fn peak(x: &[f32]) -> f64 {
    x.iter().map(|a| f64::from(a.abs())).fold(0., f64::max)
}

fn common_gain(takes: &[Take], target: f64) -> Result<f64, String> {
    let largest = takes
        .iter()
        .map(|t| peak(&t.samples).max(t.signal.iter().map(|s| s.abs()).fold(0., f64::max)))
        .fold(0., f64::max);
    if largest > 0. && target > 0. && target < 1. {
        Ok(target / largest)
    } else {
        Err("need a nonzero group peak and a reference in (0, 1)".into())
    }
}

fn tracks(order: &Path) -> Result<Vec<Take>, String> {
    let parent = order.parent().ok_or("missing list folder")?;
    let mut seen = BTreeSet::new();
    let list = fs::read_to_string(order).map_err(|e| e.to_string())?;
    list.lines()
        .filter(|s| !s.is_empty() && !s.starts_with('#'))
        .map(|row| {
            let (id, source) = row.split_once('\t').ok_or("order needs two columns")?;
            if id.is_empty() || !id.bytes().all(|b| b.is_ascii_digit()) || !seen.insert(id) || source.contains('\t') {
                return Err(format!("bad or repeated track number in {row}"));
            }
            Take::read(parent, id, source).map_err(|e| format!("{id} {source}: {e}"))
        })
        .collect()
}

fn save(path: &Path, takes: &[Take], gain: f64) -> std::io::Result<()> {
    let listen = path.join("Listen");
    let labelled = path.join("With text");
    fs::create_dir(path)?;
    fs::create_dir(&listen)?;
    fs::create_dir(&labelled)?;
    let mut key = String::from("track\tspeaker\tmanner\traw_peak\tgain\tsource\n");
    for t in takes {
        let scaled = t.samples.iter().map(|s| (f64::from(*s) * gain) as f32).collect::<Vec<_>>();
        let wav = mono::wav(&scaled, AUDIO_SAMPLING_RATE_HZ as u32).map_err(std::io::Error::other)?;
        for dir in [&listen, &labelled] {
            fs::write(dir.join(&t.id).with_extension("wav"), &wav)?;
        }
        fs::write(labelled.join(&t.id).with_extension("txt"), &t.text)?;
        writeln!(
            key,
            "{}\t{}\t{}\t{}\t{gain}\t{}",
            t.id,
            t.body,
            t.mode,
            peak(&t.samples),
            t.stem.display()
        )
        .unwrap();
    }
    fs::write(path.join("Key.tsv"), key)?;
    fs::write(listen.join("Listen.md"), "# Sung words\n\nStart quietly. Use one volume setting, with loudness matching off. Without looking at the key, jot down what you hear as syllables or words. Leave a question mark for each uncertain sound. Which syllables fade out? Which consonants or vowels are unclear?\n")
}

pub(super) fn make(args: &[String]) -> Result<(), String> {
    let [order, folder, reference, threads] = args else {
        return Err("--audition ORDER DIR PEAK THREADS".into());
    };
    let want = threads.parse::<usize>().map_err(|e| e.to_string())?;
    let takes = tracks(Path::new(order))?;
    let gain = common_gain(&takes, reference.parse::<f64>().map_err(|e| e.to_string())?)?;
    println!("one linear gain {gain} on {} recordings", takes.len());
    let path = Path::new(folder);
    save(path, &takes, gain).map_err(|e| e.to_string())?;
    if want > 0 {
        let dir = path.join("Recognition");
        fs::create_dir(&dir).map_err(|e| e.to_string())?;
        for take in takes {
            take.recognize(&dir, threads, gain)?;
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_quiet_take_and_a_silent_one_keep_their_levels() {
        let take = |x| Take {
            id: String::new(),
            stem: PathBuf::new(),
            body: String::new(),
            mode: String::new(),
            samples: vec![x],
            signal: vec![f64::from(x)],
            phones: Vec::new(),
            text: String::new(),
        };
        let mut takes = [take(-0.25), take(0.015625), take(0.)];
        let gain = common_gain(&takes, 0.5).unwrap();
        assert_eq!(gain, 2.);
        assert_eq!(takes.each_ref().map(|t| peak(&t.samples) * gain), [0.5, 0.03125, 0.]);
        takes[0].signal[0] = 0.5;
        assert_eq!(common_gain(&takes, 0.5), Ok(1.));
        assert!(common_gain(&takes[2..], 0.5).is_err());
    }

    #[test]
    fn reject_truncation_and_wrong_syllables() {
        let seconds = 1. / f64::from(AUDIO_SAMPLING_RATE_HZ);
        assert!(read_samples(&1f32.to_le_bytes(), seconds).is_ok());
        assert!(read_samples(&1f32.to_le_bytes()[..3], seconds).is_err());
        assert!(read_samples(&1f32.to_le_bytes(), 1.).is_err());
        assert!(read_samples(&f32::NAN.to_le_bytes(), seconds).is_err());
        let mut word = ["p", "E", "t", "a"]
            .into_iter()
            .enumerate()
            .map(|(k, s)| serde_json::json!({"ipa":"pɛ.ta", "sampa":s, "start":k as f64, "duration":1.}))
            .collect::<Vec<_>>();
        assert_eq!(text_of(&word, 4.).unwrap().1, "0.00000\tpɛ.ta\n");
        assert!(text_of(&word[..3], 4.).is_err());
        word[2]["sampa"] = Value::from("i");
        assert!(text_of(&word, 4.).is_err());
    }
}
