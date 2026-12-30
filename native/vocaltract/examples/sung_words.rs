/*!
    A blind comparison of consonants in the same short sung words. Give the body, MIDI pitch,
    seconds per syllable, manner, output directory, peak for the recognizer, threads and IPA
    words, each syllable separated by a dot. The model receives just the sound. Keep the
    unscaled sound and solver evidence beside its report, and a peak-matched WAV for listening.
    See research/SOFT_CONSONANTS_HANDOFF.md.
*/
use musebots_registry::arithmetic::{HALF, PAIR};
use musebots_vocaltract::{
    blend, corpora, measures::{self, READ_RATE}, part::{Note, Part}, parting, recorded, segments::is_nucleus,
    ssml, v24::{constants::AUDIO_SAMPLING_RATE_HZ, passive::{Breath, Trace}, performed, voice::Voice},
};
use serde_json::Value;
use std::{env, fs, path::Path, process::Command};

fn data(file: &str) -> Result<Value, String> {
    let text = fs::read_to_string(format!("{}/voices/{file}.json", musebots_vocaltract::home())).map_err(|e| e.to_string())?;
    serde_json::from_str(&text).map_err(|e| e.to_string())
}

fn run(cmd: &mut Command) -> Result<(), String> {
    let output = cmd.output().map_err(|e| e.to_string())?;
    if output.status.success() { Ok(()) } else { Err(String::from_utf8_lossy(&output.stderr).into()) }
}

/// Whisper hears one file at a time. No stimulus, phone list, previous reading or expected language model text is supplied.
fn hear(path: &Path, peak: f64, threads: &str, signal: &[f64]) -> Result<String, String> {
    let greatest = signal.iter().copied().map(f64::abs).fold(0.0, f64::max);
    if !(greatest > 0.0 && peak > 0.0 && peak < 1.0 && signal.iter().all(|x| x.is_finite())) {
        return Err("silence, nonfinite audio or invalid reference peak".into());
    }
    let pcm = path.with_extension("heard.f32");
    let wav = path.with_extension("wav");
    let bytes: Vec<_> = signal.iter().flat_map(|s| ((s * peak / greatest) as f32).to_le_bytes()).collect();
    fs::write(&pcm, bytes).map_err(|e| e.to_string())?;
    run(Command::new("ffmpeg").args(["-loglevel", "error", "-y", "-f", "f32le", "-ar", &READ_RATE.to_string(), "-ac", "1", "-i"]).arg(pcm).args(["-threads", "1", "-c:a", "pcm_s16le"]).arg(&wav))?;
    let model = env::var("MUSEBOTS_WHISPER_MODEL").map_err(|_| "set MUSEBOTS_WHISPER_MODEL to the fixed local model")?;
    run(Command::new("whisper-cli").args(["-m", &model, "-l", "en", "-np", "-nt", "-otxt", "-t", threads]).arg(&wav))?;
    fs::read_to_string(path.with_extension("wav.txt")).map(|s| s.trim().to_string()).map_err(|e| e.to_string())
}

/// Measure the whole phone, including a stop's closure. Also report the minimum passage and the range of glottal flow.
fn measure(samples: &[f64], breath: &[Breath], rate: f64, sounds: &[measures::Segment], heard: &[String]) -> Result<(), String> {
    let voicing = measures::voicing(samples, READ_RATE, sounds)?;
    let voiced: Vec<_> = sounds.iter().zip(voicing).filter_map(|(p, v)| (!p.phone.is_empty()).then_some(v[1])).collect();
    let keep: Vec<_> = sounds.iter().filter(|p| !p.phone.is_empty()).collect();
    let expected: Vec<_> = keep.iter().map(|p| p.phone.as_str()).collect();
    let labels: Vec<_> = heard.iter().map(String::as_str).collect();
    let beside = corpora::beside(&expected, &labels);
    let level = |i: usize| measures::loudness(samples, READ_RATE, (keep[i].begin_s, keep[i].end_s));
    let at = |s: f64| ((s * rate) as usize).min(breath.len());
    let (mut right, mut count, mut vowels) = (0, 0, 0);
    println!("target\theard\tC_dB\tV_dB\tC-V_dB\tmin_cm2\tflow_min\tflow_max\tvowel\tV_mid_voiced\tV_contact_share");
    for (i, phone) in keep.iter().enumerate() {
        let got = beside[i].map_or("-", |j| labels[j]);
        if is_nucleus(&phone.phone) {
            vowels += usize::from(got == phone.phone);
            continue;
        }
        let next = (i + 1..keep.len()).find(|&k| is_nucleus(&keep[k].phone)).ok_or("a consonant without a following vowel")?;
        let cut = &breath[at(phone.begin_s)..at(phone.end_s)];
        if cut.is_empty() { return Err(format!("no trace for {}", phone.phone)); }
        let least = cut.iter().map(|b| b.least).fold(f64::INFINITY, f64::min);
        let lo = cut.iter().map(|b| b.flow).fold(f64::INFINITY, f64::min);
        let hi = cut.iter().map(|b| b.flow).fold(f64::NEG_INFINITY, f64::max);
        let (c, v) = (level(i)?, level(next)?);
        let during = &breath[at(keep[next].begin_s)..at(keep[next].end_s)];
        if during.is_empty() { return Err(format!("no trace for {}", expected[next])); }
        let contact = during.iter().filter(|b| b.contact > 0.0).count() as f64 / during.len() as f64;
        println!("{}\t{got}\t{c:.2}\t{v:.2}\t{:.2}\t{least:.5}\t{lo:.2}\t{hi:.2}\t{}\t{:.2}\t{contact:.3}", phone.phone, c-v, expected[next], voiced[next]);
        count += 1;
        right += usize::from(got == phone.phone);
    }
    let words = expected.chunks_exact(PAIR * PAIR);
    let total = words.len();
    let hits = words.enumerate().filter(|(k, word)| {
        let i = k * word.len();
        beside[i].is_some_and(|j| word.iter().enumerate().all(|(n, p)| beside[i+n] == Some(j+n) && labels.get(j+n) == Some(p)))
    }).count();
    println!("matched {right}/{count} consonants, {vowels}/{} vowels, {hits}/{total} CVCV words, {} transcript phones", keep.len() - count, labels.len());
    Ok(())
}

fn main() -> Result<(), String> {
    let args: Vec<String> = env::args().skip(1).collect();
    let [body, midi, seconds, mode, folder, peak, threads, words @ ..] = args.as_slice() else { return Err("BODY MIDI SECONDS MODE OUT PEAK THREADS IPA...".into()) };
    if words.is_empty() { return Err("give CVCV words".into()); }
    let parse = |s: &str| s.parse::<f64>().ok().filter(|n| n.is_finite() && *n > 0.0).ok_or_else(|| format!("expected positive number, got {s}"));
    let (pitch, step) = (parse(midi)?, parse(seconds)?);
    let (speaking, singing) = (data("speaking")?, data("singing")?);
    let file = blend::Voices::read(&blend::voices_file())?.file(&blend::synthesis_home(), body)?;
    let config = parting::File::open()?;
    let returns = config.speakers.get(body).ok_or("unknown body")?;
    let reference = returns.pressures.iter().position(|p| *p == 1.0).ok_or("no ordinary pressure")?;
    let quiet = returns.levels_db[0] - returns.levels_db[reference];
    let (level, gap, register) = match mode.as_str() {
        "mf" => (0.0, 0.0, 0.0),
        "soft" => (quiet, 0.0, 0.0),
        "whispery" => (quiet, HALF, 0.0),
        "falsetto" => (0.0, 0.0, 1.0),
        _ => return Err("mf, soft, whispery or falsetto".into()),
    };
    let mut options = config.settings;
    let flat = ["0"; ssml::LEVELS].join(",");
    options.extend([format!("base_hz={}", speaking["baseHz"][body]), format!("f0_tau={}", singing["stream"]["f0TauS"]), format!("pitch_levels={flat}"), format!("volume_levels={flat}"), "intonation=none".into()]);
    let (voice, settings) = Voice::reader(&file, &options)?;
    let mut part = Part::default();
    for word in words {
        let (a,b) = word.split_once('.').filter(|(a,b)| !a.is_empty() && !b.is_empty() && !b.contains('.')).ok_or("give two syllables separated by a dot")?;
        for text in [a.to_string(), format!("{b} ")] {
            let at = part.notes.len() as f64 * step;
            part.notes.push(Note { at, end: Some(at + step), pitch, text, language: Some("en-us-fonipa".into()), pitched: vec![(0.0, 1.0)], level, breathy: vec![(0.0, gap)], register: vec![(0.0, register)], ..Note::default() });
        }
    }
    let mut reading = part.perform(Some("en-us"), &settings)?;
    let mut tract = voice.speaker.tract.clone();
    let tail = speaking["model"]["breath"]["tailS"].as_f64().ok_or("no tail")?;
    let performances = voice.perform(&mut reading, &settings, &mut tract, tail)?;
    let [said] = performances.as_slice() else { return Err("expected a single continuous phrase".into()) };
    let target: Vec<_> = said.sounds.iter().filter(|p| !p.phone.is_empty()).map(|p| p.phone.as_str()).collect();
    if target.len() != part.notes.len() * PAIR || !target.chunks_exact(PAIR).all(|p| !is_nucleus(p[0]) && is_nucleus(p[1])) {
        return Err(format!("need one onset and nucleus per syllable, got {target:?}"));
    }
    println!("{body} {mode} pitch {pitch} level {level:.2} gap {gap} register {register} {target:?} {:?}", reading.warnings);
    let rate = f64::from(AUDIO_SAMPLING_RATE_HZ);
    let step_rate = rate * voice.steps() as f64;
    let (audio, mut synth) = voice.sound(&tract, &said.score, &said.curves, Trace::breath());
    let breath = synth.passive.as_mut().ok_or("no physics trace")?.trace.take_breath();
    let signal = measures::thinned(&audio, rate)?;
    let path = Path::new(folder);
    fs::create_dir_all(path).map_err(|e| e.to_string())?;
    let name = format!("{body}-{mode}");
    let stem = path.join(&name);
    let report = reading.report("2.4", rate, -said.origin_s, &[(said.origin_s, Vec::new())], audio.len(), (0.0, 0.0));
    performed::written(path, &name, &(audio, report))?;
    let text = hear(&stem, parse(peak)?, threads, &signal)?;
    let recognized = if text.is_empty() { Vec::new() } else {
        ssml::read(&recorded::document(&text, "en-us"), &settings)?.phones.into_iter().map(|p| p.sampa).filter(|s| !s.is_empty()).collect()
    };
    println!("transcript {text:?} {recognized:?}");
    measure(&signal, &breath, step_rate, &said.sounds, &recognized)
}
