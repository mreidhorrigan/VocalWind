/*!
    A blind comparison of consonants in the same short sung words. Give the body, MIDI pitch,
    seconds per syllable, manner, output directory, peak for the recognizer, threads and IPA
    words, each syllable separated by a dot. The model receives just the sound. Keep the
    unscaled sound and solver evidence beside its report, and a peak-matched WAV for recognition.
    --audition ORDER DIR PEAK THREADS gives every take in ORDER one common playback level.
    ORDER gives a track number and a raw take's filename without the .f32 suffix, tab separated.
    Set THREADS to zero to prepare the listening directory without automatic recognition.
    A manner of probe:ROW:GAP:REGISTER measures the vowel after each consonant on a
    zero-based row of voice-returns. It never sends the sound to the recognizer.
    With --fixed=BODY before the arguments, the breathy control uses that body's
    low-pressure [h] opening at all pressures in the in-memory trial only.
    With --posterior, transfer the breathy increment of the narrower triangle's
    resting area behind the vocal processes. Retain the consonant's parting.
    With --spoken, reproduce the old use of intervocalic [h] in singing.
    With --fixed-note, use the measured limit at the named pitch throughout
    the phrase, ignoring pitch transitions. With --late, remove the measured lead
    time from the consonants. With --tract, check against the same score in chest.
    With --vowels=men or --vowels=women, open [i] and [u] toward the
    next vowel by the default shares in voices/close-vowels.json.
    See research/SOFT_CONSONANTS_HANDOFF.md and research/SOFT_WORDS_HANDOFF.md.
*/
#[path = "sung_words/audition.rs"]
mod audition;
use musebots_registry::{arithmetic::{HALF, ONE, PAIR, THREE, TWO, ZERO}, pitch::midi_hz, units::SEMITONES_PER_OCTAVE};
use musebots_vocaltract::{
    blend, corpora, measures::{self, READ_RATE}, muscles, part::{Note, Part}, parting, recorded, segments::{is_nucleus, vowel_shape_on},
    ssml, v24::{constants::AUDIO_SAMPLING_RATE_HZ, gestural::CURVE_SAMPLING_RATE,
        glottis::{CHINK_AREA, FREQUENCY, LOWER_END_X, PRESSURE, REST_F0, REST_LENGTH, UPPER_END_X}, passive::{Breath, Trace}, performed, tract::VocalTract, voice::Voice},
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
    transcribe(path, threads, signal.iter().map(|s| (s * peak / greatest) as f32))
}

fn transcribe(path: &Path, threads: &str, samples: impl Iterator<Item = f32>) -> Result<String, String> {
    let pcm = path.with_extension("heard.f32");
    let wav = path.with_extension("wav");
    let bytes: Vec<_> = samples.flat_map(f32::to_le_bytes).collect();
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
    println!("target\theard\tC_dB\tV_dB\tC-V_dB\tmin_cm2\tflow_min\tflow_max\tvowel\tV_mid_voiced\tV_contact_share");
    for (i, phone) in keep.iter().enumerate() {
        let got = beside[i].map_or("-", |j| labels[j]);
        if is_nucleus(&phone.phone) {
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
    }
    report(&expected, &labels, &beside);
    Ok(())
}

/// One word needs the four requested phones in succession, with no intervening phone or substitution.
fn report(expected: &[&str], labels: &[&str], beside: &[Option<usize>]) {
    let right = |vowel| expected.iter().zip(beside).filter(|(phone, at)| {
        is_nucleus(phone) == vowel && at.and_then(|i| labels.get(i)) == Some(*phone)
    }).count();
    let count = expected.iter().filter(|s| !is_nucleus(s)).count();
    let words = expected.chunks_exact(PAIR * PAIR);
    let total = words.len();
    let hits = words.enumerate().filter(|(k, word)| {
        let i = k * word.len();
        beside[i].is_some_and(|j| word.iter().enumerate().all(|(n, p)| beside[i+n] == Some(j+n) && labels.get(j+n) == Some(p)))
    }).count();
    println!("matched {}/{count} consonants, {}/{} vowels, {hits}/{total} CVCV words, {} transcript phones",
        right(false), right(true), expected.len() - count, labels.len());
}

fn heard(text: &str, settings: &ssml::Settings) -> Result<Vec<String>, String> {
    if text.is_empty() { return Ok(Vec::new()) }
    Ok(ssml::read(&recorded::document(text, "en-us"), settings)?.phones.into_iter().map(|p| p.sampa).filter(|s| !s.is_empty()).collect())
}

/** Compare the commanded lung pressure with the actual drop across the folds.
    The ear reads the middle and final thirds independently of fold contact. */
fn returns_after(samples: &[f64], breath: &[Breath], rate: f64, said: &performed::Performed, label: &str) -> Result<(), String> {
    let (sounds, curves) = (&said.sounds, &said.curves);
    let swings = said.swung(breath, rate)?;
    let voicing = measures::voicing(samples, READ_RATE, sounds)?;
    let phones = sounds.iter().zip(voicing).zip(swings).filter(|((s, _), _)| !s.phone.is_empty()).collect::<Vec<_>>();
    let frame = |t: f64| ((t * rate) as usize).min(breath.len());
    let step = |t: f64| ((t * CURVE_SAMPLING_RATE as f64) as usize).min(curves.glottis[PRESSURE].len());
    for pair in phones.chunks_exact(PAIR) {
        let ((onset, _), _) = pair[0];
        let ((vowel, voiced), fold) = pair[1];
        let third = (vowel.end_s - vowel.begin_s) / THREE;
        let (from, to) = (vowel.begin_s + third, vowel.end_s - third);
        let during = &breath[frame(from)..frame(to)];
        let commands = step(from)..step(to);
        if during.is_empty() || commands.is_empty() { return Err("empty vowel middle".into()); }
        let mean = |control: usize| curves.glottis[control][commands.clone()].iter().sum::<f64>() / commands.len() as f64;
        let lungs = commands.clone().map(|i| curves.pressure_dpa(i)).sum::<f64>() / commands.len() as f64;
        let drop = during.iter().map(|b| b.under - b.over).sum::<f64>() / during.len() as f64;
        let db = measures::loudness(samples, READ_RATE, (from, to))?;
        let pitch = measures::pitches(samples, READ_RATE, &[vowel.begin_s, from, to, vowel.end_s])?[1];
        let hz = pitch.map_or("-".into(), |st| format!("{:.2}", TWO.powf(st / SEMITONES_PER_OCTAVE)));
        let off = fold.off_st.map_or("-".into(), |st| format!("{st:.2}"));
        let flow = during.iter().map(|b| b.flow).collect::<Vec<_>>();
        let contact = during.iter().map(|b| b.contact).collect::<Vec<_>>();
        let (period, repeats) = muscles::cycle(&flow, rate / mean(FREQUENCY));
        let touch = muscles::touching(&contact, period);
        let air = flow.iter().sum::<f64>() / flow.len() as f64;
        println!("return {label} {} {} {lungs:.1} {drop:.1} {:.5} {:.5} {:.3} {:.3} {hz} {db:.2} {:.3} {off} {} {repeats:.3} {touch:.3} {air:.2}",
            onset.phone, vowel.phone, mean(LOWER_END_X), mean(UPPER_END_X), voiced[1], voiced[PAIR], fold.stands_s, fold.as_meant());
    }
    Ok(())
}

/// The stream's sung close-vowel gesture at the same share on every such vowel.
fn open_vowels(tract: &mut VocalTract, singing: &Value, group: &str) -> Result<(), String> {
    let table = data("close-vowels")?;
    let shares = table["shares"][group]["default"].as_object().ok_or("no such group of recorded singers")?;
    let chains = singing["openToPitch"]["chains"]["default"].as_array().ok_or("missing default vowel chains")?;
    for (name, amount) in shares {
        let share = amount.as_f64().ok_or("missing close-vowel share")?;
        let toward = chains.iter().find(|c| c[0] == name.as_str()).and_then(|c| c[1].as_str()).ok_or("no more open vowel")?;
        let shape = |phone| vowel_shape_on(phone, |s| tract.shape(s).is_some())
            .and_then(|s| tract.shape(&s).map(|p| (s, p))).ok_or_else(|| format!("no shape for {phone}"));
        let ((own, a), (other, b)) = (shape(name)?, shape(toward)?);
        let place = tract.shapes.iter_mut().find(|(s, _)| *s == own).ok_or("no close vowel")?;
        place.1 = std::array::from_fn(|k| a[k] + share * (b[k] - a[k]));
        println!("vowel {own} toward {other} by {share}");
    }
    Ok(())
}

fn options(mut settings: Vec<String>, speaking: &Value, singing: &Value, body: &str) -> Vec<String> {
    let flat = ["0"; ssml::LEVELS].join(",");
    settings.extend([format!("base_hz={}", speaking["baseHz"][body]), format!("f0_tau={}", singing["stream"]["f0TauS"]), format!("pitch_levels={flat}"), format!("volume_levels={flat}"), "intonation=none".into()]);
    settings
}

fn main() -> Result<(), String> {
    let mut args = env::args().skip(1).peekable();
    let (mut posterior, mut compare, mut late, mut spoken, mut note, mut fixed) = (false, false, false, false, false, None);
    let mut vowels = None;
    while let Some(arg) = args.next_if(|arg| arg.starts_with("--")) {
        match arg.as_str() {
            "--audition" => return audition::make(&args.collect::<Vec<_>>()),
            "--posterior" => posterior = true,
            "--tract" => compare = true,
            "--late" => late = true,
            "--spoken" => spoken = true,
            "--fixed-note" => note = true,
            opt if opt.starts_with("--vowels=") => vowels = opt.strip_prefix("--vowels=").map(str::to_owned),
            _ => fixed = Some(arg.strip_prefix("--fixed=").ok_or_else(|| format!("unknown control {arg}"))?.to_owned()),
        }
    }
    let args: Vec<String> = args.collect();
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
        _ => {
            let fields = mode.split(':').collect::<Vec<_>>();
            let ["probe", row, gap, register] = fields.as_slice() else { return Err("mf, soft, whispery, falsetto or probe:ROW:GAP:REGISTER".into()) };
            let share = |s: &str| s.parse::<f64>().ok().filter(|x| (ZERO..=ONE).contains(x)).ok_or_else(|| format!("expected a fraction, got {s}"));
            let index = row.parse::<usize>().map_err(|e| e.to_string())?;
            let db = returns.levels_db.get(index).ok_or("pressure row outside the voice")?;
            (*db - returns.levels_db[reference], share(gap)?, share(register)?)
        }
    };
    let options = options(config.settings, &speaking, &singing, body);
    let (mut voice, mut settings) = Voice::reader(&file, &options)?;
    let opening = voice.opening_cm(midi_hz(pitch), register);
    println!("opening {body} {pitch} {register} rest {} Hz, extra {opening:?} cm", voice.speaker.glottis.statics[REST_F0].x);
    if spoken || fixed.is_some() || note { voice.open_muscles = None; }
    let table = settings.returns.as_mut().ok_or("missing reader returns")?;
    if late {
        for times in &mut table.back_s { times.fill(ZERO); }
    }
    if fixed.is_some() || note {
        let opening = if let Some(other) = &fixed {
            if note { return Err("choose --fixed or --fixed-note".into()); }
            let row = config.speakers.get(other).ok_or("unknown comparison body")?;
            row.at(row.pressures[0]).breathy_cm()
        } else { opening.ok_or("no measured opening")? };
        table.hisses_cm.get_mut(parting::BREATH).ok_or("missing [h]")?.fill(opening);
        println!("fixed {opening} cm");
    }
    let mut part = Part::default();
    for word in words {
        let (a,b) = word.split_once('.').filter(|(a,b)| !a.is_empty() && !b.is_empty() && !b.contains('.')).ok_or("give two syllables separated by a dot")?;
        for text in [a.to_string(), format!("{b} ")] {
            let at = part.notes.len() as f64 * step;
            part.notes.push(Note { at, end: Some(at + step), pitch, text, language: Some("en-us-fonipa".into()), pitched: vec![(0.0, 1.0)], level, breathy: vec![(0.0, gap)], register: vec![(0.0, register)], ..Note::default() });
        }
    }
    let mut reading = part.perform(Some("en-us"), &settings)?;
    if let Some(group) = vowels { open_vowels(&mut voice.speaker.tract, &singing, &group)?; }
    let mut tract = voice.speaker.tract.clone();
    let tail = speaking["model"]["breath"]["tailS"].as_f64().ok_or("no tail")?;
    let mut performances = voice.perform(&mut reading, &settings, &mut tract, tail)?;
    let [said] = performances.as_mut_slice() else { return Err("expected a single continuous phrase".into()) };
    if compare {
        let mut other = part.clone();
        for note in &mut other.notes { note.register.clear(); }
        let mut chest = other.perform(Some("en-us"), &settings)?;
        let mut fresh = voice.speaker.tract.clone();
        let control = voice.perform(&mut chest, &settings, &mut fresh, tail)?;
        let [base] = control.as_slice() else { return Err("unpaired register trial".into()) };
        println!("identical tract {} pressure {}", base.curves.tract == said.curves.tract,
            base.curves.glottis[PRESSURE] == said.curves.glottis[PRESSURE]);
    }
    if posterior {
        for note in &mut part.notes { note.breathy.clear(); }
        let mut plain = part.perform(Some("en-us"), &settings)?;
        let mut fresh = voice.speaker.tract.clone();
        let control = voice.perform(&mut plain, &settings, &mut fresh, tail)?;
        let [base] = control.as_slice() else { return Err("unpaired breathy trial".into()) };
        let length = voice.speaker.glottis.statics[REST_LENGTH].x;
        let (a, b) = (&mut said.curves.glottis, &base.curves.glottis);
        if a[PRESSURE] != b[PRESSURE] { return Err("unpaired breaths".into()); }
        for i in 0..a[PRESSURE].len() {
            let width = |row: &[Vec<f64>]| row[LOWER_END_X][i].min(row[UPPER_END_X][i]).max(ZERO);
            a[CHINK_AREA][i] += length * (width(a) - width(b));
            for k in [LOWER_END_X, UPPER_END_X] { a[k][i] = b[k][i]; }
        }
    }
    let target: Vec<_> = said.sounds.iter().filter(|p| !p.phone.is_empty()).map(|p| p.phone.as_str()).collect();
    if (fixed.is_some() || note) && target.iter().any(|&s| matches!(s, "h" | "h\\")) {
        return Err("the fixed-gap control requires words without an h".into());
    }
    if target.len() != part.notes.len() * PAIR || !target.chunks_exact(PAIR).all(|p| !is_nucleus(p[0]) && is_nucleus(p[1])) {
        return Err(format!("need one onset and nucleus per syllable, got {target:?}"));
    }
    println!("{body} {mode} pitch {pitch} level {level:.2} gap {gap} register {register} {target:?} {:?}", reading.warnings);
    let rate = f64::from(AUDIO_SAMPLING_RATE_HZ);
    let step_rate = rate * voice.steps() as f64;
    let (audio, mut synth) = voice.sound(&tract, &said.score, &said.curves, Trace::breath());
    let breath = synth.passive.as_mut().ok_or("no physics trace")?.trace.take_breath();
    let signal = measures::thinned(&audio, rate)?;
    if mode.starts_with("probe:") {
        return returns_after(&signal, &breath, step_rate, said, &format!("{body} {pitch} {mode}"));
    }
    let path = Path::new(folder);
    fs::create_dir_all(path).map_err(|e| e.to_string())?;
    let name = format!("{body}-{mode}");
    let stem = path.join(&name);
    let report = reading.report("2.4", rate, -said.origin_s, &[(said.origin_s, Vec::new())], audio.len(), (0.0, 0.0));
    performed::written(path, &name, &(audio, report))?;
    let text = hear(&stem, parse(peak)?, threads, &signal)?;
    let recognized = heard(&text, &settings)?;
    println!("transcript {text:?} {recognized:?}");
    measure(&signal, &breath, step_rate, &said.sounds, &recognized)
}
