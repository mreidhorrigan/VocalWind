/*! Measure an IPA vowel, a Part or a spoken line with its physical trace.
For speech, language= selects the reading. phones=1 shows each event,
raw=1 keeps the original float samples. Only fully sung notes outside
laughter use pitch correction by default. bout=1 leaves it off for
the entire performance unless pitchhold=1 is requested. ID:own says a
line with that person's mouth shapes for its language (blend::speaking);
prepared=FILE uses that person's vtl-blend chart and hiss settings. ID:mixed
says it with any body vtl-blend weighed, at the speakers' pitches weighed, base_hz= where another is asked. A context
comparison puts complete performances at one common gain. A one-phrase
recording starts on its own score clock and includes the full decay
used by vtl-say. Only that reader adds the document's starting offset. */
#[path = "phonation/noise.rs"]
mod noise;
#[path = "phonation/context.rs"]
mod context;
#[path = "phonation/first.rs"]
mod first;
#[path = "phonation/characters.rs"]
mod characters;
#[path = "phonation/responses.rs"]
mod responses;
#[path = "phonation/line.rs"]
mod line;
#[path = "phonation/cycles.rs"]
mod cycles;
#[path = "phonation/reference.rs"]
mod reference;
#[path = "phonation/dictionaries.rs"]
mod dictionaries;
use musebots_registry::{
    arithmetic::{HALF, PAIR, TRIPLE, TWO},
    fourier::{hann, PartialPowers, Plan},
    units::DB_PER_BEL,
    wave::mono,
};
use musebots_vocaltract::{
    blend, measures, muscles, singers,
    part::{Note, Part},
    parting, ssml, yin,
    still::Still,
    technique::FoldSite,
    v24::{
        anatomy, constants::AUDIO_SAMPLING_RATE_HZ, gestural::CURVE_SAMPLING_RATE,
        glottis::{CHINK_AREA, FLUTTER, FREQUENCY, LOWER_END_X, REST_F0, UPPER_END_X},
        masses::{CYCLE_MEAN_CYCLES, FLUTTER_HZ, OCTAVE_CENTS}, passive::Trace, speaker::Speaker, tract::ADITUS, voice::{History, Voice},
    },
};
use std::{env, fs};

fn spectrum(samples: &[f64], rate: f64) -> impl Fn(f64, f64) -> Result<(f64, f64), String> {
    let size = samples.len().next_power_of_two();
    let mut re = vec![0.; size];
    let mut im = vec![0.; size];
    for (i, &s) in samples.iter().enumerate() {
        re[i] = s * hann(i, samples.len() - 1);
    }
    Plan::new(size, false).transform(&mut re, &mut im);
    move |low, high| {
        let bin = |x: f64| ((x * size as f64 / rate).ceil() as usize).min(size / PAIR);
        (bin(low)..bin(high))
            .map(|k| (k as f64 * rate / size as f64, re[k] * re[k] + im[k] * im[k]))
            .max_by(|a, b| a.1.total_cmp(&b.1))
            .ok_or_else(|| "empty band".into())
    }
}

/** Hann projection at one physical frequency. Return peak amplitudes,
including the window's coherent gain. With the negative Fourier sign,
a positive angular difference means the upper margin arrives later. */
fn component(ac: &[f64], rate: f64, hz: f64) -> [f64; PAIR] {
    let omega = std::f64::consts::TAU * hz / rate;
    let mut weight = 0.;
    let mut xy = [0.; PAIR];
    for (i, &u) in ac.iter().enumerate() {
        let (s, c) = (omega * i as f64).sin_cos();
        let w = hann(i, ac.len() - 1);
        weight += w;
        xy[0] += w * u * c;
        xy[1] -= w * u * s;
    }
    if weight > 0. { xy.map(|x| TWO * x / weight) } else { [0.; PAIR] }
}

fn lag_degrees(a: [f64; PAIR], b: [f64; PAIR]) -> f64 {
    (a[1] * b[0] - a[0] * b[1]).atan2(a[0] * b[0] + a[1] * b[1]).to_degrees()
}

/** Read motion separately in the walls and true vocal folds. A
spectral line in the output alone cannot identify its source. A
voiceless trill can have a moving supraglottal wall without periodic
glottal movement. Measure it in either case. */
fn margins(name: &str, rows: &[[f64; PAIR]], rate: f64, carrier: Option<f64>, natural: f64) -> Result<(), String> {
    use musebots_vocaltract::v24::tube::MIN_AREA_CM2;
    let mut phasors = [None; PAIR];
    for k in 0..PAIR {
        let mean = rows.iter().map(|r| r[k]).sum::<f64>() / rows.len() as f64;
        let min = rows.iter().map(|r| r[k]).fold(f64::INFINITY, f64::min);
        let under = rows.iter().filter(|r| r[k] < MIN_AREA_CM2).count();
        let ac: Vec<_> = rows.iter().map(|r| r[k] - mean).collect();
        let rms = (ac.iter().map(|x| x*x).sum::<f64>() / ac.len() as f64).sqrt();
        let low = CYCLE_MEAN_CYCLES * rate / ac.len() as f64;
        if low + rate / (ac.len() as f64) < HALF * rate {
            let (f, power) = spectrum(&ac, rate)(low, HALF * rate)?;
            if power > 0. && f > 0. {
                let lag = (rate / f).round() as usize;
                let score = muscles::repeats(&ac, lag);
                println!("{name} {k} wall peak {f:.2} Hz above {low:.2}, repeat {score:.5} at {:.2} Hz, RMS {rms:.6e} cm²", rate / lag as f64);
            }
        }
        let Some(carrier) = carrier.filter(|_| rms >= MIN_AREA_CM2) else {
            let why = if carrier.is_none() { "no periodic glottal opening" } else { "wall motion below one area floor" };
            println!("{name} {k} target {natural:.2} Hz, opening {mean:.5} ± {rms:.3e} cm², min {min:.5}, below floor {under}/{}, {why}, no ratio", rows.len());
            continue;
        };
        let xy = component(&ac, rate, carrier);
        if xy[0].hypot(xy[1]) >= MIN_AREA_CM2 { phasors[k] = Some(xy); }
        let peak = spectrum(&ac, rate);
        let (f, _) = peak(rate / ac.len() as f64, TWO * carrier.max(natural))?;
        let mut orders = PartialPowers::new(rate, HALF * carrier, PAIR);
        let ratio = orders.measure(&ac);
        let d = DB_PER_BEL * (ratio[0] / ratio[1]).log10();
        println!("{name} {k} target {natural:.2} Hz, opening {mean:.5} ± {rms:.6} cm², min {min:.5}, below floor {under}/{}, maximum {f:.2} Hz, half/carrier {d:+.2} dB", rows.len());
    }
    if let (Some(f), [Some(a), Some(b)]) = (carrier, phasors) {
        println!("{name} upper lags lower by {:+.1}° at {f:.2} Hz", lag_degrees(a, b));
    }
    Ok(())
}

/** Peaks independent of the score, over the same window and up
to the audio Nyquist limit. Require as many cycles as the pitch
diagnostic. A peak alone need not be the fundamental. */
fn peak(xs: &[f64], rate: f64, low: f64, high: f64) -> Result<f64, String> {
    let (hz, power) = spectrum(xs, rate)(low, high)?;
    Ok(if power > 0. { hz } else { 0. })
}

fn centred(mut x: Vec<f64>) -> Vec<f64> {
    let mean = x.iter().sum::<f64>() / x.len() as f64;
    for v in &mut x { *v -= mean; }
    x
}

/** Measure left against right in the same band as the two heights.
The common frequency is the largest area line. Each side's peak
and the repeatability at the common period remain independent. */
fn lateral_motion(rows: &[[[f64; PAIR]; PAIR]], rate: f64, [low, high]: [f64; PAIR], common: Option<f64>) -> Result<(), String> {
    let count = rows.len() as f64;
    for (k, edge) in ["lower", "upper"].into_iter().enumerate() {
        let sides = [0, 1].map(|side| centred(rows.iter().map(|v| v[side][k]).collect()));
        let rms = sides.each_ref().map(|s| (s.iter().map(|x| x * x).sum::<f64>() / count).sqrt());
        let difference = sides[0].iter().zip(&sides[1]).map(|(left, right)| (left - right) * (left - right)).sum::<f64>();
        let apart = (difference / count).sqrt();
        let peaks = [peak(&sides[0], rate, low, high)?, peak(&sides[1], rate, low, high)?];
        let own = std::array::from_fn::<_, PAIR, _>(|i| {
            let [a, b] = component(&sides[i], rate, peaks[i]);
            a.hypot(b)
        });
        println!("bilateral {edge} left/right RMS {rms:.8?} cm, difference RMS {apart:.8} cm, peaks Hz {peaks:.2?}, cm {own:.8?}");
        let Some(frequency) = common else { continue };
        let lag = (rate / frequency).round() as usize;
        let [a, b] = sides.each_ref().map(|s| component(s, rate, frequency));
        let amplitudes = [a, b].map(|[x, y]| x.hypot(y));
        let repeats = sides.each_ref().map(|s| muscles::repeats(s, lag));
        if amplitudes.iter().all(|&v| v > 0.) {
            println!("bilateral {edge} right lags left by {:+.2}° at area peak {frequency:.2} Hz, peaks {amplitudes:.7?} cm, repeat {repeats:.5?}", lag_degrees(a, b));
        }
    }
    Ok(())
}

fn motion_peaks(label: &str, rows: &[musebots_vocaltract::v24::passive::EdgeMotion], solver_rate: f64,
    breath: &[musebots_vocaltract::v24::passive::Breath], rate: f64, audio: Option<&[f64]>, sides: Option<&[[[f64; PAIR]; PAIR]]>) -> Result<(), String> {
    let low = CYCLE_MEAN_CYCLES * solver_rate / rows.len() as f64;
    let high = HALF * rate;
    if low + solver_rate / rows.len() as f64 >= high { return Ok(()); }
    let ac = centred(breath.iter().map(|b| b.gap).collect());
    let frequency = peak(&ac, solver_rate, low, high)?;
    let margins = [0, 1].map(|k| centred(rows.iter().map(|v| v.offset_cm[k]).collect()));
    if let Some(audio) = audio {
        println!("peak Hz above {low:.2} lower {:.2} upper {:.2} area {frequency:.2} sound {:.2}",
            peak(&margins[0], solver_rate, low, high)?, peak(&margins[1], solver_rate, low, high)?, peak(&centred(audio.to_vec()), rate, low, high)?);
    }
    let [re, im] = component(&ac, solver_rate, frequency);
    let resolved = frequency > 0. && re.hypot(im) >= musebots_vocaltract::v24::tube::MIN_AREA_CM2;
    if let Some(pair) = sides {
        lateral_motion(pair, solver_rate, [low, high], resolved.then_some(frequency))?;
    }
    if resolved {
        let lag = (solver_rate / frequency).round() as usize;
        let [a, b] = margins.each_ref().map(|s| component(s, solver_rate, frequency));
        let amplitudes = [a, b].map(|[x, y]| x.hypot(y));
        let repeats = margins.each_ref().map(|s| muscles::repeats(s, lag));
        if amplitudes.iter().all(|&v| v > 0.) {
            println!("{label} upper lags lower by {:+.2}° at area peak {frequency:.2} Hz, peaks {amplitudes:.7?} cm, repeat {repeats:.5?}", lag_degrees(a, b));
        }
    }
    Ok(())
}

/** Strongest resolved line in a band between neighbouring half orders.
Allow the vibrating folds to depart from the pitch command. */
fn bands(samples: &[f64], rate: f64, note: f64, measured: Option<f64>, harmonic: usize) -> Result<(), String> {
    let pick = spectrum(samples, rate);
    let report = |basis: &str, hz: f64| -> Result<(), String> {
        let width = hz * HALF * HALF;
        let peak = |centre: f64| pick(centre - width, centre + width);
        let half = peak(hz * HALF)?;
        let carrier = peak(hz)?;
        let relative = |p: f64| DB_PER_BEL * (p / carrier.1).log10();
        print!("{basis} {hz:.2} Hz, carrier band {:.2} Hz, ¼–¾ band {:.2} Hz {:+.2} dB", carrier.0, half.0, relative(half.1));
        if let Ok(focus) = peak(hz * harmonic as f64) {
            println!(", partial {harmonic} {:.2} Hz {:+.2} dB", focus.0, relative(focus.1));
        } else {
            println!(", partial {harmonic} unresolved");
        }
        Ok(())
    };
    report("note", note)?;
    if let Some(hz) = measured { report("area repeat", hz)?; }
    Ok(())
}

/// How a body of several speakers is named after the one whose walls it has.
const MIXED: &str = "mixed";

/** One reference subject or a singer drawn on that subject. Keep the measured walls,
airways and pockets together. Draw the tract and fold dimensions independently. */
fn subject(spec: &str, options: &mut Vec<String>) -> Result<(String, String), String> {
    let voices = blend::Voices::read(&blend::voices_file())?;
    let (id, draw) = spec.split_once(':').map_or((spec, None), |(id, draw)| (id, Some(draw)));
    let file = voices.file(&blend::synthesis_home(), id)?;
    let Some(draw) = draw else { return Ok((id.into(), file)) };
    let entry = &voices.speakers[id];
    options.retain(|s| !s.starts_with("tissue="));
    options.extend([format!("tissue={}", entry.walls), format!("airways={}", entry.walls)]);
    if let Some([a, b]) = entry.fossae {
        options.push(format!("fossa={},{},{},{}", a.length_cm, a.volume_cm3, b.length_cm, b.volume_cm3));
    }
    if !matches!(draw, "own" | MIXED) {
        let (name, quantiles) = draw.split_once(':').ok_or("BODY is ID, ID:own, ID:mixed or ID:TYPE:TRACT,FOLDS")?;
        let (a, b) = quantiles.split_once(',').ok_or("two quantiles")?;
        let q = |s: &str| s.parse::<f64>().ok().filter(|x| (0.0..=1.0).contains(x)).ok_or("expected a quantile");
        let model = Speaker::read(&file)?;
        let bodies = singers::bodies();
        let c = bodies.chorister(name, [q(a)?, q(b)?], &anatomy::of(&model.tract), model.glottis.statics[REST_F0].x, bodies.reach_of("en", [id]))?;
        let tract = c.measures.map(|x| x.to_string()).join(",");
        options.extend([format!("anatomy=singer,{tract}"), format!("vocal-folds=length:{}", c.rest_length)]);
        println!("draw {name} tract {:.2} mm, folds {:.2} mm, rest {:.4} cm, {:?}", c.tract_mm, c.folds_mm, c.rest_length, c.held);
    }
    Ok((id.into(), file))
}

fn excursions(name: &str, track: &[f64], dt: f64) {
    if track.len() < PAIR { return }
    let mean = track.iter().sum::<f64>() / track.len() as f64;
    let cents: Vec<_> = track.iter().map(|p| p - mean).collect();
    let rms = (cents.iter().map(|c| c * c).sum::<f64>() / cents.len() as f64).sqrt();
    let at = FLUTTER_HZ.map(|hz| TWO * PartialPowers::new(dt.recip(), hz, 1).measure(&cents)[0].sqrt() / cents.len() as f64);
    println!("{name} {rms:.2} cents RMS, components {at:.2?} cents at {FLUTTER_HZ:?} Hz");
}

/** Repeat the pitch measurement independently on the glottal aperture. Read
the area period by autocorrelation over two running-mean spans centred at
each YIN step. Report modulation only on uninterrupted voiced tracks. */
fn fluctuations(sound: &[f64], rate: f64, begin: f64, end: f64, gap: &[f64], hz: f64) -> Result<(), String> {
    let dt = yin::TIME_STEP_S;
    let times: Vec<_> = (0..=((end - begin) / dt) as usize).map(|k| begin + k as f64 * dt).collect();
    let Some(track) = measures::pitches(sound, rate, &times)?.into_iter().collect::<Option<Vec<_>>>() else { return Ok(()) };
    excursions("pitch", &track.iter().map(|v| v * parting::CENTS_ST).collect::<Vec<_>>(), dt);
    let span = (TWO * CYCLE_MEAN_CYCLES * rate / hz).ceil() as usize;
    let step = (rate * dt).round() as usize;
    let cycles = gap.windows(span).step_by(step).map(|window| muscles::cycle(window, rate / hz));
    if let Some(values) = cycles.map(|(period, r)| (r > 0.).then(|| OCTAVE_CENTS * (rate / period).log2())).collect::<Option<Vec<_>>>() {
        excursions("area pitch", &values, dt);
    }
    Ok(())
}

fn write(path: &str, audio: &[f64], peak: f64, raw: bool) -> Result<(), String> {
    if audio.is_empty() || !audio.iter().all(|a| a.is_finite()) { return Err("empty or non-finite take".into()) }
    if path == "-" { return Ok(()) }
    let divisor = if raw || peak == 0. { 1. } else { TWO * peak };
    let pcm = audio.iter().map(|s| (s / divisor) as f32).collect::<Vec<_>>();
    if !pcm.iter().all(|x| x.is_finite()) { return Err("out of range for floating-point WAVE".into()) }
    fs::write(path, mono::wav(&pcm, AUDIO_SAMPLING_RATE_HZ as u32)?).map_err(|e| e.to_string())
}

#[test]
fn an_intact_silent_take_is_still_a_recording() {
    assert!(write("-", &[0.; 480], 0., true).is_ok());
    assert!(write("-", &[], 0., true).is_err());
    assert!(write("-", &[f64::NAN], 0., true).is_err());
}

fn main() -> Result<(), String> {
    let args: Vec<_> = env::args().skip(1).collect();
    let (body, pitch, seconds, ipa, technique, partial, modulation, path, extra) = match args.as_slice() {
        [command, language] if command == "inventory" => return dictionaries::inspect(language),
        [command, file, trace] if command == "review" => return noise::review(file,trace),
        [command, key, heard] if command == "first" => return first::report(key,heard),
        [command, table] if matches!(command.as_str(), "characters" | "words") => return characters::report(table, command),
        [command, key, heard] if command == "responses" => return responses::report(key,heard),
        [command, order, destination, gap, peak] if command == "context" => return context::join(order,destination,gap,peak),
        [command, phone] if command == "reference" => return reference::measure(phone),
        [body, kind, content, technique, path, extra @ ..] if matches!(kind.as_str(), "part" | "say") =>
            (body, kind.as_str(), "", content, technique, "", "", path, extra),
        [body, pitch, seconds, ipa, technique, partial, modulation, path, extra @ ..] =>
            (body, pitch.as_str(), seconds.as_str(), ipa, technique, partial.as_str(), modulation.as_str(), path, extra),
        _ => {
        return Err("BODY MIDI SECONDS IPA TECHNIQUE PARTIAL MODULATION_HZ OUT.wav|- [reader settings] or BODY part|say FILE|TEXT TECHNIQUE OUT.wav|- [before=old.wav] [reader settings] or inventory LANGUAGE < lines.txt or characters|words TRANSCRIPT.tsv or first|responses ANSWERS.tsv LISTENER.tsv or context ORDER DIR GAP_S PEAK_DBFS or review RAW.wav|- TRACE (mono-48k.f64le on stdin for -) or reference VOWEL|bout < mono-16k.f64le".into()); }
    };
    let positive = |s: &str| s.parse::<f64>().ok().filter(|x| x.is_finite() && *x > 0.).ok_or_else(|| format!("bad positive number {s}"));
    let line = matches!(pitch, "part" | "say");
    let (height, duration) = if line { (0., 0.) } else { (positive(pitch)?, positive(seconds)?) };
    let singing: serde_json::Value = serde_json::from_str(include_str!("../voices/singing.json")).map_err(|e| e.to_string())?;
    let speaking: serde_json::Value = serde_json::from_str(include_str!("../voices/speaking.json")).map_err(|e| e.to_string())?;
    let mut options = parting::File::open()?.settings;
    let (id, original) = subject(body, &mut options)?;
    let prepared = musebots_vocaltract::v24::voice::asked(extra, "prepared");
    let file = prepared.unwrap_or(&original);
    let mut base_hz = speaking["baseHz"][&id].as_f64().ok_or_else(|| format!("{id}: no speaking pitch"))?;
    if prepared.is_some() {
        let voices = blend::Voices::read(&blend::voices_file())?;
        let weights = voices.body(file, &Speaker::read(file)?.root)?;
        if body.ends_with(MIXED) {
            base_hz = blend::speaking_hz(&weights)?;
            options.extend(voices.beside(&weights)?);
        } else if !body.ends_with(":own") || !matches!(&weights[..], [(one, w)] if one == &id && *w > 0.) {
            return Err("prepared= needs ID:mixed, or ID:own with that same single speaker from vtl-blend".into())
        }
    } else if body.ends_with(MIXED) { return Err("ID:mixed needs prepared=".into()) }
    let levels = ["0"; ssml::LEVELS].join(",");
    options.extend([
        format!("technique={technique}"),
        format!("base_hz={base_hz}"),
        if line { format!("f0_tau={}", singing["stream"]["f0TauS"]) } else { "f0_tau=0".into() },
        format!("pitch_levels={levels}"),
        format!("volume_levels={levels}"),
        "intonation=none".into(),
    ]);
    let before = extra.iter().find_map(|s| s.strip_prefix("before="));
    let interval = extra.iter().find_map(|s| s.strip_prefix("interval_s=")).map(|s| {
        let (a, b) = s.split_once(':').ok_or("interval_s needs start:end in seconds")?;
        let (a, b) = (a.parse::<f64>().map_err(|_| "interval_s start")?, positive(b)?);
        if line || !(a >= 0. && b <= duration && b - a >= yin::TIME_STEP_S) {
            return Err("interval_s needs a single held vowel and at least one pitch hop inside its duration".into());
        }
        Ok::<_, String>((a, b))
    }).transpose()?;
    let sources = extra.iter().any(|s| s == "sources=1");
    let raw = extra.iter().any(|s| s == "raw=1");
    let bout = extra.iter().any(|s| s == "bout=1");
    let part = if pitch == "part" {
        let bytes = fs::read(ipa).map_err(|e| e.to_string())?;
        Some(serde_json::from_slice::<Part>(&bytes).map_err(|e| e.to_string())?)
    } else { None };
    if bout { options.push("pitchhold=0".into()); }
    let phones = extra.iter().any(|s| s == "phones=1");
    let language = musebots_vocaltract::v24::voice::asked(extra, "language").unwrap_or("en-us");
    let phone_bands = extra.iter().any(|s| s == "bands=1");
    let edges = extra.iter().any(|s| s == "edges=1");
    let period = extra.iter().find_map(|s| s.strip_prefix("profile_s=")).map(positive).transpose()?.or((line && edges).then_some(yin::TIME_STEP_S));
    if period.is_some_and(|p| p < yin::TIME_STEP_S) { return Err("profile_s shorter than YIN step".into()); }
    let lips = extra.iter().any(|s| s == "lips=1");
    let shapes = extra.iter().any(|s| s == "shapes=1");
    options.extend(extra.iter().filter(|s| !s.starts_with("before=") && !s.starts_with("profile_s=") && !s.starts_with("interval_s=") && !s.starts_with("language=") && !s.starts_with("prepared=") && !matches!(s.as_str(), "sources=1" | "lips=1" | "bands=1" | "shapes=1" | "edges=1" | "raw=1" | "phones=1" | "bout=1")).cloned());
    let said = Some(language).filter(|_| prepared.is_none() && line && body.ends_with(":own"));
    let (voice, settings) = Voice::reader_with(file, &options, |file| blend::speaking(file, said))?;
    let mut reading = match pitch {
        "say" => ssml::read(&musebots_vocaltract::recorded::document(ipa, language), &settings)?,
        "part" => part.ok_or("missing part")?.perform(Some(language), &settings)?,
        _ => {
            let mut part = Part::default();
            part.notes.push(Note { pitch: height, text: ipa.clone(), language: Some("en-us-fonipa".into()), end: Some(duration), pitched: vec![(0., 1.)], ..Note::default() });
            part.perform(Some("en-us"), &settings)?
        }
    };
    if pitch == "say" {
        if let Some(manner) = settings.manner.as_ref() { reading.retime(manner); }
    }
    if phones {
        for p in &reading.phones {
            println!("phone\t{}\t{:.4}\t{:.4}\t{}\t{}", p.text.unwrap_or_default(), p.start_s, p.duration_s, p.ipa, p.sampa);
        }
        for &(ms, st) in &reading.intonation { println!("tone\t{ms:.1}\t{st:.3}"); }
        for warning in &reading.warnings { println!("warning\t{warning}"); }
        if path == "-" && !(shapes || lips || sources || phone_bands || edges || period.is_some()) { return Ok(()) }
    }
    let mut tract = voice.speaker.tract.clone();
    let tail = speaking["model"]["breath"]["tailS"].as_f64().ok_or("missing breath tail")?;
    let phrases = voice.perform(&mut reading, &settings, &mut tract, tail)?;
    let [said] = phrases.as_slice() else { return Err("give one continuous phrase".into()) };
    let holding = voice.pitch_control(&reading, said);
    let first = holding(0.);
    let mut previous = first;
    let mut mixed = false;
    let step = musebots_vocaltract::v24::synth::NUM_CHUNK_SAMPLES as f64 / f64::from(AUDIO_SAMPLING_RATE_HZ);
    for i in 0..(said.score.duration_s() / step).ceil() as usize {
        let at = i as f64 * step;
        let held = holding(at);
        if i == 0 || held != previous {
            println!("feedback\t{at:.5}\t{held}");
            previous = held;
            mixed |= held != first;
        }
    }
    println!("pitch hold {}", if mixed { "mixed" } else if first { "true" } else { "false" });
    if phones {
        context::words(&reading, said.origin_s, language.ends_with("-fonipa"));
        for s in &said.sounds { println!("timed\t{:.5}\t{:.5}\t{}", s.begin_s, s.end_s, s.phone); }
    }
    if shapes || lips {
        if shapes { line::shapes(said, voice.technique.motion.sounding(&tract).into_owned(), &options); }
        if lips { line::lips(said, voice.technique.motion.sounding(&tract).into_owned()); }
        if path == "-" && !sources { return Ok(()) }
    }
    let trace = if sources { Trace::breath().with_sources() } else { Trace::breath() };
    let stride = AUDIO_SAMPLING_RATE_HZ as usize * voice.steps() / CURVE_SAMPLING_RATE as usize;
    let trace = if edges { trace.with_edges(stride) } else if period.is_some() { trace.with_postures(stride) } else { trace };
    let mut history = History::default();
    let (audio, mut synth) = voice.sound_performed(&tract, &reading, said, trace, line.then_some(&mut history));
    let rate = f64::from(AUDIO_SAMPLING_RATE_HZ);
    if let Some(meter) = synth.glottis.masses.as_ref().and_then(|m| m.exposure.as_ref()) {
        println!("{}", meter.report());
    }
    if let Some(memory) = synth.glottis.masses.as_ref().and_then(|m| m.cover_memory.as_ref()) {
        println!("{}", memory.report());
    }
    let core = synth.passive.as_mut().ok_or("missing trace")?;
    if let Some(r) = core.respiration() {
        println!("{}", r.report());
    }
    if let Some(a) = core.account.as_ref() {
        let residual = a.residual();
        let (newton, unsettled) = synth.glottis.masses.as_ref().map_or((0, 0), |m| (m.newton_steps, m.unsettled));
        println!("erg fold solver signed {:.5e} positive {:.5e}, Newton {newton}, unresolved steps {unsettled}", a.folds_residual, a.positive_folds_residual);
        println!("erg turbulence residual {:.5e} worst {:.5e}", a.jets_residual, a.worst_jets);
        println!("erg initial air {:.5e} folds {:.5e}, air residual {:.5e}, glottal edge {:.5e} worst {:.5e}", a.initial_air, a.initial_folds, a.air_residual, a.edge_residual, a.worst_edge);
        println!("erg lungs {:.6e}, muscles {:.6e}, tract {:.6e}, air and fold losses {:.6e} {:.6e}, stored {:.6e}", a.lungs, a.muscles, a.tract, a.losses, a.folds_lost, a.energy + a.folds);
        println!("erg residual {residual:.4e}, peak {:.4e}, largest step errors air {:.4e} folds {:.4e}", a.peak, a.worst_residual, a.worst_folds_residual);
    }
    for site in FoldSite::BOTH {
        let name = site.name();
        if let Some((_, areas)) = core.slit_openings(site) {
            let low = [0, 1].map(|i| areas.iter().map(|r| r[i]).fold(f64::INFINITY, f64::min));
            let under = [0, 1].map(|i| areas.iter().filter(|r| r[i] < 0.).count());
            println!("{name} whole minima {low:.6?} cm², negative samples {under:?}");
            if let Some(c) = core.slit_contact(site) {
                println!("{name} contact steps {:?} pressure peak dPa {:.4?} impulse dPa s {:.6?} command work {:.6e} loss {:.6e} erg, worst gap work {:.4e}, unresolved {}", c.steps, c.peak_dpa, c.impulse_dpa_s, c.work, c.loss, c.worst, c.unresolved);
            }
        }
        if let Some([given, back]) = core.slit_spring_work(site) {
            if given != 0. || back != 0. {
                println!("{name} bulk stiffness work {given:+.6e} {back:+.6e} erg within geometry work");
            }
        }
        if let Some(c) = core.slit_cover(site) {
            println!("{name} cover {:.5} cm, modulus {:.3} dyn/cm² viscosity {:.5} dyn s/cm²", c.thickness_cm, c.modulus, c.viscosity);
            println!("{name} normal strain min {:.6?} max {:.6?} heat {:.6?} erg, during contact {:.6?} erg", c.strain_min, c.strain_max, c.heat, c.in_contact);
        }
        if let Some(s) = core.slit_shear(site) {
            use musebots_vocaltract::v24::constants::VENTRICULAR_MUCOSA_LINEAR;
            if s.reference_hz > 0. {
                println!("{name} mucosa at {:.4} Hz fraction {:.5} depth {:.6} cm, G {:.3} dyn/cm² viscosity {:.5} dyn s/cm²", s.reference_hz, s.fraction, s.depth_cm, s.modulus, s.viscosity);
            }
            if let Some(limit) = s.limit {
                println!("{name} shear limit {limit:.6}, peak including history {:.6}, retained {:.6}, released {:.6e} erg", s.largest_strain, s.retained(), s.softening_erg);
            }
            println!("{name} shear peak {:.6}, above {VENTRICULAR_MUCOSA_LINEAR} for {:.6} of {:.6} s, heat {:.6e} erg", s.peak, s.beyond_s, s.duration_s, s.loss);
        }
        if let Some([local, coupled]) = core.slit_modes(site) {
            println!("{name} final unloaded Hz, separate {local:.2?}, coupled {coupled:.2?}");
        }
    }
    let peak = audio.iter().copied().map(f64::abs).fold(0., f64::max);
    if raw { write(path, &audio, peak, true)?; }
    let finish = || if raw { Ok(()) } else { write(path, &audio, peak, false) };
    let breath = core.trace.take_breath();
    if phones { line::listened(&said.sounds, &audio, rate)?; }
    if phone_bands { line::bands(said, &audio, rate)?; }
    if let Some(period) = period {
        let moving_inlet = (said.curves.tract.len() > ADITUS).then(|| voice.technique.motion.sounding(&tract).into_owned());
        line::profile(said, &audio, rate, &breath, voice.steps(), period, core, moving_inlet, Some(voice.technique.motion.sounding(&tract).into_owned()))?;
    }
    if let Some(drives) = core.trace.take_sources() {
        line::sources(said, &audio, rate, &breath, &drives, voice.steps())?;
    }
    let laughing = voice.technique.laughing();
    if bout || laughing {
        line::bout(said, &audio, rate, &breath, voice.steps())?;
    }
    if bout {
        line::flow(&audio, rate, &breath, voice.steps())?;
        println!("{body} {pitch} {ipa} {technique} peak {peak:.5}, {:?}", reading.warnings);
        return finish()
    }
    if line {
        println!("{body} {pitch} {ipa} {technique} peak {peak:.5}, {:?}", reading.warnings);
        let tuning = line::Tuning { notes: &reading.notes, laugh: laughing.then_some(&voice.technique.laugh) };
        line::measure(said, &audio, rate, &breath, voice.steps(), before, tuning)?;
        return finish()
    }
    let (index, vowel) = said.sounds.iter().enumerate().find(|(_, s)| s.part == measures::Part::Nucleus).ok_or("missing vowel")?;
    let centre = HALF * (vowel.begin_s + vowel.end_s);
    let (begin, end) = interval.unwrap_or((HALF * (vowel.begin_s + centre), HALF * (centre + vowel.end_s)));
    let t = interval.map_or(centre, |(a, b)| HALF * (a + b));
    if interval.is_some() { println!("measurement {begin:.5} to {end:.5} s, voicing thirds and work over the original spans"); }
    let middle = (t * CURVE_SAMPLING_RATE as f64).round() as usize;
    let hz = said.curves.glottis[FREQUENCY][middle];
    let shape: Vec<_> = said.curves.tract.iter().map(|lane| lane[middle]).collect();
    let mut sounding = voice.technique.motion.sounding(&tract);
    let tract = sounding.to_mut();
    tract.calculate(&shape);
    let mut still = Still::new(&tract, &options);
    let natural = core.ventricular_openings().map(|(hz, _)| hz);
    if natural.is_some() || core.slit_openings(FoldSite::Aryepiglottic).is_some() {
        let frame: Vec<_> = said.curves.glottis.iter().map(|lane| lane[middle]).collect();
        still = still.supraglottal_frame(&voice.technique, natural, &frame)?;
        if let Some(lengths) = voice.technique.ventricular_lengths(&tract.tube()) {
            println!("ventricular mid-vowel lengths below, through, above {lengths:.5?} cm");
        }
    }
    let poles = still.resonances(&tract.tube(), TRIPLE);
    println!("{body} [{ipa}] {technique} command {hz:.2} Hz, resting poles at {t:.4} s {poles:.1?} Hz, {:?}", reading.warnings);
    let p = said.curves.pressure_dpa(middle);
    let [lower, upper, chink, flutter] = [LOWER_END_X, UPPER_END_X, CHINK_AREA, FLUTTER].map(|k| said.curves.glottis[k][middle]);
    println!("command {p:.1} dPa, lower/upper {lower:.4}/{upper:.4} cm, chink {chink:.4} cm², flutter {flutter:.2}%");
    let clip = |r: f64| (begin * r) as usize..(end * r) as usize;
    let b = breath.get(clip(rate * voice.steps() as f64)).filter(|a| !a.is_empty()).ok_or("empty trace")?;
    let contact = b.iter().map(|b| b.contact).sum::<f64>() / b.len() as f64;
    let pressure = b.iter().map(|b| b.under - b.over).sum::<f64>() / b.len() as f64;
    let level = measures::loudness(&audio, rate, (begin, end))?;
    if !level.is_finite() || !contact.is_finite() || !pressure.is_finite() || peak == 0. {
        return Err("silent or unstable".into());
    }
    let span = if interval.is_some() { "measured interval" } else { "middle half" };
    println!("{span} {level:.2} dB, average contact {contact:.5} cm², mean pressure difference {pressure:.2} dPa, whole peak {peak:.5}");
    let flow = b.iter().map(|s| s.flow).sum::<f64>() / b.len() as f64;
    let under = b.iter().map(|s| s.under).sum::<f64>() / b.len() as f64;
    let area = b.iter().map(|s| s.gap).sum::<f64>() / b.len() as f64;
    let spread = (b.iter().map(|s| (s.gap - area).powi(2)).sum::<f64>() / b.len() as f64).sqrt();
    let steps = voice.steps();
    let gap: Vec<_> = b.iter().step_by(steps).map(|s| s.gap).collect();
    if let Some(rows) = core.trace.edges() {
        let r = rate * steps as f64;
        let edges = rows.get(clip(r)).ok_or("incomplete edge motion")?;
        println!("edges middle seconds, front closed, lower then upper half range cm, Hz and repeat");
        line::edges(t, edges, r, hz);
        let sides = core.trace.margins().map(|p| p.get(clip(r)).ok_or("incomplete bilateral motion")).transpose()?;
        motion_peaks("true", edges, r, b, rate, Some(&audio[clip(rate)]), sides)?;
        if let Some(state) = core.trace.posture((t * r).round() as usize) {
            println!("edge posture fraction {:.6}, medial height {:.7} cm, hold {:.3} cents", state.edge_fraction, state.thickness_cm, state.hold_cents);
        }
    }
    let moving = spread >= musebots_vocaltract::v24::tube::MIN_AREA_CM2;
    let (lag, repeat) = if moving { muscles::cycle(&gap, rate / hz) } else { (rate / hz, 0.) };
    let measured = (moving && repeat > 0.).then_some(rate / lag);
    let voiced = measures::voicing(&audio, rate, &said.sounds)?;
    let periodic = if measured.is_some() { format!("area repeat {repeat:.4} at {:.2} Hz", rate / lag) } else if moving { "no area repeat in pitch search".into() } else { "motion smaller than one area floor".into() };
    println!("subglottal {under:.1} dPa, flow {flow:.2} cm³/s, area {area:.5} ± {spread:.6} cm², {periodic}, voiced thirds {:?}", voiced[index]);
    for site in FoldSite::BOTH {
        let Some((natural, rows)) = core.slit_openings(site) else { continue };
        let aligned = line::aligned_slit(rows, breath.len())?;
        let r = rate * steps as f64;
        margins(site.name(), &aligned[clip(r)], r, measured, natural)?;
        if moving {
            let contact = line::aligned_slit(core.slit_touches(site).unwrap(), breath.len())?;
            let loads = core.slit_loads(site).map(|x| line::aligned_slit(x, breath.len())).transpose()?;
            cycles::Interval {
                breath: b, rows: &aligned[clip(r)], contact: &contact[clip(r)], rate: r,
                edges: core.trace.edges().map(|e| &e[clip(r)]), loads: loads.map(|x| &x[clip(r)]),
            }.adjacent(site.name(), 1);
        }
    }
    if !moving {
        println!("no carrier-relative ratios for negligible movement of the true folds");
        return finish()
    }
    fluctuations(&audio, rate, begin, end, &gap, hz)?;
    let modulation = positive(modulation)?;
    if modulation >= rate * HALF { return Err("modulation exceeds the measured band".into()) }
    let power: Vec<_> = audio[clip(rate)].iter().map(|v| v*v).collect();
    let total = power.iter().sum::<f64>();
    let envelope: Vec<_> = power.iter().map(|p| p - total / power.len() as f64).collect();
    let relative = PartialPowers::new(rate,modulation,1).measure(&envelope)[0].sqrt() / total;
    println!("power modulation at {modulation} Hz relative to DC {relative:.4}");
    bands(&audio[clip(rate)], rate, hz, measured, partial.parse().map_err(|_| "integer partial")?)?;
    finish()
}
