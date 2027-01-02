/*
    The vocal tract reads SSML aloud (src/ssml.rs): eSpeak NG's phones and timing, VocalTractLab's rules for their
    gestures, the document's pitches and volumes. Or it performs a part (src/part.rs): notes, each with its syllable, as
    MIDI 2.0's core reads them out of a clip, in JSON -- said in their rhythm, sung on their pitches as far as they are
    pitched, their lyrics in language= where they name none; and part=FILE writes a text's own rhythm as such a part, in
    the language= named. The settings SSML leaves to the reader asked for as key=value, none with
    a default: version -- 2.4 (JD2, M01 or W02, 48 kHz) --, oversampling -- 2.4's
    steps a sample (1 as 2.4 is, with its 12 kHz low-pass; 2 or more without it: docs/VOCAL_TRACT.md, "What the high band
    holds") -- and, where asked, solver=envelope|tree (2.4's each step solved in its own order, as where none
    is asked, or the tube's) --, base_hz, pitch_levels and volume_levels (five each, x-low to x-high and x-soft to x-loud, in
    semitones and decibels), f0_tau, intonation (whose pitch and loudness its vowels have over the document's: speakers
    for its language's recorded ones', src/accents.rs, where they are measured, else eSpeak NG's; espeak for eSpeak NG's
    pitch alone, none for the document's alone), timing (whose timing its sounds have: its language's recorded speakers', src/timing.rs, where they
    are measured and none is asked; timing=espeak for eSpeak NG's lengths), performer (which of those speakers it is, one by name or some
    with their shares, bdl:1,rms:3: src/corpora.rs `Performer`; all of them alike where none is asked), tail (how long (s) each utterance's score runs
    on past its end, its lungs letting go, so it rings down, not cut off), workers (the threads its geometry is made on, ahead of its acoustics: src/live.rs), mended (1 for
    VocalTractLab's bugs mended, 0 for its own: "Found in reading"; 2.4's noise's speed is held under sound's either
    way); acoustics=vocalwind for the passive core in place of 2.4's network with its fitted wall-loss law (VocalWind
    4.0, step 1 of 4), or acoustics=vocalfork for the same core with 2.4's loss laws (VocalFork 3.0:
    PassiveModel::acoustics) (src/v24/passive.rs; its physics' switches, walls= folds= reattachment= borda= velocity=
    tract= noise= account=, each 0 or 1, and losses=fitted|2.4|zk|viscous|thermal, overriding the name's:
    PassiveModel::take_switches; and how finely its trachea is laid, trachea=sections|fine|<cm>, one element to each of
    its sections where none is asked: PassiveModel::layout_switches; and cores=N, its step spread over so many
    performance cores, the same sound to the bit, one where none is asked: PassiveModel::cores,
    src/v24/passive/parallel.rs; and trace=FILE, on one core, each step's record -- the first utterance's at FILE, each
    later one's at FILE.N: passive::Trace, native/vocaltract/clicks.mjs). 2.4's body and larynx as vtl-stream takes
    them, each refused as it refuses them (src/v24/setup.rs): its anatomy (anatomy=none, age,MONTHS,male|female, the
    thirteen measures, or singer,...), fossa=, ventricle=, epilarynx=, subglottal=, airways=, the folds moved by the air
    (masses=, tension=, section=, covertissue=, closure=, fibres=, muscles=, margin=, film=, inertia=, pitchhold=, pitchmap=;
    their section where none is asked the one the body's returns were read on, voices/voice-returns.json) and
    lower-tract=; its sung folds (sungfolds=) or fold law (foldlaw=), contact= and
    jitter=. Folds the air moves are parted for each voiceless sound, and their breath led, by the body's own returns
    (src/parting.rs, voices/voice-returns.json). The habits of measured actors (actors=03:1,10:3, state=anger:0.5,
    way=breathy:0.4, reader=JD2:plain) supply a manner, a base_hz and a tail, the last two overridden where stated.
    Reader names the measured baseline for the habits. The body and its physics are still asked for separately.
    Where the calibrated muscles supply pitch feedback it follows only fully pitched notes outside laughter.
    pitchhold=1 keeps it throughout, pitchhold=0 leaves it off. Speech retains its pitch contour in either case.
    A setting given again holds over the one before it. Writes 32-bit float samples, raw, at the version's
    rate; says what its acoustics' thread cost, in instructions a sample, and, built with the feature `tally`, by the
    step's pieces (src/tally.rs); prints what it read as JSON: its rate, each phone, each mark, where each utterance begins, what was
    substituted -- times on the output's line, eSpeak's own plus the silence each score begins with.
      vtl-say JD2.speaker text.ssml out.f32 version=2.4 oversampling=1 base_hz=110 pitch_levels=-6,-3,0,3,6 \
              volume_levels=-12,-6,0,6,12 f0_tau=0.03 intonation=espeak tail=0.4 workers=2 mended=1

    With the measured section and exact solver, account=1 also reports contact work. The experimental
    contact-softening=H:R leaves fraction R of the transverse stiffness in the limit of large contact loss,
    halfway there at H erg/cm³. contact-dose= sets the starting dose. Each phrase inherits the last one's dose.
    respiration=reference adds lung recoil and lower airway resistance. motion= takes independent timed controls.
    See research/VOCALWIND_TECHNIQUES.md for technique=, respiration= and the material experiment. */
use musebots_vocaltract::blend::speaking;
use musebots_vocaltract::counters::Counts;
use musebots_vocaltract::part::Part;
use musebots_vocaltract::ssml::{self, Reading, Settings};
use musebots_vocaltract::tally;
use musebots_vocaltract::v24::constants::AUDIO_SAMPLING_RATE_HZ;
use musebots_vocaltract::v24::ema;
use musebots_vocaltract::v24::gestural::NUM_CHUNK_SAMPLES;
use musebots_vocaltract::v24::leaps;
use musebots_vocaltract::v24::passive::Trace;
use musebots_vocaltract::v24::swings;
use musebots_vocaltract::v24::tract::NUM_PARAMS;
use musebots_vocaltract::v24::voice::{asked, number, Voice};
use std::time::Instant;

/// Each utterance's sound, from where its score begins on eSpeak's time line (s).
type Sounded = Vec<(f64, Vec<f64>)>;

fn fail(e: impl std::fmt::Display) -> ! {
    eprintln!("vtl-say: {e}");
    std::process::exit(1)
}

/// A setting refused before anything is read.
fn refuse(e: impl std::fmt::Display) -> ! {
    eprintln!("vtl-say: {e}");
    std::process::exit(2)
}

/// The language a document or a part is in, whose mouth shapes its speaker reads it with (blend::speaking).
fn language<'a>(document: &'a str, args: &'a [String]) -> Option<&'a str> {
    asked(args, "language").or_else(|| document.split_once("xml:lang=\"")?.1.split('"').next())
}

/// The document read: a part of notes performed where it is one, in the language= named where its lyrics name none, else SSML in its manner; and the part it makes written, where part= asks.
fn read(document: &str, args: &[String], settings: &Settings) -> Result<Reading, String> {
    let performed = document.trim_start().starts_with('{');
    let mut reading = if performed { Part::from_json(document)?.perform(asked(args, "language"), settings)? } else { ssml::read(document, settings)? };
    if let Some(manner) = settings.manner.as_ref().filter(|_| !performed) {
        reading.retime(manner);
    }
    if let Some(file) = asked(args, "part") {
        let language = asked(args, "language").ok_or("part= writes a part in the language= named")?;
        std::fs::write(file, Part::of(&reading, language, settings).json()).map_err(|e| format!("part={file}: {e}"))?;
    }
    Ok(reading)
}

/*
    (trace=FILE: the first utterance's record there, each later one's at FILE.N, N its place in the reading: each traced
    from its first step to its last.)

    (score=FILE, for diagnosis: the score as the rules and the manner left it, in 2.4's own form -- a later score of the
    same reading written over an earlier, a reading spoken whole having one.)

    (leaps=FILE, for diagnosis: every slice of the tract whose air leaps as its utterances move it, and what in the tract's
    laying does it: v24::leaps; a sentence takes minutes.)

    (points=FILE: where the tongue's back, middle and tip, the lips and the jaw are from the first sound to the end of the last,
    the points an articulograph follows (v24::ema), x to the front and y up, cm, on the sound's own time line, in the form of
    native/listeners' `places`; a later utterance's at FILE.N.)

    (folds=FILE, for diagnosis: every sound whose folds swing where they are to stand, or stand where they are to swing, with
    how far apart they stood and the pressure across them: v24::swings. In trace='s place, on one core.)

    (account=1: the energy's account said at the score's end, erg -- what the breath gave, what the losses took, what the
    walls' and folds' motion gave: v24::passive::EnergyAccount.) */
/// 2.4's speaker's reading performed and sounded (v24::voice), what its acoustics cost and what its energy's account says told; and how long it took to read (s).
fn sounded(voice: &Voice, reading: &mut Reading, settings: &Settings, args: &[String], began: Instant) -> Result<(Sounded, f64, Option<usize>), String> {
    if let Some((model, _)) = &voice.core {
        eprintln!("vtl-say: {} at {} steps a sample", model.named(), voice.steps());
    }
    let mut tract = voice.speaker.tract.clone();
    let performed = tally::whole(tally::Piece::Planning, || voice.perform(reading, settings, &mut tract, number(args, "tail")?))?;
    let read_s = began.elapsed().as_secs_f64();
    let mut sounded = Vec::new();
    let mut cores = None;
    let mut history = musebots_vocaltract::v24::voice::History::default();
    let mut folds = String::new();
    for (n, said) in performed.into_iter().enumerate() {
        if let Some(file) = asked(args, "score") {
            std::fs::write(file, said.score.to_xml()).map_err(|e| format!("score={file}: {e}"))?;
        }
        if let Some(file) = asked(args, "leaps") {
            let postures: Vec<[f64; NUM_PARAMS]> = said.score.frames_of(&said.curves).iter().map(|(tract, _)| std::array::from_fn(|k| tract[k])).collect();
            let told = leaps::told(&mut voice.technique.motion.sounding(&tract).into_owned(), &postures, said.origin_s, NUM_CHUNK_SAMPLES as f64 / AUDIO_SAMPLING_RATE_HZ as f64);
            let file = if n == 0 { file.to_string() } else { format!("{file}.{n}") };
            std::fs::write(&file, told).map_err(|e| format!("leaps={file}: {e}"))?;
        }
        if let Some(file) = asked(args, "points") {
            let points = ema::coils();
            let frames = ema::places(&said.score, &said.curves, &mut voice.technique.motion.sounding(&tract).into_owned(), &points);
            let sounds = || said.sounds.iter().filter(|sound| !sound.phone.is_empty());
            let ends = [sounds().next().map(|sound| sound.begin_s), sounds().next_back().map(|sound| sound.end_s)];
            let [from, to] = ends.map(|s| ((s.unwrap_or_default() * ema::EMA_SAMPLING_RATE_HZ) as usize).min(frames.len()));
            let names: Vec<_> = points.iter().flat_map(|p| [format!("{} x", p.name), format!("{} y", p.name)]).collect();
            let start = said.origin_s + reading.reach_s + from as f64 / ema::EMA_SAMPLING_RATE_HZ;
            let places = serde_json::json!({"places": {"rate": ema::EMA_SAMPLING_RATE_HZ, "from": start, "names": names, "frames": frames[from..to]}});
            let file = if n == 0 { file.to_string() } else { format!("{file}.{n}") };
            std::fs::write(&file, places.to_string()).map_err(|e| format!("points={file}: {e}"))?;
        }
        let mut trace = match (n, asked(args, "trace")) {
            (_, Some(_)) if asked(args, "folds").is_some() => return Err("trace= and folds=: one record at a time".into()),
            (0, Some(file)) => Trace::file(file),
            (n, Some(file)) => Trace::file(&format!("{file}.{n}")),
            (_, None) if asked(args, "folds").is_some() => Trace::breath(),
            (_, None) => Trace::default(),
        };
        let openings = asked(args, "openings");
        if openings.is_some() {
            if asked(args, "trace").is_none() {
                return Err("openings= also needs trace=".into());
            }
            trace.follow_openings();
        }
        let from = Counts::now();
        let (audio, mut synth) = tally::whole(tally::Piece::Sound, || voice.sound_performed(&tract, reading, &said, trace, Some(&mut history)));
        if let Some(meter) = synth.glottis.masses.as_ref().and_then(|m| m.exposure.as_ref()) {
            eprintln!("vtl-say: {}", meter.report());
        }
        if let Some(lung) = synth.passive.as_ref().and_then(|p| p.respiration()) {
            eprintln!("vtl-say {}", lung.report());
        }
        if let Some(path) = openings {
            let path = if n == 0 { path.to_string() } else { format!("{path}.{n}") };
            synth.passive.as_ref().ok_or("openings= needs VocalWind acoustics")?.trace.write_openings(&path)?;
        }
        if let (Some(_), Some(passive)) = (asked(args, "folds"), synth.passive.as_mut()) {
            let did = said.swung(&passive.trace.take_breath(), f64::from(AUDIO_SAMPLING_RATE_HZ) * voice.steps() as f64)?;
            folds.push_str(&swings::told(&said.sounds, &did, said.origin_s));
        }
        let cost = Counts::now().zip(from).map(|(now, from)| now.since(&from));
        if let Some(a) = synth.passive.as_ref().and_then(|p| p.account.as_ref()) {
            if voice.masses.exact {
                eprintln!("vtl-say energy (erg) initial air {:.6e}, initial folds {:.6e}, integrated residual {:.6e}, air {:.6e}, sampled glottis {:.6e}, sampled jets {:.6e}",
                    a.initial_air, a.initial_folds, a.residual(), a.air_residual, a.edge_residual, a.jets_residual);
            }
            eprintln!(
                "vtl-say: the energy's account (erg): now {:.4e}, its peak {:.4e}; the lungs gave {:.4e}, the losses took {:.4e}, the walls and folds gave {:.4e} by the air they displaced and {:.4e} by the masses they changed; the folds hold {:.4e}, their damping took {:.4e}, the muscles gave {:.4e}, the air gave the folds {:.4e}; the walls at their strength's limit hold {:.4e}, at the most {:.4e}; the air cut off beside contacts holds {:.4e}, at the most {:.4e}; the identity's worst residual a step {:.2e} of the peak",
                a.energy, a.peak, a.lungs, a.losses, a.volumes, a.geometry, a.folds, a.folds_lost, a.muscles, a.exchanged, a.held, a.held_most, a.cut, a.cut_most, a.worst_residual / a.peak
            );
        }
        if voice.core.is_some() {
            let n = synth.cores();
            cores = Some(n);
            eprintln!("vtl-say: the passive core's acoustics on {n} core{}", if n == 1 { "" } else { "s" });
            if let Some(cost) = cost {
                eprintln!("vtl-say: its thread: {}", cost.report(audio.len() as f64, "sample", None));
            }
            let pieces = tally::json();
            if pieces != "null" {
                eprintln!("vtl-say: counted {pieces}");
            }
            if n > 1 {
                let (helped, all) = synth.helped();
                eprintln!("vtl-say: its main thread stepped {helped} of its other parts' {all} stages");
            }
        }
        sounded.push((said.origin_s, audio));
    }
    if let Some(file) = asked(args, "folds") {
        std::fs::write(file, folds).map_err(|e| format!("folds={file}: {e}"))?;
    }
    Ok((sounded, read_s, cores))
}

/*
    (cores= asked: its acoustics on so many performance cores, and the threads it starts with them, as the live
    engine's -- one core's time then a performance core's, as its crew's is.) */
fn main() {
    let mut args: Vec<String> = std::env::args().skip(1).collect();
    if asked(&args, "tail").is_none() {
        if let Some(reading) = musebots_vocaltract::speaking::requested(&args).unwrap_or_else(|e| refuse(e)) {
            args.push(format!("tail={}", reading.tail_s));
        }
    }
    if args.iter().any(|a| a.starts_with("cores=")) {
        musebots_vocaltract::counters::prefer_performance_cores();
    }
    let version = asked(&args, "version").unwrap_or_else(|| refuse("version= is asked for (none is assumed)"));
    let document = std::fs::read_to_string(&args[1]).unwrap_or_else(|e| fail(format!("{}: {e}", args[1])));
    let began = Instant::now();
    let (rate, lead_s, reading, (utterances, read_s, _)) = match version {
        "2.4" => {
            Settings::asked(&args).unwrap_or_else(|e| refuse(e));
            let (voice, settings) = tally::whole(tally::Piece::Speaker, || Voice::reader_with(&args[0], &args, |file| speaking(file, language(&document, &args)))).unwrap_or_else(|e| fail(e));
            let mut reading = tally::whole(tally::Piece::Reading, || read(&document, &args, &settings)).unwrap_or_else(|e| fail(e));
            let sounded = sounded(&voice, &mut reading, &settings, &args, began).unwrap_or_else(|e| fail(e));
            (f64::from(AUDIO_SAMPLING_RATE_HZ), reading.reach_s, reading, sounded)
        }
        x => refuse(format!("version={x}: expected 2.4")),
    };
    let out = reading.mixed(&utterances, rate, lead_s).unwrap_or_else(|e| fail(e));
    let wall_s = began.elapsed().as_secs_f64();
    #[cfg(feature = "tally")]
    eprintln!("vtl-say: {} f64 samples, local comparison {:016x}", out.len(), tally::sample_bits(&out));
    std::fs::write(&args[2], out.iter().flat_map(|x| (*x as f32).to_le_bytes()).collect::<Vec<u8>>()).unwrap_or_else(|e| fail(format!("{}: {e}", args[2])));
    println!("{}", reading.report(version, rate, lead_s, &utterances, out.len(), (read_s, wall_s)));
}
