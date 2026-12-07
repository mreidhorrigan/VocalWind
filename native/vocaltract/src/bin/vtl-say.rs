// The vocal tract reads SSML aloud (src/ssml.rs): eSpeak NG's phones and timing, VocalTractLab's rules for their
// gestures, the document's pitches and volumes. The settings SSML leaves to the reader asked for as key=value, none with
// a default: version -- 2.3 (its speaker JD3, 44.1 kHz) or 2.4 (JD2, M01 or W02, 48 kHz) --, oversampling -- 2.4's
// steps a sample (1 as 2.4 is, with its 12 kHz low-pass; 2 or more without it: docs/VOCAL_TRACT.md, "What the high band
// holds"; 1 for 2.3) -- and, where asked, solver=envelope|tree (2.4's each step solved in its own order, as where none
// is asked, or the tube's) --, base_hz, pitch_levels and volume_levels (five each, x-low to x-high and x-soft to x-loud, in
// semitones and decibels), f0_tau, intonation (espeak for eSpeak NG's own over the document's pitches, none for the
// document's alone), tail (how long (s) each utterance's score runs on past its end, its lungs letting go, so it rings
// down, not cut off), workers (the threads its geometry is made on, ahead of its acoustics: src/live.rs), mended (1 for
// VocalTractLab's bugs mended, 0 for its own: "Found in reading"; 2.4's noise's speed is held under sound's either
// way); acoustics=vocalwind for the passive core in place of 2.4's network with its fitted wall-loss law (VocalWind
// 4.0, step 1 of 4), or acoustics=vocalfork for the same core with 2.4's loss laws (VocalFork 3.0:
// PassiveModel::acoustics) (src/v24/passive.rs; its physics' switches, walls= folds= reattachment= borda= velocity=
// tract= noise= account=, each 0 or 1, and losses=fitted|2.4|zk|viscous|thermal, overriding the name's:
// PassiveModel::take_switches; and how finely its trachea is laid, trachea=sections|fine|<cm>, one element to each of
// its sections where none is asked: PassiveModel::layout_switches; and cores=N, its step spread over so many
// performance cores, the same sound to the bit, one where none is asked: PassiveModel::cores,
// src/v24/passive/parallel.rs; and trace=FILE, on one core, each step's record -- the first utterance's at FILE, each
// later one's at FILE.N: passive::Trace, native/vocaltract/clicks.mjs). 2.4's body and larynx as vtl-stream takes
// them, each refused as it refuses them (src/v24/setup.rs): its anatomy (anatomy=none, age,MONTHS,male|female, the
// thirteen measures, or singer,...), fossa=, ventricle=, epilarynx=, subglottal=, airways=, the folds moved by the air
// (masses=, tension=, covertissue=, closure=, fibres=, muscles=, margin=, film=, inertia=, pitchhold=, pitchmap=) and
// lower-tract=; its sung folds (sungfolds=) or fold law (foldlaw=), contact= and
// jitter=. A setting given again holds over the one before it. Writes 32-bit float samples, raw, at the version's
// rate; prints what it read as JSON: its rate, each phone, each mark, where each utterance begins, what was
// substituted -- times on the output's line, eSpeak's own plus the silence each score begins with.
//   vtl-say JD3.speaker text.ssml out.f32 version=2.3 oversampling=1 base_hz=110 pitch_levels=-6,-3,0,3,6 \
//           volume_levels=-12,-6,0,6,12 f0_tau=0.03 intonation=espeak tail=0.4 workers=2 mended=1
//   vtl-say JD2.speaker text.ssml out.f32 version=2.4 oversampling=2 ...
use musebots_vocaltract::f0_targets;
use musebots_vocaltract::gestural::{Gesture, GestureSequence, CURVE_SAMPLING_RATE, DEFAULT_TIME_CONSTANT_S, F0, LUNG_PRESSURE, NUM_CHUNK_SAMPLES};
use musebots_vocaltract::live;
use musebots_vocaltract::manner::Manner;
use musebots_vocaltract::ssml::{self, Settings, RULES_REACH_S};
use musebots_vocaltract::v24::setup;
use std::time::Instant;

fn json(s: &str) -> String {
    let mut o = String::from("\"");
    for c in s.chars() {
        match c {
            '"' => o += "\\\"",
            '\\' => o += "\\\\",
            c if (c as u32) < 0x20 => o += &format!("\\u{:04x}", c as u32),
            c => o.push(c),
        }
    }
    o + "\""
}

/// The tail: the score run on, its lungs' last target -- none: they let go -- held for it, every curve still approaching
/// its last target. (Its last frame held instead kept a voice that ends voiced vibrating on the pressure left in it,
/// some 11 dPa, for good: a floor at -98 dBFS after "Ja, sehr schön!".)
fn run_on(lungs: &mut GestureSequence, tail: f64) {
    let tau_s = lungs.gestures.last().map(|g| g.tau_s).unwrap_or(DEFAULT_TIME_CONSTANT_S);
    lungs.gestures.push(Gesture { duration_s: tail, d_val: 0.0, slope: 0.0, s_val: String::new(), tau_s, neutral: false });
}

/// And its pitch through the tail: the F0 tier's last target, played on at its slope to the score's end `until`, kept
/// within the pitches the voice has (f0_targets::run_on: the line to their edge, and the edge from there).
fn run_on_pitch(f0: &mut GestureSequence, until: f64, pitches: (f64, f64)) -> Result<(), String> {
    let values = f0_targets::range(f0, pitches)?;
    f0_targets::run_on(&mut f0.gestures, until, values);
    Ok(())
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    // (cores= asked: its acoustics on so many performance cores, and the threads it starts with them, as the live
    // engine's -- one core's time then a performance core's, as its crew's is.)
    if args.iter().any(|a| a.starts_with("cores=")) {
        musebots_vocaltract::counters::prefer_performance_cores();
    }
    // (A setting given again holds over the one before it, as the acoustics' switches and vtl-stream's do: a
    // trial's over a tool's own.)
    let get = |k: &str| -> String {
        args.iter().rev().find_map(|a| a.strip_prefix(&format!("{k}=")).map(str::to_string)).unwrap_or_else(|| {
            eprintln!("vtl-say: {k}= is asked for (none is assumed)");
            std::process::exit(2)
        })
    };
    let num = |k: &str| -> f64 { get(k).parse().unwrap_or_else(|_| panic!("{k}: not a number")) };
    // (2.4's each step's system solved in its own order, as 2.4 solves it, or the tube's own, solver=tree: the same
    // equations, as accurate -- research/VOCAL_TRACT_REALTIME_PLAN.md, 1.)
    let solver = match args.iter().rev().find_map(|a| a.strip_prefix("solver=")) {
        None | Some("envelope") => musebots_vocaltract::v24::tds::Solver::Envelope,
        Some("tree") => musebots_vocaltract::v24::tds::Solver::Tree,
        Some(x) => {
            eprintln!("vtl-say: solver={x}: envelope (2.4's order) or tree (the tube's own)");
            std::process::exit(2)
        }
    };
    let five = |k: &str| -> [f64; 5] {
        let v: Vec<f64> = get(k).split(',').map(|x| x.trim().parse().unwrap_or_else(|_| panic!("{k}: not numbers"))).collect();
        v.try_into().unwrap_or_else(|_| panic!("{k}: five values"))
    };
    let settings = Settings {
        base_hz: num("base_hz"),
        pitch_levels_st: five("pitch_levels"),
        volume_levels_db: five("volume_levels"),
        f0_tau_s: num("f0_tau"),
        intonation: match get("intonation").as_str() {
            "espeak" => true,
            "none" => false,
            x => panic!("intonation={x}: espeak or none"),
        },
        // (The manner it is spoken in, where one is asked: manner=KEY:VALUE,... -- src/manner.rs.)
        manner: Manner::asked(&args).unwrap_or_else(|e| {
            eprintln!("vtl-say: {e}");
            std::process::exit(2)
        }),
    };
    let version = get("version");
    let oversampling = num("oversampling") as usize;
    let workers = num("workers") as usize;
    let tail = num("tail");
    let mended = num("mended") != 0.0;
    let doc = std::fs::read_to_string(&args[1]).expect("the document");
    let t0 = Instant::now();
    let mut reading = ssml::read(&doc, &settings).unwrap_or_else(|e| {
        eprintln!("vtl-say: {e}");
        std::process::exit(1)
    });
    // (A manner's lengths: each phone's, before any rule sees them.)
    if let Some(manner) = &settings.manner {
        reading.retime(manner);
    }
    // Each utterance's audio and where its score begins on eSpeak's line; the version's rate and the silence each of its
    // scores begins with.
    let fail = |e: String| -> ! {
        eprintln!("vtl-say: {e}");
        std::process::exit(1)
    };
    // (The folds moved by the air, where asked, each setting checked against the others: src/v24/setup.rs Masses.)
    let folds = setup::masses_asked(&args).unwrap_or_else(|e| fail(e));
    let (rate, lead, utterances, read_s): (f64, f64, Vec<(f64, Vec<f64>)>, f64) = match version.as_str() {
        "2.3" => {
            use musebots_vocaltract::speaker::Speaker;
            use musebots_vocaltract::synth::Synthesizer;
            use musebots_vocaltract::tds::TdsModel;
            use musebots_vocaltract::tract::VocalTract;
            if oversampling != 1 {
                fail("oversampling: 2.3 is stepped at its own rate alone (oversampling=1)".into());
            }
            if settings.manner.is_some() {
                fail("manner= is laid on 2.4's scores (version=2.4)".into());
            }
            // (2.4's larynx, folds and lower tract refused, as vtl-stream refuses them.)
            setup::refused_on_2_3(&args, &folds).and_then(|_| setup::larynx_asked(&args, false)?.refused_on_2_3()).unwrap_or_else(|e| fail(e));
            let mut speaker = Speaker::read(&args[0]).unwrap_or_else(|e| panic!("{e}"));
            let mut tract = VocalTract::from_xml(speaker.root.child("vocal_tract_model").expect("a vocal tract")).unwrap_or_else(|e| panic!("{e}"));
            tract.mended = mended;
            speaker.glottis.mended = mended;
            // (the pitches its voice has, its glottis's pitch control's range: the reader asks none beyond them)
            let pitch = &speaker.glottis.control[musebots_vocaltract::glottis::FREQUENCY];
            let pitches = (pitch.min, pitch.max);
            let scores = reading.scores(&settings, &mut tract, pitches).unwrap_or_else(|e| fail(e));
            let read_s = t0.elapsed().as_secs_f64();
            let neutral: Vec<f64> = speaker.glottis.control.iter().map(|p| p.neutral).collect();
            let made = scores
                .into_iter()
                .map(|(origin, mut score)| {
                    run_on(&mut score.seq[LUNG_PRESSURE], tail);
                    let until = score.duration_s();
                    run_on_pitch(&mut score.seq[F0], until, pitches).unwrap_or_else(|e| fail(e));
                    let frames = score.frames(&tract, &speaker.glottis.shapes, &neutral);
                    let mut synth = Synthesizer::new(speaker.glottis.clone(), TdsModel::new());
                    (origin, live::render(&tract, &mut synth, &frames, NUM_CHUNK_SAMPLES, workers, 8))
                })
                .collect();
            (44100.0, RULES_REACH_S, made, read_s)
        }
        "2.4" => {
            use musebots_vocaltract::v24::speaker::Speaker;
            use musebots_vocaltract::v24::synth::Synthesizer;
            use musebots_vocaltract::v24::tds::TdsModel;
            let mut speaker = Speaker::read(&args[0]).unwrap_or_else(|e| panic!("{e}"));
            speaker.tract.mended = mended;
            speaker.glottis.mended = mended;
            // (Its body and its larynx as asked, laid as every program lays them: its anatomy (anatomy=none,
            // age,MONTHS,male|female, the thirteen measures or a singer's), fossa, ventricle, epilarynx, subglottal
            // system and airways, the folds moved by the air and its lower tract; its sung folds or fold law, their
            // contact and their jitter -- src/v24/setup.rs.)
            setup::lay_body(&mut speaker, &args, &folds, &args[0]).unwrap_or_else(|e| fail(e));
            let larynx = setup::larynx_asked(&args, folds.on).unwrap_or_else(|e| fail(e));
            let mut tract = speaker.tract.clone();
            // (acoustics=vocalwind or vocalfork: the passive core's acoustics and its glottis's band-limited jitter, at
            // the steps its physics asks or more, its loss law as the name asks, built as every program builds it:
            // src/v24/passive.rs, setup::vocalwind; else 2.4's network)
            let switches = musebots_vocaltract::v24::passive::PassiveModel::acoustics(&args);
            let mut fork = switches.as_ref().map(|switches| setup::vocalwind(&speaker.tract, &speaker.glottis, TdsModel::new().options, switches));
            if let Some((model, needed)) = fork.as_ref() {
                eprintln!("vtl-say: {} at {} steps a sample", model.named(), (*needed).max(oversampling));
            }
            // (the pitches its voice has: its glottis's pitch control's range, without its ceiling where the passive
            // core plays it; the reader asks none beyond them)
            let pitches = musebots_vocaltract::v24::synth::pitches(&speaker.glottis, fork.is_some());
            let scores = reading.scores_v24(&settings, &mut tract, pitches).unwrap_or_else(|e| fail(e));
            let read_s = t0.elapsed().as_secs_f64();
            // (trace=FILE: the first score's record there, each later one's at FILE.N, N its place in the reading)
            let traced = args.iter().rev().find_map(|a| a.strip_prefix("trace=")).map(str::to_string);
            let made = scores
                .into_iter()
                .enumerate()
                .map(|(n, (origin, mut score, laid))| {
                    run_on(&mut score.seq[LUNG_PRESSURE], tail);
                    let until = score.duration_s();
                    run_on_pitch(&mut score.seq[F0], until, pitches).unwrap_or_else(|e| fail(e));
                    // (score=FILE, for diagnosis: the score as the rules and the manner left it, in 2.4's own form
                    // -- a later score of the same reading written over an earlier, a reading spoken whole having one.)
                    if let Some(file) = args.iter().rev().find_map(|a| a.strip_prefix("score=")) {
                        std::fs::write(file, score.to_xml()).unwrap_or_else(|e| fail(format!("score={file}: {e}")));
                    }
                    // (Its curves given the fold law, where asked, as far as its glottis is in the modal shape, as the
                    // live voice gives a phrase's.)
                    let mut curves = score.curves(&tract, &speaker.glottis);
                    larynx.lay_on_score(&mut curves, &score, &speaker.glottis);
                    // (A manner's folds and its tract's setting, after the law.)
                    if let Some(manner) = &settings.manner {
                        manner.lay_on_curves(&mut curves, &score.glottal_shape_weight("modal"), &tract, &speaker.glottis, &reading.fries(origin, manner), &manner.partings(&laid, &speaker.glottis));
                    }
                    let frames = score.frames_of(&curves);
                    let mut synth = Synthesizer::new(speaker.glottis.clone(), TdsModel::new());
                    if let Some((model, needed)) = fork.as_mut() {
                        // (trace=FILE: a copy keeps none, so the first score's model is handed it, and each later
                        // score's a record of its own -- each traced from its first step to its last.)
                        let mut own = model.clone();
                        own.trace = match (n, traced.as_deref()) {
                            (0, _) | (_, None) => std::mem::take(&mut model.trace),
                            (_, Some(file)) => musebots_vocaltract::v24::passive::Trace::file(&format!("{file}.{n}")),
                        };
                        synth.use_vocalfork(own);
                        synth.set_oversampling((*needed).max(oversampling));
                    } else {
                        synth.set_oversampling(oversampling.max(1));
                    }
                    synth.tds.options.solver = solver;
                    larynx.give(&mut synth);
                    // (The bringing back to 48 kHz delays it a little: that much is dropped from its start.)
                    let late = synth.latency_samples().round() as usize;
                    let audio = live::render_v24_jittered(&tract, &mut synth, &frames, workers, 8, larynx.jitter);
                    // (account=1: the energy's account said at the score's end, erg -- what the breath gave, what the
                    // losses took, what the walls' and folds' motion gave: v24::passive::EnergyAccount.)
                    if let Some(a) = synth.passive.as_ref().and_then(|p| p.account.as_ref()) {
                        eprintln!(
                            "vtl-say: the energy's account (erg): now {:.4e}, its peak {:.4e}; the lungs gave {:.4e}, the losses took {:.4e}, the walls and folds gave {:.4e} by the air they displaced and {:.4e} by the masses they changed; the folds hold {:.4e}, their damping took {:.4e}, the muscles gave {:.4e}, the air gave the folds {:.4e}; the walls at their strength's limit hold {:.4e}, at the most {:.4e}; the air cut off beside contacts holds {:.4e}, at the most {:.4e}; the identity's worst residual a step {:.2e} of the peak",
                            a.energy, a.peak, a.lungs, a.losses, a.volumes, a.geometry, a.folds, a.folds_lost, a.muscles, a.exchanged, a.held, a.held_most, a.cut, a.cut_most, a.worst_residual / a.peak
                        );
                    }
                    if fork.is_some() {
                        let n = synth.cores();
                        eprintln!("vtl-say: the passive core's acoustics on {n} core{}", if n == 1 { "" } else { "s" });
                        if n > 1 {
                            let (helped, all) = synth.helped();
                            eprintln!("vtl-say: its main thread stepped {helped} of its other parts' {all} stages");
                        }
                    }
                    (origin, audio[late.min(audio.len())..].to_vec())
                })
                .collect();
            (48000.0, reading.reach_s, made, read_s)
        }
        x => fail(format!("version={x}: 2.3 or 2.4")),
    };
    let mut out: Vec<f64> = Vec::new();
    for (origin, audio) in &utterances {
        let at = ((origin + lead) * rate).round().max(0.0) as usize;
        if out.len() < at + audio.len() {
            out.resize(at + audio.len(), 0.0);
        }
        for (k, x) in audio.iter().enumerate() {
            out[at + k] += x;
        }
    }
    // The document's volumes, the gain moving over each frame of 2.5 ms.
    let frame = (rate / CURVE_SAMPLING_RATE as f64) as usize;
    let gain = |n: usize| -> f64 { reading.gain_at(((n as f64 / rate) - lead) * 1000.0).unwrap_or_else(|e| panic!("{e}")) };
    let frames = out.len().div_ceil(frame);
    let g: Vec<f64> = (0..=frames).map(|k| gain(k * frame)).collect();
    for (n, x) in out.iter_mut().enumerate() {
        let (k, r) = (n / frame, (n % frame) as f64 / frame as f64);
        *x *= g[k] + (g[k + 1] - g[k]) * r;
    }
    let wall = t0.elapsed().as_secs_f64();
    std::fs::write(&args[2], out.iter().flat_map(|x| (*x as f32).to_le_bytes()).collect::<Vec<u8>>()).expect("write");
    let phones: Vec<String> = reading
        .phones
        .iter()
        .map(|p| format!("{{\"sampa\":{},\"ipa\":{},\"start\":{:.4},\"duration\":{:.4},\"stress\":{}}}", json(&p.sampa), json(&p.ipa), p.start_s + lead, p.duration_s, p.stress))
        .collect();
    let marks: Vec<String> = reading.marks.iter().map(|(n, t)| format!("{{\"name\":{},\"time\":{:.4}}}", json(n), t + lead)).collect();
    let intonation: Vec<String> = reading.intonation.iter().map(|(ms, st)| format!("[{:.4},{st:.3}]", ms / 1000.0 + lead)).collect();
    let starts: Vec<String> = utterances.iter().map(|(t, _)| format!("{:.4}", t + lead)).collect();
    let mut warnings = reading.warnings.clone();
    warnings.sort();
    warnings.dedup();
    let warnings: Vec<String> = warnings.iter().map(|w| json(w)).collect();
    println!(
        "{{\"version\":{},\"rate\":{rate},\"seconds\":{:.4},\"read_s\":{read_s:.3},\"wall_s\":{wall:.3},\"utterances\":[{}],\"marks\":[{}],\"warnings\":[{}],\"intonation\":[{}],\"phones\":[{}]}}",
        json(&version),
        out.len() as f64 / rate,
        starts.join(","),
        marks.join(","),
        warnings.join(","),
        intonation.join(","),
        phones.join(",")
    );
}
