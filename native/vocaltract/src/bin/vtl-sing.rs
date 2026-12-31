/*
    The vocal tract sings a score: each line "start end pitch vowel pressure" (seconds, seconds, MIDI number -- any real
    value --, one of the speaker's vowel shapes, dPa); the singing's settings as key=value (src/sing.rs Singing: glottis,
    tau, onset, release, legato, portamento, vibrato_hz, vibrato_cents, anticipation, tail; none has a default: each is
    asked for); version (2.4, JD2, M01 or W02, 48 kHz), its geometry made on `workers`
    other threads (src/live.rs), and oversampling (2.4's steps a sample: 1 as 2.4 is, 2 or more without its 12 kHz
    low-pass), solver=envelope|tree (2.4's each step solved in its own order -- as where none is asked -- or
    the tube's); mended=1 for VocalTractLab's bugs mended, 0 for its own (docs/VOCAL_TRACT.md, "Found in
    reading"; 2.4's noise's speed is held under sound's either way); acoustics=vocalwind for the passive core in place of
    2.4's network with its fitted wall-loss law (VocalWind 4.0, step 1 of 4), or acoustics=vocalfork for the same core with
    2.4's loss laws (VocalFork 3.0: PassiveModel::acoustics) (src/v24/passive.rs; its steps its physics's, or oversampling's
    if more; its physics' switches, walls= folds= reattachment= borda= velocity= tract= noise= account=, each 0 or 1, and
    losses=fitted|2.4|zk|viscous|thermal, overriding the name's: PassiveModel::take_switches; and how finely its trachea
    is laid, trachea=sections|fine|<cm>, one element to each of its sections where none is asked:
    PassiveModel::layout_switches; and cores=N, its step spread over so many performance cores, the same sound to the
    bit, one where none is asked: PassiveModel::cores, src/v24/passive/parallel.rs). 2.4's body and larynx as vtl-stream
    takes them, each refused as it refuses them (src/v24/setup.rs): its anatomy (anatomy=none, age,MONTHS,male|female,
    the thirteen measures, or singer,...), fossa=, ventricle=, epilarynx=, subglottal=, airways=, the folds moved by the
    air (masses=, tension=, covertissue=, closure=, fibres=, muscles=, margin=, film=, inertia=, pitchhold=, pitchmap=)
    and lower-tract=;
    its sung folds (sungfolds=) or fold law (foldlaw=, on its frames as far as its glottis is in the modal shape),
    contact= and
    jitter=. A setting given again holds over the one before it. Writes 32-bit float samples, raw, at the version's rate.
      vtl-sing JD2.speaker score.txt out.f32 version=2.4 oversampling=1 glottis=modal tau=0.015 onset=0.04 release=0.08 \
               legato=0.03 portamento=0.06 vibrato_hz=0 vibrato_cents=0 anticipation=0.05 tail=0.3 workers=2 mended=1 */
use musebots_vocaltract::live;
use musebots_vocaltract::sing::{self, Singing, SungNote};
use musebots_vocaltract::v24::{setup, speaker::Speaker, voice::{asked, number}};
use std::time::Instant;

/*
    (cores= asked: its acoustics on so many performance cores, and the threads it starts with them, as the live
    engine's -- one core's time then a performance core's, as its crew's is.)

    (A setting given again holds over the one before it, as the acoustics' switches and vtl-stream's do: a
    trial's over a tool's own.)

    (The folds moved by the air, where asked, each setting checked against the others: src/v24/setup.rs Masses.)

    (2.4's each step's system solved in its own order, as 2.4 solves it, or the tube's own, solver=tree: the same
    equations, as accurate -- research/VOCAL_TRACT_REALTIME_PLAN.md, 1.)

    (2.4's larynx, folds and lower tract refused, as vtl-stream refuses them.)

    (Its body and its larynx as asked, laid as every program lays them: its anatomy (anatomy=none,
    age,MONTHS,male|female, the thirteen measures or a singer's), fossa, ventricle, epilarynx, subglottal
    system and airways, the folds moved by the air and its lower tract; its sung folds or fold law, their
    contact and their jitter -- src/v24/setup.rs.)

    (The fold law on its frames as far as its glottis is in the modal shape, which it holds throughout or
    not.)

    (acoustics=vocalwind or vocalfork: the passive core's acoustics and its glottis's band-limited jitter, at
    the steps its physics asks or more, its loss law as the name asks, built as every program builds it:
    src/v24/passive.rs, setup::vocalwind; else 2.4's network) */
fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    if args.iter().any(|a| a.starts_with("cores=")) {
        musebots_vocaltract::counters::prefer_performance_cores();
    }
    let score = std::fs::read_to_string(&args[1]).expect("score");
    let sung = render(&args, &score, Speaker::read).unwrap_or_else(|e| {
        eprintln!("vtl-sing: {e}");
        std::process::exit(2)
    });
    if let Some(n) = sung.cores {
        eprintln!("vtl-sing: the passive core's acoustics on {n} core{}", if n == 1 { "" } else { "s" });
        if n > 1 {
            let (helped, all) = sung.help;
            eprintln!("vtl-sing: its main thread stepped {helped} of its other parts' {all} stages");
        }
    }
    let bytes: Vec<u8> = sung.samples.iter().flat_map(|x| x.to_le_bytes()).collect();
    std::fs::write(&args[2], bytes).expect("write");
    let secs = sung.samples.len() as f64 / sung.rate;
    let (version, wall, rate) = (sung.version, sung.wall, sung.rate);
    println!("vtl-sing: {version}, {} notes, {secs:.2} s sung in {wall:.2} s ({:.2} times real time) at {rate} Hz", sung.notes, secs / wall);
}

struct Render<'a> {
    version: &'a str,
    notes: usize,
    rate: f64,
    wall: f64,
    samples: Vec<f32>,
    cores: Option<usize>,
    help: (u64, u64),
}

/** The score and the body may already be in memory. Return the sound
    and the thread counts which the command reports. */
fn render<'a>(args: &'a [String], score: &str, load: impl FnOnce(&str) -> Result<Speaker, String>) -> Result<Render<'a>, String> {
    use musebots_vocaltract::v24::{constants::AUDIO_SAMPLING_RATE_HZ, synth::NUM_CHUNK_SAMPLES};
    let get = |k: &str| asked(args, k).ok_or_else(|| format!("{k}= is asked for (none is assumed)"));
    let folds = setup::masses_asked(args)?;
    let solver = match asked(args, "solver") {
        None | Some("envelope") => musebots_vocaltract::v24::tds::Solver::Envelope,
        Some("tree") => musebots_vocaltract::v24::tds::Solver::Tree,
        Some(x) => return Err(format!("solver={x}: envelope (2.4's order) or tree (the tube's own)")),
    };
    let mended = number(args, "mended")? != 0.0;
    let notes: Vec<SungNote> = score
        .lines()
        .filter(|l| !l.trim().is_empty() && !l.trim_start().starts_with('#'))
        .map(|l| {
            let w: Vec<&str> = l.split_whitespace().collect();
            SungNote { start: w[0].parse().unwrap(), end: w[1].parse().unwrap(), pitch: w[2].parse().unwrap(), vowel: w[3].to_string(), pressure_dpa: w[4].parse().unwrap() }
        })
        .collect();
    let s = Singing {
        glottis_shape: get("glottis")?.into(),
        tau_s: number(args, "tau")?,
        onset_s: number(args, "onset")?,
        release_s: number(args, "release")?,
        legato_gap_s: number(args, "legato")?,
        portamento_s: number(args, "portamento")?,
        vibrato_hz: number(args, "vibrato_hz")?,
        vibrato_cents: number(args, "vibrato_cents")?,
        anticipation_s: number(args, "anticipation")?,
    };
    let workers = number(args, "workers")? as usize;
    let version = get("version")?;
    let oversampling = number(args, "oversampling")? as usize;
    let t0 = Instant::now();
    if version != "2.4" {
        return Err(format!("version={version}: expected 2.4"));
    }
    let rate = f64::from(AUDIO_SAMPLING_RATE_HZ);
    let mut sp = load(&args[0])?;
    sp.tract.mended = mended;
    sp.glottis.mended = mended;
    setup::lay_body(&mut sp, args, &folds, &args[0])?;
    let larynx = setup::larynx_asked(args, folds.on)?;
    let mut frames = sing::frames_every(&sp.tract, &sp.glottis.shapes, &notes, &s, number(args, "tail")?, NUM_CHUNK_SAMPLES as f64 / rate)?;
    let modal_weight = if s.glottis_shape == "modal" { 1.0 } else { 0.0 };
    larynx.lay_on_frames(&mut frames, modal_weight, &sp.glottis);
    let mut synth = musebots_vocaltract::v24::synth::Synthesizer::new(sp.glottis.clone(), musebots_vocaltract::v24::tds::TdsModel::new());
    let passive = musebots_vocaltract::v24::passive::PassiveModel::acoustics(args);
    if let Some(switches) = &passive {
        let (model, needed) = setup::vocalwind(&sp.tract, &sp.glottis, synth.tds.options, switches);
        let name = model.named();
        synth.use_vocalfork(model);
        synth.set_oversampling(needed.max(oversampling));
        eprintln!("vtl-sing: {name} at {} steps a sample", needed.max(oversampling));
    } else {
        synth.set_oversampling(oversampling.max(1));
    }
    synth.tds.options.solver = solver;
    larynx.give(&mut synth);
    let late = synth.latency_samples().round() as usize;
    let audio = live::render_v24_jittered(&sp.tract, &mut synth, &frames, workers, 8, larynx.jitter);
    let cores = passive.as_ref().map(|_| synth.cores());
    let help = synth.helped();
    let samples = audio[late.min(audio.len())..].iter().map(|&x| x as f32).collect();
    Ok(Render { version, notes: notes.len(), rate, wall: t0.elapsed().as_secs_f64(), samples, cores, help })
}
