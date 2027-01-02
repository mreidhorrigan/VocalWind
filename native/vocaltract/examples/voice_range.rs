/*
    A voice's range on VocalWind (15 November 2026, check the fourth part of the dynamics design against measured
    levels across singers’ ranges): notes on /a/, modal, each held at a
    lung pressure, sung by the voice the dial and the musebot singer sing with (stream.rs LiveVoice::new_vocalwind:
    VocalFork's acoustics at the steps its network asks, 2.4's order; its speaker's glottis and tract mended, as the dial
    has them), each from rest, and each note's last half second measured: its level (RMS, dBFS), its pitch (`period`:
    VocalTractLab's YIN low-passes at 1 kHz, made for speech, and takes a soprano's top for a subharmonic) and its spectral
    balance (alpha: the level from 1 to 5 kHz less that from 50 Hz to 1 kHz, Hann-windowed, as Sundberg & Nordenberg 2006
    measure a voice's, doi:10.1121/1.2208451). Its notes are a
    file's lines, "<MIDI> <dPa>" (the range check, voice-range.mjs, writes them), or "<MIDI> <dPa> <relative amplitude>
    <phase lag> <pulse shape>", the modal shape's three set so (the fold fit, fold-fit.mjs); a line out for each, in their
    order: "<MIDI> <dPa> <dBFS> <Hz> <alpha dB> <times started again> <open quotient>" (the fifth: the stream's safety
    net, `LiveVoice::unstable`, over the whole note; the last: the share of the measured part's steps in which the folds
    were apart, Glottis2025::open_steps), sung `threads` at a time. Given a highest f0
    (Hz), the glottis takes pitches up to it where its own range (Geometric glottis 2025's, 40 to 600 Hz) holds every
    higher note at 600: what opening it would sing. Given engine=2.4, the notes are sung by 2.4's own acoustics at its
    own rate (LiveVoice::new24), its glottis taking the pressures and pitches VocalWind's takes: the fold fit's first,
    coarse pass, its last made on VocalWind. Given foldlaw=SPEAKER:WEIGHT,..., a note given no shape takes the fold law's
    at its pitch and pressure (design C, src/fold_law.rs): what a sung phrase's held modal vowel takes from it.
    For the source fit (source-fit.mjs, 17 November 2026): a line may go on, "... <pulse shape> <rest gap cm> <chink
    cm2>", the folds' rest gap (both edges' displacement at the vocal processes) and the chink set so; contact=CM, how
    softly the folds meet (Glottis2025::contact_cm); sung=K2:KPA0:KPA1:F0MEAN:VOICE, a singer's open quotient by effort
    on its folds (Glottis2025::sung), in M2 its voice's as measured (men, women: fold_law::second_mechanism); vowel=NAME, the vowel sung where it is not /a/; the passive core's
    own switches as a render gives them (tissue=, noise=, losses=, radiation=; and trace=FILE, its glottis each step for
    diagnosis, v24::passive::Trace: one note, one thread, the file each note's anew); jitter=PERCENT_PER_HZ, the folds'
    jitter a share of their pitch, as vtl-stream takes it (LiveVoice::set_jitter_share);
    and sound=FOLDER, each note's measured half second written there raw (<its line's number from 0>.f32, 48 kHz), for
    one measure to read the engine and a recorded singer alike (research/voice-listening/held-notes.mjs); onset=FOLDER,
    each note's whole sound from its breath's start written there the same way, for when its voice arrives
    (sung-levels.mjs: a singer's breath led by it). Each note's breath rises as a sung phrase's, and its folds stand at
    its pitch from its first frame, as a singer's are set before the note.
    For the second mechanism's own law (source-fit.mjs --register, 23 November 2026): register=SHARE, every note sung at
    that register (Glottis2025's REGISTER: 0, chest, to 1, falsetto and head voice), a note given no shape taking the
    sung folds' law's there (FoldLaw::at_register); flow=1, with sound=, each note's glottal flow over the same half
    second written beside its sound (<its number>-flow.f32, at the rate VocalWind steps its network: its length over
    the half second), for the flow's own harmonics; and each line out goes on with the four controls the note was sung
    with where a line or a law gave them, "... <relative amplitude> <phase lag> <pulse shape> <chink cm2>".
    For the marks' levels on the folds moved by the air (sung-levels.mjs --masses, research/VOCALWIND_DEEPER_MODELS.md
    1.7, 20 November 2026): a note's line is then its pitch and pressure alone.
    Its voice is laid as vtl-stream lays the singer's (6 December 2026, use the engine’s own settings loader here
    so later changes carry over automatically): every setting vtl-stream takes for a 2.4 speaker's body, its folds and its
    larynx is taken here by the same code -- v24::setup::masses_asked, lay_body and larynx_asked, LiveVoice::take_larynx
    -- and the passive core takes the settings whole, as vtl-stream gives them (v24::passive::PassiveModel::acoustics:
    tissue=, noise=, breath=, losses=, radiation=, trace=, airways' and every other switch of its own). So a tool hands it
    the singer's own settings (public/shared/vocal/sung-voice.js engineSettings), and what the singer gains, it gains.
    Until 6 December 2026 this program read a list of its own, which had fallen behind: it took neither the law from
    measured larynges nor each note's muscles, the airways as measured nor the lower tract, refused masses=exact, and read
    jitter= as the glottis's static where the singer's settings give a share of the pitch. vtl-stream's own settings are
    taken as it takes them: version=2.4 (2.3's is not this program's), mended= (1 where none is given, as before),
    oversampling=, solver=, lookahead=, and adapt=0; VocalWind's acoustics where none other is asked (acoustics=vocalwind,
    as before), and 2.4's own network with engine=2.4. Its own beside them: the notes' file and the positional threads and
    highest f0, engine=2.4, vowel=, sound=, onset=, flow=, register= (with the masses only where a law lays them, which reads it, as
    vtl-stream's `set g.Register=`) and sung= (the source fit's trial law, over the larynx's). A notes' file of no notes
    lays the voice, builds it once and sings nothing: what the settings' check takes (test/audio/tools-sing-as-the-singer.test.mjs).
      cargo run --release --example voice_range -- <speaker.speaker> <notes file> [threads] [highest f0] [engine=2.4] [vowel=NAME] [sound=FOLDER] [onset=FOLDER] [flow=1]
        [register=SHARE] [sung=K2:KPA0:KPA1:F0MEAN:VOICE] [vtl-stream's settings for a 2.4 speaker: v24::setup, the passive core's switches] */
use musebots_vocaltract::rules::rules24;
use musebots_vocaltract::stream::LiveVoice;
use musebots_vocaltract::v24::glottis::{CHINK_AREA, FREQUENCY, LOWER_END_X, PHASE_LAG, PRESSURE, PULSE_SHAPE, REGISTER, RELATIVE_AMPLITUDE, UPPER_END_X};
use musebots_vocaltract::v24::passive::PassiveModel;
use musebots_vocaltract::v24::setup;
use musebots_vocaltract::v24::speaker::Speaker;
use musebots_vocaltract::v24::tds::Solver;

const RATE: f64 = 48000.0;
/// Each note's length, and its last part measured (s): the breath and the pitch long settled.
const HELD_S: f64 = 1.2;
const MEASURED_S: f64 = 0.5;
/**
    The frames its pipeline reads ahead where no lookahead= is given, as built before (the singer's is
    voices/singing.json `stream.lookahead`, which its settings give). */
const OWN_LOOKAHEAD: usize = 4;
/// What VocalWind's acoustics are asked by where a tool asks none, as before (v24::passive::PassiveModel::acoustics).
const OWN_ACOUSTICS: &str = "acoustics=vocalwind";

/// A band's power by the DFT of the windowed signal, bin by bin (Goertzel), from `lo` to `hi` Hz.
fn band_power(x: &[f64], lo: f64, hi: f64) -> f64 {
    let n = x.len();
    let step = RATE / n as f64;
    let mut sum = 0.0;
    let mut k = (lo / step).ceil() as usize;
    while (k as f64) * step < hi {
        let w = 2.0 * std::f64::consts::PI * k as f64 / n as f64;
        let c = 2.0 * w.cos();
        let (mut s1, mut s2) = (0.0, 0.0);
        for v in x {
            let s0 = v + c * s1 - s2;
            s2 = s1;
            s1 = s0;
        }
        sum += s1 * s1 + s2 * s2 - c * s1 * s2;
        k += 1;
    }
    sum
}

/**
    How often a sound or a flow repeats (Hz; 0 where nothing does): of the periods from 2 kHz to 50 Hz past the zero lag's own lobe,
    the shortest whose normalized autocorrelation is within a tenth of the best (as the render audit's `sounding` takes
    it: an octave below is as periodic), refined by a parabola through its neighbours; none where the best is under a
    half. The lobe ends where the autocorrelation first falls under nothing: within it a low, smooth note correlates
    with itself whether or not it repeats, and a ripple on it is no period (the bass's lowest notes at pp with the
    jet's breath read 1.7 to 2 kHz so, 22 November 2026: sung-levels run 202611222051). */
/*
    (The period: the top of the first rise within a tenth of the best, however its flank ripples -- M01's 41 with the
    jet's breath alone read 92.6 Hz for 87.3 at a ripple's top so; none where that top is a slope at the longest
    period's end: nothing repeats within the range read.) */
fn period(x: &[f64], rate: f64) -> f64 {
    let (shortest, longest) = ((rate / 2000.0) as usize, (rate / 50.0) as usize);
    let r: Vec<f64> = (0..=longest + 1)
        .map(|lag| {
            let (a, b) = (&x[..x.len() - lag], &x[lag..]);
            let ab: f64 = a.iter().zip(b).map(|(p, q)| p * q).sum();
            let (aa, bb): (f64, f64) = (a.iter().map(|p| p * p).sum(), b.iter().map(|q| q * q).sum());
            ab / (aa * bb).sqrt().max(1e-30)
        })
        .collect();
    let Some(lobe) = (1..=longest).find(|&lag| r[lag] < 0.0) else {
        return 0.0;
    };
    let from = shortest.max(lobe);
    let best = (from..=longest).map(|lag| r[lag]).fold(f64::MIN, f64::max);
    if best < 0.5 {
        return 0.0;
    }
    let Some(rise) = (from..=longest).find(|&lag| r[lag] >= 0.9 * best) else {
        return 0.0;
    };
    let lag = (rise..=longest).take_while(|&lag| r[lag] >= 0.9 * best).fold(rise, |top, lag| if r[lag] > r[top] { lag } else { top });
    if r[lag + 1] > r[lag] {
        return 0.0;
    }
    let (before, at, after) = (r[lag - 1], r[lag], r[lag + 1]);
    let shift = 0.5 * (before - after) / (before - 2.0 * at + after).min(-1e-30);
    rate / (lag as f64 + shift)
}

/**
    A held note's pitch (Hz; 0 where nothing repeats): its sound's, or an octave under it where the folds' own flow repeats half as
    often. Where a vowel's resonance stands at the second harmonic (a tenor's [a] from D4 to E4) the first lies 12 to 17 dB under
    it, and the sound repeats nearly as well at half its period, though the folds swing and the note is heard at the whole. The flow
    is read about its mean: air that never stops passing is as like itself at every lag. */
fn pitch(sound: &[f64], flow: &[f64]) -> f64 {
    let mean = flow.iter().sum::<f64>() / flow.len().max(1) as f64;
    let swing: Vec<f64> = flow.iter().map(|v| v - mean).collect();
    let (heard, folds) = (period(sound, RATE), if swing.is_empty() { 0.0 } else { period(&swing, swing.len() as f64 / MEASURED_S) });
    if folds > 0.0 && (heard / folds).round() == 2.0 { heard / 2.0 } else { heard }
}

/**
    A note: its pitch (MIDI), its lung pressure (dPa), the modal shape's relative amplitude, phase lag and pulse
    shape where they are set, and its folds' rest gap (cm) and chink (cm2) where they are. */
struct Note {
    midi: f64,
    dpa: f64,
    shape: Option<[f64; 3]>,
    folds: Option<[f64; 2]>,
}

/**
    How every note is sung beyond its own line: the settings its voice is laid by (vtl-stream's: v24::setup), the
    passive core's switches where VocalWind's or VocalFork's acoustics are asked (none: 2.4's own network, engine=2.4),
    whether the folds are moved by the air, how its network is stepped and read ahead, the source fit's trial law where
    it is given (over the larynx's sung folds), the vowel, the register where it is, where each note's measured part is
    written, and whether its glottal flow is written beside it.

    `onset`: Each note's whole sound, from its breath's start, written here (onset=FOLDER): when its voice is heard to
    arrive, read by the singer's own ear (sung-levels.mjs, ness.mjs arrivalOf). */
struct Sung {
    settings: Vec<String>,
    switches: Option<Vec<String>>,
    masses: bool,
    oversampling: usize,
    solver: Solver,
    lookahead: usize,
    folds: Option<musebots_vocaltract::v24::glottis::SungFolds>,
    vowel: String,
    register: Option<f64>,
    sound: Option<String>,
    onset: Option<String>,
    flow: bool,
}

/**
    A note's voice, on the laid speaker, built as vtl-stream builds the singer's: VocalWind's acoustics as its switches
    ask (LiveVoice::new_vocalwind), or 2.4's own network, its pressure and pitch unbounded but as asked (the fold fit's
    coarse pass), and its larynx taken as vtl-stream takes it (v24::setup::larynx_asked, LiveVoice::take_larynx) -- the
    source fit's trial law over the sung folds that gives. */
fn voice_of<'a>(speaker: &'a Speaker, how: &'a Sung, vowels: usize) -> impl Fn() -> LiveVoice + Sync + 'a {
    let frames = ((HELD_S * RATE) as usize).div_ceil(musebots_vocaltract::v24::synth::NUM_CHUNK_SAMPLES);
    let wind = how.switches.as_ref().map(|s| LiveVoice::repeated_vocalwind(&speaker.tract, &speaker.glottis, s, how.oversampling, how.solver, 1, how.lookahead, frames * vowels));
    let larynx = setup::larynx_asked(&how.settings, how.masses).expect("its larynx, taken before the first note");
    move || {
        let mut voice = match &wind {
            Some(start) => start(),
            None => LiveVoice::new24(speaker.tract.clone(), speaker.glottis.clone(), how.oversampling, how.solver, 1, how.lookahead),
        };
        voice.take_larynx(larynx.clone()).expect("its larynx, taken before the first note");
        if how.folds.is_some() {
            voice.set_sung_folds(how.folds);
        }
        voice
    }
}

/*
    (Its breath rising as a sung phrase's does, its pressure's gesture's time constant 2.4's rules' own
    (languages/rules-2.4.json `lungs.onset_tau_s`), its folds set at its pitch from its first frame (stream.rs
    step_asked): its voice's arrival what a singer's first note's is, from its breath's start.) */
fn sung(mut voice: LiveVoice, vowel: &str, note: &Note, how: &Sung, index: usize) -> (f64, f64, f64, u32, f64) {
    voice.controls.vowel = vowel.to_string();
    voice.controls.glottis = "modal".into();
    if let Some([gap, chink]) = note.folds {
        voice.controls.glottis_values[LOWER_END_X] = Some(gap);
        voice.controls.glottis_values[UPPER_END_X] = Some(gap);
        voice.controls.glottis_values[CHINK_AREA] = Some(chink);
    }
    if let Some(s) = note.shape {
        for (j, v) in [RELATIVE_AMPLITUDE, PHASE_LAG, PULSE_SHAPE].into_iter().zip(s) {
            voice.controls.glottis_values[j] = Some(v);
        }
    }
    if let Some(share) = how.register {
        voice.controls.glottis_values[REGISTER] = Some(share);
    }
    voice.controls.pitch = note.midi;
    voice.controls.pressure_dpa = note.dpa;
    voice.controls.ramp_s = rules24().lungs.onset_tau_s;
    voice.controls.sounding = true;
    let mut held = voice.pull(((HELD_S - MEASURED_S) * RATE) as usize);
    voice.glottis24().expect("2.4's glottis").open_steps = (0, 0);
    if how.flow || how.switches.is_some() && last(&how.settings, "trace=").is_none() {
        voice.passive24().expect("flow=1: VocalWind's acoustics").trace = musebots_vocaltract::v24::passive::Trace::breath();
    }
    held.extend(voice.pull((MEASURED_S * RATE) as usize));
    if let Some(folder) = &how.onset {
        let bytes: Vec<u8> = held.iter().flat_map(|v| v.to_le_bytes()).collect();
        std::fs::write(format!("{folder}/{index}.f32"), bytes).expect("the note's whole sound");
    }
    let (steps, open) = voice.glottis24().expect("2.4's glottis").open_steps;
    let open_quotient = open as f64 / steps.max(1) as f64;
    let tail: Vec<f64> = held[held.len() - (MEASURED_S * RATE) as usize..].iter().map(|v| *v as f64).collect();
    let flow: Vec<f64> = voice.passive24().map_or_else(Vec::new, |wind| wind.trace.take_breath()).iter().map(|b| b.flow).collect();
    if let Some(folder) = &how.sound {
        let bytes: Vec<u8> = tail.iter().flat_map(|v| (*v as f32).to_le_bytes()).collect();
        std::fs::write(format!("{folder}/{index}.f32"), bytes).expect("the note's sound");
        if how.flow {
            let bytes: Vec<u8> = flow.iter().flat_map(|v| (*v as f32).to_le_bytes()).collect();
            std::fs::write(format!("{folder}/{index}-flow.f32"), bytes).expect("the note's glottal flow");
        }
    }
    let level = 10.0 * (tail.iter().map(|v| v * v).sum::<f64>() / tail.len() as f64 + 1e-30).log10();
    let f0 = pitch(&tail, &flow);
    let n = tail.len();
    let windowed: Vec<f64> = tail.iter().enumerate().map(|(i, v)| v * 0.5 * (1.0 - (2.0 * std::f64::consts::PI * i as f64 / (n - 1) as f64).cos())).collect();
    let alpha = 10.0 * ((band_power(&windowed, 1000.0, 5000.0) + 1e-30) / (band_power(&windowed, 50.0, 1000.0) + 1e-30)).log10();
    (level, f0, alpha, voice.unstable.0, open_quotient)
}

/**
    The value last given for `key` (with its `=`): a setting given again holds over the one before it, as vtl-stream
    takes its settings -- a tool's own after the singer's. */
fn last<'a>(settings: &'a [String], key: &str) -> Option<&'a str> {
    settings.iter().rev().find_map(|a| a.strip_prefix(key))
}

/// A refusal, said in the program's name, as vtl-stream says its own.
fn refused(e: String) -> ! {
    eprintln!("voice_range: {e}");
    std::process::exit(2)
}

/*
    (Its settings, vtl-stream's as a tool gives them -- the singer's own, sung-voice.js engineSettings -- with
    VocalWind's acoustics where none other is asked and 2.4's own network is not, as built before.)

    (vtl-stream's own settings, taken as it takes them: 2.4's speakers alone, its steps held as its physics asks, its
    network stepped and solved and its frames read ahead as asked, its speaker mended where nothing says otherwise.)

    (Its body laid as vtl-stream lays it -- its piriform fossa, laryngeal ventricle, epilarynx, subglottal system and
    airways, its anatomy, the folds moved by the air with their stepping, their law and each note's muscles, their
    pitch held and told, and its lower tract: v24::setup::masses_asked and lay_body, each setting checked against the
    others.)

    (Its larynx as vtl-stream takes it, checked once before any note -- refused on the masses, which move as their
    own physics has them -- and taken by each note's voice: voice_of.)

    (the masses read none of a shape's three, nor its rest gap and chink as a line gives them)

    (The register every note is sung at, where asked: the sung folds' law's share, and with the masses the law's that
    lays them -- 2.4's law reads none of it -- as vtl-stream takes `set g.Register=` where a law is laid.)

    (Each note given no shape the larynx's law's at its pitch and pressure: the sung folds' four controls at its
    register and their sung gap (sungfolds=, voices/sung-folds.json), else the fold law's three (foldlaw=, design C).)

    (the source fit's trial law, sung=K2:KPA0:KPA1:F0MEAN:VOICE: a singer's open quotient by effort, in M2 its
    voice's as measured, over the larynx's sung folds; M2's soft end its own, m2zone= the sung folds')

    (Each note's whole sound, and how to read it: its rate and its measured part, s from its breath's start.)

    (No notes: its voice laid and built once, nothing sung -- the check that it takes the singer's settings.)

    (and the four controls it was sung with, where a line or a law gave them) */
fn main() {
    let args: Vec<String> = std::env::args().collect();
    if args.len() < 3 {
        eprintln!("voice_range <speaker.speaker> <notes file> [threads] [highest f0] [engine=2.4] [vowel=NAME] [sound=FOLDER] [onset=FOLDER] [flow=1] [register=SHARE] [sung=...] [vtl-stream's settings]");
        std::process::exit(2);
    }
    let score = std::fs::read_to_string(&args[2]).unwrap_or_else(|e| panic!("{}: {e}", args[2]));
    for row in render(&args, &score, Speaker::read).unwrap_or_else(|e| refused(e)) {
        println!("{row}");
    }
}

/** Read and report the same notes from an existing speaker or a file. */
fn render(args: &[String], score: &str, load: impl FnOnce(&str) -> Result<Speaker, String>) -> Result<Vec<String>, String> {
    render_vowels(args, score, load, &[])
}

/** On one cast, sing every note afresh for each vowel in order.
An empty list means the single vowel of the ordinary command. */
fn render_vowels(args: &[String], score: &str, load: impl FnOnce(&str) -> Result<Speaker, String>, vowels: &[String]) -> Result<Vec<String>, String> {
    let own = args[3..].iter().any(|a| a == "engine=2.4");
    let mut settings: Vec<String> = args[3..].iter().filter(|a| a.contains('=')).cloned().collect();
    match (own, last(&settings, "acoustics=")) {
        (true, Some(a)) => return Err(format!("acoustics={a}: engine=2.4 sings 2.4's own network")),
        (false, None) => settings.insert(0, OWN_ACOUSTICS.to_string()),
        _ => {}
    }
    if let Some(v) = last(&settings, "version=").filter(|v| *v != "2.4") {
        return Err(format!("version={v}: this program sings 2.4's speakers (version=2.4)"));
    }
    if let Some(a) = last(&settings, "adapt=").filter(|a| *a != "0") {
        return Err(format!("adapt={a}: its steps held as its physics asks (adapt=0)"));
    }
    let whole = |key: &str, unasked: usize| -> Result<usize, String> {
        last(&settings, key).map_or(Ok(unasked), |v| v.parse().map_err(|_| format!("{key}{v}: a whole number")))
    };
    let (oversampling, lookahead) = (whole("oversampling=", 1)?, whole("lookahead=", OWN_LOOKAHEAD)?);
    let most = musebots_vocaltract::v24::synth::MOST_OVERSAMPLING;
    if oversampling == 0 || (!own && oversampling > most) {
        return Err(format!("oversampling={oversampling}: once a sample or more, VocalWind's to {most}"));
    }
    let solver = match last(&settings, "solver=") {
        None | Some("envelope") => Solver::Envelope,
        Some("tree") => Solver::Tree,
        Some(other) => return Err(format!("solver={other}: envelope (2.4's order) or tree (the tube's own)")),
    };
    let mended = match last(&settings, "mended=") {
        Some(m) => m.parse::<f64>().map_err(|_| format!("mended={m}: 0 or 1"))? != 0.0,
        None => true,
    };
    let mut speaker = load(&args[1])?;
    speaker.tract.mended = mended;
    speaker.glottis.mended = mended;
    let folds = setup::masses_asked(&settings)?;
    setup::lay_body(&mut speaker, &settings, &folds, &args[1])?;
    let larynx = setup::larynx_asked(&settings, folds.on)?;
    let masses = folds.on;
    let notes: Vec<Note> = score
        .lines()
        .filter(|l| !l.trim().is_empty())
        .map(|l| {
            let v: Vec<f64> = l.split_whitespace().map(|x| x.parse().unwrap_or_else(|_| panic!("a note: <MIDI> <dPa> [<relative amplitude> <phase lag> <pulse shape>], not '{l}'"))).collect();
            match v.len() {
                2 => Note { midi: v[0], dpa: v[1], shape: None, folds: None },
                5 => Note { midi: v[0], dpa: v[1], shape: Some([v[2], v[3], v[4]]), folds: None },
                7 => Note { midi: v[0], dpa: v[1], shape: Some([v[2], v[3], v[4]]), folds: Some([v[5], v[6]]) },
                _ => panic!("a note: <MIDI> <dPa> [<relative amplitude> <phase lag> <pulse shape> [<rest gap> <chink>]], not '{l}'"),
            }
        })
        .collect();
    if masses && notes.iter().any(|n| n.shape.is_some() || n.folds.is_some()) {
        return Err("with the masses a note's line is <MIDI> <dPa>: the shape is the laid glottis's".into());
    }
    let register = last(&settings, "register=").map(|r| {
        r.parse().ok().filter(|r: &f64| (0.0..=1.0).contains(r)).ok_or_else(|| format!("register={r}: a share, 0 (chest) to 1 (falsetto and head voice)"))
    }).transpose()?;
    if masses && register.is_some() && folds.law.is_none() {
        return Err("register= with the masses is read by the law from measured larynges (tension=measured or cover): 2.4's law reads none of it".into());
    }
    if masses && last(&settings, "sung=").is_some() {
        return Err("sung= acts on a glottis laid by a formula, not on the masses (masses=1, centred or exact)".into());
    }
    let notes: Vec<Note> = notes
        .into_iter()
        .map(|n| {
            let hz = 440.0 * 2f64.powf((n.midi - 69.0) / 12.0);
            match (&larynx.fold_law, n.shape) {
                (Some(law), None) => match law.sung() {
                    Some((gap, _, _)) => {
                        let v = law.at_register(hz, n.dpa, register.unwrap_or(0.0));
                        Note { shape: Some([v[0], v[1], v[2]]), folds: Some([gap, v[3]]), ..n }
                    }
                    None => Note { shape: Some(law.at(hz, n.dpa)), ..n },
                },
                _ => n,
            }
        })
        .collect();
    let how = Sung {
        switches: if own { None } else { PassiveModel::acoustics(&settings) },
        masses,
        oversampling,
        solver,
        lookahead,
        folds: last(&settings, "sung=").map(|law| {
            let (numbers, voice) = law.rsplit_once(':').expect("sung=K2:KPA0:KPA1:F0MEAN:VOICE");
            let v: Vec<f64> = numbers.split(':').map(|x| x.parse().expect("sung=K2:KPA0:KPA1:F0MEAN:VOICE")).collect();
            let m2 = musebots_vocaltract::fold_law::second_mechanism(voice).unwrap_or_else(|e| panic!("sung=...:{voice}: {e}"));
            musebots_vocaltract::v24::glottis::SungFolds { k2: v[0], kpa: [v[1], v[2]], f0_mean_hz: v[3], gap_cm: 0.0, m2, softest: musebots_vocaltract::fold_law::softest_over_threshold().unwrap_or_else(|e| panic!("{e}")), m2_zone: Default::default() }
        }),
        vowel: last(&settings, "vowel=").unwrap_or("a").to_string(),
        register,
        sound: last(&settings, "sound=").map(str::to_string),
        onset: last(&settings, "onset=").map(str::to_string),
        flow: match last(&settings, "flow=") {
            None | Some("0") => false,
            Some("1") => true,
            Some(other) => panic!("flow={other}: 0 or 1"),
        },
        settings,
    };
    if how.flow && (how.sound.is_none() || own) {
        panic!("flow=1: each note's glottal flow written beside its sound (sound=FOLDER), on VocalWind's acoustics");
    }
    if let Some(folder) = &how.sound {
        std::fs::create_dir_all(folder).expect("the sound's folder");
    }
    if let Some(folder) = &how.onset {
        std::fs::create_dir_all(folder).expect("the onsets' folder");
        let about = format!("{{\"rate\":{RATE},\"held\":[{},{HELD_S}]}}\n", HELD_S - MEASURED_S);
        std::fs::write(format!("{folder}/about.json"), about).expect("the onsets' account");
    }
    let positional: Vec<&String> = args[3..].iter().filter(|a| !a.contains('=')).collect();
    let threads: usize = positional.first().map(|t| t.parse().expect("threads: a number")).unwrap_or(1).max(1);
    let threads = musebots_vocaltract::pieces::workers(threads);
    let highest_hz: Option<f64> = positional.get(1).map(|h| h.parse().expect("the highest f0: Hz"));
    if let Some(hz) = highest_hz {
        speaker.glottis.control[FREQUENCY].max = hz;
    }
    if how.switches.is_none() {
        speaker.glottis.control[PRESSURE].max = f64::INFINITY;
        if highest_hz.is_none() {
            speaker.glottis.control[FREQUENCY].max = f64::INFINITY;
        }
    }
    let start = voice_of(&speaker, &how, vowels.len().max(1));
    if notes.is_empty() {
        drop(start());
        return Ok(Vec::new());
    }
    let vowels = if vowels.is_empty() { std::slice::from_ref(&how.vowel) } else { vowels };
    let trials: Vec<_> = vowels.iter().flat_map(|vowel| notes.iter().map(move |note| (vowel, note))).enumerate().collect();
    let out = musebots_vocaltract::pieces::shared(threads.min(trials.len()), &trials, || (), |_, &(index, (vowel, note))| {
        sung(start(), vowel, note, &how, index)
    });
    let mut rows = Vec::with_capacity(trials.len());
    for ((_, (_, note)), made) in trials.into_iter().zip(out) {
        let (level, f0, alpha, unstable, open_quotient) = made;
        let controls = match (note.shape, note.folds) {
            (Some([amplitude, lag, pulse]), Some([_, chink])) => format!(" {amplitude:.6} {lag:.6} {pulse:.6} {chink:.6}"),
            _ => String::new(),
        };
        rows.push(format!("{} {:.0} {level:.2} {f0:.2} {alpha:.2} {unstable} {open_quotient:.4}{controls}", note.midi, note.dpa));
    }
    Ok(rows)
}
