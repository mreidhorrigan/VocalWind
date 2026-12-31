/*
    A sweep for runaways (13 November 2026, correct the model wherever the sweep detects a
    runaway): on the engine itself, each of 2.4's speakers, each of its shapes and its neutral tract, its tube made once,
    its acoustics stepped as the synthesizer steps (Synthesizer::add_tube; the tube's own order of the solve, as accurate
    as 2.4's: research/VOCAL_TRACT_REALTIME_PLAN.md, 1), at 48 and 192 kHz, a third of a second each, its lungs rising to
    8,000 or 16,000 dPa over 12 ms:
      held  -- each of its glottal shapes, and the glottis held at its extremes, wide open (its displacements 0.3 cm, its
               chink 0.25 cm2) and shut (-0.05 cm, -0.25 cm2);
      turned -- on its vowels, the glottis turned at once from open (h, breathy, voiceless fricative, wide open) to shut
               (stop, pressed, voiced plosive, shut) halfway, and back;
      larynx -- its larynx's static parameters at their corners (the folds' rest thickness and length, the chink's length:
               each its least and most), modal, on its neutral tract, /a/, /i/ and /u/;
      anatomy -- its anatomy made a child's or young person's (1.5, 5, 10 and 15 years, female and male, by 2.4's growth
               curves), or one of its thirteen measures at its least or most (src/v24/anatomy.rs), modal, on its
               neutral tract and its vowels, at 192 kHz;
      masses -- its folds moved by the air (research/VOCALWIND_DEEPER_MODELS.md, 1.10), as the singer sings them: its
               Triangular glottis laid on it, stepped centred, their pitch held and told by its own map (vtl-stream
               masses=centred pitchhold=1 pitchmap=; voices/masses-pitch.json `bodies`), its flutter the singer's
               (voices/singing.json `flutter`), on VocalWind's acoustics as the singer's stream asks them and at the steps a
               sample its physics asks (voices/singing.json `stream`), its body as the singer's is by default (its
               speaker's walls and measured piriform fossa, a laryngeal ventricle and the breath by its jet's laws:
               voices/singing.json `switches`, sung-voice.js bodySettings and larynxSettings); their size the least, the
               file's own and the most a chorister's folds are given (voices/voice-types.json `bodies`, src/singers.rs),
               its map's pitches moved by its size as a chorister's are (sung-voice.js pitchMapText); on its neutral tract,
               /a/, /i/ and /u/: at pitches from an octave under the lowest its bodies' pitch maps were measured at to an
               octave over the highest, a fifth apart, and lungs from an octave under the least pressure they were
               measured at to an octave over the most, an octave apart (voices/masses-pitch.json `measure`), rising as the
               others' do; its folds at each of its triangular glottis's shapes, at the end of the line from closed to
               breathy (its modal opened by voices/singing.json `breathy.line`'s gap and chink), and held wide open and
               shut (their rests and the chink at their ranges' ends); and on /a/ turned at once from open (the line's
               end, wide open) to shut (its modal, shut) halfway, and back.
    A runaway: any section's pressure past what the stream's safety net takes for a model gone unstable (src/stream.rs
    unstable_beyond_dpa: three times the lungs' pressure, or the page's most), read in the acoustics it steps; or its
    sound not finite. Each is printed, with when it ran away and where; then the count of each kind.
    In the environment, for the masses' cases: EDGE=explicit|implicit, the glottis's edge's stepping (the passive core's
    glottisedge=); STEPS=N, its steps a sample in place of its physics's; MASSES=exact, the folds and the air stepped as
    one body (vtl-stream masses=exact), the last film between the folds laid by the wave law with it as there, or
    FILM=area, by the film's designed area (vtl-stream film=area), and INERTIA=escape, the squeezed air's own inertia
    laid by the wave law's share (vtl-stream inertia=escape), the glottis's air otherwise on the paper's plate, or
    MEDIAL=steps, in two even sections (vtl-stream medial=steps); ACCOUNT=1, the energy's account kept and said at each
    case's end -- each identity's worst residual a step against the energy's peak, the steps whose move was not found,
    and the sums; LOSSES=LAW, the passive core's boundary layer (its losses=: zk or thermal lay its thermal half), and
    AIRWAYS=men|women, the airways as measured below the glottis in 2.4's duct's place (vtl-stream airways=; their heat
    always laid); SET=KEY=VALUE,..., more of the passive core's switches, as vtl-stream takes them (as branchflow=1);
    TENSION=measured|cover, the law from measured larynges laid on the folds as vtl-stream's tension= lays it (with
    measured the paper's body under the cover, stepped with the air too where MASSES=exact), told the pitch asked and
    held there, the map measured on 2.4's law left off.
      cargo run --release --example v24_stability_sweep -- <2.4's folder> [threads 3] [seconds 0.3] [only: cases whose
      description holds this] [trace: each of them followed to its end, past a runaway, each chunk's pressures and flow
      printed -- whether what passed the bound came back under it] */
use musebots_vocaltract::singers::bodies;
use musebots_vocaltract::stream::unstable_beyond_dpa;
use musebots_vocaltract::v24::anatomy;
use musebots_vocaltract::v24::glottis::{Glottis2025, FLUTTER, FREQUENCY, PRESSURE};
use musebots_vocaltract::v24::masses::{Folds, Masses, PitchHold, PitchMap, OWN_STATICS, REST_LENGTH};
use musebots_vocaltract::v24::passive::PassiveModel;
use musebots_vocaltract::v24::setup;
use musebots_vocaltract::v24::speaker::Speaker;
use musebots_vocaltract::v24::synth::{Synthesizer, NUM_CHUNK_SAMPLES};
use musebots_vocaltract::v24::tds::{Solver, TdsModel, TubeCoefficients};
use musebots_vocaltract::v24::tube::{Airways, Fossae, Pocket, Tube, FIRST_GLOTTIS_SECTION, FIRST_PHARYNX_SECTION, LAST_TRACHEA_SECTION, NUM_SECTIONS};
use serde_json::Value;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::{Arc, Mutex};

const X_BOTTOM: usize = 2;
const X_TOP: usize = 3;
const CHINK: usize = 4;
/// The rate a chunk's samples are counted at (Hz), and the time the lungs take to rise (s, its time constant).
const RATE_HZ: f64 = 48000.0;
const LUNGS_RISE_S: f64 = 0.012;
/**
    The masses' grid: their pitches a fifth apart and their lungs an octave apart, reaching an octave past the pitch
    maps' measure each way (semitones; a pressure's octave its double); a note's pitch from its MIDI number, by A4's. */
const FIFTH_SEMITONES: f64 = 7.0;
const OCTAVE_SEMITONES: f64 = 12.0;
const OCTAVE: f64 = 2.0;
const A4_MIDI: f64 = 69.0;
const A4_HZ: f64 = 440.0;
/**
    A chorister's folds at the ends of their draw (src/singers.rs Bodies::chorister: their quantile); its tract's draw,
    its glottis's rest (cm, Hz) and its reach at their middle and its own, which leave the folds' size as it is; and the
    file's own folds' size, at which its map was measured. */
const FOLDS_LEAST_AND_MOST: [f64; 2] = [0.0, 1.0];
const TRACT_DRAWN: f64 = 0.5;
const OWN_REST_F0: f64 = 1.0;
const OWN_REACH: (f64, f64) = (1.0, 1.0);
const OWN_SIZE: f64 = 1.0;
/**
    The corrected leapfrog's limit on a mode's frequency times the step, 2 sqrt 3 (src/v24/passive.rs, steps_needed);
    and a kilohertz's hertz. */
const SCHEME_LIMIT: f64 = 3.464_101_615_137_754_4;
const KILO: f64 = 1000.0;

/**
    `set`: Its set of tubes (the speaker's own, or an anatomy's) and the tube in it.

    `size`: Its folds moved by the air at this one of its speaker's sizes, on VocalWind's acoustics (the masses kind); else
    the laid glottis on 2.4's network. */
struct Job {
    what: String,
    speaker: usize,
    set: usize,
    tube: usize,
    glottis: Vec<f64>,
    then: Option<Vec<f64>>,
    statics: Option<Vec<f64>>,
    size: Option<usize>,
    pressure: f64,
    n: usize,
}

/**
    A speaker's folds moved by the air, as the masses kind sings them: its geometric glottis with its Triangular glottis
    laid on it, VocalWind's acoustics for the singer's tract with the steps a sample they ask (PassiveModel::
    for_speaker), each copied for a case; and each size its folds are given, with its map moved to it. */
struct Moved {
    glottis: Glottis2025,
    acoustics: PassiveModel,
    steps: usize,
    sized: Vec<(f64, PitchMap)>,
}

#[derive(Default)]
pub struct Parameters {
    pub airways: Option<String>,
    pub edge: Option<String>,
    pub losses: Option<String>,
    pub more: Vec<String>,
    pub exact: bool,
    pub area: bool,
    pub escape: bool,
    pub medial_steps: bool,
    pub tension: Option<String>,
    pub modes: Option<String>,
    pub account: bool,
    pub steps: Option<usize>,
}

#[derive(Debug)]
pub struct Account {
    pub air: f64,
    pub folds: f64,
    pub defect: f64,
    pub unsettled: u64,
}

pub struct Summary {
    pub masses: usize,
    pub runaway: Vec<(String, String)>,
    pub accounts: Vec<(String, Account)>,
}

const NAMES: [&str; 3] = ["JD2", "M01", "W02"];

/*
    (Each speaker's tubes: its neutral tract's, then each shape's.)

    (Its larynx at its corners: each static parameter's least or most, the other two likewise.)

    (Each speaker's anatomies: its tubes made again on each, its neutral tract and its vowels.)

    (Each speaker's folds moved by the air, its body the singer's, at the pitches and pressures its bodies' maps reach
    and an octave past them, given each size a chorister's folds take.)

    (The singer's body as it sings by default, voices/singing.json `switches`: its walls its speaker's tissue and its
    piriform fossa its speaker's measured one (voices/speakers.json), a laryngeal ventricle, and the breath by its
    jet's laws -- sung-voice.js bodySettings, larynxSettings -- on the acoustics its stream asks.)

    (AIRWAYS=men|women: the airways as measured, as vtl-stream airways= lays them)

    (EDGE=explicit: the glottis's edge stepped as it was before 21 November 2026, where the folds moved by the air
    ran away -- the passive core's glottisedge=, research/VOCALWIND_DEEPER_MODELS.md, 1.10; implicit, the default.)

    (LOSSES=LAW: the boundary layer's law, vtl-stream's losses=)

    (SET=KEY=VALUE,...: more of its switches)

    (the air the folds displace, as the stream takes it with folds moved by the air)

    (Its map, measured on its own folds, moved to each size as a chorister's is: its rows' pitches by the size
    it was measured at over the size sung -- sung-voice.js pitchMapText.) */
fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let folder = &args[0];
    let threads: usize = args.get(1).and_then(|x| x.parse().ok()).unwrap_or(3);
    let seconds: f64 = args.get(2).and_then(|x| x.parse().ok()).unwrap_or(0.3);
    let speakers: Vec<Speaker> = NAMES.iter().map(|n| Speaker::read(&format!("{folder}/{n}.speaker")).expect("speaker")).collect();
    let settings = Parameters {
        airways: std::env::var("AIRWAYS").ok(),
        edge: std::env::var("EDGE").ok(),
        losses: std::env::var("LOSSES").ok(),
        more: std::env::var("SET").map(|v| v.split(',').map(String::from).collect()).unwrap_or_default(),
        exact: std::env::var("MASSES").is_ok_and(|v| v == "exact"),
        area: std::env::var("FILM").is_ok_and(|v| v == "area"),
        escape: std::env::var("INERTIA").is_ok_and(|v| v == "escape"),
        medial_steps: std::env::var("MEDIAL").is_ok_and(|v| v == "steps"),
        tension: std::env::var("TENSION").ok(),
        modes: std::env::var("MODES").ok(),
        account: std::env::var("ACCOUNT").is_ok(),
        steps: std::env::var("STEPS").ok().and_then(|x| x.parse().ok()),
    };
    sweep(&speakers, threads, seconds, args.get(3).map(String::as_str), args.get(4).is_some_and(|x| x == "trace"), settings);
}

fn fixed(speakers: &[Speaker]) -> (Vec<Vec<(String, Tube)>>, Vec<Job>) {
    let names = NAMES;
    let mut tubes: Vec<Vec<(String, Tube)>> = Vec::new();
    for sp in speakers {
        let mut tract = sp.tract.clone();
        tract.mended = true;
        let neutral: Vec<f64> = tract.param.iter().map(|p| p.neutral).collect();
        let shapes: Vec<(String, Vec<f64>)> = std::iter::once(("neutral".to_string(), neutral)).chain(tract.shapes.iter().map(|(n, v)| (n.clone(), v.to_vec()))).collect();
        tubes.push(
            shapes
                .into_iter()
                .map(|(name, params)| {
                    tract.calculate(&params);
                    let mut t = Tube::new();
                    t.set_from_tract(&tract.tube());
                    (name, t)
                })
                .collect(),
        );
    }
    let vowel = |name: &str| !name.contains('-') && name != "neutral";
    let mut jobs: Vec<Job> = Vec::new();
    for (s, sp) in speakers.iter().enumerate() {
        let shape = |name: &str| sp.glottis.shapes.iter().find(|(n, _)| n == name).map(|(_, v)| v.clone());
        let modal = shape("modal").expect("a modal glottis");
        let mut open = modal.clone();
        (open[X_BOTTOM], open[X_TOP], open[CHINK]) = (0.3, 0.3, 0.25);
        let mut shut = modal.clone();
        (shut[X_BOTTOM], shut[X_TOP], shut[CHINK]) = (-0.05, -0.05, -0.25);
        let mut held: Vec<(String, Vec<f64>)> = sp.glottis.shapes.clone();
        held.push(("wide open".into(), open.clone()));
        held.push(("shut".into(), shut.clone()));
        let opens: Vec<(String, Vec<f64>)> = ["h", "breathy", "voiceless-fricative"].iter().filter_map(|n| shape(n).map(|v| (n.to_string(), v))).chain([("wide open".to_string(), open)]).collect();
        let shuts: Vec<(String, Vec<f64>)> = ["stop", "pressed", "voiced-plosive"].iter().filter_map(|n| shape(n).map(|v| (n.to_string(), v))).chain([("shut".to_string(), shut)]).collect();
        let rest_f0 = sp.glottis.statics[2].x;
        for &n in &[1usize, 4] {
            for &pressure in &[8000.0, 16000.0] {
                for (t, (tube_name, _)) in tubes[s].iter().enumerate() {
                    for (g, values) in &held {
                        let mut v = values.clone();
                        v[0] = rest_f0;
                        jobs.push(Job { what: format!("held: {} {tube_name}, glottis {g}", names[s]), speaker: s, set: s, tube: t, glottis: v, then: None, statics: None, size: None, pressure, n });
                    }
                    if !vowel(tube_name) {
                        continue;
                    }
                    for (a, va) in &opens {
                        for (b, vb) in &shuts {
                            for (from, to, fa, fb) in [(a, b, va, vb), (b, a, vb, va)] {
                                let (mut x, mut y) = (fa.clone(), fb.clone());
                                x[0] = rest_f0;
                                y[0] = rest_f0;
                                jobs.push(Job { what: format!("turned: {} {tube_name}, glottis {from} to {to}", names[s]), speaker: s, set: s, tube: t, glottis: x, then: Some(y), statics: None, size: None, pressure, n });
                            }
                        }
                    }
                }
            }
        }
        let st: Vec<(f64, f64)> = sp.glottis.statics.iter().map(|p| (p.min, p.max)).collect();
        for corner in 0..8 {
            let mut statics: Vec<f64> = sp.glottis.statics.iter().map(|p| p.x).collect();
            for (bit, k) in [0usize, 1, 3].iter().enumerate() {
                statics[*k] = if corner >> bit & 1 == 1 { st[*k].1 } else { st[*k].0 };
            }
            for (t, (tube_name, _)) in tubes[s].iter().enumerate() {
                if !["neutral", "a", "i", "u"].contains(&tube_name.as_str()) {
                    continue;
                }
                for &pressure in &[8000.0, 16000.0] {
                    let mut v = shape("modal").unwrap();
                    v[0] = rest_f0;
                    jobs.push(Job { what: format!("larynx: {} {tube_name}, modal, rest thickness {:.2} length {:.2} chink length {:.2}", names[s], statics[0], statics[1], statics[3]), speaker: s, set: s, tube: t, glottis: v, then: None, statics: Some(statics.clone()), size: None, pressure, n: 4 });
                }
            }
        }
    }
    for (s, sp) in speakers.iter().enumerate() {
        let own = anatomy::of(&sp.tract);
        let mut variants: Vec<(String, [f64; anatomy::NUM_ANATOMY_PARAMS])> = Vec::new();
        for years in [1.5, 5.0, 10.0, 15.0] {
            for male in [false, true] {
                variants.push((format!("{} of {years} years", if male { "male" } else { "female" }), anatomy::from_age((years * 12.0) as i32, male)));
            }
        }
        for (i, p) in anatomy::ANATOMY_PARAMS.iter().enumerate() {
            for (end, v) in [("least", p.min), ("most", p.max)] {
                let mut x = own;
                x[i] = v;
                variants.push((format!("its {} at its {end}", p.key), x));
            }
        }
        let modal = sp.glottis.shapes.iter().find(|(n, _)| n == "modal").expect("modal").1.clone();
        for (label, x) in variants {
            let mut tract = sp.tract.clone();
            tract.mended = true;
            anatomy::set_for(&x, &mut tract, &sp.tract);
            let neutral: Vec<f64> = tract.param.iter().map(|p| p.neutral).collect();
            let shapes: Vec<(String, Vec<f64>)> = std::iter::once(("neutral".to_string(), neutral)).chain(tract.shapes.iter().filter(|(n, _)| vowel(n)).map(|(n, v)| (n.clone(), v.to_vec()))).collect();
            let set = tubes.len();
            tubes.push(
                shapes
                    .into_iter()
                    .map(|(name, params)| {
                        tract.calculate(&params);
                        let mut t = Tube::new();
                        t.set_from_tract(&tract.tube());
                        (name, t)
                    })
                    .collect(),
            );
            for (t, (tube_name, _)) in tubes[set].iter().enumerate() {
                for &pressure in &[8000.0, 16000.0] {
                    let mut v = modal.clone();
                    v[0] = sp.glottis.statics[2].x;
                    jobs.push(Job { what: format!("anatomy: {} as a {label}, {tube_name}, modal", names[s]), speaker: s, set, tube: t, glottis: v, then: None, statics: None, size: None, pressure, n: 4 });
                }
            }
        }
    }
    (tubes, jobs)
}

/** A request for the moving folds alone needs no fixed-glottis tubes.
    Keep the speaker files in their original order. */
pub fn sweep(speakers: &[Speaker], threads: usize, seconds: f64, only: Option<&str>, trace: bool, settings: Parameters) -> Summary {
    let names = NAMES;
    let (mut tubes, mut jobs) = if only.is_some_and(|s| s.starts_with("masses:")) { (Vec::new(), Vec::new()) } else { fixed(speakers) };
    let read = |name: &str| -> Value { serde_json::from_str(&std::fs::read_to_string(format!("{}/voices/{name}", musebots_vocaltract::home())).expect(name)).expect(name) };
    let (maps, singing, described) = (read("masses-pitch.json"), read("singing.json"), read("speakers.json"));
    let measure = &maps["measure"];
    let ranges: Vec<f64> = measure["ranges"].as_object().expect("the maps' ranges").iter().filter(|(k, _)| *k != "about").flat_map(|(_, r)| r.as_array().expect("a range").iter().map(|x| x.as_f64().expect("a note"))).collect();
    let (lowest, highest) = ranges.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), &x| (lo.min(x), hi.max(x)));
    let dpa: Vec<f64> = measure["dpa"].as_array().expect("the maps' pressures").iter().map(|x| x.as_f64().expect("a pressure")).collect();
    let (least_dpa, most_dpa) = dpa.iter().fold((f64::INFINITY, 0.0f64), |(lo, hi), &x| (lo.min(x), hi.max(x)));
    let pitches: Vec<f64> = (0..).map(|k| lowest - OCTAVE_SEMITONES + FIFTH_SEMITONES * k as f64).take_while(|&m| m <= highest + OCTAVE_SEMITONES).collect();
    let pressures: Vec<f64> = (0..).map(|k| least_dpa / OCTAVE * OCTAVE.powi(k)).take_while(|&p| p <= most_dpa * OCTAVE).collect();
    let line = &singing["breathy"]["line"];
    let (gap_cm, chink_cm2) = (line["gapCm"].as_f64().expect("the line's gap"), line["chinkCm2"].as_f64().expect("the line's chink"));
    let flutter = singing["flutter"]["carried"].as_f64().expect("the singer's flutter");
    let default = |k: &str| singing["switches"][k]["default"].as_str().unwrap_or_else(|| panic!("voices/singing.json `switches.{k}.default`")).to_string();
    assert!(default("tissue") == "speaker" && default("fossa") == "measured", "voices/singing.json `switches`: a body's walls or fossa laid otherwise than its speaker's, which the sweep does not yet lay");
    let ventricle_cm3: f64 = default("ventricle").parse().expect("the ventricle's volume");
    let stream: Vec<String> = singing["stream"]["settings"].as_array().expect("the singer's stream").iter().map(|x| x.as_str().expect("a setting").to_string()).collect();
    let b = bodies();
    let own = anatomy::of(&speakers[0].tract);
    let size_at = |q: f64| b.types.keys().map(move |t| b.chorister(t, [TRACT_DRAWN, q], &own, OWN_REST_F0, OWN_REACH).expect("a chorister").masses);
    let sizes = [size_at(FOLDS_LEAST_AND_MOST[0]).fold(f64::INFINITY, f64::min), OWN_SIZE, size_at(FOLDS_LEAST_AND_MOST[1]).fold(0.0, f64::max)];
    let mut moved: Vec<Option<Moved>> = Vec::new();
    for (s, sp) in speakers.iter().enumerate() {
        let Some(triangular) = &sp.triangular else {
            eprintln!("v24_stability_sweep: {} has no Triangular glottis: its folds are not moved by the air", names[s]);
            moved.push(None);
            continue;
        };
        let body = &described["speakers"][names[s]];
        let mut tract = sp.tract.clone();
        tract.mended = true;
        tract.anatomy.ventricle_cm3 = ventricle_cm3;
        if let Some(fossae) = body["fossae"].as_array() {
            tract.anatomy.fossae = Fossae::Two(std::array::from_fn(|i| Pocket { length_cm: fossae[i]["length_cm"].as_f64().expect("its fossa's length"), volume_cm3: fossae[i]["volume_cm3"].as_f64().expect("its fossa's volume") }));
        }
        if let Some(asked) = &settings.airways {
            tract.anatomy.airways = Airways::named(asked).expect("AIRWAYS=duct|men|women");
        }
        let set = tubes.len();
        tubes.push(
            ["neutral", "a", "i", "u"]
                .iter()
                .map(|&name| {
                    let params: Vec<f64> = match name {
                        "neutral" => tract.param.iter().map(|p| p.neutral).collect(),
                        _ => tract.shapes.iter().find(|(n, _)| n == name).expect("its vowel").1.to_vec(),
                    };
                    tract.calculate(&params);
                    let mut t = Tube::new();
                    t.set_from_tract(&tract.tube());
                    (name.to_string(), t)
                })
                .collect(),
        );
        let mut glottis = sp.glottis.clone();
        glottis.mended = true;
        triangular.lay_on(&mut glottis);
        let edge = settings.edge.as_ref().map(|v| format!("glottisedge={v}"));
        let losses = settings.losses.as_ref().map(|v| format!("losses={v}"));
        let more = settings.more.iter().cloned();
        let asked: Vec<String> = stream.iter().cloned().chain([format!("tissue={}", body["walls"].as_str().expect("its walls")), format!("breath={}", default("breath"))]).chain(edge).chain(losses).chain(more).collect();
        let switches = PassiveModel::acoustics(&asked).expect("the singer's stream on VocalWind's acoustics");
        let mut options = TdsModel::new().options;
        PassiveModel::layout_switches(&mut options, &switches);
        let (mut acoustics, steps) = PassiveModel::for_speaker(&tract, &glottis, options);
        acoustics.take_switches(&switches);
        acoustics.folds_displace = true;
        let map = &maps["bodies"][names[s]];
        let measured_at = map["size"].as_f64().unwrap_or(OWN_SIZE);
        let rows = map["rows"].as_array().expect("its pitch map");
        let sized: Vec<(f64, PitchMap)> = sizes
            .iter()
            .map(|&size| {
                let row = |r: &Value| {
                    let points: String = r["points"].as_array().expect("a row's points").iter().map(|p| format!(":{:.0}:{:.3}", p["dpa"].as_f64().expect("a pressure"), p["cents"].as_f64().expect("its cents"))).collect();
                    format!("{:.3}{points}", r["hz"].as_f64().expect("a row's pitch") * measured_at / size)
                };
                (size, PitchMap::parse(&rows.iter().map(row).collect::<Vec<_>>().join(",")).expect("its pitch map"))
            })
            .collect();
        let shape = |name: &str| glottis.shapes.iter().find(|(n, _)| n == name).map(|(_, v)| v.clone());
        let modal = shape("modal").expect("a modal triangular glottis");
        let range = |k: usize| (glottis.control[k].min, glottis.control[k].max);
        let mut breathy = modal.clone();
        (breathy[X_BOTTOM], breathy[X_TOP], breathy[CHINK]) = (modal[X_BOTTOM] + gap_cm, modal[X_TOP] + gap_cm, modal[CHINK] + chink_cm2);
        let mut open = modal.clone();
        (open[X_BOTTOM], open[X_TOP], open[CHINK]) = (range(X_BOTTOM).1, range(X_TOP).1, range(CHINK).1);
        let mut shut = modal.clone();
        (shut[X_BOTTOM], shut[X_TOP], shut[CHINK]) = (range(X_BOTTOM).0, range(X_TOP).0, range(CHINK).0);
        let held: Vec<(String, Vec<f64>)> = glottis.shapes.iter().cloned().chain([("at the line's breathy end".to_string(), breathy.clone()), ("wide open".to_string(), open.clone()), ("shut".to_string(), shut.clone())]).collect();
        let turns = [("at the line's breathy end", &breathy, "modal", &modal), ("at the line's breathy end", &breathy, "shut", &shut), ("wide open", &open, "modal", &modal), ("wide open", &open, "shut", &shut)];
        for (k, &size) in sizes.iter().enumerate() {
            for &midi in &pitches {
                let hz = A4_HZ * OCTAVE.powf((midi - A4_MIDI) / OCTAVE_SEMITONES);
                let at = |v: &[f64]| {
                    let mut v = v.to_vec();
                    (v[FREQUENCY], v[FLUTTER]) = (hz, flutter);
                    v
                };
                for &pressure in &pressures {
                    for (t, (tube_name, _)) in tubes[set].iter().enumerate() {
                        for (g, values) in &held {
                            jobs.push(Job { what: format!("masses: {} {tube_name}, size {size:.3}, {hz:.1} Hz, glottis {g}", names[s]), speaker: s, set, tube: t, glottis: at(values), then: None, statics: None, size: Some(k), pressure, n: steps });
                        }
                        if tube_name != "a" {
                            continue;
                        }
                        for (a, va, z, vz) in turns {
                            for (from, to, fa, fb) in [(a, z, va, vz), (z, a, vz, va)] {
                                jobs.push(Job { what: format!("masses: {} {tube_name}, size {size:.3}, {hz:.1} Hz, glottis {from} to {to}", names[s]), speaker: s, set, tube: t, glottis: at(fa), then: Some(at(fb)), statics: None, size: Some(k), pressure, n: steps });
                            }
                        }
                    }
                }
            }
        }
        eprintln!("v24_stability_sweep: {}'s folds moved by the air at sizes {}, stepped {steps} times a sample", names[s], sizes.map(|x| format!("{x:.3}")).join(", "));
        moved.push(Some(Moved { glottis, acoustics, steps, sized }));
    }
    if let Some(only) = only {
        jobs.retain(|j| j.what.contains(only));
    }
    eprintln!("v24_stability_sweep: {} cases on {threads} threads, {seconds} s each", jobs.len());
    let (jobs, tubes, next, found, done) = (Arc::new(jobs), Arc::new(tubes), Arc::new(AtomicUsize::new(0)), Arc::new(Mutex::new(Vec::<(String, String)>::new())), Arc::new(AtomicUsize::new(0)));
    let glottises: Arc<Vec<Glottis2025>> = Arc::new(speakers.iter().map(|s| { let mut g = s.glottis.clone(); g.mended = true; g }).collect());
    let moved = Arc::new(moved);
    let settings = Arc::new(settings);
    let accounts = Arc::new(Mutex::new(Vec::new()));
    let workers: Vec<_> = (0..threads)
        .map(|_| {
            let (settings, accounts) = (settings.clone(), accounts.clone());
            let (jobs, tubes, next, found, done, glottises, moved) = (jobs.clone(), tubes.clone(), next.clone(), found.clone(), done.clone(), glottises.clone(), moved.clone());
            std::thread::spawn(move || loop {
                let k = next.fetch_add(1, Ordering::Relaxed);
                let Some(job) = jobs.get(k) else { break };
                let (failure, account) = run(job, &tubes[job.set][job.tube].1, &glottises[job.speaker], moved[job.speaker].as_ref(), seconds, trace, &settings);
                if let Some(a) = account {
                    accounts.lock().unwrap().push((format!("{}, {:.0} dPa", job.what, job.pressure), a));
                }
                if let Some(said) = failure {
                    println!("RUNAWAY {}, {:.0} dPa, {} kHz: {said}", job.what, job.pressure, 48 * job.n);
                    found.lock().unwrap().push((job.what.clone(), said));
                }
                let d = done.fetch_add(1, Ordering::Relaxed) + 1;
                if d % 1000 == 0 {
                    eprintln!("v24_stability_sweep: {d} of {}", jobs.len());
                }
            })
        })
        .collect();
    for w in workers {
        w.join().unwrap();
    }
    let found = Arc::into_inner(found).unwrap().into_inner().unwrap();
    let count = |kind: &str| found.iter().filter(|(what, _)| what.starts_with(kind)).count();
    let total = |kind: &str| jobs.iter().filter(|j| j.what.starts_with(kind)).count();
    println!(
        "v24_stability_sweep: runaways -- held {} of {}, turned {} of {}, larynx {} of {}, anatomy {} of {}, masses {} of {}",
        count("held"),
        total("held"),
        count("turned"),
        total("turned"),
        count("larynx"),
        total("larynx"),
        count("anatomy"),
        total("anatomy"),
        count("masses"),
        total("masses")
    );
    Summary { masses: total("masses"), runaway: found, accounts: Arc::into_inner(accounts).unwrap().into_inner().unwrap() }
}

/**
    One case stepped with its optional account: None where it stayed bounded, else when and where it ran away -- traced, followed to its end
    whatever it did, each chunk's worst pressure, the pressures about the glottis and its flow printed. */
/*
    (its folds moved by the air given the case's size, as vtl-blend writes a chorister's and vtl-stream lays them
    for the singer: src/singers.rs masses_statics, src/bin/vtl-stream.rs)

    (MASSES=exact: the folds and the air stepped as one body, vtl-stream's masses=exact -- research/
    VOCALWIND_DEEPER_MODELS.md, 1.10, *The exchange made exact*.)

    (ACCOUNT=1: the energy's account kept, and said at the case's end.)

    (an experiment's steps a sample in place of the physics's, where asked: STEPS=N)

    (The step against the scheme's limit, on the glottis as it stands: the network's highest frequency times
    the step, which the corrected leapfrog holds only under 2 sqrt 3 -- research/VOCALWIND_DEEPER_MODELS.md,
    1.10, *To do* (a). Read on a copy, so that reading changes nothing.)

    (the glottis's sections as laid for the acoustics, and the masses' displacements, where they move it)

    (The energy's account, where kept: each identity's worst residual a step against the energy's peak -- the air's,
    the folds' own where they and the air are one body, and what the air's volumes and geometry gave beyond what
    the folds took, which with the tract still is the exchange's own defect -- then the sums, erg.)

    (and the most the air pushed each mass's walls with, over the lungs' pressure) */
fn run(job: &Job, tube: &Tube, glottis: &Glottis2025, moved: Option<&Moved>, seconds: f64, trace: bool, settings: &Parameters) -> (Option<String>, Option<Account>) {
    let mut synth = match (job.size, moved) {
        (Some(k), Some(m)) => {
            let (size, map) = &m.sized[k];
            let mut g = m.glottis.clone();
            let statics = g.masses.as_ref().expect("its masses laid").statics;
            let mut masses = Masses::new(bodies().masses_statics(&statics, *size));
            masses.centred = true;
            masses.exact = settings.exact;
            masses.wave = masses.exact && !settings.area;
            masses.escape = masses.wave && settings.escape;
            masses.plate = masses.wave && !masses.escape && !settings.medial_steps;
            masses.hold = Some(PitchHold::default());
            masses.map = Some(map.clone());
            if let Some(asked) = &settings.tension {
                let stepping = if masses.exact { "masses=exact" } else { "masses=centred" };
                let mut asking = vec![stepping.to_string(), "acoustics=vocalwind".to_string(), format!("tension={asked}")];
                asking.extend(settings.modes.as_ref().map(|modes| format!("modes={modes}")));
                let set = setup::masses_asked(&asking).unwrap_or_else(|e| panic!("TENSION={asked}: {e}"));
                let folds = Folds::of_size(masses.statics[REST_LENGTH] / OWN_STATICS[REST_LENGTH]);
                setup::lay_law(&mut masses, &set, folds).unwrap_or_else(|e| panic!("TENSION={asked}: {e}"));
                masses.map = None;
            }
            g.attach_masses(masses);
            let mut synth = Synthesizer::new(g, TdsModel::new());
            let mut acoustics = m.acoustics.clone();
            if settings.account {
                acoustics.account = Some(Box::default());
            }
            synth.use_vocalfork(acoustics);
            synth.set_oversampling(settings.steps.unwrap_or(m.steps));
            synth
        }
        _ => {
            let mut g = glottis.clone();
            if let Some(s) = &job.statics {
                for (p, x) in g.statics.iter_mut().zip(s) {
                    p.x = *x;
                }
            }
            let mut tds = TdsModel::new();
            tds.options.solver = Solver::Tree;
            let mut synth = Synthesizer::new(g, tds);
            synth.set_oversampling(job.n);
            synth
        }
    };
    let bound_dpa = unstable_beyond_dpa(job.pressure);
    let chunks = (seconds * RATE_HZ / NUM_CHUNK_SAMPLES as f64) as usize;
    let mut out = vec![0.0; NUM_CHUNK_SAMPLES];
    let mut ran_away = None;
    for c in 0..=chunks {
        let t = c as f64 * NUM_CHUNK_SAMPLES as f64 / RATE_HZ;
        let mut v = match &job.then {
            Some(then) if c > chunks / 2 => then.clone(),
            _ => job.glottis.clone(),
        };
        v[PRESSURE] = job.pressure * (1.0 - (-t / LUNGS_RISE_S).exp());
        let made = if c == 0 { 0 } else { NUM_CHUNK_SAMPLES };
        synth.add_tube(&v, tube, &mut out[..made]);
        let (worst, at) = (0..NUM_SECTIONS).map(|i| (synth.section_pressure(i).abs(), i)).fold((0.0f64, 0), |a, b| if !(b.0 <= a.0) { b } else { a });
        let finite = out[..made].iter().all(|x| x.is_finite());
        if trace {
            if let Some(a) = synth.passive.as_ref() {
                let mut probe = (**a).clone();
                let mut tds = synth.stepper.tds.clone();
                tds.set_tube(tube, false);
                let mut k = TubeCoefficients::default();
                tds.tube_coefficients(&mut k);
                let w = probe.highest_frequency(&k);
                println!("TRACE {}, {:.0} dPa: {t:.4} s, the network's highest frequency {:.1} kHz, times the step {:.3} (the scheme's limit {:.3})", job.what, job.pressure, w / (2.0 * std::f64::consts::PI) / KILO, w * a.time_step, SCHEME_LIMIT);
            }
            let p = |i: usize| synth.section_pressure(i);
            let flow = synth.passive.as_ref().map_or(f64::NAN, |a| a.glottal_flow());
            let (lengths, areas) = synth.glottis.tube_data();
            let moved = synth.glottis.masses.as_ref().map_or([f64::NAN; 2], |m| m.displacement());
            println!(
                "TRACE {}, {:.0} dPa: {t:.4} s, worst section {at} at {worst:.3e} dPa; the trachea's top {:.3e}, the glottis's {:.3e} and {:.3e}, the pharynx's first {:.3e} dPa; the glottis's flow {flow:.1} cm3/s; its sections {:.3} and {:.3} cm long, {:.4} and {:.4} cm2; the masses moved {:.4} and {:.4} cm",
                job.what,
                job.pressure,
                p(LAST_TRACHEA_SECTION),
                p(FIRST_GLOTTIS_SECTION),
                p(FIRST_GLOTTIS_SECTION + 1),
                p(FIRST_PHARYNX_SECTION),
                lengths[0],
                lengths[1],
                areas[0],
                areas[1],
                moved[0],
                moved[1]
            );
        }
        if ran_away.is_none() && (!(worst <= bound_dpa) || !finite) {
            ran_away = Some(format!("at {t:.3} s, section {at} at {worst:.3e} dPa"));
            if !trace {
                break;
            }
        }
        if !finite {
            break;
        }
    }
    let account = synth.passive.as_ref().and_then(|p| p.account.as_ref()).map(|a| {
        let pressed = synth.glottis.masses.as_ref().map_or([f64::NAN; 2], |m| m.pressed);
        let cushioned = synth.glottis.masses.as_ref().map_or([f64::NAN; 2], |m| m.cushioned);
        println!(
            "ACCOUNT {}, {:.0} dPa: peak {:.4e} erg; worst residual a step over it: the air's {:.1e}, the folds' {:.1e}, the exchange's {:.1e}; {} steps unsettled; lungs {:.4e}, losses {:.4e}, volumes {:.4e}, geometry {:.4e}; the folds' energy {:.4e}, their damping {:.4e}, the air gave them {:.4e}, the muscles {:.4e}, the tract's own {:.4e}; the squeezed air laid again took {:.4e}, the least a step {:.3e}; the walls pushed at the most {:.3} and {:.3} of the lungs' pressure, beyond the pressure they face {:.3} and {:.3}",
            job.what,
            job.pressure,
            a.peak,
            a.worst_residual / a.peak,
            a.worst_folds_residual / a.peak,
            a.tract_most / a.peak,
            synth.glottis.masses.as_ref().map_or(0, |m| m.unsettled),
            a.lungs,
            a.losses,
            a.volumes,
            a.geometry,
            a.folds,
            a.folds_lost,
            a.exchanged,
            a.muscles,
            a.tract,
            a.escaped,
            a.escaped_least,
            pressed[0] / job.pressure,
            pressed[1] / job.pressure,
            cushioned[0] / job.pressure,
            cushioned[1] / job.pressure
        );
        Account {
            air: a.worst_residual / a.peak, folds: a.worst_folds_residual / a.peak, defect: a.tract_most / a.peak,
            unsettled: synth.glottis.masses.as_ref().map_or(0, |m| m.unsettled),
        }
    });
    (ran_away, account)
}
