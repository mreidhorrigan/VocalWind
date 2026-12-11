/*
    The check of research/VOCALWIND_DEEPER_MODELS.md 1.3: the pressures VocalFork's acoustics give the folds' masses within
    the glottis (PassiveModel::glottis_pressures, rebuilt from its one edge) against those VocalTractLab 2.4's network holds
    in its two glottal sections, on a speaker's triangular glottis (src/v24/speaker.rs Triangular) holding a vowel. Both
    as the same folds and as folds each network moves:
     - the same opening: 2.4's network sings the vowel on the masses; each step's glottal sections (their lengths and
       areas) are kept and laid, step by step, in VocalFork's acoustics, which so carry the same opening; the pressures at
       the lower and upper sections compared step by step over the last half of the note as shares of the lungs'
       pressure, where the folds stand apart (the mean and the largest difference, and the 99th percentile) and where
       they are closed;
     - the folds moved by each: the masses on each network, free; their cycle's period, each mass's swing, the share of
       steps the folds stand apart and the glottis's largest flow, compared.
    Each with VocalFork on 2.4's own laws for its losses and its sinuses' walls and its folds displacing no air
    (folds=0 losses=2.4 sinuswalls=2.4, as test/audio/vocaltract compares their vowels) and as it is; the turbulence
    noise off in both networks, 2.4's network as 2.4 has it (its parity's options) but for its glottis's air, held as
    one body as VocalFork's is (TdsModel's hold_glottis_momentum): 2.4's flow held as an area changes is not to be had
    of VocalFork (research/VOCAL_TRACT_PASSIVE_CORE.md, "One mechanism"), and with it, as the folds close, the two
    networks' flows part by an eighth and the pressures at the masses by a sixth of the lungs'. Nothing moves in the
    tract, so the walls' air is none in either.
      cargo run --release --example v24_glottis_pressures -- JD2.speaker [vowel a] [f0 Hz, the modal shape's]
        [lungs dPa, 8000] [steps a sample, VocalFork's need] */
use musebots_vocaltract::v24::glottis::{Glottis2025, FREQUENCY, PRESSURE};
use musebots_vocaltract::v24::passive::PassiveModel;
use musebots_vocaltract::v24::speaker::Speaker;
use musebots_vocaltract::v24::synth::{StepRecord, Synthesizer, NUM_CHUNK_SAMPLES};
use musebots_vocaltract::v24::tds::TdsModel;
use musebots_vocaltract::v24::tube::{Tube, FIRST_PHARYNX_SECTION, FIRST_TRACHEA_SECTION, LAST_TRACHEA_SECTION, LOWER_GLOTTIS_SECTION, UPPER_GLOTTIS_SECTION};

/// 48 kHz, a sample's rate.
const SAMPLE_HZ: f64 = 48000.0;
/// The note's length (s), its last half measured, and the lungs' pressure's rise (s).
const NOTE_S: f64 = 0.6;
const RISE_S: f64 = 0.012;
/// A share as a percent.
const PERCENT: f64 = 100.0;
/// The switches that put VocalFork on 2.4's own laws (test/audio/vocaltract's comparison of their vowels).
const ON_24S_ASSUMPTIONS: &str = "folds=0 losses=2.4 sinuswalls=2.4 noise=0";
/// How many rows of one cycle are printed.
const ROWS: usize = 24;

/// What a step of a run kept.
#[derive(Clone, Copy, Default)]
struct Step {
    lengths: [f64; 2],
    areas: [f64; 2],
    lungs: f64,
    pressure: [f64; 4],
    displacement: [f64; 2],
    apart: bool,
    flow: f64,
}

/// The network a run steps.
enum Network<'a> {
    Tds,
    Fork(&'a str),
}

fn masses_glottis(speaker: &Speaker) -> Glottis2025 {
    let mut glottis = speaker.glottis.clone();
    speaker.triangular.as_ref().expect("the speaker's Triangular glottis").lay_on(&mut glottis);
    glottis
}

/**
    A run: the note sung on the masses, free (`laid` None), or on VocalFork with the glottis's sections laid from
    another run's steps. */
fn run(speaker: &Speaker, vowel: &str, network: Network, controls: &[f64], dpa: f64, n: usize, laid: Option<&[Step]>) -> Vec<Step> {
    let mut tract = speaker.tract.clone();
    let shape = tract.shape(vowel).expect("a tract shape").to_vec();
    tract.calculate(&shape);
    let mut tube = Tube::new();
    tube.set_from_tract(&tract.tube());
    let glottis = masses_glottis(speaker);
    let mut tds = TdsModel::new();
    tds.options.generate_noise_sources = false;
    tds.options.bound_noise_velocity = false;
    tds.options.recover_at_branches = false;
    tds.options.passive_bernoulli = false;
    tds.options.hold_glottis_momentum = true;
    let mut synth = Synthesizer::new(glottis.clone(), tds);
    if let Network::Fork(switches) = network {
        let switches: Vec<String> = switches.split_whitespace().map(String::from).collect();
        let mut options = TdsModel::new().options;
        PassiveModel::layout_switches(&mut options, &switches);
        let (mut model, _) = PassiveModel::for_speaker(&speaker.tract, &glottis, options);
        model.take_switches(&switches);
        model.take_switches(&["noise=0".to_string()]);
        synth.use_vocalfork(model);
    }
    synth.set_oversampling(n);
    let mut record = StepRecord::default();
    let mut g = controls.to_vec();
    let mut out = Vec::new();
    let chunks = (NOTE_S * SAMPLE_HZ / NUM_CHUNK_SAMPLES as f64) as usize;
    for c in 0..=chunks {
        let t = c as f64 * NUM_CHUNK_SAMPLES as f64 / SAMPLE_HZ;
        g[PRESSURE] = dpa * (1.0 - (-t / RISE_S).exp());
        if c == 0 {
            synth.stepper.start(&tube, &g);
            continue;
        }
        for i in 0..NUM_CHUNK_SAMPLES * n {
            synth.stepper.step(i, NUM_CHUNK_SAMPLES * n, &tube, &g, &mut record);
            for (k, p) in synth.glottis.control.iter_mut().enumerate() {
                p.x = record.glottis[k];
            }
            let before = synth.glottis.open_steps.1;
            synth.glottis.calc_geometry();
            let apart = synth.glottis.open_steps.1 > before;
            let (mut lengths, mut areas) = synth.glottis.tube_data();
            let lungs = synth.glottis.control[PRESSURE].x;
            let step = out.len();
            if let Some(steps) = laid {
                let s: &Step = &steps[step];
                (lengths, areas) = (s.lengths, s.areas);
            }
            let pressure;
            let flow;
            if let Some(p) = synth.passive.as_mut() {
                p.set_glottis_sections(&lengths, &areas);
                p.set_folds_length(synth.glottis.derived.length);
                p.set_pressure_source(lungs, FIRST_TRACHEA_SECTION as i32);
                pressure = p.glottis_pressures();
                if laid.is_none() {
                    synth.glottis.inc_time(p.time_step, &pressure);
                }
                p.proceed_time_step_with(&record.tube);
                flow = p.glottal_flow();
            } else {
                let tds = &mut synth.tds;
                tds.set_glottis_sections(&lengths, &areas);
                tds.set_folds_length(synth.glottis.derived.length);
                tds.set_flow_source(0.0, -1);
                tds.set_pressure_source(lungs, FIRST_TRACHEA_SECTION as i32);
                pressure = [tds.section_pressure(LAST_TRACHEA_SECTION), tds.section_pressure(LOWER_GLOTTIS_SECTION), tds.section_pressure(UPPER_GLOTTIS_SECTION), tds.section_pressure(FIRST_PHARYNX_SECTION)];
                synth.glottis.inc_time(tds.time_step, &pressure);
                tds.proceed_time_step_with(&record.tube);
                flow = tds.section_flow_out(UPPER_GLOTTIS_SECTION);
            }
            let displacement = synth.glottis.masses.as_ref().unwrap().displacement();
            let apart = laid.map_or(apart, |s| s[step].apart);
            out.push(Step { lengths, areas, lungs, pressure, displacement, apart, flow });
        }
        synth.stepper.finish(&tube, &g);
    }
    out
}

/// The share `q` (0 to 1) of the values sorted.
fn quantile(mut v: Vec<f64>, q: f64) -> f64 {
    if v.is_empty() {
        return f64::NAN;
    }
    v.sort_by(|a, b| a.partial_cmp(b).unwrap());
    v[((v.len() - 1) as f64 * q).round() as usize]
}

/**
    A free run's measures over its last half: its period (s, from the lower mass's upward crossings of its mean), each
    mass's swing (cm, largest less least), the share of steps apart, the largest flow (cm3/s). */
fn measures(steps: &[Step], rate: f64) -> (f64, [f64; 2], f64, f64) {
    let half = &steps[steps.len() / 2..];
    let mean = half.iter().map(|s| s.displacement[0]).sum::<f64>() / half.len() as f64;
    let ups: Vec<usize> = (1..half.len()).filter(|&i| half[i - 1].displacement[0] < mean && half[i].displacement[0] >= mean).collect();
    let period = if ups.len() > 1 { (ups[ups.len() - 1] - ups[0]) as f64 / (ups.len() - 1) as f64 / rate } else { f64::NAN };
    let swing = [0, 1].map(|m| half.iter().map(|s| s.displacement[m]).fold(f64::MIN, f64::max) - half.iter().map(|s| s.displacement[m]).fold(f64::MAX, f64::min));
    let apart = half.iter().filter(|s| s.apart).count() as f64 / half.len() as f64;
    let flow = half.iter().map(|s| s.flow).fold(f64::MIN, f64::max);
    (period, swing, apart, flow)
}

/*
    (one cycle, from an upward crossing of the lower mass near the end; then the open steps of the last half where
    the two differ most, each with the steps about it) */
fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let speaker = Speaker::read(&args[0]).expect("speaker");
    let glottis = masses_glottis(&speaker);
    let mut controls = glottis.shapes.iter().find(|(name, _)| name == "modal").expect("its modal shape").1.clone();
    if let Some(f0) = args.get(2).and_then(|x| x.parse().ok()) {
        controls[FREQUENCY] = f0;
    }
    let vowel = args.get(1).map_or("a", |s| s.as_str());
    let dpa: f64 = args.get(3).and_then(|x| x.parse().ok()).unwrap_or(8000.0);
    let (_, need) = PassiveModel::for_speaker(&speaker.tract, &glottis, TdsModel::new().options);
    let n: usize = args.get(4).and_then(|x| x.parse().ok()).unwrap_or(need);
    let rate = SAMPLE_HZ * n as f64;
    println!("v24_glottis_pressures: {} [{vowel}], f0 {:.1} Hz, {dpa} dPa, rests {:.4} {:.4} cm, chink {:.4} cm2; {n} steps a sample (VocalFork needs {need})", args[0], controls[FREQUENCY], controls[2], controls[3], controls[4]);
    let tds = run(&speaker, vowel, Network::Tds, &controls, dpa, n, None);
    let (period, swing, apart, flow) = measures(&tds, rate);
    println!("2.4's network, free: period {:.3} ms ({:.2} Hz), swings {:.4} {:.4} cm, apart {:.1}% of steps, largest flow {:.1} cm3/s", period * 1e3, 1.0 / period, swing[0], swing[1], apart * PERCENT, flow);
    for (label, switches) in [("on 2.4's laws", ON_24S_ASSUMPTIONS), ("as it is", "noise=0")] {
        let laid = run(&speaker, vowel, Network::Fork(switches), &controls, dpa, n, Some(&tds));
        let half = tds.len() / 2;
        for (edge, k) in [("lower", 1usize), ("upper", 2)] {
            let mut open = Vec::new();
            let mut closed = Vec::new();
            let mut signed = 0.0;
            for i in half..tds.len() {
                let d = (laid[i].pressure[k] - tds[i].pressure[k]) / tds[i].lungs;
                if tds[i].apart {
                    open.push(d.abs());
                    signed += d;
                } else {
                    closed.push(d.abs());
                }
            }
            let count = open.len().max(1) as f64;
            println!(
                "VocalFork {label}, the same opening: its {edge} section's pressure from 2.4's, of the lungs': apart mean {:.2}% (signed {:+.2}%), 99th percentile {:.2}%, largest {:.2}%; closed mean {:.2}%, largest {:.2}%",
                open.iter().sum::<f64>() / count * PERCENT,
                signed / count * PERCENT,
                quantile(open.clone(), 0.99) * PERCENT,
                quantile(open, 1.0) * PERCENT,
                closed.iter().sum::<f64>() / closed.len().max(1) as f64 * PERCENT,
                quantile(closed, 1.0) * PERCENT
            );
        }
        let flows: Vec<f64> = (half..tds.len()).map(|i| (laid[i].flow - tds[i].flow).abs()).collect();
        let peak = tds[half..].iter().map(|s| s.flow.abs()).fold(0.0, f64::max);
        println!("VocalFork {label}, the same opening: its flow from 2.4's, of 2.4's largest: mean {:.2}%, largest {:.2}%", flows.iter().sum::<f64>() / flows.len() as f64 / peak * PERCENT, quantile(flows, 1.0) / peak * PERCENT);
        if std::env::var("CYCLE").is_ok() {
            let cycle = (rate * period).round() as usize;
            let from = tds.len() - 2 * cycle;
            let row = |i: usize| {
                let (a, b) = (&tds[i], &laid[i]);
                println!("  {:6} {:.5} {:.5} {:10.1} {:10.1} {:10.1} {:10.1} {:9.1} {:9.1}{}", i, a.areas[0], a.areas[1], a.pressure[1], b.pressure[1], a.pressure[2], b.pressure[2], a.flow, b.flow, if a.apart { "" } else { "  closed" });
            };
            println!("  step    a1 cm2   a2 cm2   2.4 lower  fork lower  2.4 upper  fork upper (dPa)  flow 2.4  fork");
            for i in (from..from + cycle).step_by((cycle / ROWS).max(1)) {
                row(i);
            }
            let mut worst: Vec<usize> = (half..tds.len()).filter(|&i| tds[i].apart).collect();
            worst.sort_by(|&i, &j| {
                let d = |k: usize| ((laid[k].pressure[1] - tds[k].pressure[1]).abs()).max((laid[k].pressure[2] - tds[k].pressure[2]).abs());
                d(j).partial_cmp(&d(i)).unwrap()
            });
            let mut shown: Vec<usize> = Vec::new();
            for &i in &worst {
                if shown.iter().any(|&s| s.abs_diff(i) < cycle / 2) {
                    continue;
                }
                shown.push(i);
                println!("  the open steps about {i}, {:.0}% into its cycle:", ((i - half) % cycle) as f64 / cycle as f64 * PERCENT);
                for k in i.saturating_sub(3)..(i + 4).min(tds.len()) {
                    row(k);
                }
                if shown.len() == 3 {
                    break;
                }
            }
        }
        let free = run(&speaker, vowel, Network::Fork(switches), &controls, dpa, n, None);
        let (p, s, a, f) = measures(&free, rate);
        println!(
            "VocalFork {label}, free: period {:.3} ms ({:+.2}% of 2.4's), swings {:.4} {:.4} cm ({:+.2}%, {:+.2}%), apart {:.1}% of steps ({:+.1} points), largest flow {:.1} cm3/s ({:+.2}%)",
            p * 1e3,
            (p / period - 1.0) * PERCENT,
            s[0],
            s[1],
            (s[0] / swing[0] - 1.0) * PERCENT,
            (s[1] / swing[1] - 1.0) * PERCENT,
            a * PERCENT,
            (a - apart) * PERCENT,
            f,
            (f / flow - 1.0) * PERCENT
        );
    }
}
