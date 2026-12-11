/*
    A speaker's vowels in frequency, as VocalWind's network answers them (src/v24/passive/frequency.rs of
    native/vocaltract: the engine's own equations at each frequency, d/dt as s), under changes to the tract -- the
    physical counterpart of the voice's effects (docs/VOICE_EFFECTS.md). For each variant and vowel: the radiated flow's
    transfer on a grid (the lips' and the nostrils' flows out for a unit flow in at the glottis, |U|, and that flow
    radiated, |s U|, the +6 dB an octave a mouth's radiation adds), and its resonances, each a pole found from a peak of
    the grid by the network's own secant search (Network::resonance), with its bandwidth, and kept where it lies nearer
    that peak than the next. A shape that shuts the tract is said to (`closed`), with no resonances. The glottis shut as its sections
    stand and the noise silent, as vocalfork_frequency lays them. Each row carries the tract's midsagittal profile as the
    vowel lays it (`profile`: VocalTract's upper, lower, tongue and epiglottis outlines and its centre line, [x, y] cm,
    VocalTractLab's own 2-D drawing of the tract), the tube's length= changes not drawn in it; and the tube that shape
    makes, as the network is laid on it (`tube`: each section's length, cm, and area, cm2, from the glottis to the lips,
    a length= change in it).
      voice-spectra speaker=JD2 [vowels=a,i,u] [variant=LABEL:CHANGE;CHANGE...]... [from=50] [to=24000] [step=10]
                    [losses=fitted] [stepping=continuous|stepped]
    A speaker is a file in the synthesis folder's vocaltractlab-2.4/ by its name, or a path. A variant's changes, each
    applied in order: `own` (none); `anatomy=...` as the tools take it (src/v24/anatomy.rs asked: age,MONTHS,male|female,
    the thirteen measures, or singer and a chorister's thirteen); `MEASURE=VALUE` for one of the thirteen (cm, or degrees
    for the oral-pharyngeal angle), the others the speaker's; `length=FACTOR`, every section of the pharynx and mouth
    that many times as long, as the tube is laid (the formants' spacing scaled by 1 / FACTOR, the areas kept). The answer
    is JSON on standard output.
    This is the library the command line (src/main.rs) and a page (src/wasm.rs, for wasm32: a speaker's text handed in,
    no file read) both call. */
use musebots_vocaltract::v24::anatomy::{self, ANATOMY_PARAMS};
use musebots_vocaltract::v24::passive::frequency::{Complex, Network, Stepping};
use musebots_vocaltract::v24::passive::PassiveModel;
use musebots_vocaltract::v24::speaker::Speaker;
use musebots_vocaltract::v24::tds::{TdsModel, TubeCoefficients};
use musebots_vocaltract::geometry::P2;
use musebots_vocaltract::splines::LineStrip2D;
use musebots_vocaltract::v24::tract::VocalTract;
use musebots_vocaltract::v24::tube::{Tube, MIN_AREA_CM2};

#[cfg(target_arch = "wasm32")]
pub mod wasm;

/// The model's audio rate, before its steps a sample (vocalfork_frequency's).
const AUDIO_RATE: f64 = 48000.0;
/// A resonance's first guess: a pole at a grid peak, this wide (Hz).
const GUESS_WIDTH_HZ: f64 = 60.0;
/// Two poles closer than this (Hz) are one.
const SAME_POLE_HZ: f64 = 1.0;
/// A pole is the peak's it was sought from only within half the way to the next peak on either side.
const HALF: f64 = 0.5;
/**
    A tract whose flow nowhere comes within this of the flow put in (dB) is closed: its shape shuts it, and its poles are
    not looked for (a stop's, not a vowel's). */
const CLOSED_BELOW_DB: f64 = -60.0;
const DEFAULT_FROM_HZ: f64 = 50.0;
/// Read up to the audio rate's Nyquist frequency: all of what a voice sung at that rate can sound.
const DEFAULT_TO_HZ: f64 = AUDIO_RATE * HALF;
const DEFAULT_STEP_HZ: f64 = 10.0;
/// Levels as 20 log10 of a magnitude; a magnitude under the floor is the floor.
const DB_PER_DECADE: f64 = 20.0;
const MAGNITUDE_FLOOR: f64 = 1e-30;

struct Variant {
    label: String,
    changes: Vec<String>,
}

/// A speaker with a variant's changes laid on it -> the speaker, and how many times as long its tube is to be.
fn laid(reference: &Speaker, text: &str, variant: &Variant) -> Result<(Speaker, f64), String> {
    let mut speaker = Speaker::parse(text)?;
    let mut length = 1.0;
    let mut measures: Option<[f64; anatomy::NUM_ANATOMY_PARAMS]> = None;
    for change in &variant.changes {
        let change = change.trim();
        if change.is_empty() || change == "own" {
            continue;
        }
        let (key, value) = change.split_once('=').ok_or_else(|| format!("{}: {change} is not key=value", variant.label))?;
        match key {
            "anatomy" => {
                if let Some(asked) = anatomy::asked(value)? {
                    asked.lay_on(&mut speaker);
                }
            }
            "length" => length *= value.parse::<f64>().map_err(|_| format!("length={value}?"))?,
            _ => {
                let i = ANATOMY_PARAMS.iter().position(|p| p.key == key).ok_or_else(|| format!("no measure {key}"))?;
                let x = measures.get_or_insert_with(|| anatomy::of(&reference.tract));
                x[i] = value.parse().map_err(|_| format!("{key}={value}?"))?;
            }
        }
    }
    if let Some(x) = measures {
        let before = speaker.tract.clone();
        anatomy::set_for(&x, &mut speaker.tract, &before);
    }
    Ok((speaker, length))
}

/**
    The network of a speaker's vowel, its tube `length` times as long -> the network and the tube's length (cm).
    Points as JSON, [[x, y], ...], to a hundredth of a millimetre. */
fn points(p: &[P2]) -> String {
    let inner: Vec<String> = p.iter().map(|q| format!("[{:.4},{:.4}]", q.x, q.y)).collect();
    format!("[{}]", inner.join(","))
}

fn outline(strip: &LineStrip2D) -> String {
    points(&(0..strip.num_points()).map(|i| strip.control_point(i as i32)).collect::<Vec<_>>())
}

/// The tract's midsagittal profile as its shape lays it.
fn profile(tract: &VocalTract) -> String {
    let centre: Vec<P2> = tract.center_line.iter().map(|c| c.point).collect();
    format!(
        "{{\"upper\":{},\"lower\":{},\"tongue\":{},\"epiglottis\":{},\"centreLine\":{}}}",
        outline(&tract.upper_outline),
        outline(&tract.lower_outline),
        outline(&tract.tongue_outline),
        outline(&tract.epiglottis_outline),
        points(&centre)
    )
}

/// The tube a shape makes: each section's length and area, from the glottis to the lips.
fn tube_json(lengths_cm: &[f64], areas_cm2: &[f64]) -> String {
    format!("{{\"lengthCm\":{},\"areaCm2\":{}}}", numbers(lengths_cm), numbers(areas_cm2))
}

fn network(speaker: &Speaker, vowel: &str, length: f64, losses: &str) -> Result<(Network, f64, String, String), String> {
    let mut options = TdsModel::new().options;
    options.generate_noise_sources = false;
    let (_, steps) = PassiveModel::for_speaker(&speaker.tract, &speaker.glottis, options);
    let mut glottis = speaker.glottis.clone();
    glottis.calc_geometry();
    let (lengths, _) = glottis.tube_data();
    let params = speaker.tract.shape(vowel).ok_or_else(|| format!("the speaker has no shape {vowel}"))?;
    let mut tract = speaker.tract.clone();
    tract.calculate(&params);
    let drawn = profile(&tract);
    let mut sections = tract.tube();
    for l in sections.length_cm.iter_mut() {
        *l *= length;
    }
    let laid = tube_json(&sections.length_cm, &sections.area_cm2);
    let mut tube = Tube::new();
    tube.set_from_tract(&sections);
    let mut tds = TdsModel::new();
    tds.options = options;
    tds.set_tube(&tube, false);
    let mut k = TubeCoefficients::default();
    tds.tube_coefficients(&mut k);
    let (mut model, _) = PassiveModel::for_speaker(&speaker.tract, &speaker.glottis, options);
    model.take_switches(&[format!("losses={losses}")]);
    model.set_rate(AUDIO_RATE * steps as f64);
    model.set_glottis_sections(&lengths, &[MIN_AREA_CM2; 2]);
    model.set_pressure_source(0.0, 0);
    Ok((model.network(&k), sections.length_cm.iter().sum(), drawn, laid))
}

fn db(x: f64) -> f64 {
    DB_PER_DECADE * x.max(MAGNITUDE_FLOOR).log10()
}

fn numbers(values: &[f64]) -> String {
    let inner: Vec<String> = values.iter().map(|v| if v.is_finite() { format!("{:.4}", v) } else { "null".into() }).collect();
    format!("[{}]", inner.join(","))
}

fn quoted(text: &str) -> String {
    format!("\"{}\"", text.replace('\\', "\\\\").replace('"', "\\\""))
}

/**
    The answer's JSON for a speaker, given as its file's text and named `name`, asked as the command line asks (its
    key=value arguments, `speaker=` among them or not). */
pub fn answer(name: &str, text: &str, args: &[String]) -> Result<String, String> {
    let speaker_name = name.to_string();
    let mut vowels: Vec<String> = vec!["a".into(), "i".into(), "u".into()];
    let mut variants: Vec<Variant> = Vec::new();
    let (mut from, mut to, mut step) = (DEFAULT_FROM_HZ, DEFAULT_TO_HZ, DEFAULT_STEP_HZ);
    let mut losses = "fitted".to_string();
    let mut stepping = Stepping::Continuous;
    for arg in args {
        let (key, value) = arg.split_once('=').ok_or_else(|| format!("{arg}: not key=value"))?;
        let number = || value.parse::<f64>().map_err(|_| format!("{key}={value}?"));
        match key {
            "speaker" => {}
            "vowels" => vowels = value.split(',').map(String::from).collect(),
            "variant" => {
                let (label, changes) = value.split_once(':').unwrap_or((value, "own"));
                variants.push(Variant { label: label.into(), changes: changes.split(';').map(String::from).collect() });
            }
            "from" => from = number()?,
            "to" => to = number()?,
            "step" => step = number()?,
            "losses" => losses = value.into(),
            "stepping" => stepping = if value == "stepped" { Stepping::Stepped } else { Stepping::Continuous },
            _ => return Err(format!("{key}? (speaker, vowels, variant, from, to, step, losses, stepping)")),
        }
    }
    if variants.is_empty() {
        variants.push(Variant { label: "own".into(), changes: vec![] });
    }
    let reference = Speaker::parse(text)?;
    let grid: Vec<f64> = (0..).map(|i| from + step * i as f64).take_while(|&f| f <= to).collect();
    let mut rows = Vec::new();
    for variant in &variants {
        let (speaker, length) = laid(&reference, text, variant)?;
        let measures: Vec<String> =
            anatomy::of(&speaker.tract).iter().zip(ANATOMY_PARAMS.iter()).map(|(v, p)| format!("{}:{:.4}", quoted(p.key), v)).collect();
        for vowel in &vowels {
            let (network, tube_cm, drawn, laid) = network(&speaker, vowel, length, &losses)?;
            let (mut flow, mut radiated) = (Vec::new(), Vec::new());
            for &f in &grid {
                let s = Complex::tone(f);
                let r = network.response(s, stepping);
                let u = r.mouth + r.nostrils;
                flow.push(db(u.abs()));
                radiated.push(db((s * u).abs()));
            }
            let closed = flow.iter().cloned().fold(f64::NEG_INFINITY, f64::max) < CLOSED_BELOW_DB;
            let peaks: Vec<usize> = if closed {
                vec![]
            } else {
                (1..grid.len().saturating_sub(1)).filter(|&i| flow[i] > flow[i - 1] && flow[i] >= flow[i + 1]).collect()
            };
            let mut poles: Vec<(f64, f64)> = Vec::new();
            for (n, &i) in peaks.iter().enumerate() {
                let below = if n > 0 { grid[peaks[n - 1]] } else { grid[0] };
                let above = peaks.get(n + 1).map_or(grid[grid.len() - 1], |&j| grid[j]);
                if let Some(p) = network.resonance(Complex::resonance(grid[i], GUESS_WIDTH_HZ), stepping) {
                    let (f, b) = p.frequency_and_bandwidth();
                    let near = f > grid[i] - HALF * (grid[i] - below) && f < grid[i] + HALF * (above - grid[i]);
                    if near && b > 0.0 && !poles.iter().any(|&(g, _)| (g - f).abs() < SAME_POLE_HZ) {
                        poles.push((f, b));
                    }
                }
            }
            poles.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap());
            let resonances: Vec<String> = poles.iter().map(|(f, b)| format!("{{\"hz\":{f:.3},\"bandwidthHz\":{b:.3}}}")).collect();
            rows.push(format!(
                "{{\"variant\":{},\"changes\":{},\"vowel\":{},\"closed\":{closed},\"tubeLengthCm\":{:.4},\"measures\":{{{}}},\"flowDb\":{},\"radiatedDb\":{},\"resonances\":[{}],\"profile\":{},\"tube\":{}}}",
                quoted(&variant.label),
                quoted(&variant.changes.join(";")),
                quoted(vowel),
                tube_cm,
                measures.join(","),
                numbers(&flow),
                numbers(&radiated),
                resonances.join(","),
                drawn,
                laid
            ));
        }
    }
    Ok(format!(
        "{{\"speaker\":{},\"losses\":{},\"stepping\":{},\"hz\":{},\"rows\":[{}]}}",
        quoted(&speaker_name),
        quoted(&losses),
        quoted(if stepping == Stepping::Stepped { "stepped" } else { "continuous" }),
        numbers(&grid),
        rows.join(",")
    ))
}
