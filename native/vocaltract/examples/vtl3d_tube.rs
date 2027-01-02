/*
    A straight tube in the engine's own network in frequency (src/v24/passive/frequency.rs), to set beside the same tube
    in VocalTractLab3D's solver (research/VOCALWIND_DEEPER_MODELS.md, 3.1, check (c); native/vocaltract/reference/vtl3d/):
    the pharynx and the mouth one tube of LENGTH_CM and AREA_CM2, its sections circles, the velum, the piriform fossae
    and the glottis shut to the least area, the lungs' end held; each resonance of the lips' flow for a flow put into
    the pharynx's first node, found as the network's pole (Network::resonance), with d/dt as s and as the step takes it.
    The body's anatomy (the trachea, the nose) only carries the tube: shut off, it takes no part.
      cargo run --release --example vtl3d_tube -- <speaker.speaker> LENGTH_CM AREA_CM2 GUESS_HZ[,GUESS_HZ...] [SWITCH...] */
use musebots_vocaltract::v24::passive::frequency::{Complex, Stepping};
use musebots_vocaltract::v24::passive::PassiveModel;
use musebots_vocaltract::v24::speaker::Speaker;
use musebots_vocaltract::v24::tds::{TdsModel, TubeCoefficients};
use musebots_vocaltract::v24::tl_model::TL_LEAST_AREA_CM2;
use musebots_vocaltract::v24::tube::{self, Articulator, Tube};

/**
    The shape whose static parts (trachea, nose, sinuses, fossae) carry the tube; the glottis's two sections' length as
    2.4 resets them (Tube::resetGlottisSections); the bandwidth a pole is first looked for at (Hz); 2.4's sampling rate,
    which the engine's steps divide. */
const BODY_SHAPE: &str = "a";
const GLOTTIS_SECTION_CM: f64 = 0.3;
const GUESS_WIDTH_HZ: f64 = 50.0;
const SAMPLING_RATE_HZ: f64 = 48000.0;

/**
    Each resonance near a guess (Hz), as its frequency and bandwidth where one is found, in a tube of `length_cm` and
    `area_cm2` under the switches, and the rate (Hz) the engine steps it at. The body's own tube gives the static parts;
    the pharynx and the mouth are made one straight tube, its sections circles; the velum, the fossae and the glottis
    are shut; the network is laid as tl_model_apart lays it. */
pub fn resonances(sp: &Speaker, length_cm: f64, area_cm2: f64, guesses: &[f64], switches: &[String], stepping: Stepping) -> (Vec<Option<(f64, f64)>>, f64) {
    let mut tract = sp.tract.clone();
    let params = tract.shape(BODY_SHAPE).unwrap_or_else(|| panic!("the speaker has no shape {BODY_SHAPE}"));
    tract.calculate(&params);
    let mut t = Tube::new();
    t.set_from_tract(&tract.tube());
    let n = tube::NUM_PHARYNX_MOUTH_SECTIONS;
    t.set_pharynx_mouth_sections(&vec![length_cm / n as f64; n], &vec![area_cm2; n], &vec![Articulator::Other; n]);
    for s in &mut t.section[tube::FIRST_PHARYNX_SECTION..tube::FIRST_PHARYNX_SECTION + n] {
        s.shape = 1.0;
    }
    let (incisor, tip) = (t.incisor_pos_cm, t.tongue_tip_side_elevation);
    t.set_aux_params(0.0, incisor, tip);
    for s in &mut t.section[tube::FIRST_FOSSA_SECTION..=tube::LAST_FOSSA_SECTION] {
        s.area_cm2 = tube::MIN_AREA_CM2;
        s.volume_cm3 = s.area_cm2 * s.length_cm;
    }
    let glottis_lengths = [GLOTTIS_SECTION_CM; 2];
    let glottis_areas = [TL_LEAST_AREA_CM2; 2];
    t.set_glottis_sections(&glottis_lengths, &glottis_areas);

    let mut options = TdsModel::new().options;
    options.generate_noise_sources = false;
    PassiveModel::layout_switches(&mut options, switches);
    let (_, steps) = PassiveModel::for_speaker(&sp.tract, &sp.glottis, options);
    let rate = SAMPLING_RATE_HZ * steps as f64;
    let mut tds = TdsModel::new();
    tds.options = options;
    tds.set_tube(&t, false);
    let mut k = TubeCoefficients::default();
    tds.tube_coefficients(&mut k);
    let (mut model, _) = PassiveModel::for_speaker(&sp.tract, &sp.glottis, options);
    model.take_switches(switches);
    model.set_rate(rate);
    model.set_glottis_sections(&glottis_lengths, &glottis_areas);
    model.set_pressure_source(0.0, 0);
    let network = model.network(&k);
    let found = |&guess: &f64| network.resonance(Complex::resonance(guess, GUESS_WIDTH_HZ), stepping).map(|p| p.frequency_and_bandwidth());
    (guesses.iter().map(found).collect(), rate)
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    assert!(args.len() >= 4, "usage: vtl3d_tube speaker LENGTH_CM AREA_CM2 GUESS_HZ[,GUESS_HZ...] [SWITCH...]");
    let sp = Speaker::read(&args[0]).expect("speaker");
    let length_cm: f64 = args[1].parse().expect("LENGTH_CM");
    let area_cm2: f64 = args[2].parse().expect("AREA_CM2");
    let guesses: Vec<f64> = args[3].split(',').map(|g| g.parse().expect("GUESS_HZ")).collect();
    let switches = &args[4..];
    let named = if switches.is_empty() { "the default".to_string() } else { switches.join(" ") };
    for (stepping, how) in [(Stepping::Continuous, "d/dt as s"), (Stepping::Stepped, "as stepped")] {
        let (found, rate) = resonances(&sp, length_cm, area_cm2, &guesses, switches, stepping);
        let said: Vec<String> = found.iter().map(|r| r.map_or("none".to_string(), |(f, b)| format!("{f:.2} ({b:.2})"))).collect();
        println!("vtl3d_tube: {length_cm} cm, {area_cm2} cm2, {named} ({how}, at {rate} Hz): {}", said.join(", "));
    }
}
