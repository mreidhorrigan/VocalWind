/*
    The engine's own transfer for one of a speaker's shapes, written as VocalTractLab3D's solver writes its input
    impedance -- a line each frequency: Hz, magnitude, phase -- so that one reading of resonances reads both (step 3.2's
    last check, research/VOCALWIND_DEEPER_MODELS.md: the tract written by vtl-contours, its resonances under 4 kHz by the
    solver within 2 percent of the engine's). The engine's network in frequency (src/v24/passive/frequency.rs), d/dt as
    s, its default laws but as the solver's file has the tract: every wall rigid (tissue=rigid) and the piriform fossa
    shut to the least area (the file is the one duct); a flow put into the pharynx's first section, the glottis shut
    beneath it as 2.4 shuts a tube for its transfer, to the flows out at the lips and the nostrils together. Measurement
    only. With TUBE.txt, the tract's geometry beside it, for a plane wave's reading of either: a line `tube LENGTH AREA`
    for each of the tube's pharynx and mouth sections, from the glottis (each the least area within its span, as 2.4
    lays them: sections.rs cross_sections_to_tube_sections), and `cross POS AREA` for each cross-section on the centre
    line (cm, cm^2), from which the solver's file is made.
    `stepped`, anywhere after STEP_HZ: the network's answer as the engine steps it at its rate (Stepping::Stepped), where
    it is otherwise read in continuous time.
      cargo run --release --example vtl3d_beside -- SPEAKER.speaker SHAPE OUT.txt HIGHEST_HZ STEP_HZ [TUBE.txt] [stepped] */
use musebots_vocaltract::v24::passive::frequency::{Complex, Stepping};
use musebots_vocaltract::v24::passive::PassiveModel;
use musebots_vocaltract::v24::speaker::Speaker;
use musebots_vocaltract::v24::tds::{TdsModel, TubeCoefficients};
use musebots_vocaltract::v24::tl_model::TL_LEAST_AREA_CM2;
use musebots_vocaltract::v24::tube::{self, Tube};

/**
    The glottis's two sections' length as 2.4 resets them (Tube::resetGlottisSections), at its least area; the
    engine's rate (its network read as d/dt, which the rate does not move); the switches that make the tract the file's. */
const GLOTTIS_SECTION_CM: f64 = 0.3;
const SAMPLING_RATE_HZ: f64 = 48000.0;
const AS_THE_FILE: [&str; 1] = ["tissue=rigid"];

fn main() {
    let all: Vec<String> = std::env::args().skip(1).collect();
    let stepping = if all.iter().skip(5).any(|a| a == "stepped") { Stepping::Stepped } else { Stepping::Continuous };
    let args: Vec<String> = all.into_iter().filter(|a| a != "stepped").collect();
    assert!(args.len() == 5 || args.len() == 6, "usage: vtl3d_beside SPEAKER SHAPE OUT.txt HIGHEST_HZ STEP_HZ [TUBE.txt] [stepped]");
    let (highest, step): (f64, f64) = (args[3].parse().expect("HIGHEST_HZ"), args[4].parse().expect("STEP_HZ"));
    let sp = Speaker::read(&args[0]).expect("speaker");
    let mut tract = sp.tract.clone();
    let params = tract.shape(&args[1]).unwrap_or_else(|| panic!("no shape {} in {}", args[1], args[0]));
    tract.calculate(&params);
    if let Some(path) = args.get(5) {
        let tt = tract.tube();
        let mut text = String::new();
        for (length, area) in tt.length_cm.iter().zip(tt.area_cm2.iter()) {
            text.push_str(&format!("tube {length} {area}\n"));
        }
        for cs in tract.cross_section.iter() {
            text.push_str(&format!("cross {} {}\n", cs.pos, cs.area));
        }
        std::fs::write(path, text).expect("the geometry written");
    }
    let mut t = Tube::new();
    t.set_from_tract(&tract.tube());
    t.set_glottis_sections(&[GLOTTIS_SECTION_CM; 2], &[TL_LEAST_AREA_CM2; 2]);
    for section in &mut t.section[tube::FIRST_FOSSA_SECTION..tube::FIRST_FOSSA_SECTION + tube::NUM_FOSSA_SECTIONS] {
        section.area_cm2 = tube::MIN_AREA_CM2;
    }
    let switches: Vec<String> = AS_THE_FILE.iter().map(|s| s.to_string()).collect();
    let mut options = TdsModel::new().options;
    options.generate_noise_sources = false;
    PassiveModel::layout_switches(&mut options, &switches);
    let mut tds = TdsModel::new();
    tds.options = options;
    tds.set_tube(&t, false);
    let mut k = TubeCoefficients::default();
    tds.tube_coefficients(&mut k);
    let (mut model, steps) = PassiveModel::for_speaker(&sp.tract, &sp.glottis, options);
    model.take_switches(&switches);
    model.set_rate(SAMPLING_RATE_HZ * steps as f64);
    model.set_glottis_sections(&[GLOTTIS_SECTION_CM; 2], &[TL_LEAST_AREA_CM2; 2]);
    model.set_pressure_source(0.0, 0);
    let network = model.network(&k);
    let mut out = String::new();
    let mut f = step;
    while f <= highest {
        let r = network.response(Complex::tone(f), stepping);
        let h = r.mouth + r.nostrils;
        out.push_str(&format!("{f} {} {}\n", h.abs(), h.im.atan2(h.re)));
        f += step;
    }
    std::fs::write(&args[2], out).expect("the transfer written");
    eprintln!("vtl3d_beside: {} /{}/, the velum's port {} cm^2, to {highest} Hz every {step} Hz", args[0], args[1], tract.nasal_port_area_cm2);
}
