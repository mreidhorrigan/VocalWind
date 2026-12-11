/*
    The parity check's port side for the vowel on Liljencrants and Fant's pulse (src/v24/vowel_lf.rs): what
    reference/vowel_lf_parity.cpp writes -- the speaker's /a/, /i/ and /u/, each tube given to the vowel with a pulse of
    its own and played through the backend's tube (the crate's own port of it, src/tds.rs) as VocalTractLab3D's
    synthesis thread plays a tube sequence -- made by the port in the same order, every value held to the C++'s bit for
    bit: each sample's flow source and pressure source with their sections, the four pressures about the glottis, the
    radiated flow and its three parts; each vowel's glottis as it closed it, and its duration.
      cargo run --release --example vowel_lf_parity -- JD3.speaker values.f64 */
use musebots_vocaltract::constants::SAMPLING_RATE;
use musebots_vocaltract::speaker::Speaker;
use musebots_vocaltract::synth::tube_from_tract;
use musebots_vocaltract::tds::TdsModel;
use musebots_vocaltract::tract::VocalTract;
use musebots_vocaltract::tube::{self, Tube};
use musebots_vocaltract::v24::lf_pulse::LfPulse;
use musebots_vocaltract::v24::vowel_lf::VowelLf;

/**
    Each shape's pulse as the C++ harness gives it -- its pitch, amplitude, open quotient, speed quotient and tilt --
    and the duration asked, in seconds of the backend's rate. */
const VOWELS: [(&str, [f64; 5], f64); 3] = [
    ("a", [120.0, 300.0, 0.5, 3.0, 0.02], 1.0),
    ("i", [220.0, 200.0, 0.6, 2.5, 0.04], 0.6),
    ("u", [98.5, 450.0, 0.4, 1.5, 0.0], 0.3),
];
const VALUES_A_SAMPLE: usize = 12;

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    assert!(args.len() == 2, "usage: vowel_lf_parity speaker values.f64");
    let speaker = Speaker::read(&args[0]).expect("speaker");
    let mut vt = VocalTract::from_xml(speaker.root.child("vocal_tract_model").expect("vocal tract")).expect("anatomy");
    let reference: Vec<f64> = std::fs::read(&args[1]).expect("the C++'s values").chunks_exact(8).map(|b| f64::from_le_bytes(b.try_into().unwrap())).collect();
    let (mut at, mut same, mut first) = (0usize, 0usize, None::<(String, f64, f64)>);
    let mut put = |ours: f64, what: &dyn Fn() -> String| {
        let theirs = reference.get(at).copied().unwrap_or(f64::NAN);
        if ours.to_bits() == theirs.to_bits() {
            same += 1;
        } else if first.is_none() {
            first = Some((what(), ours, theirs));
        }
        at += 1;
    };
    let (mut samples, mut loudest) = (0usize, 0.0f64);

    for (shape, p, seconds) in VOWELS {
        let params = vt.shape(shape).expect("a shape");
        vt.calculate(&params);
        let mut tube = Tube::new();
        tube_from_tract(&vt.tube(), &mut tube);
        let pulse = LfPulse { f0: p[0], amp: p[1], oq: p[2], sq: p[3], tl: p[4] };
        let duration = (seconds * SAMPLING_RATE as f64) as i32;
        let mut vowel = VowelLf::with(tube, &pulse, duration, SAMPLING_RATE);

        let t = vowel.tube().clone();
        put(t.section[tube::LOWER_GLOTTIS_SECTION].length_cm, &|| format!("/{shape}/, the lower glottis's length"));
        put(t.section[tube::UPPER_GLOTTIS_SECTION].length_cm, &|| format!("/{shape}/, the upper glottis's length"));
        put(t.section[tube::LOWER_GLOTTIS_SECTION].area_cm2, &|| format!("/{shape}/, the lower glottis's area"));
        put(t.section[tube::UPPER_GLOTTIS_SECTION].area_cm2, &|| format!("/{shape}/, the upper glottis's area"));
        put(vowel.duration_pt() as f64, &|| format!("/{shape}/, its duration"));

        let mut tds = TdsModel::new();
        tds.reset_motion();
        let n = vowel.duration_pt();
        for i in 0..n {
            let t = vowel.tube().clone();
            let (flow, flow_section) = vowel.flow_source();
            let (pressure_source, pressure_section) = vowel.pressure_source();
            tds.set_tube(&t, i != 0);
            tds.set_flow_source(flow, flow_section);
            tds.set_pressure_source(pressure_source, pressure_section);
            let pressure = [
                tds.section_pressure(tube::LAST_TRACHEA_SECTION),
                tds.section_pressure(tube::LOWER_GLOTTIS_SECTION),
                tds.section_pressure(tube::UPPER_GLOTTIS_SECTION),
                tds.section_pressure(tube::FIRST_PHARYNX_SECTION),
            ];
            vowel.inc_pos(&pressure);
            let (total, mouth, nostril, skin) = tds.proceed_time_step();
            loudest = loudest.max(total.abs());
            let values = [flow, flow_section as f64, pressure_source, pressure_section as f64, pressure[0], pressure[1], pressure[2], pressure[3], total, mouth, nostril, skin];
            for (k, v) in values.iter().enumerate() {
                put(*v, &|| format!("/{shape}/, sample {i}, value {k} of {VALUES_A_SAMPLE}"));
            }
        }
        samples += n as usize;
    }
    assert_eq!(at, reference.len(), "the C++ wrote {} values, the port {}", reference.len(), at);
    println!("vowel_lf_parity: {same} of {at} values identical ({samples} samples of three vowels); the radiated flow up to {loudest:.1} cm3/s");
    if let Some((what, ours, theirs)) = first {
        println!("vowel_lf_parity: first difference at {what}: {ours:e} against the C++'s {theirs:e}");
        std::process::exit(1);
    }
}
