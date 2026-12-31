/*
    The parity check's port side for VocalTractLab 2.4's triangular glottis (src/v24/masses.rs, stepped by
    src/v24/glottis.rs) in its whole synthesis: reference/v24_triangular_parity.cpp's frames played as its Synthesizer
    plays them (the first frame only setting where it starts, then 120 samples a frame), each frame's six glottis values
    laid into the geometric glottis's nine (pitch, pressure, the two rest displacements, the arytenoid area; the
    aspiration strength, which 2.4's acoustics never read, left out; the flutter 2.4's own, fixed), the audio compared
    with 2.4's sample for sample. TRACE=out.f64 writes each step's two masses' displacements, to look at.
      cargo run --release --example v24_triangular_parity -- JD2.speaker frames.txt audio.f64 */
use musebots_vocaltract::v24::glottis::{CHINK_AREA, FREQUENCY, LOWER_END_X, NUM_CONTROL_PARAMS, PRESSURE, UPPER_END_X};
use musebots_vocaltract::v24::masses::{Masses, TRIANGULAR_OWN_FLUTTER_PERCENT};
use musebots_vocaltract::v24::speaker::Speaker;
use musebots_vocaltract::v24::synth::{Synthesizer, NUM_CHUNK_SAMPLES};
use musebots_vocaltract::v24::tds::TdsModel;
use musebots_vocaltract::v24::tract::NUM_PARAMS;

/**
    The triangular glottis's control parameters in a frame: f0, pressure, the lower and upper rest displacements, the
    arytenoid area, the aspiration strength. */
const TRIANGULAR_CONTROLS: usize = 6;

/*
    (2.4 as it is: its noise's speed not held under sound's.)

    (a sample at a time, to read the masses after each) */
fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    compare(&args);
}

pub(crate) fn compare(args: &[String]) -> (usize, usize, usize) {
    let speaker = Speaker::read(&args[0]).expect("speaker");
    let block = speaker.root.child("glottis_models").and_then(|m| m.children.iter().find(|c| c.attr("type") == Some("Triangular glottis"))).expect("the speaker's Triangular glottis");
    let mut masses = Masses::from_xml(block).expect("its static parameters");
    masses.flutter_fixed = Some(TRIANGULAR_OWN_FLUTTER_PERCENT);
    let mut glottis = speaker.glottis;
    glottis.attach_masses(masses);
    let mut tract = speaker.tract;
    let frames = std::fs::read_to_string(&args[1]).expect("frames");
    let reference: Vec<f64> = std::fs::read(&args[2]).expect("audio").chunks_exact(8).map(|b| f64::from_le_bytes(b.try_into().unwrap())).collect();
    let mut tds = TdsModel::new();
    tds.options.bound_noise_velocity = false;
    tds.options.recover_at_branches = false;
    tds.options.passive_bernoulli = false;
    let mut synth = Synthesizer::new(glottis, tds);
    let trace = std::env::var("TRACE").ok();
    let mut displacements: Vec<f64> = Vec::new();
    let mut out = Vec::with_capacity(reference.len());
    let mut buffer = vec![0.0; NUM_CHUNK_SAMPLES];
    for (f, line) in frames.lines().enumerate() {
        let v: Vec<f64> = line.split_whitespace().map(|x| x.parse().unwrap()).collect();
        assert_eq!(v.len(), NUM_PARAMS + TRIANGULAR_CONTROLS, "frame {f}: 19 tract parameters and the glottis's 6");
        let g = &v[NUM_PARAMS..];
        let mut nine = [0.0; NUM_CONTROL_PARAMS];
        nine[FREQUENCY] = g[0];
        nine[PRESSURE] = g[1];
        nine[LOWER_END_X] = g[2];
        nine[UPPER_END_X] = g[3];
        nine[CHINK_AREA] = g[4];
        let n = if f == 0 { 0 } else { NUM_CHUNK_SAMPLES };
        tract.calculate(&v[..NUM_PARAMS]);
        let geometry = tract.tube();
        if trace.is_some() && n > 0 {
            for k in 0..n {
                synth.add_geometry(&geometry, &nine, &mut buffer[k..k + 1]);
                displacements.extend_from_slice(&synth.glottis.masses.as_ref().unwrap().displacement());
            }
        } else {
            synth.add_geometry(&geometry, &nine, &mut buffer[..n]);
        }
        out.extend_from_slice(&buffer[..n]);
    }
    if let Some(path) = &trace {
        std::fs::write(path, displacements.iter().flat_map(|x| x.to_le_bytes()).collect::<Vec<u8>>()).expect("write");
    }
    let n = out.len().min(reference.len());
    let identical = (0..n).filter(|&i| out[i].to_bits() == reference[i].to_bits()).count();
    let first = (0..n).find(|&i| out[i].to_bits() != reference[i].to_bits());
    let largest = (0..n).map(|i| (out[i] - reference[i]).abs()).fold(0.0, f64::max);
    let peak = reference.iter().fold(0.0f64, |m, x| m.max(x.abs()));
    let (steps, open) = synth.glottis.open_steps;
    println!(
        "v24_triangular_parity: {} samples (reference {}), {identical} identical, first difference {}, largest {largest:.3e} (the reference's peak {peak:.3e}); its folds apart in {open} of {steps} steps",
        out.len(),
        reference.len(),
        first.map(|i| i.to_string()).unwrap_or("none".into()),
    );
    (out.len(), reference.len(), identical)
}
