/*
    The parity check's port side for VocalTractLab 2.4's synthesizer, its frequency side (src/v24/synth_frequency.rs):
    what reference/v24_synth_frequency_parity.cpp writes -- on the speaker's /a/, /i/ and /u/ (its velum half open), each
    tube given to fresh acoustics under 2.4's options, the impedances below and above the closed glottis and the
    transfer, each impulse response and its spectrum -- made by the port in the same order, every value held to the
    C++'s bit for bit; then a gestural score's transfers every millisecond, written by the port, its text held to the
    C++'s byte for byte.
      cargo run --release --example v24_synth_frequency_parity -- JD2.speaker score.ges values.f64 transfers.txt ours.txt */
use musebots_vocaltract::v24::gestural::GesturalScore;
use musebots_vocaltract::v24::speaker::Speaker;
use musebots_vocaltract::v24::synth_frequency::{self, Response};
use musebots_vocaltract::v24::tds::TdsModel;
use musebots_vocaltract::v24::tl_model::TlModel;
use musebots_vocaltract::v24::tract::{NUM_PARAMS, VO};
use musebots_vocaltract::v24::tube::Tube;

/// The shapes and their velum (-1: the shape's own), as the C++ harness has them.
const SHAPES: [(&str, f64); 3] = [("a", -1.0), ("i", -1.0), ("u", 0.5)];

/// The C++'s values, read in order, and how many of the port's are the same to the bit; the first that is not.
struct Check {
    reference: Vec<f64>,
    at: usize,
    same: usize,
    first: Option<(String, f64, f64)>,
}

impl Check {
    fn put(&mut self, ours: f64, what: impl Fn() -> String) {
        let theirs = self.reference[self.at];
        if ours.to_bits() == theirs.to_bits() {
            self.same += 1;
        } else if self.first.is_none() {
            self.first = Some((what(), ours, theirs));
        }
        self.at += 1;
    }

    fn response(&mut self, r: &Response, what: &dyn Fn() -> String) {
        for (i, v) in r.impulse.iter().enumerate() {
            self.put(*v, || format!("{}, sample {i}", what()));
        }
        for (i, v) in r.spectrum.iter().enumerate() {
            self.put(v.re, || format!("{}, line {i}, real", what()));
            self.put(v.im, || format!("{}, line {i}, imaginary", what()));
        }
    }
}

/*
    (2.4's own acoustics: its noise's speed not held under sound's, its whole pressure recovered at a junction
    with a side branch, no Bernoulli term on the passive tube) */
fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    assert!(args.len() == 5, "usage: v24_synth_frequency_parity speaker score.ges values.f64 transfers.txt ours.txt");
    let speaker = Speaker::read(&args[0]).expect("speaker");
    let mut vt = speaker.tract.clone();
    let reference: Vec<f64> = std::fs::read(&args[2]).expect("the C++'s values").chunks_exact(8).map(|b| f64::from_le_bytes(b.try_into().unwrap())).collect();
    let mut check = Check { reference, at: 0, same: 0, first: None };

    for (shape, velum) in SHAPES {
        let mut p: [f64; NUM_PARAMS] = vt.shape(shape).expect("a shape");
        if velum > -1.0 {
            p[VO] = velum;
        }
        vt.calculate(&p);
        let mut tube = Tube::new();
        tube.set_from_tract(&vt.tube());
        let mut tds = TdsModel::new();
        tds.options.bound_noise_velocity = false;
        tds.options.recover_at_branches = false;
        tds.options.passive_bernoulli = false;
        tds.set_tube(&tube, false);
        let below = synth_frequency::subglottal_impedance(&mut tds);
        check.response(&below, &|| format!("/{shape}/, the impedance below the glottis"));
        let above = synth_frequency::supraglottal_impedance(&mut tds);
        check.response(&above, &|| format!("/{shape}/, the impedance above the glottis"));
        let transfer = synth_frequency::transfer_function(&mut tds);
        check.response(&transfer, &|| format!("/{shape}/, the transfer"));
    }
    assert_eq!(check.at, check.reference.len(), "the C++ wrote {} values, the port {}", check.reference.len(), check.at);

    let (score, _) = GesturalScore::parse(&std::fs::read_to_string(&args[1]).expect("score")).expect("a gestural score");
    let mut model = TlModel::new();
    let mut ours = Vec::new();
    synth_frequency::gestural_score_to_transfer_functions(&score, &mut vt, &speaker.glottis, &mut model, &mut ours).expect("written");
    std::fs::write(&args[4], &ours).expect("the port's transfers written");
    let theirs = std::fs::read(&args[3]).expect("2.4's transfers");
    let lines = ours.iter().filter(|&&b| b == b'\n').count();
    let text = if ours == theirs {
        format!("identical to 2.4's, {lines} lines, {} bytes", ours.len())
    } else {
        let line = ours.split(|&b| b == b'\n').zip(theirs.split(|&b| b == b'\n')).position(|(a, b)| a != b);
        format!("not 2.4's ({} bytes against {}; first different line {})", ours.len(), theirs.len(), line.map(|l| (l + 1).to_string()).unwrap_or("past the shorter's end".into()))
    };

    println!("v24_synth_frequency_parity: {} of {} values identical; the transfers' text {text}", check.same, check.at);
    if let Some((what, ours, theirs)) = check.first {
        println!("v24_synth_frequency_parity: first difference at {what}: {ours:e} against the C++'s {theirs:e}");
        std::process::exit(1);
    }
    if ours != theirs {
        std::process::exit(1);
    }
}
