// VocalTractLab 2.4's tract in frequency (src/v24/tl_model.rs, held to 2.4's own bit for bit) beside the engine's own
// network in frequency (src/v24/passive/frequency.rs), on the same tubes: the speaker's /a/ and /i/ (their velum shut)
// and /u/ (its velum half open), the glottis shut as 2.4 shuts a tube for its transfer -- two sections of 0.3 cm at
// 2.4's least area -- the lungs' end held. Each model's transfer from a flow put into the pharynx's first section to the
// flows out at the lips and the nostrils together, on one grid of lines, read by 2.4's own reading of peaks
// (tl_model::read_peaks): each resonance's frequency apart (cents, the read's own above the other's) and bandwidths (the
// read's own), and the level apart in bands up to 2.4's cutoff. 2.4's model under
// its own options, as lossy lines and with hard walls; the engine under 2.4's laws (losses=2.4 sinuswalls=2.4), its
// default and Zwikker and Kosten's (losses=zk), each with d/dt as s and as the step takes it; and under 2.4's laws
// with its sinuses' walls as measured (acoustics/tract.json `sinusWalls`), the default's. Measurement only
// (research/VOCALTRACTLAB_PORT_LEDGER.md, row 1: "then against the engine's own network in frequency, the two said
// apart where they differ").
//   cargo run --release --example tl_model_apart -- <speaker.speaker>
use musebots_vocaltract::v24::passive::frequency::{Complex, Stepping};
use musebots_vocaltract::v24::passive::PassiveModel;
use musebots_vocaltract::v24::speaker::Speaker;
use musebots_vocaltract::v24::tds::{TdsModel, TubeCoefficients};
use musebots_vocaltract::v24::tl_model::{read_peaks, Options, Peak, SpectrumType, TlModel, TL_ABOVE_CUTOFF, TL_FORMANTS_LOWEST_HZ, TL_LEAST_AREA_CM2};
use musebots_vocaltract::v24::tract::VO;
use musebots_vocaltract::v24::tube::{self, Tube};

/// The shapes and their velum (-1: the shape's own), as the parity check has them; the glottis's two sections' length
/// as 2.4 resets them (Tube::resetGlottisSections); the spectrum's lines (8192: 5.86 Hz apart, 2.4's cutoff at 10 kHz
/// its 1706th); the most peaks read; how far apart two peaks may be and still be one resonance's (cents); the bands the
/// levels are compared in (Hz); 2.4's sampling rate.
const SHAPES: [(&str, f64); 3] = [("a", -1.0), ("i", -1.0), ("u", 0.5)];
const GLOTTIS_SECTION_CM: f64 = 0.3;
const LINES: usize = 8192;
const MOST_PEAKS: usize = 32;
const SAME_RESONANCE_CENTS: f64 = 300.0;
const BANDS_HZ: [f64; 7] = [0.0, 1000.0, 2000.0, 4000.0, 6000.0, 8000.0, 10000.0];
const SAMPLING_RATE_HZ: f64 = 48000.0;
const CENTS_PER_OCTAVE: f64 = 1200.0;
const DB_PER_DECADE: f64 = 20.0;

/// A transfer's magnitude on the grid's lines (line 0 read at line 1, as 2.4's getters read it), and the peaks read on
/// it.
struct Read {
    name: String,
    magnitude: Vec<f64>,
    peaks: Vec<Peak>,
}

fn peaks_of(magnitude: &[f64], f0: f64) -> Vec<Peak> {
    read_peaks(magnitude, f0, (TL_FORMANTS_LOWEST_HZ / f0) as usize, magnitude.len() - 1, MOST_PEAKS)
}

fn cents(f: f64, reference: f64) -> f64 {
    CENTS_PER_OCTAVE * (f / reference).log2()
}

/// Each of `reference`'s peaks with the nearest of `other`'s within SAME_RESONANCE_CENTS, and `other`'s left unmatched.
fn matched(reference: &[Peak], other: &[Peak]) -> (Vec<(Peak, Option<Peak>)>, Vec<Peak>) {
    let mut taken = vec![false; other.len()];
    let pairs = reference
        .iter()
        .map(|p| {
            let nearest = (0..other.len()).filter(|&j| !taken[j]).min_by(|&a, &b| cents(other[a].frequency_hz, p.frequency_hz).abs().total_cmp(&cents(other[b].frequency_hz, p.frequency_hz).abs()));
            match nearest.filter(|&j| cents(other[j].frequency_hz, p.frequency_hz).abs() <= SAME_RESONANCE_CENTS) {
                Some(j) => {
                    taken[j] = true;
                    (*p, Some(other[j]))
                }
                None => (*p, None),
            }
        })
        .collect();
    let left = other.iter().zip(&taken).filter(|(_, t)| !**t).map(|(q, _)| *q).collect();
    (pairs, left)
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    assert!(args.len() == 1, "usage: tl_model_apart speaker");
    let sp = Speaker::read(&args[0]).expect("speaker");
    let f0 = SAMPLING_RATE_HZ / LINES as f64;
    let glottis_lengths = [GLOTTIS_SECTION_CM; 2];
    let glottis_areas = [TL_LEAST_AREA_CM2; 2];
    let tl_variants: [(&str, Options); 4] = [
        ("2.4's model, its own options", Options::default()),
        ("2.4's model as lossy lines", Options { lumped_elements: false, ..Options::default() }),
        ("2.4's model, hard walls", Options { soft_walls: false, ..Options::default() }),
        ("2.4's model without its sinuses", Options { paranasal_sinuses: false, ..Options::default() }),
    ];
    let (own, lines, hard, no_sinuses) = (0, 1, 2, 3);
    // (each of the engine's laws, each read beside 2.4's own; 2.4's with every wall rigid, beside 2.4's model with hard
    // walls; and 2.4's with its sinuses' necks shut to the least area, beside 2.4's model without its sinuses)
    let engine_variants: [(&str, &[&str], usize, bool); 6] = [
        ("losses=2.4 sinuswalls=2.4", &["losses=2.4", "sinuswalls=2.4"], own, false),
        ("the default", &[], own, false),
        ("losses=zk", &["losses=zk"], own, false),
        ("losses=2.4 tissue=rigid", &["losses=2.4", "tissue=rigid"], hard, false),
        ("losses=2.4 sinuswalls=2.4, its sinuses shut", &["losses=2.4", "sinuswalls=2.4"], no_sinuses, true),
        ("losses=2.4, its sinuses' walls as measured", &["losses=2.4"], own, false),
    ];
    // (SHAPE=u: that shape alone; ENGINES=0,3: those of the engine's variants alone -- to look closer, faster)
    let only_shape = std::env::var("SHAPE").ok();
    let only_engines: Option<Vec<usize>> = std::env::var("ENGINES").ok().map(|v| v.split(',').map(|x| x.parse().expect("ENGINES=0,3")).collect());
    for (shape, velum) in SHAPES {
        if only_shape.as_deref().is_some_and(|s| s != shape) {
            continue;
        }
        let mut tract = sp.tract.clone();
        let mut params = tract.shape(shape).unwrap_or_else(|| panic!("no shape {shape} in {}", args[0]));
        if velum > -1.0 {
            params[VO] = velum;
        }
        tract.calculate(&params);
        let mut t = Tube::new();
        t.set_from_tract(&tract.tube());
        t.set_glottis_sections(&glottis_lengths, &glottis_areas);
        // (SHUT=0,2: those sinuses' necks shut to the least area in both models, to tell which sinus they differ in)
        for n in std::env::var("SHUT").unwrap_or_default().split(',').filter(|x| !x.is_empty()) {
            t.section[tube::FIRST_SINUS_SECTION + n.parse::<usize>().expect("SHUT=sinus,sinus")].area_cm2 = tube::MIN_AREA_CM2;
        }
        // (SINUS=n:AREA_CM2:LENGTH_CM:VOLUME_CM3: that sinus's neck and cavity so in both models)
        if let Ok(asked) = std::env::var("SINUS") {
            let x: Vec<f64> = asked.split(':').map(|v| v.parse().expect("SINUS=n:AREA_CM2:LENGTH_CM:VOLUME_CM3")).collect();
            let s = &mut t.section[tube::FIRST_SINUS_SECTION + x[0] as usize];
            (s.area_cm2, s.length_cm, s.volume_cm3) = (x[1], x[2], x[3]);
        }
        let mut reads: Vec<Read> = Vec::new();
        let mut lines_computed = 0;
        for (name, options) in &tl_variants {
            let mut model = TlModel::new();
            model.tube = t.clone();
            model.options = *options;
            let s = model.spectrum(SpectrumType::FlowSourceTf, LINES, tube::FIRST_PHARYNX_SECTION as i32);
            // (the lines reckoned: those above the cutoff hold 2.4's least value)
            lines_computed = s.iter().take(LINES / 2).position(|v| v.re == TL_ABOVE_CUTOFF && v.im == 0.0).unwrap_or(LINES / 2);
            let magnitude: Vec<f64> = s[..lines_computed].iter().map(|v| v.magnitude()).collect();
            let peaks = peaks_of(&magnitude, f0);
            reads.push(Read { name: name.to_string(), magnitude, peaks });
        }
        // (which read to set beside which: every one beside 2.4's own; the engine on 2.4's laws, continuous, beside
        // 2.4's lines too, and with rigid walls beside 2.4's hard walls)
        let mut against: Vec<(usize, usize)> = (1..reads.len()).map(|i| (i, own)).collect();
        for (v, (name, switches, beside, sinuses_shut)) in engine_variants.iter().enumerate() {
            if only_engines.as_ref().is_some_and(|e| !e.contains(&v)) {
                continue;
            }
            let mut t = t.clone();
            if *sinuses_shut {
                for section in &mut t.section[tube::FIRST_SINUS_SECTION..=tube::LAST_SINUS_SECTION] {
                    section.area_cm2 = tube::MIN_AREA_CM2;
                }
            }
            let switches: Vec<String> = switches.iter().map(|s| s.to_string()).collect();
            let mut options = TdsModel::new().options;
            options.generate_noise_sources = false;
            PassiveModel::layout_switches(&mut options, &switches);
            let (_, steps) = PassiveModel::for_speaker(&sp.tract, &sp.glottis, options);
            let rate = SAMPLING_RATE_HZ * steps as f64;
            let mut tds = TdsModel::new();
            tds.options = options;
            tds.set_tube(&t, false);
            let mut k = TubeCoefficients::default();
            tds.tube_coefficients(&mut k);
            let (mut model, _) = PassiveModel::for_speaker(&sp.tract, &sp.glottis, options);
            model.take_switches(&switches);
            model.set_rate(rate);
            model.set_glottis_sections(&glottis_lengths, &glottis_areas);
            model.set_pressure_source(0.0, 0);
            let network = model.network(&k);
            for (stepping, how) in [(Stepping::Continuous, "d/dt as s"), (Stepping::Stepped, "as stepped")] {
                let at = |i: usize| {
                    let r = network.response(Complex::tone(f0 * i.max(1) as f64), stepping);
                    (r.mouth + r.nostrils).abs()
                };
                let magnitude: Vec<f64> = (0..lines_computed).map(at).collect();
                let peaks = peaks_of(&magnitude, f0);
                reads.push(Read { name: format!("the engine, {name}, {how} (at {rate} Hz)"), magnitude, peaks });
                let i = reads.len() - 1;
                against.push((i, *beside));
                if v == 0 && stepping == Stepping::Continuous {
                    against.push((i, lines));
                }
            }
        }
        // (DUMP=FROM:TO:STEP (Hz): each read's level there, in dB, one line a read)
        if let Ok(asked) = std::env::var("DUMP") {
            let x: Vec<f64> = asked.split(':').map(|v| v.parse().expect("DUMP=FROM:TO:STEP")).collect();
            let mut f = x[0];
            let mut at = Vec::new();
            while f <= x[1] {
                at.push((f / f0).round() as usize);
                f += x[2];
            }
            println!("/{shape}/ at {}", at.iter().map(|&i| format!("{:.0}", i as f64 * f0)).collect::<Vec<_>>().join(" "));
            for read in &reads {
                println!("  {}: {}", read.name, at.iter().map(|&i| format!("{:.1}", DB_PER_DECADE * read.magnitude[i].log10())).collect::<Vec<_>>().join(" "));
            }
        }
        let reference = &reads[own];
        println!("/{shape}/ ({} lines of {f0} Hz to {} Hz): {}: {}", lines_computed, f0 * (lines_computed - 1) as f64, reference.name, reference.peaks.iter().map(|p| format!("{:.0} ({:.0})", p.frequency_hz, p.bandwidth_hz)).collect::<Vec<_>>().join(", "));
        for &(i, r) in &against {
            set_beside(&reads[i], &reads[r], f0, lines_computed);
        }
    }
}

/// One read beside another: each of the other's peaks with this one's nearest (cents apart, this one's bandwidth), this
/// one's own besides, and the level apart in each band (its mean, and its most).
fn set_beside(read: &Read, reference: &Read, f0: f64, lines_computed: usize) {
    let (pairs, left) = matched(&reference.peaks, &read.peaks);
    let apart: Vec<String> = pairs
        .iter()
        .map(|(p, q)| match q {
            Some(q) => format!("{:+.0}c ({:.0})", cents(q.frequency_hz, p.frequency_hz), q.bandwidth_hz),
            None => "--".to_string(),
        })
        .collect();
    let bands: Vec<String> = BANDS_HZ
        .windows(2)
        .map(|b| {
            let lines: Vec<usize> = (1..lines_computed).filter(|&i| f0 * i as f64 >= b[0] && f0 * (i as f64) < b[1]).collect();
            let db: Vec<f64> = lines.iter().map(|&i| DB_PER_DECADE * (read.magnitude[i] / reference.magnitude[i]).log10()).collect();
            let mean = db.iter().sum::<f64>() / db.len() as f64;
            let most = db.iter().fold(0.0f64, |m, x| if x.abs() > m.abs() { *x } else { m });
            format!("{:.0}-{:.0}k {mean:+.1} ({most:+.1})", b[0] / 1000.0, b[1] / 1000.0)
        })
        .collect();
    println!("  {} -- beside {}: {}", read.name, reference.name, apart.join(", "));
    if !left.is_empty() {
        println!("    its own besides: {}", left.iter().map(|p| format!("{:.0} ({:.0})", p.frequency_hz, p.bandwidth_hz)).collect::<Vec<_>>().join(", "));
    }
    println!("    level apart, mean (most), dB: {}", bands.join(", "));
}
