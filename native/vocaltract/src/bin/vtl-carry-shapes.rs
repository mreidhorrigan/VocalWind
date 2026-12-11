/*
    Shapes carried from a VocalTractLab 2.3 speaker (the speech2vocaltract corpus's JD3, with the shapes vtl-speaker-fit
    found) to one of VocalWind's 2.4 speakers by their area functions (src/carry.rs; research/VOCALWIND_LANGUAGES.md,
    design 2), and each one's resonances in the 2.4 engine beside the source's area function laid on the carried shape's
    length -- and, where the 2.4 speaker has a shape of the name, beside its own.
      vtl-carry-shapes <2.3 speaker> <2.4 speaker> [found=<found.json>] [shapes=vowels|found|a,e,...] [steps=60]
        [out=<carried.json>]
    shapes=vowels (without found=, the default) carries the 2.3 speaker's own vowels that the 2.4 speaker has too: the
    check of the carrying itself. shapes=found (with found=, the default) carries the shapes the 2.3 speaker lacked.
    Each begins from the 2.4 speaker's shape whose area function is nearest the source's. */
use musebots_vocaltract::carry::{self, laid, profile_23, profile_24, resonances, resonances_with, INTERVALS};
use musebots_vocaltract::v24::tds::Options;
use musebots_vocaltract::speech2vocaltract::FoundSpeaker;
use musebots_vocaltract::tract::{VocalTract as Tract23, VO};
use musebots_vocaltract::v24::speaker::Speaker;
use serde_json::json;
use std::path::Path;

const TOP_HZ: f64 = 5000.0;

fn cents(a: f64, b: f64) -> f64 {
    1200.0 * (a / b).log2()
}

/// Each of `reference`'s resonances and the nearest of `other`'s to it, in cents.
fn apart(reference: &[f64], other: &[f64]) -> Vec<f64> {
    reference.iter().map(|&f| other.iter().map(|&g| cents(g, f)).fold(f64::NAN, |best, c| if best.is_nan() || c.abs() < best.abs() { c } else { best })).collect()
}

/*
    (intervals=N: the stretches the area functions are compared over.)

    (check=laid: the yardstick checked -- each of the 2.4 speaker's own vowels laid on its own length as a carried
    shape's source is, its resonances beside its own tube's.)

    (fossa=0, walls=0: the piriform fossae closed, the walls rigid.)

    The 2.4 speaker's shapes a carrying may begin from (not its "-raw" ones, the shapes before their contact rules). */
fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    if args.len() < 2 {
        eprintln!("usage: vtl-carry-shapes <2.3 speaker> <2.4 speaker> [found=<found.json>] [shapes=vowels|found|a,e,...] [steps=60] [out=<carried.json>]");
        std::process::exit(2);
    }
    let setting = |key: &str| args[2..].iter().find_map(|a| a.strip_prefix(&format!("{key}=")).map(str::to_string));
    let root = musebots_vocaltract::xml::parse(&std::fs::read_to_string(&args[0]).expect("2.3 speaker")).expect("2.3 speaker");
    let mut source = Tract23::from_xml(root.child("vocal_tract_model").expect("vocal tract")).expect("anatomy");
    let own_23 = source.clone();
    let found = setting("found").map(|f| FoundSpeaker::read(Path::new(&f)).expect("found"));
    if let Some(f) = &found {
        f.apply(&mut source).expect("found");
    }
    let mut target = Speaker::read(&args[1]).expect("2.4 speaker").tract;
    let names: Vec<String> = match setting("shapes").as_deref().unwrap_or(if found.is_some() { "found" } else { "vowels" }) {
        "vowels" => own_23.shapes.iter().map(|(n, _)| n.clone()).filter(|n| !n.contains('(') && !n.ends_with("-raw") && target.shape(n).is_some()).collect(),
        "found" => found.as_ref().expect("shapes=found takes found=").shapes.iter().filter(|s| !s.speaker_has).map(|s| s.name.clone()).collect(),
        list => list.split(',').map(str::to_string).collect(),
    };
    let intervals: usize = setting("intervals").map(|s| s.parse().expect("intervals")).unwrap_or(INTERVALS);
    if setting("check").as_deref() == Some("laid") {
        let vowels: Vec<(String, [f64; 19])> = target.shapes.iter().filter(|(n, _)| !n.contains('(') && !n.ends_with("-raw")).cloned().collect();
        for (name, s) in vowels {
            let (p, t) = profile_24(&mut target, &s, intervals);
            let off = |o: &mut Options| {
                o.piriform_fossa &= setting("fossa").as_deref() != Some("0");
                o.soft_walls &= setting("walls").as_deref() != Some("0");
            };
            let (own, laid_own) = (resonances_with(&t, TOP_HZ, off), resonances_with(&laid(&t, &p), TOP_HZ, off));
            println!("/{name}/ own {} laid {} ({} c)", own.iter().take(4).map(|x| format!("{x:.0}")).collect::<Vec<_>>().join(" "), laid_own.iter().take(4).map(|x| format!("{x:.0}")).collect::<Vec<_>>().join(" "), apart(&own, &laid_own).iter().take(4).map(|x| format!("{x:+.0}")).collect::<Vec<_>>().join(" "));
        }
        return;
    }
    let steps: usize = setting("steps").map(|s| s.parse().expect("steps")).unwrap_or(60);
    let starts: Vec<(String, [f64; 19])> = target.shapes.iter().filter(|(n, _)| !n.ends_with("-raw")).cloned().collect();
    let mut out = Vec::new();
    for name in &names {
        let params = source.shape(name).unwrap_or_else(|| panic!("no shape {name} in the 2.3 speaker"));
        let from = profile_23(&mut source, &params, intervals);
        let (start_name, start) = starts
            .iter()
            .map(|(n, s)| {
                let p = profile_24(&mut target, s, intervals).0;
                (n, s, p.log_area.iter().zip(&from.log_area).map(|(a, b)| (a - b).powi(2)).sum::<f64>())
            })
            .min_by(|a, b| a.2.total_cmp(&b.2))
            .map(|(n, s, _)| (n.clone(), *s))
            .unwrap();
        let carried = carry::carry(&mut target, &from, &start, params[VO], steps);
        let (made, tube) = profile_24(&mut target, &carried.params, intervals);
        let laid_tube = laid(&tube, &from);
        let (f_laid, f_carried) = (resonances(&laid_tube, TOP_HZ), resonances(&tube, TOP_HZ));
        let own = target.shape(name).map(|s| {
            let (p, t) = profile_24(&mut target, &s, intervals);
            (p, resonances(&t, TOP_HZ))
        });
        let show = |f: &[f64]| f.iter().take(4).map(|x| format!("{x:.0}")).collect::<Vec<_>>().join(" ");
        let show_c = |c: &[f64]| c.iter().take(4).map(|x| format!("{x:+.0}")).collect::<Vec<_>>().join(" ");
        let mut line = format!(
            "/{name}/ from /{start_name}/, {} steps: log areas {:.3} rms; {:.2} cm (the source {:.2}); resonances laid {} / carried {} ({} c)",
            carried.steps,
            carried.rms_log_area,
            made.length_cm,
            from.length_cm,
            show(&f_laid),
            show(&f_carried),
            show_c(&apart(&f_laid, &f_carried))
        );
        if let Some((p, f)) = &own {
            let rms = (p.log_area.iter().zip(&from.log_area).map(|(a, b)| (a - b).powi(2)).sum::<f64>() / intervals as f64).sqrt();
            line += &format!("; its own {} ({} c), log areas {rms:.3} rms from the source, {:.2} cm", show(f), show_c(&apart(&f_laid, f)), p.length_cm);
        }
        println!("{line}");
        out.push(json!({
            "name": name,
            "params": target.param.iter().zip(carried.params.iter()).map(|(p, x)| (p.name.clone(), json!(x))).collect::<serde_json::Map<_, _>>(),
            "begun_from": start_name,
            "steps": carried.steps,
            "rms_log_area": carried.rms_log_area,
            "length_cm": made.length_cm,
            "source_length_cm": from.length_cm,
            "resonances_hz": {
                "laid": f_laid.iter().take(6).collect::<Vec<_>>(),
                "carried": f_carried.iter().take(6).collect::<Vec<_>>(),
                "own": own.as_ref().map(|(_, f)| f.iter().take(6).cloned().collect::<Vec<_>>()),
            },
        }));
    }
    if let Some(file) = setting("out") {
        let doc = json!({
            "about": "Shapes carried by vtl-carry-shapes from a VocalTractLab 2.3 speaker to a 2.4 speaker by their area functions (src/carry.rs; research/VOCALWIND_LANGUAGES.md, design 2): each one's 19 parameters, the rms of its log areas' differences from the source's over equal stretches of the tract (src/carry.rs INTERVALS), and its resonances below 5 kHz in the 2.4 engine beside the source's area function laid on its length (and the 2.4 speaker's own shape of the name, where it has one).",
            "source": Path::new(&args[0]).file_name().map(|f| f.to_string_lossy().to_string()),
            "found": setting("found").map(|f| Path::new(&f).file_name().map(|x| x.to_string_lossy().to_string())),
            "target": Path::new(&args[1]).file_name().map(|f| f.to_string_lossy().to_string()),
            "shapes": out,
        });
        std::fs::write(&file, serde_json::to_string_pretty(&doc).unwrap() + "\n").expect("out");
        println!("written {file}");
    }
}
