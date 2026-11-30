// Shapes carried from measured area functions (an MRI's sections from the glottis to the lips) to one of VocalWind's 2.4
// speakers (src/carry.rs; research/VOCALWIND_LANGUAGES.md, design 2, and "Rhotic vowels"), and each one's resonances in
// the 2.4 engine beside the measured area function laid on the carried shape's length and on its own; with `tune=yes`, its
// first resonances then brought to the laid area function's on the engine itself (carry::tune; languages/carry.json
// `tune`, whose settings, and the carrying's steps and the resonances' ceiling, are this tool's defaults).
//   vtl-carry-area <area-functions.json> <speaker id> [name=<shape name>] [steps=60] [sublingual=extend|none]
//     [tune=yes] [out=<carried.json>]
// The area functions' file: {"source": {...}, "area_functions": [{"name", "ipa", "section_cm", "areas_cm2": [glottis ...
// lips], "sublingual": {"areas_cm2", "section_cm", "opening_from_lips_cm"}, "predicted_hz": {...}, "measured_hz": {...}}]}.
// The speaker is voices/speakers.json's (with the shapes learned for it), each carrying begun from its shape whose area
// function is nearest the measured one's, its velum held at that shape's. A sublingual space (the cavity below a raised
// tongue, which the 2.4 tube has no branch for) is taken as Espy-Wilson et al. 2000 take it in their experiment 3 (JASA
// 108(1) 343-356, doi:10.1121/1.429469: "a uniform tube ... the largest area of the sublingual space ... the measured
// length of the sublingual space", inserted into the front cavity at its opening), which they found "essentially
// equivalent" to it as a side branch for the resonances; `sublingual=none` leaves it out. `name` names the carried shape
// (its phone's shape, languages/phones.json), else the area function's own name.
use musebots_vocaltract::blend::{self, Voices};
use musebots_vocaltract::carry::{self, laid, profile, profile_24, resonances, resonances_fine, Profile, INTERVALS};
use musebots_vocaltract::v24::speaker::Speaker;
use musebots_vocaltract::v24::tract::{TractTube, NUM_PARAMS, VO};
use serde::Deserialize;
use serde_json::json;
use std::path::Path;

#[derive(Deserialize)]
struct File {
    source: serde_json::Value,
    area_functions: Vec<AreaFunction>,
}

#[derive(Deserialize)]
struct AreaFunction {
    name: String,
    ipa: String,
    section_cm: f64,
    areas_cm2: Vec<f64>,
    #[serde(default)]
    sublingual: Option<Sublingual>,
    #[serde(default)]
    predicted_hz: serde_json::Value,
    #[serde(default)]
    measured_hz: serde_json::Value,
}

#[derive(Deserialize)]
struct Sublingual {
    areas_cm2: Vec<f64>,
    section_cm: f64,
    opening_from_lips_cm: f64,
}

/// The measured sections end to end from the glottis (their lengths and areas), the sublingual space inserted as a
/// uniform tube where it opens, if asked.
fn sections(a: &AreaFunction, extend: bool) -> (Vec<f64>, Vec<f64>) {
    let mut lengths = vec![a.section_cm; a.areas_cm2.len()];
    let mut areas = a.areas_cm2.clone();
    if let (true, Some(s)) = (extend, &a.sublingual) {
        let total: f64 = lengths.iter().sum();
        // (Its opening at a section's edge: the nearest edge to it.)
        let at = ((total - s.opening_from_lips_cm) / a.section_cm).round() as usize;
        let largest = s.areas_cm2.iter().cloned().fold(0.0, f64::max);
        let length = s.section_cm * s.areas_cm2.len() as f64;
        lengths.insert(at, length);
        areas.insert(at, largest);
    }
    (lengths, areas)
}

/// The measured area function on its own length: a tube laid as the target's is, its sections' lengths scaled to it.
fn on_its_own_length(tube: &TractTube, from: &Profile) -> TractTube {
    let mut t = tube.clone();
    let scale = from.length_cm / t.length_cm.iter().sum::<f64>();
    for l in t.length_cm.iter_mut() {
        *l *= scale;
    }
    laid(&t, from)
}

fn show(f: &[f64]) -> String {
    f.iter().take(4).map(|x| format!("{x:.0}")).collect::<Vec<_>>().join(" ")
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    if args.len() < 2 {
        eprintln!("usage: vtl-carry-area <area-functions.json> <speaker id> [name=<shape>] [steps=60] [sublingual=extend|none] [tune=yes] [out=<carried.json>]");
        std::process::exit(2);
    }
    let setting = |key: &str| args[2..].iter().find_map(|a| a.strip_prefix(&format!("{key}=")).map(str::to_string));
    let file: File = serde_json::from_str(&std::fs::read_to_string(&args[0]).expect("area functions")).expect("area functions");
    let id = &args[1];
    let voices = Voices::read(&blend::voices_file()).unwrap_or_else(|e| panic!("{e}"));
    let text = voices.blend_text(&blend::synthesis_home(), &format!("{id}=1")).unwrap_or_else(|e| panic!("{e}"));
    let mut target = Speaker::parse(&text).unwrap_or_else(|e| panic!("{id}: {e}")).tract;
    let settings = carry::settings();
    let top_hz = settings.top_hz;
    let steps: usize = setting("steps").map(|s| s.parse().expect("steps")).unwrap_or(settings.steps);
    let extend = setting("sublingual").as_deref() != Some("none");
    let tuning = setting("tune").as_deref() == Some("yes");
    let mut out = Vec::new();
    for a in &file.area_functions {
        let name = setting("name").unwrap_or_else(|| a.name.clone());
        // (Begun from none of the speaker's shapes carried before under the same name: carried again, it is made as it
        // was first.)
        let starts: Vec<(String, [f64; 19])> = target.shapes.iter().filter(|(n, _)| !n.ends_with("-raw") && *n != name).cloned().collect();
        let (lengths, areas) = sections(a, extend);
        let from = profile(&lengths, &areas, INTERVALS);
        let (start_name, start) = starts
            .iter()
            .map(|(n, s)| {
                let p = profile_24(&mut target, s, INTERVALS).0;
                (n, s, p.log_area.iter().zip(&from.log_area).map(|(x, y)| (x - y).powi(2)).sum::<f64>())
            })
            .min_by(|x, y| x.2.total_cmp(&y.2))
            .map(|(n, s, _)| (n.clone(), *s))
            .unwrap();
        let carried = carry::carry(&mut target, &from, &start, start[VO], steps);
        let (made, tube) = profile_24(&mut target, &carried.params, INTERVALS);
        let (f_own, f_laid, f_carried) = (resonances(&on_its_own_length(&tube, &from), top_hz), resonances(&laid(&tube, &from), top_hz), resonances(&tube, top_hz));
        // (profile=N: the measured and the carried area functions side by side over N equal stretches, glottis first.)
        if let Some(n) = setting("profile").map(|s| s.parse::<usize>().expect("profile")) {
            let (m, c) = (profile(&lengths, &areas, n), profile_24(&mut target, &carried.params, n).0);
            let begun = profile_24(&mut target, &start, n).0;
            println!("  stretch  measured  carried  begun from /{start_name}/ (cm2)");
            for k in 0..n {
                println!("  {:>7}  {:8.2}  {:7.2}  {:7.2}", k + 1, m.log_area[k].exp(), c.log_area[k].exp(), begun.log_area[k].exp());
            }
        }
        println!(
            "[{}] {name} on {id}, from /{start_name}/, {} steps: log areas {:.3} rms; {:.2} cm (the measured {:.2}{}); resonances on its own length {} / laid on the carried shape's {} / carried {}; predicted {} measured {}",
            a.ipa,
            carried.steps,
            carried.rms_log_area,
            made.length_cm,
            from.length_cm,
            if extend && a.sublingual.is_some() { ", its sublingual space inserted" } else { "" },
            show(&f_own),
            show(&f_laid),
            show(&f_carried),
            a.predicted_hz,
            a.measured_hz.get("mean").cloned().unwrap_or_default()
        );
        // The carried shape's first resonances brought to the laid area function's (each found to a hundredth of a hertz),
        // no section where the tongue and lips bound it narrower than a share of the measured area function's least.
        let tuned = tuning.then(|| {
            let t = &settings.tune;
            let goal: Vec<f64> = resonances_fine(&laid(&tube, &from), top_hz).into_iter().take(t.formants).collect();
            let floor = t.least_area_share * from.log_area.iter().cloned().fold(f64::INFINITY, f64::min).exp();
            // (Each parameter within what the speaker's own vowels span and where the carrying itself put it -- a
            // rhotic's tongue lies beyond its vowels', as its measured area function asks, and goes no further:
            // carry::reasonable_bounds. Its own shape kept before, learned for the speaker, is not among them.)
            let vowels: Vec<([f64; NUM_PARAMS], Option<f64>)> = target.shapes.iter().filter(|(n, _)| blend::is_vowel_shape(n) && *n != name).map(|(n, p)| (*p, blend::vowel_rounding(n))).collect();
            let bounds = carry::reasonable_bounds(&carry::whole_ranges(&target), &vowels, blend::vowel_rounding(&name), &carried.params);
            match carry::tune(&mut target, &carried.params, &goal, floor, t, top_hz, &[VO], None, &bounds) {
                Ok(d) => {
                    let kept = d.cents.iter().all(|c| c.abs() <= t.kept_within_cents);
                    println!(
                        "  tuned in {} steps to {} (goal {}): {} cents; least closable area {:.3} cm2 (refused under {floor:.3}); parameters moved {:.3} of their ranges rms; {}",
                        d.steps,
                        show(&d.resonances_hz),
                        show(&goal),
                        d.cents.iter().map(|c| format!("{c:+.0}")).collect::<Vec<_>>().join(" "),
                        d.least_area_cm2,
                        d.moved,
                        if kept { "kept" } else { "not kept" }
                    );
                    Ok((d, goal, floor, kept))
                }
                Err(e) => {
                    println!("  not tuned: {e}");
                    Err(e)
                }
            }
        });
        let params = match &tuned {
            Some(Ok((d, ..))) => d.params,
            _ => carried.params,
        };
        out.push(json!({
            "name": name,
            "ipa": a.ipa,
            "measured": a.name,
            "params": target.param.iter().zip(params.iter()).map(|(p, x)| (p.name.clone(), json!(x))).collect::<serde_json::Map<_, _>>(),
            "begun_from": start_name,
            "steps": carried.steps,
            "rms_log_area": carried.rms_log_area,
            "length_cm": made.length_cm,
            "source_length_cm": from.length_cm,
            "sublingual": if a.sublingual.is_none() { "none measured" } else if extend { "inserted into the front cavity at its opening (Espy-Wilson et al. 2000, experiment 3)" } else { "left out" },
            "resonances_hz": {
                "measured_on_its_own_length": f_own.iter().take(6).collect::<Vec<_>>(),
                "laid": f_laid.iter().take(6).collect::<Vec<_>>(),
                "carried": f_carried.iter().take(6).collect::<Vec<_>>(),
                "predicted": a.predicted_hz,
                "measured": a.measured_hz,
            },
            "tuned": match &tuned {
                None => json!(null),
                Some(Err(e)) => json!({"refused": e}),
                Some(Ok((d, goal, floor, kept))) => json!({
                    "goal_hz": goal,
                    "resonances_hz": d.resonances_hz,
                    "cents": d.cents,
                    "least_closable_area_cm2": d.least_area_cm2,
                    "refused_under_cm2": floor,
                    "moved_rms_of_ranges": d.moved,
                    "steps": d.steps,
                    "kept": kept,
                    "carried": target.param.iter().zip(carried.params.iter()).map(|(p, x)| (p.name.clone(), json!(x))).collect::<serde_json::Map<_, _>>(),
                }),
            },
        }));
    }
    if let Some(path) = setting("out") {
        let doc = json!({
            "about": "Shapes carried by vtl-carry-area from measured area functions to a 2.4 speaker (src/carry.rs; research/VOCALWIND_LANGUAGES.md, \"Rhotic vowels\"): each one's 19 parameters, the rms of its log areas' differences from the measured over equal stretches of the tract (src/carry.rs INTERVALS), and its resonances below 5 kHz in the 2.4 engine -- the measured area function on its own length and laid on the carried shape's, the carried shape's own -- beside those its source predicted and measured. Where `tuned` is given, its parameters are the carried shape's tuned (its first resonances brought to the laid area function's on the engine, languages/carry.json `tune`), the carried shape's own beside them.",
            "source": file.source,
            "area_functions": Path::new(&args[0]).file_name().map(|f| f.to_string_lossy().to_string()),
            "target": id,
            "shapes": out,
        });
        std::fs::write(&path, serde_json::to_string_pretty(&doc).unwrap() + "\n").expect("out");
        println!("written {path}");
    }
}
