/*
    The voice's fits (src/fitting.rs; research/VOCALWIND_FITS.md): every fit of the tract's acoustics on the engine's own
    network in frequency, against what was measured of printed tracts and living ones.
      vtl-fit import SUPPLEMENT DRESDEN_SECTIONS   acoustics/printed-tracts.json from Birkholz, Blandin & Kurbis 2023's
                                                   supplement (its Supplemental-material folder) and the Dresden Vocal
                                                   Tract Dataset's sections as research/vocal-tract-passive-core/dresden.py
                                                   laid them (its sections/\*-flow.json)
      vtl-fit scoreboard [SWITCH ...]              each set's agreement with its measurements, under its own conditions'
                                                   switches and these (losses=, radiation=, surfaces=, ...)
      vtl-fit spectra STEM.wav female|male [STEM.wav female|male ...]
                                                   each sung stem's long-term spectrum in third octaves beside Monson,
                                                   Lotto & Story 2012's singers', each band against its overall level: an
                                                   audio target, the time domain's (research/VOCALWIND_FITS.md, Next 1)
      vtl-fit fit PARAMETER ON [--check SET,...] [SWITCH ...]
                                                   the parameter's value in its feasible range (acoustics/tract.json
                                                   `free`) that brings set ON's bandwidths nearest the measured (Fant's
                                                   measure), the others checked with it; written to acoustics/fitted.json
                                                   with its data and date, adopted by no default */
use musebots_vocaltract::fitting::{self, Case, Matched, Printed, Section, Set};
use std::collections::BTreeMap;

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let fail = |e: String| -> ! {
        eprintln!("vtl-fit: {e}");
        std::process::exit(1)
    };
    match args.first().map(String::as_str) {
        Some("import") if args.len() == 3 => import(&args[1], &args[2]).unwrap_or_else(|e| fail(e)),
        Some("scoreboard") => scoreboard(&args[1..]).unwrap_or_else(|e| fail(e)),
        Some("fit") if args.len() >= 3 => fit(&args[1], &args[2], &args[3..]).unwrap_or_else(|e| fail(e)),
        Some("spectra") if args.len() >= 3 && args.len() % 2 == 1 => spectra(&args[1..]).unwrap_or_else(|e| fail(e)),
        _ => fail("import SUPPLEMENT DRESDEN_SECTIONS | scoreboard [SWITCH ...] | fit PARAMETER ON [--check SET,...] [SWITCH ...] | spectra STEM.wav female|male ...".into()),
    }
}

/// The two printed sets, from their sources' files, into acoustics/printed-tracts.json.
/*
    (the tubes: Birkholz et al.'s order of their measured resonances, bandwidths_axisymmetric_tubes.m's resonatorNames)

    (the Dresden tracts: each flow-sections file's sections, mm to cm, and the resonances measured of its print) */
fn import(supplement: &str, dresden: &str) -> Result<(), String> {
    let read = |p: &str| std::fs::read_to_string(p).map_err(|e| format!("{p}: {e}"));
    const TUBES: [&str; 16] = ["tense-a", "tense-e", "tense-i", "tense-o", "tense-u", "tense-ae", "tense-oe", "tense-y", "lax-ae", "lax-i", "lax-o", "lax-u", "lax-y", "lax-oe", "schwa", "tiefschwa"];
    let table = read(&format!("{supplement}/Tube-shaped-resonators/tubes_frequencies_bandwidths.txt"))?;
    let mut measured: BTreeMap<usize, Vec<[f64; 2]>> = BTreeMap::new();
    for line in table.lines().skip(1) {
        let v: Vec<f64> = line.split(',').filter_map(|x| x.trim().parse().ok()).collect();
        if v.len() == 3 {
            measured.entry(v[0] as usize).or_default().push([v[1], v[2]]);
        }
    }
    let mut tubes = Vec::new();
    for (k, name) in TUBES.iter().enumerate() {
        let sections = fitting::sections_of_area_function(&read(&format!("{supplement}/Tube-shaped-resonators/Printable-models/areas-{name}.txt"))?);
        let m = measured.get(&(k + 1)).ok_or_else(|| format!("tube {} ({name}): no measured resonances", k + 1))?.clone();
        tubes.push(Case { name: name.to_string(), sections: rounded(sections), measured: m });
    }
    let mut names: Vec<String> = std::fs::read_dir(dresden).map_err(|e| format!("{dresden}: {e}"))?.filter_map(|e| e.ok()).map(|e| e.file_name().to_string_lossy().into_owned()).filter(|n| n.ends_with("-flow.json")).collect();
    names.sort();
    let mut tracts = Vec::new();
    for n in &names {
        let v: serde_json::Value = serde_json::from_str(&read(&format!("{dresden}/{n}"))?).map_err(|e| format!("{n}: {e}"))?;
        let sections: Vec<Section> = v["sections"].as_array().ok_or(format!("{n}: its sections"))?.iter().map(|s| [s[0].as_f64().unwrap_or(0.0) / 10.0, s[1].as_f64().unwrap_or(0.0) / 100.0, s[2].as_f64().unwrap_or(0.0) / 10.0]).collect();
        let m: Vec<[f64; 2]> = v["resonances"]["measured"].as_array().ok_or(format!("{n}: its measured resonances"))?.iter().map(|r| [r[0].as_f64().unwrap_or(0.0), r[1].as_f64().unwrap_or(0.0)]).collect();
        tracts.push(Case { name: v["name"].as_str().unwrap_or(n).to_string(), sections: rounded(sections), measured: m });
    }
    let mut sets = BTreeMap::new();
    sets.insert("printed-tubes".to_string(), Set {
        about: "Sixteen straight axisymmetric tubes of circular section, German vowels' area functions from VocalTractLab 2.3 with the epilaryngeal tube widened (its radius 8.5 mm at the glottal end to 3.5 mm 1.8 cm above), 3D-printed in PLA with 3 mm walls and 57 mm flanges at both ends; each one's volume-velocity transfer measured, its resonances read from it.".into(),
        source: "P. Birkholz, R. Blandin & S. Kurbis 2023, \"Bandwidths of vocal tract resonances in physical models compared to transmission-line simulations\", JASA 153(6), 3281-3291, doi:10.1121/10.0019682, CC BY 4.0: its supplement's Tube-shaped-resonators/Printable-models/areas-*.txt (the printed geometry, piecewise linear) and tubes_frequencies_bandwidths.txt (research-downloads/voice/birkholz-2023-bandwidths)".into(),
        condition: "hard walls, the glottal end closed, the lips radiating from a 57 mm flange".into(),
        switches: vec!["tissue=rigid".into()],
        cases: tubes,
    });
    sets.insert("printed-tracts".to_string(), Set {
        about: "Thirty-two vocal tracts printed from MRI of two German speakers (the Dresden Vocal Tract Dataset), their lips' horn with them; each one's volume-velocity transfer measured. Their sections as the air's steady flow through each tract's mesh lays them, every 2 mm (research/vocal-tract-passive-core/dresden.py, SECTIONS=flow: the Dresden check of 13 November 2026), resampled to the engine's fifty.".into(),
        source: "P. Birkholz, S. Kurbis, S. Stone, P. Hasner, R. Blandin & M. Fleischer 2020, \"Printable 3D vocal tract shapes from MRI data and their acoustic and aerodynamic properties\", Scientific Data 7, 255, doi:10.1038/s41597-020-00597-w; its archive doi:10.6084/m9.figshare.11897187.v1, CC0 (research-downloads/voice/dresden-vocal-tract-dataset)".into(),
        condition: "hard walls, the glottis closed, the lips radiating as printed".into(),
        switches: vec!["tissue=rigid".into()],
        cases: tracts,
    });
    let printed = Printed {
        about: "Printed tracts' geometry and the resonances measured of them: what the voice's ducts and radiation are held to, hard-walled, before its living walls (src/fitting.rs, vtl-fit; research/VOCALWIND_FITS.md). Each case's sections from the glottis to the lips, [length cm, area cm^2, wall's length cm], and its resonances [Hz, bandwidth Hz]. Made by `vtl-fit import` from its sources' files.".into(),
        sets,
    };
    let path = fitting::acoustics("printed-tracts.json");
    std::fs::write(&path, to_json(&printed)).map_err(|e| format!("{path}: {e}"))?;
    println!("{path}: {} tubes, {} tracts", printed.sets["printed-tubes"].cases.len(), printed.sets["printed-tracts"].cases.len());
    Ok(())
}

/// Sections to a micrometre and a hundredth of a square millimetre: the file's size kept down, nothing lost a fit sees.
fn rounded(s: Vec<Section>) -> Vec<Section> {
    s.into_iter().map(|x| [(x[0] * 1e4).round() / 1e4, (x[1] * 1e4).round() / 1e4, (x[2] * 1e4).round() / 1e4]).collect()
}

/// The file's JSON: its prose and names a line each, each case's numbers on one line.
fn to_json(p: &Printed) -> String {
    let mut out = format!("{{\n \"about\": {},\n \"sets\": {{\n", serde_json::to_string(&p.about).unwrap());
    let sets: Vec<String> = p
        .sets
        .iter()
        .map(|(name, s)| {
            let cases: Vec<String> = s.cases.iter().map(|c| format!("    {}", serde_json::to_string(c).unwrap())).collect();
            format!(
                "  {}: {{\n   \"about\": {},\n   \"source\": {},\n   \"condition\": {},\n   \"switches\": {},\n   \"cases\": [\n{}\n   ]\n  }}",
                serde_json::to_string(name).unwrap(),
                serde_json::to_string(&s.about).unwrap(),
                serde_json::to_string(&s.source).unwrap(),
                serde_json::to_string(&s.condition).unwrap(),
                serde_json::to_string(&s.switches).unwrap(),
                cases.join(",\n")
            )
        })
        .collect();
    out.push_str(&sets.join(",\n"));
    out.push_str("\n }\n}\n");
    out
}

/// Each set's cases matched under its own switches and these, in parallel over the machine's cores but one.
fn matched(set: &Set, extra: &[String]) -> Vec<Vec<Matched>> {
    let switches: Vec<String> = set.switches.iter().chain(extra).cloned().collect();
    let cores = std::thread::available_parallelism().map_or(1, |n| n.get().saturating_sub(1).clamp(1, 4));
    let chunks: Vec<Vec<(usize, &Case)>> = (0..cores).map(|w| set.cases.iter().enumerate().filter(|(i, _)| i % cores == w).collect()).collect();
    let mut all: Vec<(usize, Vec<Matched>)> = std::thread::scope(|s| {
        let handles: Vec<_> = chunks.iter().map(|chunk| s.spawn(|| chunk.iter().map(|(i, c)| (*i, fitting::matched_first(c, &switches))).collect::<Vec<_>>())).collect();
        handles.into_iter().flat_map(|h| h.join().expect("a worker")).collect()
    });
    all.sort_by_key(|(i, _)| *i);
    all.into_iter().map(|(_, m)| m).collect()
}

fn followed(set: &Set, extra: &[String], before: &[Vec<Matched>]) -> Vec<Vec<Matched>> {
    let switches: Vec<String> = set.switches.iter().chain(extra).cloned().collect();
    let cores = std::thread::available_parallelism().map_or(1, |n| n.get().saturating_sub(1).clamp(1, 4));
    let mut all: Vec<(usize, Vec<Matched>)> = std::thread::scope(|s| {
        let handles: Vec<_> = (0..cores)
            .map(|w| {
                let switches = &switches;
                s.spawn(move || set.cases.iter().enumerate().filter(|(i, _)| i % cores == w).map(|(i, c)| (i, fitting::followed(c, switches, &before[i]))).collect::<Vec<_>>())
            })
            .collect();
        handles.into_iter().flat_map(|h| h.join().expect("a worker")).collect()
    });
    all.sort_by_key(|(i, _)| *i);
    all.into_iter().map(|(_, m)| m).collect()
}

fn said(name: &str, s: &fitting::Score) -> String {
    let band = |x: Option<f64>| x.map_or("  -  ".to_string(), |v| format!("{v:5.2}"));
    format!(
        "{name:16} {:3} of {:3} matched; bandwidths {:+5.1} dB on the mean, {:4.1} rms; over the measured by band (0-1, 1-2, 2-3, 3-4, 4+ kHz) {} {} {} {} {}; frequencies {:+5.0} c median, {:4.0} c mean size",
        s.matched, s.measured, s.mean_db, s.rms_db, band(s.ratio_by_band[0]), band(s.ratio_by_band[1]), band(s.ratio_by_band[2]), band(s.ratio_by_band[3]), band(s.ratio_by_band[4]), s.median_cents, s.mean_abs_cents
    )
}

fn scoreboard(extra: &[String]) -> Result<(), String> {
    let printed = fitting::printed()?;
    println!("vtl-fit scoreboard{}: the engine's network in frequency, each resonance its pole as the step takes it", if extra.is_empty() { String::new() } else { format!(" {}", extra.join(" ")) });
    for (name, set) in &printed.sets {
        println!("{}", said(name, &fitting::score(&matched(set, extra))));
    }
    living(extra)
}

/*
    (The living tracts: the measured speakers' vowels with the walls each was measured to have -- a child, made from
    them, is no measurement of a tract: src/children.rs.) */
const VOWELS: [&str; 12] = ["a", "e", "i", "o", "u", "E", "O", "2", "9", "y", "I", "@"];
fn speakers() -> Result<Vec<(String, String, String)>, String> {
    use musebots_vocaltract::blend::{synthesis_home, voices_file, Voices};
    let voices = Voices::read(&voices_file())?;
    let sex = |walls: &str| if walls == "women" { "female" } else { "male" };
    voices.speakers.iter().filter(|(_, s)| s.child.is_none()).map(|(id, s)| Ok((voices.file(&synthesis_home(), id)?, sex(&s.walls).to_string(), s.walls.clone()))).filter(|r: &Result<(String, String, String), String>| r.as_ref().map_or(true, |(f, _, _)| std::path::Path::new(f).exists())).collect()
}
fn living(extra: &[String]) -> Result<(), String> {
    let speakers = speakers()?;
    if speakers.is_empty() {
        println!("living           skipped: no speaker's file on this machine");
        return Ok(());
    }
    for (sex, fant, curve, n) in fitting::living_score(&speakers, &VOWELS, extra)? {
        let r = |x: Option<f64>| x.map_or("  -  ".to_string(), |v| format!("{v:5.2}"));
        println!("living {sex:9} {n:3} vowels, each speaker's walls its own; bandwidths over Fant's formulas at their resonances (medians) B1 {} B2 {} B3 {}; B1 over Fujimura & Lindqvist's curve {}", r(fant[0]), r(fant[1]), r(fant[2]), r(curve));
    }
    Ok(())
}

/*
    (the poles found once, where the range begins, then followed)

    (written with its data and date; adopted by no default) */
fn fit(parameter: &str, on: &str, rest: &[String]) -> Result<(), String> {
    let printed = fitting::printed()?;
    let (lo, hi, source) = fitting::feasible(parameter)?;
    let mut check: Vec<String> = Vec::new();
    let mut extra: Vec<String> = Vec::new();
    let mut i = 0;
    while i < rest.len() {
        if rest[i] == "--check" && i + 1 < rest.len() {
            check = rest[i + 1].split(',').map(String::from).collect();
            i += 2;
        } else {
            extra.push(rest[i].clone());
            i += 1;
        }
    }
    let set = printed.sets.get(on).ok_or_else(|| format!("no set {on}: {}", printed.sets.keys().cloned().collect::<Vec<_>>().join(", ")))?;
    let with = |x: f64| -> Vec<String> { extra.iter().cloned().chain(std::iter::once(format!("{parameter}={x}"))).collect() };
    let started = matched(set, &with(lo));
    let before = fitting::score(&started);
    let (best, least, evaluations) = fitting::golden(|x| fitting::error(&followed(set, &with(x), &started)), lo, hi, fitting::GOLDEN_TOLERANCE * (hi - lo));
    let after = fitting::score(&followed(set, &with(best), &started));
    let at_bound = best <= lo + fitting::GOLDEN_TOLERANCE * (hi - lo) || best >= hi - fitting::GOLDEN_TOLERANCE * (hi - lo);
    println!("vtl-fit fit {parameter} on {on}: {best:.4} in [{lo}, {hi}] ({evaluations} evaluations; its error {least:.2} dB^2){}", if at_bound { " -- AT A BOUND: a finding, not a value" } else { "" });
    println!("{}", said(&format!("{on} at {lo}"), &before));
    println!("{}", said(&format!("{on} at {best:.3}"), &after));
    let mut checked = BTreeMap::new();
    if check.iter().any(|c| c == "living") {
        println!("-- living, at {lo} and at {best:.3}:");
        living(&with(lo))?;
        living(&with(best))?;
    }
    for name in check.iter().filter(|c| *c != "living") {
        let s = printed.sets.get(name).ok_or_else(|| format!("no set {name}"))?;
        let (a, b) = (fitting::score(&matched(s, &with(lo))), fitting::score(&matched(s, &with(best))));
        println!("{}", said(&format!("{name} at {lo}"), &a));
        println!("{}", said(&format!("{name} at {best:.3}"), &b));
        checked.insert(name.clone(), serde_json::json!({"before": a, "after": b}));
    }
    let path = std::env::var("MUSEBOTS_TRACT_FIT_OUT").unwrap_or_else(|_| fitting::acoustics("fitted.json"));
    let mut fitted: serde_json::Value = match std::fs::read_to_string(&path) {
        Ok(text) => serde_json::from_str(&text).map_err(|e| format!("{path}: {e}"))?,
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => {
        serde_json::json!({"about": "The voice's fits' results, each as vtl-fit wrote it: the parameter's value, its feasible range and that range's source, the set it was fitted on and those checked with it, the error before and after (Fant's measure), and when (src/fitting.rs; research/VOCALWIND_FITS.md). A value here is adopted by no default: a switch asks it, once the owner has heard it.", "fits": {}})
        }
        Err(e) => return Err(format!("{path}: {e}")),
    };
    let date = std::process::Command::new("date").arg("+%Y-%m-%dT%H:%M").output().ok().map(|o| String::from_utf8_lossy(&o.stdout).trim().to_string()).unwrap_or_default();
    let key = format!("{parameter} on {on}{}", if extra.is_empty() { String::new() } else { format!(" with {}", extra.join(" ")) });
    fitted["fits"][key] = serde_json::json!({
        "value": best, "kind": "fit", "range": [lo, hi], "rangeSource": source, "atBound": at_bound,
        "fit": {"method": "golden-section search on Fant's measure (vtl-fit fit)", "data": on, "date": date, "switches": extra, "evaluations": evaluations},
        "before": before, "after": after, "checked": checked,
    });
    std::fs::write(&path, serde_json::to_string_pretty(&fitted).unwrap() + "\n").map_err(|e| format!("{path}: {e}"))?;
    println!("-> {path}");
    Ok(())
}

/**
    Each stem beside Monson et al.'s singers of its sex: every band from 1 kHz, ours over theirs; the 8 and 16 kHz octaves
    together (the bands from 5.6 kHz); and the bands' mean size of difference from 1 to 10 kHz. */
fn spectra(pairs: &[String]) -> Result<(), String> {
    for pair in pairs.chunks(2) {
        let (file, sex) = (&pair[0], pair[1].as_str());
        if sex != "female" && sex != "male" {
            return Err(format!("{file}: female or male, not {sex}"));
        }
        let (centres, theirs) = fitting::monson(sex)?;
        let (samples, rate) = fitting::read_wav(file)?;
        let ours = fitting::third_octaves(&samples, rate, &centres);
        let name = file.rsplit('/').next().unwrap_or(file);
        let bands: Vec<String> = centres.iter().zip(ours.iter().zip(&theirs)).filter(|(fc, _)| **fc >= fitting::SPECTRA_BANDS_HZ[0]).map(|(fc, (o, t))| format!("{:.1}k {:+.0}", fc / 1000.0, o - t)).collect();
        let high = |l: &[f64]| 10.0 * centres.iter().zip(l).filter(|(fc, _)| **fc >= fitting::SPECTRA_BANDS_HZ[1]).map(|(_, x)| 10f64.powf(x / 10.0)).sum::<f64>().log10();
        let mid: Vec<f64> = centres.iter().zip(ours.iter().zip(&theirs)).filter(|(fc, _)| **fc >= fitting::SPECTRA_BANDS_HZ[0] && **fc <= fitting::SPECTRA_BANDS_HZ[2]).map(|(_, (o, t))| (o - t).abs()).collect();
        println!("{name} beside Monson et al.'s {sex} singers, ours over theirs by band (dB): {}", bands.join(", "));
        println!("  the 8 and 16 kHz octaves together: ours {:.1} dB, theirs {:.1} dB against the overall level; from 1 to 10 kHz the bands {:.1} dB apart on the mean", high(&ours), high(&theirs), mid.iter().sum::<f64>() / mid.len().max(1) as f64);
    }
    Ok(())
}
