/*
    The speech2vocaltract corpus's speaker found from its frames (src/speaker_fit.rs; research/VOCALWIND_LANGUAGES.md):
    every shape its sentences' scores read, fitted by least squares through this port's VocalTractLab 2.3 rules and
    curves, the phones the authors added made as languages/speech2vocaltract.json says. Writes the shapes found as JSON
    (speech2vocaltract::FoundSpeaker) and reports how far each phone's and each parameter's frames still are from the
    corpus's.
      vtl-speaker-fit <speaker> <spec.json> <corpus folder> out=<found.json> [languages=english,korean,portuguese]
        [sentences=N a language, spread through it; all for every one] [threads=2] [outer=3] [inner=8] [start=<found.json>]
        [fit=0: report only] [phones=speaker: only sentences of the speaker's own phones; phones=lacking: only those with a
        phone whose shape the speaker lacks] [hold=speaker: fit only the shapes the speaker lacks; hold=speaker,start: nor
        those the start file gives, which are written with the shapes found]
    A shape some sentences begin on is read from their first frames (where they agree, VocalTractLab's curves beginning at
    the first target) and held; the rest are fitted. */
use musebots_vocaltract::speaker_fit::{first_frames, shapes_read, Fit, Item};
use musebots_vocaltract::speech2vocaltract::{Corpus, FoundShape, FoundSpeaker, PARAM_NAMES};
use musebots_vocaltract::tract::{VocalTract, TS1, TS2, TS3};
use std::collections::BTreeMap;
use std::path::Path;

/**
    The speaker's vowel nearest a shape in the kept parameters (its other shapes are a consonant's in a context or "-raw",
    before their rules): a shape the speaker lacks takes its sides, which no frame holds (research/VOCALWIND_LANGUAGES.md,
    design 1). */
fn nearest_vowel<'a>(speaker: &'a VocalTract, v: &[f64; 19], kept: &[usize]) -> &'a (String, [f64; 19]) {
    let d = |s: &[f64; 19]| kept.iter().map(|&k| (s[k] - v[k]).powi(2)).sum::<f64>();
    speaker.shapes.iter().filter(|(n, _)| !n.contains('(') && !n.ends_with("-raw")).min_by(|a, b| d(&a.1).total_cmp(&d(&b.1))).expect("the speaker's vowels")
}

/// Each shape the speaker lacks given the sides of the speaker's vowel nearest it.
fn sides_from_nearest(vt: &mut VocalTract, speaker: &VocalTract, kept: &[usize]) {
    for (name, v) in vt.shapes.iter_mut() {
        if speaker.shape(name).is_none() {
            let near = &nearest_vowel(speaker, v, kept).1;
            for k in [TS1, TS2, TS3] {
                v[k] = near[k];
            }
        }
    }
}

/*
    A shape the speaker lacks begins as its schwa.

    (phones=lacking: only sentences with a phone whose shape the speaker lacks -- with hold=speaker, the others
    read no shape fitted, and add the same to every step's cost.)

    Every shape a score reads is an unknown.

    A shape some sentences begin on is read from their first frames, where they all agree, and held.

    (hold=speaker: the speaker's own shapes held as the speaker has them, or as a start file gives them; hold=start, or
    both, the start file's shapes held, and written with the shapes found.)

    (Reporting only, the scores made once serve every count; a fit's scores are made again from the shapes found.)

    Where the residuals are: by phone (each frame the phone sounding at its time), by parameter, by sentence.

    The sentences whose frames are not as many as the corpus's: those made, those given.

    The sides the fit held it at: the speaker's own, or its vowel's nearest the shape (no frame holds them). */
fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    if args.len() < 3 {
        eprintln!("usage: vtl-speaker-fit <speaker> <spec.json> <corpus folder> out=<found.json> [languages=...] [sentences=N|all] [threads=2] [outer=3] [inner=8] [start=<found.json>] [fit=0]");
        std::process::exit(2);
    }
    let setting = |key: &str| args[3..].iter().find_map(|a| a.strip_prefix(&format!("{key}=")).map(str::to_string));
    let number = |key: &str, default: usize| setting(key).map(|v| v.parse::<usize>().expect(key)).unwrap_or(default);
    let root = musebots_vocaltract::xml::parse(&std::fs::read_to_string(&args[0]).expect("speaker")).expect("speaker");
    let speaker = VocalTract::from_xml(root.child("vocal_tract_model").expect("vocal tract")).expect("anatomy");
    let corpus = Corpus::open(Path::new(&args[1]), Path::new(&args[2])).expect("corpus");
    let spec = &corpus.spec;
    let extra = spec.extra();
    let kept = spec.param_indices();
    let mut vt = speaker.clone();
    let started = setting("start").map(|start| {
        let f = FoundSpeaker::read(Path::new(&start)).expect("start");
        f.apply(&mut vt).expect("start");
        println!("starting from {start}");
        (start, f.shapes.iter().map(|s| s.name.clone()).collect::<Vec<_>>())
    });
    let schwa = vt.shape("@").expect("schwa");
    for (_, shape) in &extra.vowels {
        if vt.shape(shape).is_none() {
            vt.shapes.push((shape.clone(), schwa));
            println!("/{shape}/ begun as /@/");
        }
    }
    let languages: Vec<String> = setting("languages").map(|l| l.split(',').map(str::to_string).collect()).unwrap_or_else(|| spec.languages.iter().map(|l| l.name.clone()).collect());
    let wanted = setting("sentences").unwrap_or_else(|| "300".into());
    let mut items = Vec::new();
    let mut labels = Vec::new();
    let mut unread = Vec::new();
    for language in &languages {
        let all = corpus.transcriptions(language).expect("transcriptions");
        let stride = if wanted == "all" { 1 } else { (all.len() / wanted.parse::<usize>().expect("sentences").max(1)).max(1) };
        for (index, (_, sampa)) in all.iter().enumerate().step_by(stride) {
            let Ok(phones) = spec.phones(sampa) else {
                unread.push(format!("{language} {index}"));
                continue;
            };
            if setting("phones").as_deref() == Some("speaker") && phones.iter().any(|p| !musebots_vocaltract::segments::is_phoneme(p) || spec.symbol(p).is_some()) {
                continue;
            }
            if setting("phones").as_deref() == Some("lacking") && !phones.iter().any(|p| extra.vowel_shape(p).is_some_and(|v| speaker.shape(v).is_none())) {
                continue;
            }
            items.push(Item { segments: spec.segments(&spec.made_as(language, &phones).expect("language")), frames: corpus.frames(language, index).expect("frames") });
            labels.push((language.clone(), index, phones));
        }
    }
    println!("{} sentences ({}); {} not read as phones ({})", items.len(), languages.join(", "), unread.len(), unread.join(", "));
    let threads = number("threads", 2);
    let probe = Fit { kept: kept.clone(), every: spec.frames.kept_every, unknowns: Vec::new(), threads, step: 1e-5 };
    let first = probe.make(&items, &vt, &extra);
    let mut read_first: Vec<(String, usize)> = Vec::new();
    for f in first_frames(&items, &first) {
        if f.spread > 0.0 {
            println!("/{}/ begins {} sentences, their first frames apart by {:.2e}: not read", f.name, f.sentences, f.spread);
            continue;
        }
        let mut v = vt.shape(&f.name).expect("a shape the score reads");
        for (&k, &x) in kept.iter().zip(&f.params) {
            v[k] = x;
        }
        vt.shapes.iter_mut().find(|(n, _)| *n == f.name).unwrap().1 = v;
        println!("/{}/ read from the first frames of {} sentences", f.name, f.sentences);
        read_first.push((f.name, f.sentences));
    }
    let mut names: Vec<String> = first.iter().flat_map(|m| shapes_read(&m.score)).collect();
    names.sort();
    names.dedup();
    let holds: Vec<String> = setting("hold").map(|h| h.split(',').map(str::to_string).collect()).unwrap_or_default();
    let hold_speaker = holds.iter().any(|h| h == "speaker");
    let held_start: Vec<String> = match &started {
        Some((_, names)) if holds.iter().any(|h| h == "start") => names.iter().filter(|n| !read_first.iter().any(|(r, _)| r == *n)).cloned().collect(),
        _ => Vec::new(),
    };
    names.retain(|n| vt.shape(n).is_some() && !read_first.iter().any(|(r, _)| r == n) && !(hold_speaker && speaker.shape(n).is_some()) && !held_start.contains(n));
    println!("{} shapes to fit: {}", names.len(), names.join(" "));
    let fit = Fit { unknowns: names, ..probe };
    let t0 = std::time::Instant::now();
    let (totals, moved, made) = if number("fit", 1) == 0 {
        sides_from_nearest(&mut vt, &speaker, &kept);
        let made = fit.make(&items, &vt, &extra);
        (fit.totals(&items, &made, &vt), vec![0; fit.unknowns.len()], made)
    } else {
        let (totals, moved) = fit.run(&items, &mut vt, &extra, number("outer", 3), number("inner", 8), |vt| sides_from_nearest(vt, &speaker, &kept), |line| println!("  {line} ({:.0} s)", t0.elapsed().as_secs_f64()));
        (totals, moved, fit.make(&items, &vt, &extra))
    };
    drop(first);
    let total_rms = (totals.cost / totals.residuals.max(1) as f64).sqrt();
    if let Some(path) = setting("metrics") {
        let metrics = serde_json::json!({"rms": total_rms, "residuals": totals.residuals, "sentences": items.len(), "counts_differ": totals.counts_differ, "scores_changed": totals.scores_changed});
        std::fs::write(path, metrics.to_string()).expect("metrics");
    }
    println!("rms {:.3e} over {} residuals; {} sentences' frames not as many as the corpus's ({:.0} s)", total_rms, totals.residuals, totals.counts_differ, t0.elapsed().as_secs_f64());

    let kn = kept.len();
    let frame_s = spec.frame_s();
    let mut by_phone: BTreeMap<String, (f64, usize)> = BTreeMap::new();
    let mut by_param = vec![(0.0, 0usize); kn];
    let mut by_shape = vec![(0.0, 0usize); fit.unknowns.len()];
    let mut worst: Vec<(f64, usize)> = Vec::new();
    for (i, (item, m)) in items.iter().zip(&made).enumerate() {
        let (r, _) = fit.residuals(item, m, &vt);
        let mut ends = Vec::new();
        let mut t = 0.0;
        for s in &item.segments {
            t += s.duration_s;
            ends.push(t);
        }
        let mut sum = 0.0;
        for (f, chunk) in r.chunks(kn).enumerate() {
            let at = f as f64 * frame_s;
            let p = ends.iter().position(|&e| at < e).map(|k| item.segments[k].name.clone()).unwrap_or_else(|| "(after)".into());
            let e = by_phone.entry(p).or_default();
            for (j, x) in chunk.iter().enumerate() {
                e.0 += x * x;
                e.1 += 1;
                by_param[j].0 += x * x;
                by_param[j].1 += 1;
                sum += x * x;
            }
        }
        for &u in &m.unknowns {
            by_shape[u].0 += sum;
            by_shape[u].1 += r.len();
        }
        worst.push(((sum / r.len().max(1) as f64).sqrt(), i));
    }
    let rms = |(s, n): (f64, usize)| (s / n.max(1) as f64).sqrt();
    let mut phones: Vec<_> = by_phone.into_iter().collect();
    phones.sort_by(|a, b| rms(b.1).total_cmp(&rms(a.1)));
    println!("by phone (rms, residuals):");
    for (p, e) in &phones {
        println!("  /{p}/ {:.2e} ({})", rms(*e), e.1);
    }
    println!("by parameter: {}", (0..kn).map(|j| format!("{} {:.1e}", spec.frames.params[j], rms(by_param[j]))).collect::<Vec<_>>().join(", "));
    worst.sort_by(|a, b| b.0.total_cmp(&a.0));
    for &(r, i) in worst.iter().take(5) {
        let (l, index, phones) = &labels[i];
        println!("  worst: {l} {index} rms {r:.2e} /{}/", phones.join(" "));
    }
    for ((item, m), (l, index, phones)) in items.iter().zip(&made).zip(&labels) {
        if m.reads.at.len() != item.frames.len() {
            println!("  frames {}/{}: {l} {index} /{}/", m.reads.at.len(), item.frames.len(), phones.join(" "));
        }
    }

    let Some(out) = setting("out") else { return };
    let found: Vec<(String, Option<usize>, String)> = read_first
        .iter()
        .map(|(n, s)| (n.clone(), None, format!("the first frames of {s} sentences")))
        .chain(held_start.iter().map(|n| (n.clone(), None, format!("held as {} gives it", started.as_ref().unwrap().0))))
        .chain(fit.unknowns.iter().enumerate().map(|(u, n)| (n.clone(), Some(u), "fitted".to_string())))
        .collect();
    let shapes = found
        .iter()
        .map(|(name, u, read_from)| {
            let v = vt.shape(name).unwrap();
            let own = speaker.shape(name);
            FoundShape {
                name: name.clone(),
                params: kept.iter().map(|&k| v[k]).collect(),
                sides: [v[TS1], v[TS2], v[TS3]],
                sides_from: if own.is_some() { name.clone() } else { nearest_vowel(&speaker, &v, &kept).0.clone() },
                speaker_has: own.is_some(),
                from_speaker: own.map(|s| kept.iter().map(|&k| (s[k] - v[k]).abs()).fold(0.0, f64::max)),
                frames: u.map(|u| moved[u]).unwrap_or(0),
                rms: u.map(|u| rms(by_shape[u])).unwrap_or(0.0),
                read_from: read_from.clone(),
            }
        })
        .collect();
    let found = FoundSpeaker {
        about: "The speech2vocaltract corpus's speaker: each shape its scores read, found by vtl-speaker-fit from the corpus's frames through this port's VocalTractLab 2.3 rules (research/VOCALWIND_LANGUAGES.md). Each replaces the speaker's shape of its name or joins them; the tongue's sides (in no frame) are those the fit held: the speaker's own, or for a shape it lacks those of its vowel nearest the shape.".into(),
        speaker: Path::new(&args[0]).file_name().map(|f| f.to_string_lossy().to_string()).unwrap_or_default(),
        params: kept.iter().map(|&k| PARAM_NAMES[k].to_string()).collect(),
        made: format!("{} sentences of {}; rms {:.3e} over {} residuals; {} sentences' frames not as many as the corpus's", items.len(), languages.join(", "), total_rms, totals.residuals, totals.counts_differ),
        shapes,
    };
    std::fs::write(&out, serde_json::to_string_pretty(&found).unwrap() + "\n").expect("out");
    println!("written {out}");
}
