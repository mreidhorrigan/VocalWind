/*
    The larynx tube's flare and each sung vowel's lower tract fitted on a body (src/lower_tract.rs; research/
    VOCALWIND_DEEPER_MODELS.md, 6, "The larynx tube's flare"): a speaker file, its anatomy as vtl-stream takes it (none,
    the speaker's own; age,MONTHS,SEX; the thirteen measures; a singer's: src/v24/anatomy.rs), its piriform fossa and
    laryngeal ventricle likewise, the vowels fitted, and whether HPA is fitted or the ratio alone (a body whose HPA nobody
    measured sung). Its answer, on its standard output as JSON, is what lower-tract.mjs writes into voices/
    lower-tract.json `types`, with the bounds each vowel's moves were held within and what it was spoken and is sung:
    {"exitShares", "spokenShares", "cost", "steps", "vowels": [{"vowel", "tongueBody", "moves", "bounds", "spoken",
    "sung"}]}.
      vtl-lower-tract BODY.speaker [anatomy=...] [fossa=LENGTH_CM,VOLUME_CM3] [ventricle=CM3] [vowels=a,e,i,o,u]
        [ratio-only=1] [steps=N] */
use musebots_vocaltract::lower_tract::{self, Heard, Measured, Settings, MOVED};
use musebots_vocaltract::v24::{anatomy, speaker::Speaker};

const MM2_PER_CM2: f64 = 100.0;

fn fail(e: impl std::fmt::Display) -> ! {
    eprintln!("vtl-lower-tract: {e}");
    std::process::exit(1)
}

fn heard(h: &Heard, formants: usize) -> String {
    let m = &h.measures;
    let f: Vec<String> = h.resonances_hz.iter().take(formants).map(|x| format!("{x:.2}")).collect();
    format!(
        "{{\"exitCm\":{:.4},\"elaMm2\":{:.2},\"hpaMm2\":{:.2},\"ratio\":{:.4},\"resonancesHz\":[{}]}}",
        m.exit_cm,
        m.ela_cm2 * MM2_PER_CM2,
        m.hpa_cm2 * MM2_PER_CM2,
        m.ratio(),
        f.join(",")
    )
}

// (Its piriform fossa and its ventricle as vtl-stream lays them.)
fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    if args.is_empty() {
        eprintln!("vtl-lower-tract BODY.speaker [anatomy=...] [fossa=LENGTH_CM,VOLUME_CM3] [ventricle=CM3] [vowels=a,e,i,o,u] [ratio-only=1] [steps=N]");
        std::process::exit(2)
    }
    let option = |k: &str| args[1..].iter().rev().find_map(|a| a.strip_prefix(&format!("{k}=")));
    let path = format!("{}/voices/lower-tract.json", musebots_vocaltract::home());
    let file: serde_json::Value = serde_json::from_str(&std::fs::read_to_string(&path).unwrap_or_else(|e| fail(format!("{path}: {e}")))).unwrap_or_else(|e| fail(format!("{path}: {e}")));
    let measured: Measured = serde_json::from_value(file["measured"].clone()).unwrap_or_else(|e| fail(format!("{path}: measured: {e}")));
    let mut settings: Settings = serde_json::from_value(file["fit"].clone()).unwrap_or_else(|e| fail(format!("{path}: fit: {e}")));
    if let Some(steps) = option("steps") {
        settings.steps = steps.parse().unwrap_or_else(|_| fail("steps=N: a count"));
    }
    let ratio_only = match option("ratio-only").unwrap_or("0") {
        "1" => true,
        "0" => false,
        x => fail(format!("ratio-only={x}: 1 or 0")),
    };
    let mut speaker = Speaker::read(&args[0]).unwrap_or_else(|e| fail(e));
    if let Some(asked) = option("fossa") {
        let v: Vec<f64> = asked.split(',').filter_map(|x| x.parse().ok()).filter(|x: &f64| *x > 0.0).collect();
        if v.len() != 2 {
            fail("fossa=LENGTH_CM,VOLUME_CM3")
        }
        speaker.tract.anatomy.piriform_fossa_length_cm = v[0];
        speaker.tract.anatomy.piriform_fossa_volume_cm3 = v[1];
    }
    if let Some(asked) = option("ventricle") {
        match asked.parse::<f64>() {
            Ok(v) if v >= 0.0 => speaker.tract.anatomy.ventricle_cm3 = v,
            _ => fail("ventricle=VOLUME_CM3"),
        }
    }
    if let Some(x) = anatomy::asked(option("anatomy").unwrap_or("none")).unwrap_or_else(|e| fail(e)) {
        x.lay_on(&mut speaker);
    }
    let vowels: Vec<&str> = option("vowels").unwrap_or("a,e,i,o,u").split(',').filter(|v| !v.is_empty()).collect();
    let mut tract = speaker.tract.clone();
    let fitted = lower_tract::fit(&mut tract, &vowels, &measured, &settings, ratio_only).unwrap_or_else(|e| fail(e));
    let names: Vec<&str> = MOVED.iter().map(|&i| tract.param[i].name.as_str()).collect();
    let vowels: Vec<String> = fitted
        .vowels
        .iter()
        .map(|v| {
            let moves: Vec<String> = names.iter().zip(&v.moves).map(|(n, x)| format!("\"{n}\":{x:.5}")).collect();
            let bounds: Vec<String> = names.iter().zip(&v.bounds).map(|(n, (lo, hi))| format!("\"{n}\":[{lo:.5},{hi:.5}]")).collect();
            format!(
                "{{\"vowel\":\"{}\",\"tongueBody\":[{:.5},{:.5}],\"moves\":{{{}}},\"bounds\":{{{}}},\"spoken\":{},\"sung\":{}}}",
                v.vowel,
                v.tongue_body[0],
                v.tongue_body[1],
                moves.join(","),
                bounds.join(","),
                heard(&v.spoken, settings.formants),
                heard(&v.sung, settings.formants)
            )
        })
        .collect();
    println!(
        "{{\"exitShares\":[{:.5},{:.5}],\"spokenShares\":[{:.5},{:.5}],\"cost\":[{:.4},{:.4}],\"steps\":{},\"ratioOnly\":{},\"vowels\":[{}]}}",
        fitted.shares[0],
        fitted.shares[1],
        fitted.spoken_shares[0],
        fitted.spoken_shares[1],
        fitted.cost[0],
        fitted.cost[1],
        fitted.steps,
        ratio_only,
        vowels.join(",")
    );
}
