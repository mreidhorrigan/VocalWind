/*
    A speaker file's vowel shapes, its tract mended as the live voice sings it: each shape's first two resonances (its
    glottis shut, carry::resonances_fine, in the band languages/carry.json `top_hz` gives), its lips' opening (cm: the
    tract's own measure, the distance between them) and the areas of its tube's last sections to the lips (cm2, the
    lips' own last: what the air and the eye meet there), on its standard output as JSON, {"VOWEL": {"hz": [R1, R2],
    "lips": CM, "front": [CM2, ...]}, ...}. Read by m2-vowels.mjs, which sings each in M2 on the engine.
      vtl-vowels SPEAKER.speaker */
use musebots_vocaltract::blend::is_vowel_shape;
use musebots_vocaltract::carry::{resonances_fine, settings};
use musebots_vocaltract::v24::speaker::Speaker;
use musebots_vocaltract::v24::tract::LD;

fn fail(e: impl std::fmt::Display) -> ! {
    eprintln!("vtl-vowels: {e}");
    std::process::exit(1)
}

/// The tube's sections said from its end: the lips' own and the three behind it.
const FRONT_SECTIONS: usize = 4;

fn pair(x: &[f64]) -> String {
    format!("[{}]", x.iter().map(|v| format!("{v:.2}")).collect::<Vec<_>>().join(","))
}

fn areas(x: &[f64]) -> String {
    format!("[{}]", x.iter().map(|v| format!("{v:.4}")).collect::<Vec<_>>().join(","))
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    if args.len() != 1 {
        eprintln!("vtl-vowels SPEAKER.speaker");
        std::process::exit(2)
    }
    let speaker = Speaker::read(&args[0]).unwrap_or_else(|e| fail(e));
    println!("{}", report(speaker));
}

/** The resonances of each vowel the singer can make. */
fn report(mut speaker: Speaker) -> String {
    let t = &mut speaker.tract;
    t.mended = true;
    let shapes: Vec<(String, _)> = t.shapes.iter().filter(|(n, _)| is_vowel_shape(n)).cloned().collect();
    let said: Vec<String> = shapes
        .iter()
        .filter_map(|(name, shape)| {
            t.calculate(shape);
            let tube = t.tube();
            let r = resonances_fine(&tube, settings().top_hz);
            let front = &tube.area_cm2[tube.area_cm2.len() - FRONT_SECTIONS..];
            (r.len() >= 2).then(|| format!("{}:{{\"hz\":{},\"lips\":{},\"front\":{}}}", serde_json::Value::from(name.as_str()), pair(&r[..2]), shape[LD], areas(front)))
        })
        .collect();
    format!("{{{}}}", said.join(","))
}
