// The registry's constants this crate's own equations take (src/air.rs, src/pitch.rs), written from
// registry/physics/constants.json as Rust constants at its build, each with what it is, its unit and its source: so
// that the equations compiled into every engine hold no number of their own (the owner, 29 November 2026: a number is
// registered in one place and used wherever it is needed). An entry missing, or in another unit than the one asked,
// refuses the build, naming it, as src/constants.rs does for every other crate.
use std::{env, fs, path::Path};

#[path = "src/dimensions.rs"]
mod dimensions;
#[path = "build/typed.rs"]
mod typed;

/// The constants taken: the registry's name, the Rust name, and the unit taken -- a number, or a list of them.
const TAKEN: &[(&str, &str, &str)] = &[
    ("a4", "A4", "Hz"),
    ("celsius-zero", "CELSIUS_ZERO", "K"),
    ("step-mass-polynomial", "STEP_MASS_POLYNOMIAL", "1"),
    ("tjoint-shunt-length-polynomial", "TJOINT_SHUNT_POLYNOMIAL", "1"),
    ("tjoint-series-length-closed", "TJOINT_SERIES_CLOSED", "1"),
    ("tjoint-series-length-open", "TJOINT_SERIES_OPEN", "1"),
    ("tjoint-matching-volume", "TJOINT_MATCHING_VOLUME", "1"),
    ("flare-mass-law", "FLARE_MASS_LAW", "1"),
    ("bore-warming", "BORE_WARMING", "K"),
    ("bore-humidity", "BORE_HUMIDITY", "1"),
    ("bore-carbon", "BORE_CARBON", "1"),
    ("cap-radiation-cutoff", "CAP_RADIATION_CUTOFF", "1"),
    ("cap-radiation-span", "CAP_RADIATION_SPAN", "°"),
    ("outside-near-share", "OUTSIDE_NEAR_SHARE", "1"),
    ("fnv-offset-basis", "FNV_OFFSET", "1"),
    ("fnv-prime", "FNV_PRIME", "1"),
    ("fnv64-offset-basis", "FNV64_OFFSET", "1"),
    ("fnv64-prime", "FNV64_PRIME", "1"),
    ("t60-db", "T60_DB", "dB"),
    ("hall-ratio-reference", "HALL_RATIO_REFERENCE", "Hz"),
    ("t30-range-db", "T30_RANGE_DB", "dB"),
    ("standard-atmosphere", "STANDARD_ATMOSPHERE", "Pa"),
    ("numpy-isclose", "NUMPY_ISCLOSE", "1"),
    ("mad-normal-scale", "MAD_NORMAL_SCALE", "1"),
];

fn main() {
    let file = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../registry/physics/constants.json");
    println!("cargo:rerun-if-changed={}", file.display());
    let text = fs::read_to_string(&file).unwrap_or_else(|e| panic!("registry: {}: {e}", file.display()));
    let all: serde_json::Value = serde_json::from_str(&text).unwrap_or_else(|e| panic!("registry: {}: {e}", file.display()));
    let mut out = String::new();
    for &(name, rust, unit) in TAKEN {
        let entry = &all["constants"][name];
        let value = &entry["value"];
        let said = entry["unit"].as_str().unwrap_or("");
        if said != unit {
            panic!("registry: {name} is in {said}, not the {unit} this crate takes");
        }
        let note = entry["note"].as_str().unwrap_or("").replace('\n', " ");
        let source = entry["source"].as_str().unwrap_or("");
        let (kind, literal) = match value {
            serde_json::Value::Number(n) => ("f64".to_string(), format!("{:?}", n.as_f64().expect("a number"))),
            serde_json::Value::Array(items) => {
                let numbers: Vec<String> = items
                    .iter()
                    .map(|v| format!("{:?}", v.as_f64().unwrap_or_else(|| panic!("registry: {name}: a list of numbers"))))
                    .collect();
                (format!("[f64; {}]", numbers.len()), format!("[{}]", numbers.join(", ")))
            }
            _ => panic!("registry: no constant {name}"),
        };
        out += &format!("/// {note} ({unit}; {source}).\npub const {rust}: {kind} = {literal};\n");
    }
    fs::write(Path::new(&env::var("OUT_DIR").expect("cargo's OUT_DIR")).join("own.rs"), out).expect("own.rs written");
    typed::write(
        &Path::new(env!("CARGO_MANIFEST_DIR")).join("../../registry"),
        Path::new(&env::var("OUT_DIR").expect("cargo's OUT_DIR")),
        env::var_os("CARGO_FEATURE_TYPED").is_some(),
    );
}
