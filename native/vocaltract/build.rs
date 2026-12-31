/*
    The tract's constants from acoustics/tract.json, each group's into the modules it names (tract_constants); and where
    eSpeak NG's library is, for the `espeak` feature: ESPEAK_NG_PREFIX, else pkg-config's, else Homebrew's. */
use std::process::Command;
#[path = "src/tract_constants.rs"]
mod tract;

/*
    acoustics/tract.json's constants as Rust's: every object with a `rust` name and a `value`, its number written to
    round-trip to the same bits, into OUT_DIR/tract-<module>.rs for each module its
    group names (`modules`), which that module include!s.

    A `value` is an f64, or a usize or an i32 where its `type` says so; `values`, an array of f64. */
fn tract_constants() {
    println!("cargo:rerun-if-changed=acoustics/tract.json");
    let text = std::fs::read_to_string("acoustics/tract.json").expect("acoustics/tract.json");
    let tract: serde_json::Value = serde_json::from_str(&text).expect("acoustics/tract.json: JSON");
    let mut files: std::collections::BTreeMap<String, String> = Default::default();
    use tract::constants;
    for (group, v) in tract.as_object().expect("acoustics/tract.json: an object") {
        let Some(modules) = v.get("modules").and_then(|m| m.as_array()) else { continue };
        let mut out = String::new();
        constants(group, v, &mut out);
        for m in modules {
            files.entry(m.as_str().expect("a module's name").to_string()).or_default().push_str(&out);
        }
    }
    let dir = std::env::var("OUT_DIR").expect("OUT_DIR");
    for (module, out) in files {
        std::fs::write(format!("{dir}/tract-{module}.rs"), out).expect("written");
    }
}

/** What the registry holds, by the names a source reads it under, each list into OUT_DIR/registry-LIST.rs. Of
    registry/physics/constants.json: the walls' measured tissue (src/v24/tissue.rs), what a sound's level is
    counted from (src/fold_law.rs) and how loud vowels were measured to open (src/manner.rs). Of registry/method/levels.json: when a reading has died away (src/v24/voice.rs `ring_down`). */
fn registry_constants() {
    const CONSTANTS: &str = "../../registry/physics/constants.json";
    const LEVELS: &str = "../../registry/method/levels.json";
    const TISSUE: &[(&str, &str)] = &[
        ("CHEEK_RELAXED_PA_M", "tract-wall-relaxed-cheek-stiffness"),
        ("CHEEK_TENSE_PA_M", "tract-wall-tense-cheek-stiffness"),
        ("CHEEK_TENSE_KG_M2", "tract-wall-tense-cheek-mass"),
        ("NECK_PA_M", "tract-wall-neck-stiffness"),
        ("TONGUE_RELAXED_M_PA", "tongue-give-voiced-stop"),
        ("TONGUE_TENSE_M_PA", "tongue-give-voiceless-stop"),
    ];
    const LEVEL: &[(&str, &str)] = &[("HEARING_PA", "sound-pressure-reference")];
    const MANNER: &[(&str, &str)] = &[("LOUDER_DB", "loud-vowel-level"), ("LOUD_OPENING_CM", "loud-vowel-opening"), ("LOUD_RISE_CM", "loud-vowel-rise")];
    const RENDERED: &[(&str, &str, &str)] = &[("SILENT", "rendered-audio", "silent"), ("LONGEST_TAIL_S", "rendered-audio", "longest-tail"), ("ENDS_S", "render-audit", "cut-seconds")];
    let read = |file: &str| -> serde_json::Value {
        println!("cargo:rerun-if-changed={file}");
        serde_json::from_str(&std::fs::read_to_string(file).expect(file)).expect(file)
    };
    let said = |name: &str, id: &str, entry: &serde_json::Value| {
        let value = entry["value"].as_f64().unwrap_or_else(|| panic!("the registry: {id}, a number"));
        format!("/// {id}: {}\nconst {name}: f64 = {value:?};\n", entry["unit"].as_str().unwrap_or_default())
    };
    let write = |list: &str, out: String| std::fs::write(format!("{}/registry-{list}.rs", std::env::var("OUT_DIR").expect("OUT_DIR")), out).expect("written");
    let (constants, levels) = (read(CONSTANTS), read(LEVELS));
    const INITIAL_MS: &[(&str, &str)] = &[("CLOSURE_MS", "mandarin-initial-closure"), ("FRICATION_MS", "mandarin-initial-frication"), ("ASPIRATION_MS", "mandarin-initial-aspiration")];
    const INITIAL_CV: &[(&str, &str)] = &[("CLOSURE_CV", "mandarin-cv-closure"), ("FRICATION_CV", "mandarin-cv-frication")];
    let phases = |id: &str, unit: &str| -> Vec<f64> {
        let entry = &constants["constants"][id];
        assert_eq!(entry["unit"], unit, "{id}");
        serde_json::from_value(entry["value"].clone()).unwrap_or_else(|why| panic!("the registry: {id}, a Mandarin initial's phases: {why}"))
    };
    let lasting = INITIAL_MS.iter().map(|(name, id)| (name, phases(id, "ms"))).map(|(name, row)| format!("const {name}: [f64; {}] = {row:?};\n", row.len()));
    let shared = INITIAL_CV.iter().map(|(name, id)| format!("const {name}: [f64; FRICATION_MS.len() * PAIR] = {:?};\n", phases(id, "%")));
    write("initials", lasting.chain(shared).collect());
    const FRICATION: &[(&str, &str)] = &[
        ("CENTRE_PERCENT", "mandarin-frication-middle"),
        ("WINDOW_MS", "mandarin-frication-window"),
        ("LOW_HZ", "mandarin-frication-low"),
        ("HIGH_HZ", "mandarin-frication-high"),
    ];
    for (list, names) in [("tissue", TISSUE), ("level", LEVEL), ("manner", MANNER), ("frication", FRICATION)] {
        write(list, names.iter().map(|(name, id)| said(name, id, &constants["constants"][*id])).collect());
    }
    write("rendered", RENDERED.iter().map(|(name, method, setting)| said(name, &format!("{method}.{setting}"), &levels["methods"][*method]["settings"][*setting])).collect());
}

fn main() {
    tract_constants();
    registry_constants();
    println!("cargo:rerun-if-env-changed=ESPEAK_NG_PREFIX");
    if std::env::var_os("CARGO_FEATURE_ESPEAK").is_none() {
        return;
    }
    let out = |cmd: &str, args: &[&str]| Command::new(cmd).args(args).output().ok().filter(|o| o.status.success()).map(|o| String::from_utf8_lossy(&o.stdout).trim().to_string());
    let lib = std::env::var("ESPEAK_NG_PREFIX")
        .ok()
        .map(|p| format!("{p}/lib"))
        .or_else(|| out("pkg-config", &["--variable=libdir", "espeak-ng"]))
        .or_else(|| out("brew", &["--prefix", "espeak-ng"]).map(|p| format!("{p}/lib")));
    if let Some(lib) = lib {
        println!("cargo:rustc-link-search=native={lib}");
        println!("cargo:rustc-link-arg=-Wl,-rpath,{lib}");
    }
    println!("cargo:rustc-link-lib=dylib=espeak-ng");
}
