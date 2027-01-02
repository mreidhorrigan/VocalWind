/*
    VocalTractLab in Rust (docs/VOCAL_TRACT.md): the articulatory synthesizer of Peter Birkholz (TU Dresden), its backend
    ported part for part and held to it sample for sample (test/audio/vocaltract.test.mjs).
      constants, rng, iir  -- its constants, its noise's generator as libc++ draws it, its recursive filters
      chance               -- the passive core's noise, by whose it is and when, and by nothing drawn before it
      counters             -- what work costs, counted by the processor: instructions and cycles a thread ran, by core
      v24/tube                 -- the branched tube: trachea, glottis, pharynx and mouth, nose and sinuses, piriform fossae
      v24/glottis              -- the geometric glottis: the folds' motion at F0 into the glottis's two sections
      v24/tds                  -- the tube's acoustics in the time domain, each sample
      v24/synth                -- frames interpolated into samples: the glottis and the tube together, the radiated sound
      xml, v24/speaker         -- speaker files
      geometry, splines, surface -- points, lines, curves, triangle meshes cut by planes
      v24/{tract, tongue, sections}    -- the vocal tract's geometry: surfaces, tongue, center line, cross-sections, tube
      live                 -- the geometry made ahead on other cores, the tube stepped on one: real time
      stream               -- the voice played live: its controls approached frame by frame, its samples made as asked
      yin                  -- VocalTractLab 2.4's F0 estimator: YIN's candidates and the cheapest path through them
      v24                  -- VocalTractLab 2.4 and VocalWind, using the same tract
      sing                 -- notes at any pitch, vowels and pressures into frames: the tract sung
      gestural             -- the gestural score: gestures on eight tiers into targets, curves and frames
      inventory, rules     -- the phones every language shares (languages/phones.json: each by its IPA, its kind, its
                              place and manner, its shapes and its own numbers) and the rules' numbers (rules-2.4.json)
      segments             -- phones (German SAMPA) and durations for the gesture rules in v24/segments
      phones, marks        -- IPA into that SAMPA, what each mark makes of the letter it is written on, and the pause
                              2.4's rules begin a sequence with
      made, airstreams     -- the shapes of the IPA's sounds a speaker's file has none of, made from its own; and what
                              moves an ejective's, an implosive's or a click's air
      hisses, parting      -- a hiss's passage, from people's flow and pressure; and how far, and when, folds the air moves
                              are parted for a voiceless sound, read on the engine (voices/voice-returns.json)
      places               -- (not in a page) the trunk's places by their names, as scripts/lib/places.mjs finds them
      npy, speech2vocaltract -- NumPy's arrays read; the speech2vocaltract corpus (English, Korean, Brazilian Portuguese:
                              phones and the tract's parameters VocalTractLab made of them), described by languages/
      cholesky             -- the symmetric linear solves used by several fits
      carry                -- shapes carried by their area functions and checked by resonance
      blend                -- a singer's body weighed from any number of speakers' files (voices/speakers.json)
      vowel_space          -- every IPA vowel at its place on the chart, a speaker's shape there from its own vowels
                              (languages/vowel-space.json)
      espeak, ssml         -- (feature espeak) SSML read aloud: eSpeak NG's phones and timing, the score and its prosody
      f0_targets           -- a read contour's F0 targets: those whose approach on the engine passes nearest it
      corpora, timing, accents, laws
                           -- recorded speakers beside whom the reader is measured (languages/corpora.json); how they time
                              each sound by its stress and its place (languages/timing.json), and how high each vowel
                              stands (languages/accents.json); and the sums both are
      measures             -- a spoken utterance read as the phonetics literature measures speech, recorded or the engine's
      recorded             -- (feature espeak) a recorded sentence with the reader's own phones on it
      still                -- the tract at rest: its resonances on the engine's network, held to a time
      resonances           -- where a language's recorded speakers' resonances are heading in each voiced sound, and how
                              they go there (languages/resonances.json), and where a body of its own size does
      fitting              -- the voice's fits: the tract's acoustics on its network in frequency against printed and
                              living tracts, its free parameters' ranges, a bounded search, one scoreboard (vtl-fit) */
/**
    This crate's own folder, where it reads its configuration as it runs (voices/, acoustics/, languages/): the folder
    named by HOME_VARIABLE where one is; else the one it was built in, or, built to be shipped (feature `shipped`), the
    folder SHIPPED_HOME beside the program (research/VOCALWIND_STANDALONE_PLAN.md, 4), so that no path of the machine
    that built it is written into what is shipped. In a browser its files are handed to it under a folder of this name
    (wasm32: public/studio/engines/vocalwind-wasi.js), so that no such path is written into what a page fetches. */
#[cfg(not(target_arch = "wasm32"))]
pub fn home() -> &'static str {
    static HOME: std::sync::OnceLock<String> = std::sync::OnceLock::new();
    HOME.get_or_init(|| match std::env::var(HOME_VARIABLE) {
        Ok(folder) if !folder.is_empty() => folder,
        _ => built_home(),
    })
}
/// The variable naming the folder the engine's files are read from, in place of the one it was built in.
#[cfg(not(target_arch = "wasm32"))]
pub const HOME_VARIABLE: &str = "MUSEBOTS_VOCALTRACT_HOME";
/**
    The folders beside a shipped program that hold the engine's files and its measured speakers'
    (blend::synthesis_home), and the file in the first where the vowels brought are kept (blend.rs BroughtBefore). */
#[cfg(not(target_arch = "wasm32"))]
pub const SHIPPED_HOME: &str = "vocaltract";
#[cfg(not(target_arch = "wasm32"))]
pub const SHIPPED_SYNTHESIS: &str = "synthesis";
#[cfg(not(target_arch = "wasm32"))]
pub const SHIPPED_HEARD: &str = "heard.jsonl";
#[cfg(all(not(target_arch = "wasm32"), not(feature = "shipped")))]
fn built_home() -> String {
    env!("CARGO_MANIFEST_DIR").to_string()
}
#[cfg(all(not(target_arch = "wasm32"), feature = "shipped"))]
fn built_home() -> String {
    beside_program(SHIPPED_HOME)
}
/// A folder of a shipped program's, beside it.
#[cfg(all(not(target_arch = "wasm32"), feature = "shipped"))]
pub fn beside_program(name: &str) -> String {
    let program = std::env::current_exe().expect("the program's own path");
    program.parent().expect("the program's folder").join(name).to_string_lossy().into_owned()
}
#[cfg(target_arch = "wasm32")]
pub fn home() -> &'static str {
    "/vocaltract"
}

mod airflow;
mod cholesky;
mod lowpass;
pub mod accents;
pub mod ahead;
pub mod airstreams;
pub mod blend;
pub mod borrowed;
pub mod carry;
pub mod chance;
#[cfg(feature = "espeak")]
pub mod chart;
pub mod children;
pub mod constants;
pub mod coils;
pub mod corpora;
#[path = "tally/voice.rs"]
mod counted;
pub mod crossings;
pub mod counters;
#[cfg(feature = "espeak")]
pub mod espeak;
pub mod environment;
pub mod f0_targets;
pub mod fitting;
pub mod fold_law;
pub mod geometry;
pub mod gestural;
pub mod heading;
pub mod hisses;
pub mod made;
pub mod iir;
pub mod inventory;
pub mod joined;
pub mod laws;
pub mod leans;
pub mod live;
pub mod lower_tract;
pub mod manner;
pub mod marks;
pub mod measures;
pub mod mouthful;
pub mod muscles;
pub mod nasals;
pub mod npy;
#[cfg(feature = "espeak")]
pub mod part;
pub mod parting;
pub mod phones;
pub mod phrasing;
pub mod pieces;
pub mod postures;
#[cfg(feature = "espeak")]
pub mod recorded;
pub mod resonances;
pub mod still;
pub mod rhythm;
pub mod rng;
pub mod rules;
#[cfg(feature = "espeak")]
pub mod scoreboard;
pub mod segments;
pub mod sing;
pub mod singers;
pub mod speaking;
pub mod speech2vocaltract;
pub mod stream;
pub mod splines;
#[cfg(feature = "espeak")]
pub mod ssml;
pub mod surface;
pub mod tally;
pub mod timing;
pub mod technique;
pub mod v24;
pub mod varieties;
pub mod vowel_space;
pub mod weights;
pub mod whisper;
pub mod xml;
pub mod yin;

/// Read a typed JSON document, keeping the source path on both kinds of error.
pub fn read_json<T: serde::de::DeserializeOwned>(path: impl AsRef<std::path::Path>) -> Result<T, String> {
    musebots_registry::read_document(path.as_ref(), |text| serde_json::from_str(text))
}

/// Quote a field on the stream and intonation wires, retaining their hexadecimal control escapes.
pub fn quoted(s: &str) -> String {
    let mut o = String::from("\"");
    for c in s.chars() {
        match c {
            '"' => o += "\\\"",
            '\\' => o += "\\\\",
            c if c < ' ' => o += &format!("\\u{:04x}", c as u32),
            c => o.push(c),
        }
    }
    o + "\""
}
