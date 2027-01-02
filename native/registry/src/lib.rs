// The registry's reader in Rust (registry/README.md; research/CONSOLIDATION_PLAN.md, 3), as registry/registry.js reads
// it: every value an instrument, its player, the physics, a method or a test takes, each with where it came from. An
// object's or player's value is found on its node, else up its line through the graph of kinds (`is`: one kind, or
// several in order; the line is native/wind-types' Tree's, the registry's graph in Rust); a `strings.*` rule is read
// with the asking node's own values; a derived value computed by its equation (equations.rs) from its inputs; a value
// passed down by a law (`passes`) scaled to the asking node and said to be borrowed. Held by the registry's test to
// registry.js on every value of every node, every setting, every measure of perception and every equation's checks
// (test/registry.test.mjs). It takes the place of registry/registry.py and registry/equations.py, which are archived
// once no Python reads them (research/CONSOLIDATION_PLAN.md, 5).
// Its pure equations (air, pitch, reeds, room), its units (units, as public/shared/units.js names them) and its one splitmix64 (random) are had alone, with no dependency, by an engine that takes the crate without its
// default feature `files` (Cargo.toml); they take the registry's own constants (`own`, written at this crate's build
// from registry/physics/constants.json by build.rs).
pub mod air;
#[cfg(feature = "anatomy")]
pub mod anatomy;
pub mod arithmetic;
pub mod complex;
/** Integer display precisions and process conventions from computing.json. */
pub mod computing {
    include!(concat!(env!("OUT_DIR"), "/computing.rs"));
}
pub mod flare;
pub mod column;
pub mod cap;
pub mod outside;
pub mod real;
pub mod tonehole;
pub mod embouchure;
pub mod junction;
pub mod batches;
pub mod transducer;
pub mod fourier;
pub mod window;
pub mod wave;
pub mod workspace;
#[cfg(feature = "number-text")]
pub mod number;
pub mod fingerprint;
pub mod pitch;
pub mod quadrature;
pub mod random;
pub mod reeds;
pub mod room;
pub mod units;
pub mod midi;

/// Read and label a document while leaving its parser and floating-point settings to the caller.
pub fn read_document<T, E: std::fmt::Display>(path: &std::path::Path, parse: impl FnOnce(&str) -> Result<T, E>) -> Result<T, String> {
    let text = std::fs::read_to_string(path).map_err(|e| format!("{}: {e}", path.display()))?;
    parse(&text).map_err(|e| format!("{}: {e}", path.display()))
}

#[cfg(feature = "files")]
pub mod constants;
#[cfg(feature = "files")]
pub mod equations;
#[cfg(feature = "files")]
pub mod json;
#[cfg(feature = "files")]
mod reader;
#[cfg(feature = "files")]
pub mod schema;
#[cfg(feature = "index")]
pub mod index;
#[cfg(feature = "files")]
pub use reader::*;
#[cfg(feature = "catalog")]
pub mod add;
#[cfg(feature = "catalog")]
pub mod agreement;
#[cfg(feature = "catalog")]
pub mod biblio;
#[cfg(feature = "catalog")]
pub mod catalog;
#[cfg(feature = "catalog")]
pub mod fed;
#[cfg(feature = "catalog")]
pub mod import;
#[cfg(feature = "catalog")]
pub mod instances;
#[cfg(feature = "catalog")]
pub mod record_units;
#[cfg(feature = "catalog")]
pub mod refile;
#[cfg(feature = "catalog")]
pub mod twice;
#[cfg(feature = "catalog")]
pub mod zotero;
#[cfg(feature = "catalog")]
pub mod figure;
#[cfg(feature = "files")]
pub mod format;
#[cfg(feature = "catalog")]
pub mod view;
#[cfg(feature = "typed")]
pub mod dimensions;
#[cfg(feature = "typed")]
pub mod exchange;
#[cfg(feature = "typed")]
pub mod formula;
#[cfg(feature = "typed")]
pub mod quantity;
#[cfg(all(feature = "files", feature = "typed"))]
mod typed;

/// The registry's physics typed: every constant of registry/physics/constants.json a quantity of its dimension (build/typed.rs).
#[cfg(feature = "typed")]
pub mod physics {
    /// registry/physics/constants.json's constants, each in the SI's base units, with what it is, its kind, its unit and its source.
    pub mod constants {
        include!(concat!(env!("OUT_DIR"), "/constants.rs"));
    }
}

/// The registry's constants its own equations take, each with what it is, its unit and its source.
pub mod own {
    include!(concat!(env!("OUT_DIR"), "/own.rs"));
}
