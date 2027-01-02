/*!
    The typed layer's written half (research/CODEBASE_RULES_PLAN.md, T2), at the crate's build where its feature `typed`
    is on. From registry/physics/units.json: `Dim`, the dimensions over its seven bases in its order, and what a product,
    a quotient and a square root make of them; each of its quantities' names, a dimension; each of its logarithmic
    units, a type; its definitions; and its table of units, for the typed reader (`UNITS`). From
    registry/physics/constants.json: every constant, typed by its unit and given in the SI's base units -- a
    logarithmic one in its unit, a counted one a whole number -- with what it is, its kind, its unit and its source. A
    unit the reader does not read, a power that is not whole, one name for two dimensions, a count that is not whole:
    each refuses the build, naming it. */
use crate::dimensions::{Offset, Prefix, Reading, Symbol, Units};
use serde_json::{Map, Value};
use std::fmt::Write as _;
use std::fs;
use std::path::Path;

/// The type of every quantity of dimension one: the SI's powers do not tell an angle from a share (the plan, T2).
const RATIO: &str = "Ratio";

/// The names the quantity module gives itself, which no name of units.json may take.
const TAKEN: &[&str] = &["Quantity", "Log", "Logarithmic", "Dimension", "Times", "Over", "Halved", "Unit", "Dim", "UNITS"];

/// A line of units.json -- a unit or a counted noun -- owned: the table borrows from it.
struct Line {
    name: String,
    powers: Vec<f64>,
    factor: f64,
    logarithmic: bool,
    prefixed: bool,
    count: bool,
    offset: Option<f64>,
    quantity: String,
}

/// What units.json says: its bases in order, its lines, its prefixes and its definitions.
struct Said {
    bases: Vec<String>,
    lines: Vec<Line>,
    prefixes: Vec<(String, f64)>,
    zero: f64,
    one: f64,
    root: f64,
}

/// A dimension units.json names: its type's name, the name as units.json writes it, its powers, and whether a unit of factor one names it.
struct Named {
    name: String,
    said: String,
    powers: Vec<f64>,
    coherent: bool,
}

/// A logarithmic unit's type: its name, its symbol, what units.json says it measures.
struct Marker {
    name: String,
    symbol: String,
    quantity: String,
}

/// The types the build names.
struct Names {
    dimensions: Vec<Named>,
    markers: Vec<Marker>,
}

/** Definitions are also needed by the bare equations in audio and WebAssembly.
    Only the typed build needs the dimension algebra and interchange tables. */
pub fn write(registry: &Path, out: &Path, typed: bool) {
    let units_path = registry.join("physics").join("units.json");
    let constants_path = registry.join("physics").join("constants.json");
    let units_text = read(&units_path);
    let source = json(&units_path, &units_text);
    let said = Said::of(&source, &units_text);
    let arithmetic = format!(
        "pub const ZERO: f64 = {};\npub const ONE: f64 = {};\npub const HALF: f64 = {};\n",
        float(said.zero), float(said.one), float(said.root)
    );
    fs::write(out.join("arithmetic.rs"), arithmetic).expect("arithmetic.rs written");
    scales(&source, out);
    computing(registry, out);
    midi(registry, out);
    if !typed {
        return;
    }
    let bases: Vec<&str> = said.bases.iter().map(String::as_str).collect();
    let symbols: Vec<Symbol<'_>> = said
        .lines
        .iter()
        .filter(|line| line.offset.is_none())
        .map(|line| Symbol { name: &line.name, powers: &line.powers, factor: line.factor, logarithmic: line.logarithmic, prefixed: line.prefixed, count: line.count })
        .collect();
    let prefixes: Vec<Prefix<'_>> = said.prefixes.iter().map(|(name, factor)| Prefix { name, factor: *factor }).collect();
    let offsets: Vec<Offset<'_>> = said
        .lines
        .iter()
        .filter_map(|line| line.offset.map(|offset| Offset { name: &line.name, powers: &line.powers, factor: line.factor, offset }))
        .collect();
    let table = Units { bases: &bases, symbols: &symbols, prefixes: &prefixes, offsets: &offsets, zero: said.zero, one: said.one, root: said.root };
    let names = Names::of(&said);
    fs::write(out.join("quantities.rs"), quantities(&said, &names, &table)).expect("quantities.rs written");
    fs::write(out.join("links.rs"), links(&source, &table)).expect("links.rs written");
    let constants = json(&constants_path, &read(&constants_path));
    fs::write(out.join("constants.rs"), constants_rs(&constants, &table, &names)).expect("constants.rs written");
}

/** Only exact identifiers go in the exchange table. Derivations use the same registry reader as typed constants. */
fn links(source: &Value, table: &Units<'_>) -> String {
    let mut out = String::from("pub static LINKS: &[Link] = &[\n");
    let mut seen = std::collections::BTreeSet::new();
    let mut add = |name: &str, qudt: &str, om: Option<&str>| {
        assert!(seen.insert(name.to_string()) && table.read(name).is_some(), "duplicate or unknown unit {name}");
        let identifier = |v:&str| !v.is_empty() && v.bytes().all(|c| c.is_ascii_alphanumeric() || c == b'_' || c == b'-');
        assert!(qudt.strip_prefix("http://qudt.org/vocab/unit/").is_some_and(identifier), "invalid QUDT unit for {name}");
        let symbol = om.map(|reference| {
            let (cd,name)=reference.split_once('#').expect("OpenMath content dictionary and symbol");
            assert!(identifier(cd) && identifier(name), "invalid OpenMath symbol {reference}");
            (cd,name)
        });
        let _ = writeln!(out, "Link {{ unit:{name:?}, qudt:{qudt:?}, symbol:{symbol:?} }},");
    };
    for (name, line) in object(&source["units"], "units") {
        if let Some(iri) = line["qudt"].as_str() { add(name, iri, line["openMath"].as_str()); }
    }
    if let Some(extra) = source["compoundQudt"].as_object() {
        for (name, iri) in extra { add(name, iri.as_str().expect("QUDT identifier"), None); }
    }
    out.push_str("];\n");
    out
}

/** Numeric exports for native code and worklets. The source is the typed
unit table, with format bounds supplied by the Rust primitive types. */
fn scales(source: &Value, out: &Path) {
    let read = |group: &str, name: &str, key: &str| {
        source[group][name][key].as_f64().filter(|n| n.is_finite() && *n > 0.0)
            .unwrap_or_else(|| panic!("expected a positive {key} in units.json {group}.{name}"))
    };
    let unit = |name| read("units", name, "factor");
    let prefix = |name| read("prefixes", name, "factor");
    let definition = |name| read("definitions", name, "value");
    let count = |name| {
        let value = definition(name);
        assert!(value.fract() == 0.0 && value <= f64::from(u32::MAX), "units.json {name} must be a whole count on wasm32");
        value
    };
    let one = definition("one");
    let two = one + one;
    let milli = prefix("m");
    let deci = prefix("d");
    let kilo = prefix("k");
    let mega = one / prefix("u");
    let octave = definition("semitones-per-octave");
    let cents = definition("cents-per-semitone");
    let inch = definition("millimetres-per-inch");
    let turn = std::f64::consts::TAU / unit("°");
    let mib = unit("MiB");
    let conversions = [
        ("MEL_CORNER_HZ", definition("mel-corner-hz")),
        ("MEL_PER_DECADE", definition("mel-per-decade")),
        ("MM_PER_M", one / milli),
        ("CM_PER_M", one / prefix("c")),
        ("MS_PER_SECOND", one / milli),
        ("PERCENT", one / unit("%")),
        ("DB_PER_BEL", one / deci),
        ("DB_AMPLITUDE", two / deci),
        ("SEMITONES_PER_OCTAVE", octave),
        ("CENTS_PER_SEMITONE", cents),
        ("CENTS_PER_OCTAVE", octave * cents),
        ("OCTAVE_RATIO", two),
        ("MIDI_A4", definition("midi-a4")),
        ("MIDI_MIDDLE_C", definition("midi-middle-c")),
        ("MIDDLE_C_OCTAVE", definition("middle-c-octave")),
        ("LETTERS_PER_OCTAVE", definition("letters-per-octave")),
        ("DPA_PER_KPA", kilo / deci),
        ("DPA_PER_CM_H2O", definition("pascal-per-cm-water") / deci),
        ("SECONDS_PER_MINUTE", unit("min")),
        ("SECONDS_PER_HOUR", definition("seconds-per-hour")),
        ("SECONDS_PER_DAY", definition("seconds-per-day")),
        ("DEGREES_PER_TURN", turn),
        ("PI_PER_TURN", two),
        ("LITRES_PER_CUBIC_METRE", one / unit("L")),
        ("NS_PER_SECOND", kilo * mega),
        ("PA_PER_KPA", kilo),
        ("DEGREES_PER_RADIAN", turn / std::f64::consts::TAU),
        ("NS_PER_MS", mega),
        ("MM_PER_INCH", inch),
        ("POINTS_PER_INCH", inch * milli / unit("pt")),
        ("MONTHS_PER_YEAR", count("months-per-year")),
        ("QUARTERS_PER_WHOLE", count("quarters-per-whole")),
        ("STEREO_CHANNELS", two),
        ("RENDER_QUANTUM", count("render-quantum")),
        ("UINT8_MAX", f64::from(u8::MAX)),
        ("UINT32_MAX", f64::from(u32::MAX)),
        ("INT32_MAX", f64::from(i32::MAX)),
        ("FLOAT32_MAX", f64::from(f32::MAX)),
        ("FLOAT32_MIN_NORMAL", f64::from(f32::MIN_POSITIVE)),
        ("DECADE", one / deci),
        ("DOUBLING", two),
        ("BYTES_PER_MIB", mib),
        ("BYTES_PER_KIB", mib.sqrt()),
        ("KILO", kilo),
        ("MEGA", mega),
        ("PPM_PER_ONE", one / unit("ppm")),
        ("UTF8_BYTES_PER_UNIT_MOST", count("utf8-bytes-per-unit-most")),
    ];
    let mut code = String::new();
    for (name, value) in conversions {
        writeln!(code, "pub const {name}: f64 = {};", float(value)).unwrap();
    }
    code.push_str("#[cfg(feature = \"files\")]\npub const SCALES: &[(&str, f64)] = &[\n");
    for (name, _) in conversions {
        writeln!(code, "    ({name:?}, {name}),").unwrap();
    }
    for name in ["HALF", "QUARTER"] {
        writeln!(code, "    ({name:?}, crate::arithmetic::{name}),").unwrap();
    }
    code.push_str("];\n");
    fs::write(out.join("scales.rs"), code).expect("unit conversions written");
}

impl Said {
    fn of(units: &Value, text: &str) -> Said {
        let definition = |name: &str| {
            units["definitions"][name]["value"].as_f64().unwrap_or_else(|| panic!("registry: units.json's definitions.{name} is no number"))
        };
        let (zero, one, root) = (definition("zero"), definition("one"), definition("sqrt"));
        let bases = in_order(text, object(&units["bases"], "bases"));
        let powers = |line: &Value| -> Vec<f64> { bases.iter().map(|base| line["powers"][base.as_str()].as_f64().unwrap_or(zero)).collect() };
        let mut lines: Vec<Line> = object(&units["units"], "units")
            .iter()
            .map(|(name, line)| Line {
                name: name.clone(),
                powers: powers(line),
                factor: line["factor"].as_f64().unwrap_or(one),
                logarithmic: line["logarithmic"].as_bool().unwrap_or(false),
                prefixed: line["prefixed"].as_bool().unwrap_or(false),
                count: false,
                offset: line["offset"].as_f64(),
                quantity: line["quantity"].as_str().unwrap_or_default().to_string(),
            })
            .collect();
        lines.extend(object(&units["counts"]["one"], "counts.one").keys().map(|noun| Line {
            name: noun.clone(),
            powers: vec![zero; bases.len()],
            factor: one,
            logarithmic: false,
            prefixed: false,
            count: true,
            offset: None,
            quantity: String::new(),
        }));
        let prefixes = object(&units["prefixes"], "prefixes")
            .iter()
            .map(|(name, prefix)| (name.clone(), prefix["factor"].as_f64().unwrap_or_else(|| panic!("registry: units.json's prefix {name} has no factor"))))
            .collect();
        Said { bases, lines, prefixes, zero, one, root }
    }
}

impl Names {
    fn of(said: &Said) -> Names {
        let mut dimensions: Vec<Named> = vec![];
        for line in said.lines.iter().filter(|line| !line.count && !line.logarithmic && line.offset.is_none()) {
            let Some((name, words)) = type_name(&line.quantity) else { continue };
            let coherent = line.factor == said.one;
            match dimensions.iter_mut().find(|named| named.name == name) {
                Some(named) if named.powers != line.powers => panic!("registry: units.json names two dimensions {words}"),
                Some(named) => named.coherent |= coherent,
                None => dimensions.push(Named { name, said: words, powers: line.powers.clone(), coherent }),
            }
        }
        if !dimensions.iter().any(|named| named.name == RATIO && named.powers.iter().all(|power| *power == said.zero)) {
            panic!("registry: units.json names no quantity of dimension one {RATIO}, the type of every quantity of dimension one");
        }
        let markers: Vec<Marker> = said
            .lines
            .iter()
            .filter(|line| line.logarithmic)
            .map(|line| Marker { name: capitalised(&line.name), symbol: line.name.clone(), quantity: line.quantity.clone() })
            .collect();
        let mut all: Vec<&str> = TAKEN.to_vec();
        all.extend(dimensions.iter().map(|named| named.name.as_str()));
        all.extend(markers.iter().map(|marker| marker.name.as_str()));
        for (k, name) in all.iter().enumerate() {
            if all[..k].contains(name) {
                panic!("registry: units.json gives the name {name} to two types");
            }
        }
        Names { dimensions, markers }
    }

    /// The type of a dimension: Ratio for dimension one, else the name units.json gives it (a coherent unit's first), else its powers.
    fn dimension(&self, powers: &[f64], zero: f64) -> String {
        if powers.iter().all(|power| *power == zero) {
            return RATIO.to_string();
        }
        let same = |named: &&Named| named.powers == powers;
        let coherent = self.dimensions.iter().filter(same).find(|named| named.coherent);
        coherent.or_else(|| self.dimensions.iter().find(same)).map(|named| named.name.clone()).unwrap_or_else(|| dim(powers, zero))
    }
}

fn quantities(said: &Said, names: &Names, table: &Units<'_>) -> String {
    let params: Vec<String> = said.bases.iter().map(|base| capitalised(base)).collect();
    if params.iter().enumerate().any(|(k, param)| params[..k].contains(param)) {
        panic!("registry: units.json's bases {} are not told apart by their first letters' case", said.bases.join(", "));
    }
    let each = |made: &dyn Fn(&str) -> String| params.iter().map(|param| made(param)).collect::<Vec<_>>().join(", ");
    let root = table.one / table.root;
    if root.fract() != table.zero || root <= table.zero {
        panic!("registry: units.json's definitions.sqrt is no whole number's reciprocal");
    }
    let root = format!("typenum::P{}", root as u64);
    let mut out = String::new();
    let o = &mut out;
    let _ = writeln!(o, "/// A dimension: its power of each of the SI's base units, as registry/physics/units.json orders them ({}).", said.bases.join(", "));
    let _ = writeln!(o, "pub struct Dim<{}>(core::marker::PhantomData<({})>);", each(&|p| p.into()), each(&|p| p.into()));
    let _ = writeln!(
        o,
        "impl<{}> Dimension for Dim<{}> {{ const POWERS: &'static [i64] = &[{}]; }}",
        each(&|p| format!("{p}: typenum::Integer")),
        each(&|p| p.into()),
        each(&|p| format!("{p}::I64"))
    );
    for (operation, bound, output) in [("Times", "core::ops::Add", "typenum::Sum"), ("Over", "core::ops::Sub", "typenum::Diff")] {
        let _ = writeln!(
            o,
            "impl<{}, {}> {operation}<Dim<{}>> for Dim<{}> where {} {{ type Output = Dim<{}>; }}",
            each(&|p| format!("L{p}")),
            each(&|p| format!("R{p}")),
            each(&|p| format!("R{p}")),
            each(&|p| format!("L{p}")),
            each(&|p| format!("L{p}: {bound}<R{p}>")),
            each(&|p| format!("{output}<L{p}, R{p}>"))
        );
    }
    let _ = writeln!(
        o,
        "impl<{}> Halved for Dim<{}> where {} {{ type Output = Dim<{}>; }}",
        each(&|p| p.into()),
        each(&|p| p.into()),
        each(&|p| format!("{p}: typenum::PartialDiv<{root}>")),
        each(&|p| format!("typenum::PartialQuot<{p}, {root}>"))
    );
    for named in &names.dimensions {
        let _ = writeln!(o, "/// The dimension of a {} (registry/physics/units.json).", named.said);
        let _ = writeln!(o, "pub type {} = {};", named.name, dim(&named.powers, said.zero));
    }
    for marker in &names.markers {
        let _ = writeln!(o, "/// {}, a logarithmic unit: {} (registry/physics/units.json).", marker.symbol, words(&marker.quantity));
        let _ = writeln!(o, "pub struct {};", marker.name);
        let _ = writeln!(o, "impl Unit for {} {{ const SYMBOL: &'static str = {:?}; }}", marker.name, marker.symbol);
    }
    let _ = writeln!(o, "use crate::arithmetic as definitions;");
    let _ = writeln!(o, "/// registry/physics/units.json's units, as the typed reader reads one (crate::dimensions).");
    let _ = writeln!(o, "pub static UNITS: crate::dimensions::Units<'static> = crate::dimensions::Units {{");
    let _ = writeln!(o, "    bases: &{:?},", table.bases);
    let _ = writeln!(o, "    symbols: &[");
    for symbol in table.symbols {
        let _ = writeln!(
            o,
            "        crate::dimensions::Symbol {{ name: {:?}, powers: &[{}], factor: {}, logarithmic: {}, prefixed: {}, count: {} }},",
            symbol.name,
            floats(symbol.powers),
            float(symbol.factor),
            symbol.logarithmic,
            symbol.prefixed,
            symbol.count
        );
    }
    let _ = writeln!(o, "    ],");
    let prefixes: Vec<String> = table.prefixes.iter().map(|p| format!("crate::dimensions::Prefix {{ name: {:?}, factor: {} }}", p.name, float(p.factor))).collect();
    let _ = writeln!(o, "    prefixes: &[{}],", prefixes.join(", "));
    let offsets: Vec<String> = table
        .offsets
        .iter()
        .map(|u| format!("crate::dimensions::Offset {{ name: {:?}, powers: &[{}], factor: {}, offset: {} }}", u.name, floats(u.powers), float(u.factor), float(u.offset)))
        .collect();
    let _ = writeln!(o, "    offsets: &[{}],", offsets.join(", "));
    let _ = writeln!(o, "    zero: definitions::ZERO,\n    one: definitions::ONE,\n    root: definitions::HALF,\n}};");
    out
}

fn constants_rs(constants: &Value, table: &Units<'_>, names: &Names) -> String {
    let mut out = String::from("use crate::quantity::*;\n");
    for (id, entry) in object(&constants["constants"], "constants") {
        let unit = entry["unit"].as_str().unwrap_or_else(|| panic!("registry: constant {id} is in no one unit"));
        let reading = table.read(unit).unwrap_or_else(|| panic!("registry: constant {id}: {unit:?} is not a unit registry/physics/units.json reads"));
        let typed = Typed { id, unit, reading: &reading, table, names };
        let (kind, made) = typed.of(&entry["value"]);
        let said = |key: &str| entry[key].as_str().map(words);
        let source: Vec<String> = [said("source"), said("at")].into_iter().flatten().collect();
        let source = if source.is_empty() { "no source".to_string() } else { source.join(", ") };
        let _ = writeln!(out, "/// {} ({}; {unit}; {source}).", said("note").unwrap_or_default(), said("kind").unwrap_or_default());
        let _ = writeln!(out, "pub const {}: {kind} = {made};", rust_name(id));
    }
    out
}

/// A constant being typed: its id, its unit and its unit read.
struct Typed<'t> {
    id: &'t str,
    unit: &'t str,
    reading: &'t Reading<'t>,
    table: &'t Units<'t>,
    names: &'t Names,
}

impl Typed<'_> {
    /// A value's type and the expression that makes it: a number's, or a list's, its members of one type.
    fn of(&self, value: &Value) -> (String, String) {
        match value {
            Value::Number(number) => self.number(number.as_f64().expect("a JSON number read as a double")),
            Value::Array(items) => {
                let each: Vec<(String, String)> = items.iter().map(|item| self.of(item)).collect();
                let kind = each.first().map(|(kind, _)| kind.clone()).unwrap_or_else(|| panic!("registry: constant {} is an empty list", self.id));
                if each.iter().any(|(other, _)| *other != kind) {
                    panic!("registry: constant {} is a list whose members differ in kind", self.id);
                }
                let made: Vec<String> = each.into_iter().map(|(_, made)| made).collect();
                (format!("[{kind}; {}]", made.len()), format!("[{}]", made.join(", ")))
            }
            _ => panic!("registry: constant {} is neither a number nor a list of numbers", self.id),
        }
    }

    fn number(&self, value: f64) -> (String, String) {
        let zero = self.table.zero;
        if !self.reading.logarithmic.is_empty() {
            let marker = self.names.markers.iter().find(|marker| marker.symbol == self.unit.trim()).unwrap_or_else(|| {
                panic!("registry: constant {}: {} is not one logarithmic unit alone, the one kind of logarithmic constant typed", self.id, self.unit)
            });
            return (format!("Logarithmic<{}>", marker.name), format!("Quantity::registered({})", float(value)));
        }
        if self.reading.count {
            if value.fract() != zero || value < zero {
                panic!("registry: constant {}: a count of {} that is not whole", self.id, self.unit);
            }
            return ("usize".to_string(), format!("{}", value as u64));
        }
        if self.reading.powers.iter().any(|power| power.fract() != zero) {
            panic!("registry: constant {}: {} has a power that is not whole, which no dimension's type has yet", self.id, self.unit);
        }
        let si = self.reading.in_si(value).expect("a unit that is not logarithmic");
        (format!("Quantity<{}>", self.names.dimension(&self.reading.powers, zero)), format!("Quantity::registered({})", float(si)))
    }
}

/**
    The keys of units.json's bases in the file's order. serde_json's map keeps no order here: its `preserve_order` would
    reorder every map of every crate built beside this one (src/json.rs), and this build takes no other reader. So each
    base is placed by where its key first stands after `"bases"`, before any value's key can be its name. */
fn in_order(text: &str, bases: &Map<String, Value>) -> Vec<String> {
    let from = text.find("\"bases\"").expect("registry: units.json has its bases");
    let mut placed: Vec<(usize, String)> = bases
        .keys()
        .map(|base| (text[from..].find(&format!("\"{base}\"")).expect("registry: each base's key in units.json"), base.clone()))
        .collect();
    placed.sort();
    placed.into_iter().map(|(_, base)| base).collect()
}

/// A quantity's name as units.json writes it, before any colon, and its type's name: None for a description ("a share of a whole").
fn type_name(quantity: &str) -> Option<(String, String)> {
    let said = quantity.split(':').next()?.trim();
    let words: Vec<&str> = said.split_whitespace().collect();
    let described = matches!(words.first(), None | Some(&"a") | Some(&"an"));
    if described || !said.chars().all(|c| c.is_ascii_alphabetic() || c == ' ') {
        return None;
    }
    Some((words.iter().map(|word| capitalised(word)).collect(), said.to_string()))
}

fn capitalised(word: &str) -> String {
    let mut chars = word.chars();
    chars.next().map(|first| first.to_uppercase().chain(chars).collect()).unwrap_or_default()
}

/// A dimension's type written by its powers.
fn dim(powers: &[f64], zero: f64) -> String {
    let each: Vec<String> = powers
        .iter()
        .map(|power| match power.partial_cmp(&zero) {
            Some(core::cmp::Ordering::Greater) => format!("typenum::P{}", *power as u64),
            Some(core::cmp::Ordering::Less) => format!("typenum::N{}", -*power as u64),
            _ => "typenum::Z0".to_string(),
        })
        .collect();
    format!("Dim<{}>", each.join(", "))
}

fn rust_name(id: &str) -> String {
    let name = id.to_uppercase().replace(['-', '.'], "_");
    if !name.starts_with(|c: char| c.is_ascii_alphabetic()) || !name.chars().all(|c| c.is_ascii_alphanumeric() || c == '_') {
        panic!("registry: constant {id} has no name Rust can write");
    }
    name
}

fn words(text: &str) -> String {
    text.split_whitespace().collect::<Vec<_>>().join(" ")
}

fn float(value: f64) -> String {
    format!("{value:?}")
}

fn floats(values: &[f64]) -> String {
    values.iter().map(|value| float(*value)).collect::<Vec<_>>().join(", ")
}

/** Protocol assignments are unsigned integers. UMP packet lengths are
    counts, MPE identifiers are octets and Flex tempo is measured in seconds. */
fn midi(registry: &Path, out: &Path) {
    fn emit(code: &mut String, id: &str, keys: &Value) {
        assert!(id.bytes().all(|b| b.is_ascii_alphanumeric() || b == b'_'), "invalid MIDI identifier {id}");
        if let Some(fields) = keys.as_object() {
            writeln!(code, "pub mod {} {{", id.to_ascii_lowercase()).unwrap();
            for (key, value) in fields {
                emit(code, key, value);
            }
            writeln!(code, "}}").unwrap();
            return;
        }
        let field = id.to_ascii_uppercase();
        if let Some(items) = keys.as_array() {
            let ty = match id {
                "WORDS" => "usize",
                "PROFILE" | "GM" | "GS" | "XG" | "GM_MASK" | "GS_MASK" | "XG_MASK" => "u8",
                _ => panic!("unrecognized MIDI sequence {id}"),
            };
            let data = items.iter().map(|n| n.as_u64().expect("MIDI layout integer")).collect::<Vec<_>>();
            writeln!(code, "pub const {field}: [{ty}; {}] = {data:?};", data.len()).unwrap();
        } else if id == "TEMPO_UNIT_SECONDS" {
            let duration = keys.as_f64().filter(|s| *s > 0.0).expect("positive UMP tempo unit");
            writeln!(code, "pub const {field}: f64 = {};", float(duration)).unwrap();
        } else {
            let n = keys.as_u64().unwrap_or_else(|| panic!("expected an unsigned MIDI value for {id}"));
            writeln!(code, "pub const {field}: u32 = {n};").unwrap();
        }
    }
    let path = registry.join("method/midi.json");
    let source = json(&path, &read(&path));
    let settings = &source["methods"]["midi-format"]["settings"];
    let mut code = String::new();
    for (name, entry) in settings.as_object().expect("MIDI wire settings") {
        assert_eq!(entry["unit"], "1", "wire format {name} unit");
        emit(&mut code, name, &entry["value"]);
    }
    fs::write(out.join("midi.rs"), code).expect("MIDI definitions written");
}

fn computing(registry: &Path, out: &Path) {
    let path = registry.join("method/computing.json");
    let source = json(&path, &read(&path));
    let path = registry.join("method/command-line.json");
    let cli = json(&path, &read(&path));
    let mut code = String::new();
    let mut origins = String::from("#[cfg(feature = \"catalog\")]\npub(crate) fn method(name: &str) -> Option<&'static str> {\n    Some(match name {\n");
    let mut register = |name: &str, method: &str| writeln!(origins, "        {name:?} => {method:?},").unwrap();
    for (method, key, name, unit, kind) in [
        ("arithmetic", "agmSteps", "AGM_STEPS", "1", "usize"),
        ("random-source", "mulberryStep", "MULBERRY_STEP", "1", "u32"),
        ("random-source", "mulberryOdd", "MULBERRY_ODD", "1", "u32"),
        ("rounding", "coarse", "COARSE", "digits", "usize"),
        ("rounding", "brief", "BRIEF", "digits", "usize"),
        ("rounding", "said", "SAID", "digits", "usize"),
        ("rounding", "fine", "FINE", "digits", "usize"),
        ("rounding", "settled", "SETTLED", "digits", "usize"),
        ("rounding", "settledFine", "SETTLED_FINE", "digits", "usize"),
        ("command-line", "checkoutDigits", "CHECKOUT_DIGITS", "digits", "usize"),
        ("command-line", "programDigits", "PROGRAM_DIGITS", "digits", "usize"),
        ("command-line", "buildJobs", "BUILD_JOBS", "1", "usize"),
        ("command-line", "buildNice", "BUILD_NICE", "1", "i32"),
        ("command-line", "testJobs", "TEST_JOBS", "1", "usize"),
        ("command-line", "testHung", "TEST_HUNG_SECONDS", "s", "u32"),
        ("command-line", "testStirs", "TEST_STIRS_SECONDS", "s", "u32"),
        ("command-line", "runPoll", "RUN_POLL_SECONDS", "s", "u32"),
        ("command-line", "signalPoll", "SIGNAL_POLL_MS", "ms", "u64"),
        ("command-line", "logBlock", "LOG_BLOCK_BYTES", "bytes", "usize"),
        ("command-line", "shortDigest", "SHORT_DIGITS", "digits", "usize"),
        ("command-line", "archiveDigest", "ARCHIVE_DIGITS", "digits", "usize"),
        ("number-text", "fixedDigits", "FIXED_DIGITS", "digits", "u8"),
        ("number-text", "reprSmall", "REPR_SMALL", "digits", "i32"),
        ("number-text", "reprLarge", "REPR_LARGE", "digits", "i32"),
        ("number-text", "roundingBand", "ROUNDING_BAND", "1", "u32"),
        ("number-text", "objectScan", "OBJECT_SCAN", "1", "usize"),
        ("number-text", "jsonDepth", "JSON_DEPTH", "1", "usize"),
        ("wave-codec", "pcm", "WAVE_PCM", "1", "u16"),
        ("wave-codec", "floating", "WAVE_FLOAT", "1", "u16"),
        ("wave-codec", "extensible", "WAVE_EXTENSIBLE", "1", "u16"),
        ("wave-codec", "monoMask", "WAVE_MONO_MASK", "1", "u32"),
        ("wave-codec", "stereoMask", "WAVE_STEREO_MASK", "1", "u32"),
        ("wave-codec", "plainBytes", "WAVE_PLAIN_BYTES", "bytes", "usize"),
        ("wave-codec", "canonicalBytes", "WAVE_CANONICAL_BYTES", "bytes", "usize"),
        ("wave-codec", "blockSamples", "WAVE_BLOCK_SAMPLES", "samples", "usize"),
        ("kaiser-fir", "halfTaps", "HALF_TAPS_PER_RATIO", "1", "usize"),
        ("kaiser-fir", "sumBlock", "SUM_BLOCK", "1", "usize"),
        ("fourier", "rotationBlock", "FOURIER_ROTATIONS", "coefficients", "usize"),
        ("run-log", "few", "LOG_FEW", "1", "usize"),
        ("run-log", "line", "LOG_CHARS", "1", "usize"),
        ("run-log", "first", "LOG_FIRST", "1", "usize"),
        ("run-log", "last", "LOG_LAST", "1", "usize"),
        ("run-log", "failures", "LOG_FAILURES", "1", "usize"),
        ("run-log", "brief", "BRIEF_CHARS", "1", "usize"),
        ("run-log", "briefFailures", "BRIEF_FAILURES", "1", "usize"),
        ("command-line", "runStartTolerance", "SAME_START", "ms", "i64"),
        ("command-line", "hostNameBytes", "HOST_NAME_BYTES", "bytes", "usize"),
        ("command-line", "runTitleChars", "TITLE_CHARS", "characters", "usize"),
        ("command-line", "usage", "USAGE", "1", "i32"),
        ("command-line", "interrupted", "INTERRUPTED", "1", "i32"),
        ("command-line", "parentPoll", "PARENT_POLL_SECONDS", "s", "u64"),
        ("fit-scheduler", "threads", "FIT_THREADS", "1", "u32"),
        ("fit-scheduler", "grace", "FIT_GRACE_SECONDS", "s", "u64"),
        ("fit-scheduler", "idLength", "FIT_ID_CHARS", "characters", "usize"),
        ("fit-scheduler", "wallDays", "FIT_WALL_DAYS", "1", "u32"),
        ("fit-scheduler", "busy", "FIT_BUSY_SECONDS", "s", "u64"),
        ("fit-scheduler", "tick", "FIT_TICK_SECONDS", "s", "u64"),
        ("fit-scheduler", "sample", "FIT_SAMPLE_MS", "ms", "u64"),
        ("fit-scheduler", "reduction", "FIT_REDUCTION", "1", "usize"),
        ("fit-scheduler", "probeSteps", "FIT_PROBE_STEPS", "1", "usize"),
        ("fit-scheduler", "probeBlocks", "FIT_PROBE_BLOCKS", "1", "usize"),
    ] {
        register(name, method);
        let area = if method == "command-line" { &cli } else { &source };
        let entry = &area["methods"][method]["settings"][key];
        assert_eq!(entry["unit"], unit, "{method}.{key} unit");
        let n = entry["value"].as_u64().unwrap_or_else(|| panic!("{method}.{key} must be an unsigned integer"));
        let reason = entry["reason"].as_str().unwrap_or_else(|| panic!("{method}.{key} has no source"));
        writeln!(code, "/// {method}.{key} ({unit}). {}\npub const {name}: {kind} = {n};", reason.replace('\n', " ")).unwrap();
    }
    for (method, key, name, unit) in [
        ("arithmetic", "epsilon", "EPSILON", "$compared"),
        ("arithmetic", "fineEpsilon", "FINE_EPSILON", "$compared"),
        ("arithmetic", "coarseEpsilon", "COARSE_EPSILON", "$compared"),
        ("arithmetic", "agmTolerance", "AGM_TOLERANCE", "1"),
        ("pitch-tolerance", "within", "PITCH_CENTS", "cents"),
        ("random-source", "normalRadiusFloor", "NORMAL_RADIUS_FLOOR", "share"),
        ("fit-scheduler", "memoryShare", "FIT_MEMORY_SHARE", "share"),
    ] {
        register(name, method);
        let entry = &source["methods"][method]["settings"][key];
        assert_eq!(entry["unit"], unit, "{method}.{key} unit");
        let n = entry["value"].as_f64().unwrap_or_else(|| panic!("{method}.{key} must be a real number"));
        writeln!(code, "pub const {name}: f64 = {n:?};").unwrap();
    }
    let window = &source["methods"]["kaiser-fir"]["settings"];
    for (key, name) in [("beta", "KAISER_BETA"), ("i0Boundary", "I0_BOUNDARY"), ("i0Small", "I0_A"), ("i0Large", "I0_B")] {
        assert_eq!(window[key]["unit"], "1");
        register(name, "kaiser-fir");
        let value = &window[key]["value"];
        if value.is_array() {
            let coefficients: Vec<f64> = serde_json::from_value(value.clone()).expect("Chebyshev coefficients");
            assert!(!coefficients.is_empty());
            writeln!(code, "pub const {name}: [f64; {}] = [{}];", coefficients.len(), floats(&coefficients)).unwrap();
        } else {
            let n = value.as_f64().expect("window constant");
            assert!(n > 0.0 && n.is_finite());
            writeln!(code, "pub const {name}: f64 = {n:?};").unwrap();
        }
    }
    let random = &source["methods"]["random-source"]["settings"];
    let xorshift = &source["methods"]["xorshift32"]["settings"];
    assert_eq!(xorshift["bits"]["value"], u32::BITS);
    for (setting, name, bits, method) in [
        (&xorshift["shifts"], "XORSHIFT32", u32::BITS, "xorshift32"),
        (&random["xorshift64Shifts"], "XORSHIFT64", u64::BITS, "random-source"),
        (&random["xoshiro256Shifts"], "XOSHIRO256", u64::BITS, "random-source"),
        (&random["mulberryShifts"], "MULBERRY", u32::BITS, "random-source"),
        (&random["splitmixShifts"], "SPLITMIX", u64::BITS, "random-source"),
    ] {
        assert_eq!(setting["unit"], "bits");
        let shifts = ["a", "b", "c"].map(|key| {
            let shift = setting["value"][key].as_u64().expect("integer shift");
            assert!((1..u64::from(bits)).contains(&shift), "{name}.{key} must be within the word");
            shift
        });
        register(&format!("{name}_SHIFTS"), method);
        writeln!(code, "pub const {name}_SHIFTS: [u32; {}] = {shifts:?};", shifts.len()).unwrap();
    }
    let mut word = |name: &str, setting: &serde_json::Value, value: &serde_json::Value| {
        assert_eq!(setting["unit"], "1");
        let [hi, lo]: [u32; 2] = serde_json::from_value(value.clone()).expect("high and low words");
        let word = (u64::from(hi) << u32::BITS) | u64::from(lo);
        register(name, "random-source");
        writeln!(code, "pub const {name}: u64 = {word:#x};").unwrap();
    };
    let split = &random["splitmixWords"];
    for key in ["step", "first", "second"] {
        word(&format!("SPLITMIX_{}", key.to_uppercase()), split, &split["value"][key]);
    }
    let offset = &random["xorshift64Offset"];
    word("XORSHIFT64_OFFSET", offset, &offset["value"]);
    code.push_str(&origins);
    code.push_str("        _ => return None,\n    })\n}\n");
    fs::write(out.join("computing.rs"), code).expect("computing.rs written");
}

fn read(path: &Path) -> String {
    println!("cargo:rerun-if-changed={}", path.display());
    fs::read_to_string(path).unwrap_or_else(|e| panic!("registry: {}: {e}", path.display()))
}

fn json(path: &Path, text: &str) -> Value {
    serde_json::from_str(text).unwrap_or_else(|e| panic!("registry: {}: {e}", path.display()))
}

fn object<'v>(value: &'v Value, what: &str) -> &'v Map<String, Value> {
    value.as_object().unwrap_or_else(|| panic!("registry: units.json's or constants.json's {what} is no object"))
}
