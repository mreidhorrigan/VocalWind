/*
    The vowel space (languages/vowel-space.json; research/VOCALWIND_LANGUAGES.md, design 4; the owner, 15 November 2026):
    every IPA vowel at its place on the IPA chart -- its row, its column, its rounding, and its rhoticity (15
    November 2026, enlarge the space or add a dimension where necessary) -- and a
    speaker's shape at any place made from its own vowels at theirs. The tongue, jaw, hyoid and velum (the 17 parameters but the lips')
    interpolated over a triangulation of the anchors by row and column, the lips by row and rounding, as VocalTractLab's
    own subspace factors a vowel (P. Birkholz 2013, PLoS ONE 8(4) e60603, doi:10.1371/journal.pone.0060603, eqs. 3-7;
    src/gestural.rs map_to_vowel_subspace). No search: a place outside the anchors' hull is taken at the hull's nearest
    point, as the engine limits its own subspace's coordinates (limit_vowel_subspace_coord). R-colouring is a measured
    rhotic shape's displacement from the speaker's space where the shape's sound puts it (`anchors.rhotic`), added to a
    place by its rhoticity: [ɝ] [ɜ˞] is [ɜ] coloured, [ɑ˞] [ɑ]. A language's vowels may stand where measured speakers of
    it put them (languages/vowel-places.json, `Places`), spread apart by a clarity (15 November 2026, keep a
    language’s vowels sufficiently distinct for intelligibility). */
use crate::carry;
use crate::coils;
use crate::inventory::{self, language_file, Kind};
use crate::made::HALVINGS;
use crate::marks;
use crate::segments::vowel_shape_on;
use crate::still::Still;
use crate::v24::tract::{LD, LP, NUM_PARAMS, TRX, VO, VS};
use crate::v24::tract::{TractTube, VocalTract};
use crate::varieties;
use serde_json::Value;
use std::collections::BTreeMap;
use std::sync::OnceLock;
use musebots_registry::arithmetic::{HALF, PAIR, QUADRUPLE, TWO};
use musebots_registry::units::CENTS_PER_OCTAVE;

/**
    A vowel's place on the chart: its row, close (0) to open; its column, front (0) to back (2); its rounding,
    unrounded (0) to rounded (1); its rhoticity, none (0) to r-coloured (1); its tongue's root, retracted (-1) to
    advanced (1) from where the vowel has it (0).

    `primary`: The rounding its row and column sound with on the chart: a place read off a sound, its own; a letter's, where
    its tongue is, that of the primary vowels there (Space::of_tongue). */
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Place {
    pub row: f64,
    pub column: f64,
    pub rounding: f64,
    pub rhotic: f64,
    pub root: f64,
    pub primary: f64,
}

impl Place {
    /// A sound's place on the chart, not r-coloured, its root its own.
    pub fn new(row: f64, column: f64, rounding: f64) -> Place {
        Place { row, column, rounding, primary: rounding, ..Place::default() }
    }

    /// Where it is on the chart and how rounded, with neither rhoticity nor a root of its own.
    fn plain(self) -> Place {
        Place { rhotic: 0.0, root: 0.0, ..self }
    }
}

/// `Toward`: Toward a place by a share of the way: the central column (`central`) or a vowel's row and column.
#[derive(Clone, Debug)]
enum Mark {
    Shift(Place),
    Toward { to: Option<Place>, share: f64 },
}

/// The chart's trapezoid (vowel-space.json `chart`).
#[derive(Clone, Copy, Debug)]
struct Chart {
    open_row: f64,
    row_height: f64,
    back_x: f64,
    front_x_close: f64,
    front_x_open: f64,
}

impl Chart {
    /// Where a place is drawn: across from the front edge, down from the close row.
    fn xy(&self, p: Place) -> (f64, f64) {
        let front = self.front_x_close + (self.front_x_open - self.front_x_close) * p.row / self.open_row;
        (front + p.column / 2.0 * (self.back_x - front), p.row * self.row_height)
    }

    /// The place drawn at a point, with a rounding.
    fn place(&self, (x, y): (f64, f64), rounding: f64) -> Place {
        let row = y / self.row_height;
        let front = self.front_x_close + (self.front_x_open - self.front_x_close) * row / self.open_row;
        Place::new(row, 2.0 * (x - front) / (self.back_x - front), rounding)
    }
}

/**
    `sources`: The inventory's vowels from these sources are a speaker's anchors.

    `moved`: A shape at another place than its phone's IPA's.

    `primary`: The rounding of the primary vowels along the rows, the front ones' and the back ones' (`primary.rows`).

    `by_sound`: Whether the anchors are placed by their sound (place_by_sound), and the corners that fix the map.

    `rhotic`: The shape r-colouring is measured from (`anchors.rhotic.shape`).

    `extension_steps`: The even shares of a vertex's push tried, beyond a speaker's own vowels (`anchors.extension.steps`).

    `root_cm`: How far a tongue's root advanced or retracted stands from where its vowel has it (`root`).

    `hearing`: How a vowel made from a speaker's space is brought to sound where its map puts it (`heard`, Sounded::heard). */
#[derive(Debug)]
pub struct Space {
    chart: Chart,
    vowels: BTreeMap<char, Place>,
    primary: Vec<(f64, [f64; PAIR])>,
    marks: BTreeMap<char, Mark>,
    precomposed: BTreeMap<char, String>,
    ignored: Vec<char>,
    sources: Vec<String>,
    moved: BTreeMap<String, Place>,
    by_sound: bool,
    corners: Vec<Place>,
    rhotic: Option<String>,
    extension_steps: usize,
    root_cm: f64,
    hearing: Hearing,
}

/**
    How a made vowel is brought to sound at its place (vowel-space.json `heard`): within `cents` at F1 and F2, in at most
    `steps` steps, each step's direction from moves of the reading `probe` long on the chart, a step halved at most
    `halvings` times until it sounds nearer; where reading does not bring it there, its shape tuned in at most
    `tune_steps` least-squares steps, each parameter's whole range moved weighing `cents_per_range`. */
#[derive(Clone, Copy, Debug)]
struct Hearing {
    cents: f64,
    steps: usize,
    probe: f64,
    halvings: usize,
    tune_steps: usize,
    cents_per_range: f64,
}

/**
    The map from a speaker's vowels' sounds to the chart (Space::sound_map): each chart coordinate a x + b y + c of the
    sound's (F2 - F1, F1 in Bark). */
#[derive(Clone, Copy, Debug)]
pub struct SoundMap {
    chart: Chart,
    x: [f64; 3],
    y: [f64; 3],
}

impl SoundMap {
    /// Where a sound (its first two resonances, Hz) is on the chart, with a rounding.
    pub fn place(&self, (f1, f2): (f64, f64), rounding: f64) -> Place {
        let (x0, y0) = (bark(f2) - bark(f1), bark(f1));
        self.chart.place((self.x[0] * x0 + self.x[1] * y0 + self.x[2], self.y[0] * x0 + self.y[1] * y0 + self.y[2]), rounding)
    }

    /// The sound (its first two resonances, Hz) the map puts at a place: `place`'s inverse.
    pub fn sound(&self, p: Place) -> (f64, f64) {
        let (cx, cy) = self.chart.xy(p);
        let (u, v) = (cx - self.x[2], cy - self.y[2]);
        let d = self.x[0] * self.y[1] - self.x[1] * self.y[0];
        let (x0, y0) = ((u * self.y[1] - v * self.x[1]) / d, (v * self.x[0] - u * self.y[0]) / d);
        (hz(y0), hz(x0 + y0))
    }
}

// (Traunmüller's constants, acoustics/tract.json "bark".)
include!(concat!(env!("OUT_DIR"), "/tract-vowel-space.rs"));

/// Hertz in Bark (H. Traunmüller 1990, JASA 88(1) 97-100, doi:10.1121/1.399849, with his corrections at the ends).
pub fn bark(hz: f64) -> f64 {
    let z = BARK[0] * hz / (BARK[1] + hz) - BARK[2];
    if z < BARK_LOW[0] {
        z + BARK_LOW[1] * (BARK_LOW[0] - z)
    } else if z > BARK_HIGH[0] {
        z + BARK_HIGH[1] * (z - BARK_HIGH[0])
    } else {
        z
    }
}

/// Bark in hertz: `bark`'s inverse, its corrections undone first.
pub fn hz(bark: f64) -> f64 {
    let z = if bark < BARK_LOW[0] {
        (bark - BARK_LOW_INVERSE[0]) / BARK_LOW_INVERSE[1]
    } else if bark > BARK_HIGH[0] {
        (bark + BARK_HIGH_INVERSE[0]) / BARK_HIGH_INVERSE[1]
    } else {
        bark
    };
    BARK[1] * (z + BARK[2]) / (BARK_INVERSE - z)
}

fn fields<'a>(doc: &'a Value, key: &str) -> Result<impl Iterator<Item = (&'a String, &'a Value)>, String> {
    let o = doc.get(key).and_then(Value::as_object).ok_or_else(|| format!("vowel space: no `{key}`"))?;
    Ok(o.iter().filter(|(k, _)| *k != "about"))
}

fn one_char(s: &str, what: &str) -> Result<char, String> {
    let mut c = s.chars();
    match (c.next(), c.next()) {
        (Some(x), None) => Ok(x),
        _ => Err(format!("vowel space: {what} [{s}] is not one character")),
    }
}

fn place_of(v: &Value, what: &str) -> Result<Place, String> {
    let a: Vec<f64> = v.as_array().map(|a| a.iter().filter_map(Value::as_f64).collect()).unwrap_or_default();
    match a[..] {
        [row, column, rounding] => Ok(Place::new(row, column, rounding)),
        _ => Err(format!("vowel space: {what}: a place is [row, column, rounding]")),
    }
}

impl Space {
    pub fn parse(text: &str) -> Result<Space, String> {
        let doc: Value = serde_json::from_str(text).map_err(|e| format!("vowel space: {e}"))?;
        let num = |path: &[&str]| -> Result<f64, String> {
            let mut v = &doc;
            for k in path {
                v = v.get(k).ok_or_else(|| format!("vowel space: no `{}`", path.join(".")))?;
            }
            v.as_f64().ok_or_else(|| format!("vowel space: `{}` is not a number", path.join(".")))
        };
        let mut vowels = BTreeMap::new();
        for (k, v) in fields(&doc, "vowels")? {
            vowels.insert(one_char(k, "the vowel")?, place_of(v, k)?);
        }
        let mut primary = Vec::new();
        for row in doc.pointer("/primary/rows").and_then(Value::as_array).ok_or("vowel space: no `primary.rows`")? {
            let vowel = |k: usize| row.get(k).and_then(Value::as_str).and_then(|letter| vowels.get(&one_char(letter, "a primary vowel").ok()?));
            let (Some(front), Some(back)) = (vowel(0), vowel(1)) else { return Err(format!("vowel space: {row}: a row's primary vowels are its front one and its back one")) };
            primary.push((front.row, [front.rounding, back.rounding]));
        }
        if primary.is_empty() {
            return Err("vowel space: no primary vowels".into());
        }
        let mut marks = BTreeMap::new();
        for (k, v) in fields(&doc, "diacritics")? {
            let get = |f: &str| v.get(f).and_then(Value::as_f64).unwrap_or(0.0);
            let mark = match v.get("toward").and_then(Value::as_str) {
                Some("central") => Mark::Toward { to: None, share: get("share") },
                Some(letter) => {
                    let to = *vowels.get(&one_char(letter, "a diacritic's `toward`")?).ok_or_else(|| format!("vowel space: [{k}] toward [{letter}], no vowel"))?;
                    Mark::Toward { to: Some(to), share: get("share") }
                }
                None => Mark::Shift(Place { row: get("row"), column: get("column"), rounding: get("rounding"), rhotic: get("rhotic"), root: get("root"), ..Place::default() }),
            };
            marks.insert(one_char(k, "the diacritic")?, mark);
        }
        let mut precomposed = BTreeMap::new();
        for (k, v) in fields(&doc, "precomposed")? {
            precomposed.insert(one_char(k, "the precomposed letter")?, v.as_str().ok_or("vowel space: a precomposed letter's parts")?.to_string());
        }
        let ignored = doc.pointer("/ignored/marks").and_then(Value::as_str).ok_or("vowel space: no `ignored.marks`")?.chars().collect();
        let anchors = doc.get("anchors").ok_or("vowel space: no `anchors`")?;
        let sources = anchors.get("sources").and_then(Value::as_array).ok_or("vowel space: no `anchors.sources`")?;
        let sources: Vec<String> = sources.iter().filter_map(|s| s.as_str().map(String::from)).collect();
        for s in &sources {
            if !inventory::inventory().sources.contains_key(s) {
                return Err(format!("vowel space: anchors' source {s} is not the inventory's"));
            }
        }
        let by_sound = match anchors.get("placed").and_then(Value::as_str) {
            Some("sound") => true,
            Some("symbol") => false,
            _ => return Err("vowel space: `anchors.placed` is \"sound\" or \"symbol\"".into()),
        };
        let corners = anchors.get("corners").and_then(Value::as_array).ok_or("vowel space: no `anchors.corners`")?;
        let mut moved = BTreeMap::new();
        for (k, v) in fields(anchors, "places")? {
            moved.insert(k.clone(), place_of(v, k)?);
        }
        let rhotic = match anchors.get("rhotic") {
            None => None,
            Some(r) => Some(r.get("shape").and_then(Value::as_str).ok_or("vowel space: `anchors.rhotic` names its `shape`")?.to_string()),
        };
        let extension_steps = anchors.pointer("/extension/steps").and_then(Value::as_u64).filter(|&n| n >= 1).ok_or("vowel space: `anchors.extension.steps` is a whole number, 1 or more")? as usize;
        let whole = |key: &str| doc.pointer(&format!("/heard/{key}")).and_then(Value::as_u64).map(|n| n as usize).ok_or_else(|| format!("vowel space: `heard.{key}` is a whole number"));
        let hearing = Hearing {
            cents: num(&["heard", "cents"])?,
            steps: whole("steps")?,
            probe: num(&["heard", "probe"])?,
            halvings: whole("halvings")?,
            tune_steps: whole("tune_steps")?,
            cents_per_range: num(&["heard", "cents_per_range"])?,
        };
        let chart = Chart {
            open_row: num(&["chart", "open_row"])?,
            row_height: num(&["chart", "row_height"])?,
            back_x: num(&["chart", "back_x"])?,
            front_x_close: num(&["chart", "front_x_close"])?,
            front_x_open: num(&["chart", "front_x_open"])?,
        };
        let mut space = Space {
            chart,
            vowels,
            primary,
            marks,
            precomposed,
            ignored,
            sources,
            moved,
            by_sound,
            corners: Vec::new(),
            rhotic,
            extension_steps,
            root_cm: num(&["root", "cm"])?,
            hearing,
        };
        for c in corners {
            let letter = c.as_str().ok_or("vowel space: a corner is a vowel's letter")?;
            space.corners.push(space.place(letter)?);
        }
        if space.corners.len() != 3 {
            return Err("vowel space: three corners fix the map from sound to the chart".into());
        }
        Ok(space)
    }

    /// How far apart two places are drawn on the chart.
    pub fn apart(&self, a: Place, b: Place) -> f64 {
        let (a, b) = (self.chart.xy(a), self.chart.xy(b));
        (a.0 - b.0).hypot(a.1 - b.1)
    }

    /**
        The place of one vowel written in IPA: its letter, displaced by its marks; marks that leave a vowel where it
        is passed over. An error where it holds no vowel letter, more than one, or a mark the space does not know. */
    pub fn place(&self, ipa: &str) -> Result<Place, String> {
        self.place_with(ipa, |_| None).map(|(p, _)| self.bounded(p))
    }

    /**
        The place of a vowel written in IPA as a language says it at a clarity: its letter where measured speakers of
        the language put it, spread apart by the clarity (`Places`), else the chart's; its marks displacing it as they do.
        A measured letter's place may lie beyond the chart, as a clear speaker's vowels lie beyond another's: a
        speaker's space reaches as far as its own extends (`anchors.extension`). */
    pub fn place_in(&self, ipa: &str, language: &str, clarity: f64) -> Result<Place, String> {
        let measured = places().language(language);
        let (p, by_measure) = self.place_with(ipa, |c| measured.and_then(|m| m.place(c, clarity)))?;
        Ok(match by_measure {
            true => Place { rounding: p.rounding.clamp(0.0, 1.0), rhotic: p.rhotic.clamp(0.0, 1.0), root: p.root.clamp(-1.0, 1.0), ..p },
            false => self.bounded(p),
        })
    }

    /// What is written in IPA, each letter that one character holds with its mark written out as the two.
    pub fn written_out(&self, ipa: &str) -> String {
        ipa.chars().map(|c| self.precomposed.get(&c).cloned().unwrap_or(c.to_string())).collect()
    }

    /// A vowel's place, and whether its letter's came from `letter`.
    fn place_with(&self, ipa: &str, letter: impl Fn(char) -> Option<Place>) -> Result<(Place, bool), String> {
        let (mut place, mut given): (Option<Place>, bool) = (None, false);
        for c in self.written_out(ipa).chars() {
            if let Some(p) = self.vowels.get(&c) {
                if place.is_some() {
                    return Err(format!("[{ipa}]: more than one vowel"));
                }
                let from = letter(c);
                given = from.is_some();
                place = Some(from.unwrap_or(*p));
            } else if let Some(m) = self.marks.get(&c) {
                let p = place.as_mut().ok_or_else(|| format!("[{ipa}]: a mark before its vowel"))?;
                match m {
                    Mark::Shift(by) => {
                        p.row += by.row;
                        p.column += by.column;
                        p.rounding += by.rounding;
                        p.rhotic += by.rhotic;
                        p.root += by.root;
                    }
                    Mark::Toward { to: None, share } => p.column += share * (1.0 - p.column),
                    Mark::Toward { to: Some(to), share } => {
                        p.row += share * (to.row - p.row);
                        p.column += share * (to.column - p.column);
                    }
                }
            } else if !self.ignored.contains(&c) {
                return Err(format!("[{ipa}]: [{c}] (U+{:04X}) is neither a vowel nor a mark the vowel space knows", c as u32));
            }
        }
        let place = place.ok_or_else(|| format!("[{ipa}]: no vowel"))?;
        Ok((if given { place } else { self.of_tongue(place) }, given))
    }

    /**
        A place on the chart as where a tongue is, whatever its lips do: the chart's sounds are those of its primary vowels,
        rounded at the back but where they are open, and a vowel said with other lips there sounds as the change of its lips has
        it (SpeakerSpace::heard). Between those rows and edges, by how far it is from each. */
    pub fn of_tongue(&self, p: Place) -> Place {
        let [front, back] = along(&self.primary, p.row);
        Place { primary: front + p.column.clamp(0.0, TWO) / TWO * (back - front), ..p }
    }

    /// The IPA's vowel letters, each at its place.
    pub fn letters(&self) -> impl Iterator<Item = (char, Place)> + '_ {
        self.vowels.iter().map(|(c, p)| (*c, *p))
    }

    /// The chart's open row (its close row 0).
    pub fn open_row(&self) -> f64 {
        self.chart.open_row
    }

    /// A place kept on the chart: its row, column, rounding, rhoticity and root each within its range.
    pub fn bounded(&self, p: Place) -> Place {
        Place { row: p.row.clamp(0.0, self.chart.open_row), column: p.column.clamp(0.0, 2.0), rounding: p.rounding.clamp(0.0, 1.0), rhotic: p.rhotic.clamp(0.0, 1.0), root: p.root.clamp(-1.0, 1.0), ..p }
    }

    /// Where a place is drawn on the chart: across from the front edge, down from the close row.
    pub fn chart(&self, p: Place) -> (f64, f64) {
        self.chart.xy(p)
    }

    /**
        A speaker's anchors: the inventory's vowels from the anchors' sources that the speaker has a shape of, each
        shape once, at its phone's IPA's place (or its own, `anchors.places`). */
    pub fn anchors(&self, shape: impl Fn(&str) -> Option<[f64; NUM_PARAMS]>) -> Vec<Anchor> {
        let mut out: Vec<Anchor> = Vec::new();
        for p in inventory::inventory().phones.values() {
            if p.kind != Kind::Vowel || !self.sources.contains(&p.source) {
                continue;
            }
            let Some(name) = p.vowel_shape() else { continue };
            if out.iter().any(|a| a.name == name) {
                continue;
            }
            let Some(params) = shape(name) else { continue };
            let place = match self.moved.get(name) {
                Some(&at) => Ok(at),
                None => p.ipa.first().ok_or_else(|| format!("{name}: no IPA")).and_then(|ipa| self.place(ipa)),
            };
            let place = place.unwrap_or_else(|e| panic!("vowel space: anchor {name}: {e}"));
            out.push(Anchor { name: name.to_string(), place, params });
        }
        out
    }

    /// Whether the anchors are to be placed by their sound.
    pub fn by_sound(&self) -> bool {
        self.by_sound
    }

    /**
        The map from a speaker's vowels' sounds to the chart: each anchor's first two resonances (`sounds`, Hz, in the
        anchors' order) in Bark, F1 down and F2 - F1 across, as Ladefoged charts vowels, carried onto the chart by the one
        map (a turn, a stretch and a shift) that puts the corners -- the anchors at the corners' letters' places -- at
        those places. */
    pub fn sound_map(&self, anchors: &[Anchor], sounds: &[(f64, f64)]) -> Result<SoundMap, String> {
        if sounds.len() != anchors.len() {
            return Err(format!("the vowel space: {} sounds for {} anchors", sounds.len(), anchors.len()));
        }
        let mut corners = Vec::new();
        for c in &self.corners {
            let k = anchors.iter().position(|a| a.place == *c).ok_or_else(|| format!("the vowel space: the speaker has no vowel at the corner {c:?}"))?;
            corners.push(sounds[k]);
        }
        self.corner_map(&corners)
    }

    /// The map that puts three sounds (each its first two resonances, Hz) at the corners' places, in their order.
    // (Each chart coordinate a x + b y + c of the sound's: three equations, one for each corner, by Cramer's rule.)
    fn corner_map(&self, sounds: &[(f64, f64)]) -> Result<SoundMap, String> {
        let from: Vec<((f64, f64), (f64, f64))> = sounds.iter().zip(&self.corners).map(|(&(f1, f2), c)| ((bark(f2) - bark(f1), bark(f1)), self.chart.xy(*c))).collect();
        let det3 = |m: [[f64; 3]; 3]| m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1]) - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0]) + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]);
        let rows: [[f64; 3]; 3] = [0, 1, 2].map(|k| [from[k].0 .0, from[k].0 .1, 1.0]);
        let d = det3(rows);
        if d.abs() < 1e-9 {
            return Err("the vowel space: the corners' sounds are in a line".into());
        }
        let solve = |out: [f64; 3]| -> [f64; 3] {
            [0, 1, 2].map(|j| {
                let mut m = rows;
                for k in 0..3 {
                    m[k][j] = out[k];
                }
                det3(m) / d
            })
        };
        Ok(SoundMap { chart: self.chart, x: solve([0, 1, 2].map(|k| from[k].1 .0)), y: solve([0, 1, 2].map(|k| from[k].1 .1)) })
    }

    /**
        The anchors placed by their sound (`anchors.placed` "sound") by the speaker's sound map, each keeping its
        rounding; a shape at a place of its own (`anchors.places`) stays. The map, for the speaker's other shapes. */
    pub fn place_by_sound(&self, anchors: &mut [Anchor], sounds: &[(f64, f64)]) -> Result<SoundMap, String> {
        let map = self.sound_map(anchors, sounds)?;
        for (a, &sound) in anchors.iter_mut().zip(sounds) {
            if !self.moved.contains_key(&a.name) {
                a.place = map.place(sound, a.place.rounding);
            }
        }
        Ok(map)
    }

    /// The shape r-colouring is measured from, a speaker's own (`anchors.rhotic.shape`).
    pub fn rhotic_shape(&self) -> Option<&str> {
        self.rhotic.as_deref()
    }

    /**
        Where the rhotic shape is uncoloured: where its sound puts it (by the speaker's sound map, where the anchors are
        placed by their sound), else its IPA's place; its rounding its IPA's. */
    pub fn rhotic_place(&self, map: Option<&SoundMap>, sound: (f64, f64)) -> Result<Place, String> {
        let name = self.rhotic.as_deref().ok_or("the vowel space has no rhotic shape")?;
        let ipa = inventory::phone(name).and_then(|p| p.ipa.first()).ok_or_else(|| format!("the vowel space: the rhotic shape {name} is no phone's"))?;
        let own = self.place(ipa)?.plain();
        Ok(match (self.by_sound, map) {
            (true, Some(m)) => m.place(sound, own.rounding),
            _ => own,
        })
    }

    /// A speaker's space from its anchors.
    pub fn speaker(&self, anchors: &[Anchor]) -> Result<SpeakerSpace, String> {
        SpeakerSpace::new(self, anchors)
    }

    /**
        A speaker's space from its own shapes, as its engine sounds them: its anchors (Space::anchors) placed by their
        sound where `anchors.placed` is "sound", its r-colouring measured from its rhotic shape where it has one. */
    pub fn of_speaker(&self, tract: &mut VocalTract) -> Result<Sounded, String> {
        let mut anchors = self.anchors(|n| tract.shape(n));
        let corners = anchors.iter().filter(|a| self.corners.contains(&a.place)).map(|a| a.name.clone()).collect();
        let map = match self.by_sound {
            true => {
                let sounds = anchors.iter().map(|a| sound(tract, &a.params)).collect::<Result<Vec<_>, _>>()?;
                Some(self.place_by_sound(&mut anchors, &sounds)?)
            }
            false => None,
        };
        let mut space = self.speaker(&anchors)?;
        if let Some(m) = &map {
            self.extend(&mut space, &anchors, tract, m);
        }
        if let Some(r) = self.rhotic.as_deref().and_then(|n| tract.shape(n)) {
            let at = self.rhotic_place(map.as_ref(), sound(tract, &r)?)?;
            space.colour(r, at);
        }
        Ok(Sounded { space, map, corners })
    }

    /**
        The space beyond a speaker's own vowels (`anchors.extension`): each vertex of its hull pushed out from the hull's
        centre, its parameters with it -- the centre's shape (at the vertex's rounding) plus the push times the vertex's
        less the centre's, within the parameters' ranges -- by the most measured clarity's spread at most
        (`Places::most_spread`), and only as far as the pushed shape, sounded on the speaker's engine, lies beyond the
        vertex where its sound puts it (`map`), and as long as it stays a vowel: its least closable area no narrower than
        languages/carry.json's `least_area_share` of the narrowest of the speaker's own vowels (narrower, it would close
        the tract to a fricative's channel, or shut the lips, its resonances a stop's, which the map puts beyond anything).
        The shares of the push are tried the farthest first, the vertex itself where none does. No search: each share is
        tried once. */
    fn extend(&self, sp: &mut SpeakerSpace, anchors: &[Anchor], tract: &mut VocalTract, map: &SoundMap) {
        let most = places().most_spread();
        let narrowest = anchors.iter().map(|a| least_area(tract, &a.params)).fold(f64::INFINITY, f64::min);
        let open = carry::settings().tune.least_area_share * narrowest;
        let n = sp.hull.len() as f64;
        let centre = (sp.hull.iter().map(|v| v.0).sum::<f64>() / n, sp.hull.iter().map(|v| v.1).sum::<f64>() / n);
        let (mut inner, mut outer) = (Vec::new(), Vec::new());
        for &v in &sp.hull {
            let near = |q: (f64, f64)| (q.0 - v.0).abs() < 1e-6 && (q.1 - v.1).abs() < 1e-6;
            let params = sp.points.iter().find(|p| near(p.0)).map(|p| p.1).expect("a hull vertex is one of the space's points");
            let rounds: Vec<f64> = anchors.iter().filter(|a| near(self.chart.xy(a.place))).map(|a| a.place.rounding).collect();
            let rounding = rounds.iter().sum::<f64>() / rounds.len().max(1) as f64;
            let from = sp.at(self.chart.place(centre, rounding));
            let (dx, dy) = (v.0 - centre.0, v.1 - centre.1);
            let mut pushed = (v, params);
            for k in (1..=self.extension_steps).rev() {
                let s = 1.0 + (most - 1.0) * k as f64 / self.extension_steps as f64;
                let shape: [f64; NUM_PARAMS] = std::array::from_fn(|j| (from[j] + s * (params[j] - from[j])).clamp(tract.param[j].min, tract.param[j].max));
                if least_area(tract, &shape) < open {
                    continue;
                }
                let Ok(heard) = sound(tract, &shape) else { continue };
                let at = self.chart.xy(map.place(heard, rounding));
                if (at.0 - v.0) * dx + (at.1 - v.1) * dy > 0.0 {
                    pushed = ((centre.0 + s * dx, centre.1 + s * dy), shape);
                    break;
                }
            }
            inner.push(params);
            outer.push(pushed);
        }
        sp.ring = Some(Ring { centre, vertices: sp.hull.clone(), inner, outer });
    }

    /// A place moved from another as drawn on the chart, `by` times as far from it as it was.
    pub fn spread(&self, at: Place, from: Place, by: f64) -> Place {
        let ((x, y), (cx, cy)) = (self.chart.xy(at), self.chart.xy(from));
        Place { rhotic: at.rhotic, root: at.root, primary: at.primary, ..self.chart.place((cx + by * (x - cx), cy + by * (y - cy)), at.rounding) }
    }

    /// Places weighed (in proportion): their row and column as drawn on the chart, their roundings, rhoticity and root.
    pub fn mean_place(&self, places: &[(Place, f64)]) -> Option<Place> {
        let total: f64 = places.iter().map(|(_, w)| w).sum();
        if places.is_empty() || total <= 0.0 {
            return None;
        }
        let mean = |f: &dyn Fn(&Place) -> f64| places.iter().map(|(p, w)| f(p) * w).sum::<f64>() / total;
        let at = self.chart.place((mean(&|p| self.chart.xy(*p).0), mean(&|p| self.chart.xy(*p).1)), mean(&|p| p.rounding));
        Some(Place { rhotic: mean(&|p| p.rhotic), root: mean(&|p| p.root), primary: mean(&|p| p.primary), ..at })
    }
}

/**
    What a vowel asked for by its IPA is said with in a language (its BCP 47 tag, or none, ""): the speaker's own shape
    of the language's own phone for it, where the speaker `has` that shape (its name), as the reader's phrases say it;
    else its place in the language at the clarity, for the speaker's space to make its shape at. An error where the IPA
    is not one vowel. */
#[derive(Clone, Debug, PartialEq)]
pub enum Said {
    Own(String),
    At(Place),
}

pub fn said_with(ipa: &str, language: &str, clarity: f64, has: impl Fn(&str) -> bool) -> Result<Said, String> {
    let own = match crate::phones::phones_in(ipa, language) {
        Some((found, false)) if found.len() == 1 && inventory::phone(found[0]).is_some_and(|p| p.kind == Kind::Vowel) => crate::segments::own_shape_on(found[0], &has),
        _ => None,
    };
    match own {
        Some(shape) => Ok(Said::Own(shape)),
        None => space().place_in(ipa, language, clarity).map(Said::At),
    }
}

/**
    A speaker's vowels as its engine sounds them (Space::of_speaker): its space, the map from its vowels' sounds to the
    chart (where the anchors are placed by their sound), and its shapes at the space's corners. */
#[derive(Clone, Debug)]
pub struct Sounded {
    pub space: SpeakerSpace,
    pub map: Option<SoundMap>,
    pub corners: Vec<String>,
}

/**
    A sound made on a speaker (Sounded::heard, Sounded::said): its shape, the place the space was read at to make it, its
    first resonances' distance (cents) from those asked -- two at a place, those a measured sound has -- as begun and as
    brought, the times it was sounded in reading the space, and the least-squares steps that moved its shape's own
    parameters where reading the space did not bring it there (none where it did); the speaker's own shape it was begun
    from, and what it weighs against another made of the same: how far past what is heard of a resonance's move (carry.json
    `heard_cents`) its furthest miss is, then all its misses', its coils' and its moves' from that one (carry::Tuned): sound
    first, as far as it can be heard, and of those that sound alike the one held as the language's speakers hold theirs. */
#[derive(Clone, Debug)]
pub struct Heard {
    pub shape: [f64; NUM_PARAMS],
    pub read: Place,
    pub before: Vec<f64>,
    pub after: Vec<f64>,
    pub soundings: usize,
    pub tuned: usize,
    pub own: [f64; NUM_PARAMS],
    pub weighs: [f64; PAIR],
}

impl Heard {
    /// How far (cents) the furthest of its resonances is from where it was asked.
    pub fn furthest(&self) -> f64 {
        self.after.iter().fold(0.0, |most: f64, c| most.max(c.abs()))
    }
}

impl Sounded {
    /**
        The speaker's shape of a marked vowel or glide (marks.rs), by its name: its letter's own brought to sound as far from
        where that sounds as the marks have it on the chart; then its lips, its root and its r-colouring moved as they have
        them, which on the chart are no place. */
    pub fn marked(&self, tract: &mut VocalTract, name: &str) -> Result<[f64; NUM_PARAMS], String> {
        let missing = || format!("{name}: no vowel its letter is said to");
        let letter = marks::letter(name);
        let vowel = inventory::phone(letter).filter(|p| p.kind == Kind::Vowel).or_else(|| inventory::phone(inventory::phone(letter)?.vowel_shape()?)).ok_or_else(missing)?;
        let own = vowel_shape_on(letter, |shape| tract.shape(shape).is_some()).and_then(|shape| tract.shape(&shape)).ok_or_else(missing)?;
        let ipa = vowel.ipa.first().ok_or_else(missing)?;
        let stands = self.placed(sound(tract, &own)?, space().place(ipa)?.rounding)?;
        let (moved, _) = space().place_with(&format!("{ipa}{}", marks::written(name)), |_| Some(stands))?;
        let moved = Place { rounding: moved.rounding.clamp(0.0, 1.0), ..moved };
        let there = Place { rounding: stands.rounding, ..moved }.plain();
        let from = if there == stands { own } else { self.heard(tract, there)?.shape };
        let (plain, whole) = (self.space.at(there), self.space.at(moved));
        Ok(std::array::from_fn(|k| (from[k] + whole[k] - plain[k]).clamp(tract.param[k].min, tract.param[k].max)))
    }

    /**
        The speaker's shape at a place, brought to sound there (SpeakerSpace::heard); where the space has no map (its
        anchors not placed by their sound), the shape read at the place. */
    pub fn heard(&self, tract: &mut VocalTract, place: Place) -> Result<Heard, String> {
        match &self.map {
            Some(map) => self.space.heard(map, tract, place),
            None => Ok(Heard { shape: self.space.at(place), read: place, before: Vec::new(), after: Vec::new(), soundings: 0, tuned: 0, own: self.space.at(place), weighs: [0.0; PAIR] }),
        }
    }

    /**
        The speaker's shape of a sound measured at its first resonances (Hz; resonances.rs), on VocalWind's own network: a
        vowel's read off the space where its first two put it, or a shape of the speaker's own, then moved within its
        bounds (carry::tune_read), its slopes taken over wide moves first and narrower ones after (languages/carry.json
        `said`), each from where the last left it. Three resonances leave its fourteen other parameters free, so that a tongue
        drawn back can sound as a scanned [i] does: its moves are weighed from the speaker's own shape throughout, and of
        those that sound there the one nearest it is taken. Where that weighing leaves it short, it is aimed past the sound
        by as much, time after time, for as long as that brings it nearer (`aimed_past`, `past_worth`). As begun where no
        move brings it nearer. */
    pub fn said(&self, tract: &mut VocalTract, still: &mut Still, goal: &[f64], begin: &Begin) -> Result<Heard, String> {
        still.forget();
        let start = match (begin.shape, &self.map) {
            (Some(shape), _) => Heard { shape, read: Place::new(0.0, 0.0, 0.0), before: Vec::new(), after: Vec::new(), soundings: 0, tuned: 0, own: begin.own.unwrap_or(shape), weighs: [0.0; PAIR] },
            (None, Some(map)) => self.space.heard_read(map, tract, map.place((goal[0], goal[1]), begin.rounding), &mut |tube| still.resonances(tube, 2))?,
            (None, None) => return Err("the vowel space: no map from a sound to its place".into()),
        };
        let room = self.room(tract, begin);
        let mut put = |shape: &[f64; NUM_PARAMS]| coils::put(tract, shape, &begin.coils.at, &begin.held, &room);
        let start = match begin.stands {
            Stands::Already => start,
            Stands::Own => Heard { own: put(&start.own), ..start },
            Stands::Nowhere => Heard { shape: put(&start.shape), own: put(&start.own), ..start },
        };
        let said = &carry::settings().said;
        let coils::Room { bounds, floor } = room.with(tract, &start.shape);
        let floor = if begin.stands == Stands::Already { self.allowed(tract, begin) } else { floor.map(|least| said.least_area_share * least) };
        let mut tuned = |shape: &[f64; NUM_PARAMS], goal: &[f64], steps: usize, difference_share: f64| {
            still.forget();
            let t = carry::Tuning { formants: goal.len(), steps, difference_share, cents_per_range: said.cents_per_range, ..carry::settings().tune.clone() };
            let t = carry::Tuning { settled_share: said.settled_share, ..t };
            carry::tune_read(tract, shape, &start.own, &begin.coils, goal, floor, &t, &mut |tube| still.resonances(tube, goal.len()), &begin.held, None, &bounds)
        };
        let missed = |t: &carry::Tuned| t.cents.iter().map(|c| c * c).sum::<f64>();
        let past = |t: &carry::Tuned| t.cents.iter().fold(0.0, |most: f64, c| most.max(c.abs() - said.again_cents));
        let mut best = tuned(&start.shape, goal, 0, 0.0)?;
        let (before, mut steps, mut aimed) = (best.cents.clone(), start.tuned, goal.to_vec());
        for time in 0..=said.aimed_past {
            let mut now = tuned(&best.params, &aimed, 0, 0.0)?;
            for &share in &said.difference_shares {
                let brought = tuned(&now.params, &aimed, said.steps, share)?;
                steps += brought.steps;
                if brought.weighs < now.weighs {
                    now = brought;
                }
            }
            let now = tuned(&now.params, goal, 0, 0.0)?;
            if time > 0 && missed(&now) > said.past_worth.powi(2) * missed(&best) {
                break;
            }
            best = now;
            if past(&best) == 0.0 {
                break;
            }
            aimed.iter_mut().zip(&best.cents).for_each(|(hz, cents)| *hz *= (-cents / CENTS_PER_OCTAVE).exp2());
        }
        let weighs = weighs(&best);
        Ok(Heard { shape: best.params, before, after: best.cents, tuned: steps, weighs, ..start })
    }

    /// The room a sound's shape has: its bounds, and no narrower than the narrowest of the speaker's own vowels.
    fn room(&self, tract: &mut VocalTract, begin: &Begin) -> coils::Room {
        let points: Vec<[f64; NUM_PARAMS]> = self.space.points.iter().map(|p| p.1).collect();
        coils::Room { bounds: begin.bounds.clone(), ..coils::Room::among(tract, &points) }
    }

    /// How narrow a shape begun so may come in each place (cm2; `coils::Room`): carry.json's `least_area_share` of the narrowest of the speaker's own vowels there, and of the one it is weighed from.
    fn allowed(&self, tract: &mut VocalTract, begin: &Begin) -> [f64; QUADRUPLE] {
        let room = self.room(tract, begin);
        let room = begin.own.or(begin.shape).map_or(room.clone(), |own| room.with(tract, &own));
        room.floor.map(|least| carry::settings().said.least_area_share * least)
    }

    /** A shape found before, no narrower anywhere than it may be (`allowed`): itself where it is not; else as far toward the one it is weighed from as opens it, and no further,
        so that it is still the one that was found. */
    pub fn opened(&self, tract: &mut VocalTract, shape: &[f64; NUM_PARAMS], begin: &Begin) -> [f64; NUM_PARAMS] {
        let (least, own) = (self.allowed(tract, begin), begin.own.or(begin.shape).unwrap_or(*shape));
        let toward = |share: f64| -> [f64; NUM_PARAMS] { std::array::from_fn(|k| shape[k] + share * (own[k] - shape[k])) };
        let mut open = |share: f64| least_areas(tract, &toward(share)).iter().zip(&least).all(|(is, least)| is >= least);
        if open(0.0) {
            return *shape;
        }
        let (mut narrow, mut wide) = (0.0, 1.0);
        for _ in 0..HALVINGS {
            let middle = HALF * (narrow + wide);
            *(if open(middle) { &mut wide } else { &mut narrow }) = middle;
        }
        toward(wide)
    }

    /// A shape with its tongue put where the language's speakers have theirs in the sound begun (`coils::put`).
    pub fn put(&self, tract: &mut VocalTract, shape: &[f64; NUM_PARAMS], begin: &Begin) -> [f64; NUM_PARAMS] {
        let room = self.room(tract, begin);
        coils::put(tract, shape, &begin.coils.at, &begin.held, &room)
    }

    /// A shape begun from as it stands, not moved: how far it sounds from `goal` (Hz), and what it weighs, as `said` would leave it.
    pub fn read_on(&self, tract: &mut VocalTract, still: &mut Still, goal: &[f64], begin: &Begin) -> Result<Heard, String> {
        still.forget();
        let shape = begin.shape.ok_or("no shape to read")?;
        let (own, said) = (begin.own.unwrap_or(shape), &carry::settings().said);
        let t = carry::Tuning { formants: goal.len(), steps: 0, cents_per_range: said.cents_per_range, ..carry::settings().tune.clone() };
        let read = carry::tune_read(tract, &shape, &own, &begin.coils, goal, [0.0; QUADRUPLE], &t, &mut |tube| still.resonances(tube, goal.len()), &begin.held, None, &carry::whole_ranges(tract))?;
        let weighs = weighs(&read);
        Ok(Heard { shape, read: Place::new(0.0, 0.0, 0.0), before: read.cents.clone(), after: read.cents, soundings: 0, tuned: 0, own, weighs })
    }

    /// Where two resonances (Hz) lie on the chart by the speaker's map; an error where its vowels are not placed by their sound.
    pub fn placed(&self, sound: (f64, f64), rounding: f64) -> Result<Place, String> {
        Ok(self.map.as_ref().ok_or("the vowel space: no map from a sound to its place")?.place(sound, rounding))
    }
}

/// What a shape brought to a measured sound weighs against another of the same (`Heard`).
fn weighs(t: &carry::Tuned) -> [f64; PAIR] {
    let heard = carry::settings().said.heard_cents;
    [t.cents.iter().fold(0.0, |most: f64, c| most.max(c.abs() - heard)), t.weighs]
}

/// Which of a beginning's shapes stand as the language's speakers hold their mouths, or are left where they are: neither, both to be put so; the one begun from, left where it sounds; or both.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub enum Stands {
    #[default]
    Nowhere,
    Own,
    Already,
}

/**
    What a measured sound's shape is begun from, and how far it may be moved (Sounded::said).

    `shape`: A shape the speaker has; none, the space's where the sound's first two resonances put it.

    `own`: The speaker's own shape of it, which its moves are weighed from; none, `shape`.

    `rounding`: The lips' on the space.

    `held`: The parameters not moved.

    `coils`: Where its coils and its throat are to stand (coils.rs), as the language's speakers' do, and `stands` what of it does so
    as it is given: the rest is put so first.

    `bounds`: What each other parameter is kept within, or where it begins. */
#[derive(Clone, Debug)]
pub struct Begin {
    pub shape: Option<[f64; NUM_PARAMS]>,
    pub own: Option<[f64; NUM_PARAMS]>,
    pub rounding: f64,
    pub held: Vec<usize>,
    pub coils: coils::Asked,
    pub stands: Stands,
    pub bounds: Vec<(f64, f64)>,
}

/**
    A shape's least closable area on a speaker's engine (carry::least_closable_area), its parameters held within their
    ranges. */
fn least_area(tract: &mut VocalTract, shape: &[f64; NUM_PARAMS]) -> f64 {
    least_areas(tract, shape).into_iter().fold(f64::INFINITY, f64::min)
}

/// The same by what bounds it (carry::least_closable_areas).
pub(crate) fn least_areas(tract: &mut VocalTract, shape: &[f64; NUM_PARAMS]) -> [f64; QUADRUPLE] {
    let v: [f64; NUM_PARAMS] = std::array::from_fn(|k| shape[k].clamp(tract.param[k].min, tract.param[k].max));
    tract.calculate(&v);
    carry::least_closable_areas(&tract.tube())
}

/**
    A shape's first two resonances on a speaker's engine (carry::resonances_fine, below languages/carry.json's
    `top_hz`: moving smoothly with the shape, as bringing a made vowel to its place steps by them), its parameters held
    within their ranges. */
pub fn sound(tract: &mut VocalTract, shape: &[f64; NUM_PARAMS]) -> Result<(f64, f64), String> {
    sound_read(tract, shape, &mut |tube| carry::resonances_fine(tube, carry::settings().top_hz))
}

/// The same, a tube's resonances (Hz) as `read` finds them.
fn sound_read(tract: &mut VocalTract, shape: &[f64; NUM_PARAMS], read: &mut dyn FnMut(&TractTube) -> Vec<f64>) -> Result<(f64, f64), String> {
    let v: [f64; NUM_PARAMS] = std::array::from_fn(|k| shape[k].clamp(tract.param[k].min, tract.param[k].max));
    tract.calculate(&v);
    match read(&tract.tube())[..] {
        [f1, f2, ..] => Ok((f1, f2)),
        _ => Err("the vowel space: a shape with fewer than two resonances".into()),
    }
}

/**
    A language's vowels where measured speakers put them: each one's place on the chart at clarity 0, and their centre
    as drawn.

    `clear`: The measured clear speech's mean increase in vowel space area, and the most clarity allowed. */
#[derive(Clone, Debug)]
pub struct LanguageVowels {
    pub source: String,
    places: BTreeMap<char, Place>,
    centre: (f64, f64),
    chart: Chart,
    clear: f64,
    most: f64,
}

impl LanguageVowels {
    /**
        A vowel letter's place at a clarity: moved from the language's centre by the square root of one plus the clarity
        times clear speech's measured increase in area (clarity between 0 and the most measured); none where unmeasured. */
    pub fn place(&self, letter: char, clarity: f64) -> Option<Place> {
        let p = *self.places.get(&letter)?;
        let spread = (1.0 + clarity.clamp(0.0, self.most) * self.clear).sqrt();
        let (x, y) = self.chart.xy(p);
        let (cx, cy) = self.centre;
        Some(self.chart.place((cx + spread * (x - cx), cy + spread * (y - cy)), p.rounding))
    }

    /// The letters measured.
    pub fn letters(&self) -> impl Iterator<Item = char> + '_ {
        self.places.keys().copied()
    }
}

/**
    Each language's vowels where measured speakers put them (languages/vowel-places.json).

    `most_spread`: How far the most clarity spreads a language's vowels from their centre. */
#[derive(Debug)]
pub struct Places {
    languages: BTreeMap<String, LanguageVowels>,
    most: f64,
    most_spread: f64,
}

impl Places {
    /**
        The measurements carried onto the space's chart: each group's vowels by the map that puts its corners' sounds at
        the space's corners (Space::sound_map's, from the group's own [i u ä]), a vowel's place its groups' mean as drawn,
        its rounding its letter's. */
    // (The group's vowels at the space's corners, in the space's order.)
    pub fn parse(text: &str, space: &Space) -> Result<Places, String> {
        let doc: Value = serde_json::from_str(text).map_err(|e| format!("vowel places: {e}"))?;
        let clarity = doc.get("clarity").ok_or("vowel places: no `clarity`")?;
        let mean_increase = |name: &str| -> Result<f64, String> {
            let o = clarity.pointer(&format!("/area_increase/{name}")).and_then(Value::as_object).ok_or_else(|| format!("vowel places: no `clarity.area_increase.{name}`"))?;
            let v: Vec<f64> = o.values().filter_map(Value::as_f64).collect();
            if v.is_empty() || v.len() != o.len() {
                return Err(format!("vowel places: `clarity.area_increase.{name}` are numbers"));
            }
            Ok(v.iter().sum::<f64>() / v.len() as f64)
        };
        let clear = mean_increase("clear")?;
        let most_name = clarity.get("most").and_then(Value::as_str).ok_or("vowel places: no `clarity.most`")?;
        let most = mean_increase(most_name)? / clear;
        let mut languages = BTreeMap::new();
        for (tag, l) in fields(&doc, "languages")? {
            let source = l.get("source").and_then(Value::as_str).unwrap_or_default().to_string();
            let corners = l.get("corners").and_then(Value::as_object).ok_or_else(|| format!("vowel places: {tag}: no `corners`"))?;
            let mut drawn: BTreeMap<char, Vec<(f64, f64)>> = BTreeMap::new();
            for (group, vowels) in fields(l, "groups")? {
                let vowels = vowels.as_object().ok_or_else(|| format!("vowel places: {tag} {group}: its vowels"))?;
                let sound = |letter: &str| -> Result<(f64, f64), String> {
                    let a: Vec<f64> = vowels.get(letter).and_then(Value::as_array).map(|a| a.iter().filter_map(Value::as_f64).collect()).unwrap_or_default();
                    match a[..] {
                        [f1, f2] => Ok((f1, f2)),
                        _ => Err(format!("vowel places: {tag} {group} [{letter}]: [F1, F2] in Hz")),
                    }
                };
                let mut at_corners = Vec::new();
                for c in &space.corners {
                    let letter = corners.iter().find(|(k, _)| space.place(k).ok() == Some(*c)).and_then(|(_, v)| v.as_str()).ok_or_else(|| format!("vowel places: {tag}: no vowel named for the corner {c:?}"))?;
                    at_corners.push(sound(letter)?);
                }
                let map = space.corner_map(&at_corners).map_err(|e| format!("vowel places: {tag} {group}: {e}"))?;
                for letter in vowels.keys() {
                    let c = one_char(letter, "a measured vowel")?;
                    let own = *space.vowels.get(&c).ok_or_else(|| format!("vowel places: {tag} [{letter}] is no vowel of the space's"))?;
                    drawn.entry(c).or_default().push(space.chart.xy(map.place(sound(letter)?, own.rounding)));
                }
            }
            let mut places = BTreeMap::new();
            for (c, xy) in &drawn {
                let n = xy.len() as f64;
                let mean = (xy.iter().map(|p| p.0).sum::<f64>() / n, xy.iter().map(|p| p.1).sum::<f64>() / n);
                places.insert(*c, space.chart.place(mean, space.vowels[c].rounding));
            }
            let n = places.len() as f64;
            let xy: Vec<(f64, f64)> = places.values().map(|p| space.chart.xy(*p)).collect();
            let centre = (xy.iter().map(|p| p.0).sum::<f64>() / n, xy.iter().map(|p| p.1).sum::<f64>() / n);
            languages.insert(tag.clone(), LanguageVowels { source, places, centre, chart: space.chart, clear, most });
        }
        Ok(Places { languages, most, most_spread: (1.0 + most * clear).sqrt() })
    }

    /// A variety's measured vowels, or its nearest relative's.
    pub fn language(&self, tag: &str) -> Option<&LanguageVowels> {
        varieties::found(&self.languages, tag)
    }

    /// The languages measured, by their tags.
    pub fn languages(&self) -> impl Iterator<Item = &str> {
        self.languages.keys().map(String::as_str)
    }

    /// How far the most clarity spreads a language's vowels from their centre (a factor of their distance).
    pub fn most_spread(&self) -> f64 {
        self.most_spread
    }

    /// How far a clarity does, between none and the most (`LanguageVowels::place`).
    pub fn spread(&self, clarity: f64) -> f64 {
        (1.0 + clarity.clamp(0.0, self.most) * (self.most_spread.powi(2) - 1.0) / self.most).sqrt()
    }

    /// The most clarity a language's vowels are spread by: the most measured increase over clear speech's.
    pub fn most_clarity(&self) -> f64 {
        self.most
    }
}

pub fn places() -> &'static Places {
    static PLACES: OnceLock<Places> = OnceLock::new();
    PLACES.get_or_init(|| Places::parse(&language_file("vowel-places.json", include_str!("../languages/vowel-places.json")), space()).unwrap_or_else(|e| panic!("languages/vowel-places.json: {e}")))
}

pub fn space() -> &'static Space {
    static SPACE: OnceLock<Space> = OnceLock::new();
    SPACE.get_or_init(|| Space::parse(&language_file("vowel-space.json", include_str!("../languages/vowel-space.json"))).unwrap_or_else(|e| panic!("languages/vowel-space.json: {e}")))
}

/// One of a speaker's own vowels, at its place.
#[derive(Clone, Debug)]
pub struct Anchor {
    pub name: String,
    pub place: Place,
    pub params: [f64; NUM_PARAMS],
}

fn is_lip(k: usize) -> bool {
    k == LP || k == LD
}

/**
    A speaker's vowels as a space: the tongue's parameters over the anchors' triangulation on the chart, the lips'
    along the rows, unrounded and rounded.

    `points`: The anchors' places on the chart (those at one place as one, their mean), and the parameters there.

    `hull`: The points' convex hull, anticlockwise.

    `lips`: The lips (LP, LD) at each row an anchor is on, unrounded and rounded (their mean where several are). By the row,
    not on the chart as the tongue is: measured no better (research/VOCALWIND_LANGUAGES.md, design 4, "A made
    vowel's lips, still by its row").

    `rhotic`: R-colouring: the rhotic shape less the space's shape where it is uncoloured.

    `ring`: The space beyond the speaker's own vowels, where it is extended (Space::extend).

    `root_cm`: How far a tongue's root advanced or retracted stands from where the space has it.

    `hearing`: How a vowel made from it is brought to sound at its place (`heard`). */
#[derive(Clone, Debug)]
pub struct SpeakerSpace {
    chart: Chart,
    points: Vec<((f64, f64), [f64; NUM_PARAMS])>,
    triangles: Vec<[usize; 3]>,
    hull: Vec<(f64, f64)>,
    lips: [Vec<(f64, [f64; 2])>; 2],
    rhotic: Option<[f64; NUM_PARAMS]>,
    ring: Option<Ring>,
    root_cm: f64,
    hearing: Hearing,
}

/**
    The space beyond a speaker's own vowels: its hull's vertices, each pushed out from the hull's centre along its ray
    (Space::extend), with the parameters at each.

    `vertices`: The hull's vertices, anticlockwise, and the parameters at each.

    `outer`: Each vertex pushed (itself where it is not), and the parameters there. */
#[derive(Clone, Debug)]
struct Ring {
    centre: (f64, f64),
    vertices: Vec<(f64, f64)>,
    inner: Vec<[f64; NUM_PARAMS]>,
    outer: Vec<((f64, f64), [f64; NUM_PARAMS])>,
}

impl Ring {
    /// The vertex whose ray, and the next's, a point lies between, seen from the centre.
    fn sector(&self, q: (f64, f64)) -> usize {
        let n = self.vertices.len();
        let between = |i: usize| cross(self.centre, self.vertices[i], q).min(-cross(self.centre, self.vertices[(i + 1) % n], q));
        (0..n).max_by(|&a, &b| between(a).total_cmp(&between(b))).unwrap_or(0)
    }

    /**
        A point within the pushed vertices' polygon (its sector's outer edge on the centre's side), or where its ray from
        the centre meets that edge: places beyond in different directions stay apart, as a nearest point would not keep
        them (two vowels spread past a vertex that could not be pushed would meet at it). */
    fn within(&self, q: (f64, f64)) -> (f64, f64) {
        let n = self.outer.len();
        let i = self.sector(q);
        let (a, b) = (self.outer[i].0, self.outer[(i + 1) % n].0);
        let (from, to) = (cross(a, b, self.centre), cross(a, b, q));
        if to >= -1e-12 || from <= to {
            return q;
        }
        let t = from / (from - to);
        (self.centre.0 + t * (q.0 - self.centre.0), self.centre.1 + t * (q.1 - self.centre.1))
    }

    /**
        The parameters at a point beyond the hull and within the pushed polygon: in its sector, between the hull edge's
        two vertices and their pushed points (the triangle of the two it is most within); and the lips' push there, the
        pushed points' lips less their vertices', weighed alike. */
    /*
        (The corners as (point, the vertex they are, pushed or not).)

        (No pushed point on either side: the hull's edge itself.) */
    fn at(&self, q: (f64, f64)) -> ([f64; NUM_PARAMS], [f64; 2]) {
        let n = self.vertices.len();
        let i = self.sector(q);
        let j = (i + 1) % n;
        let (vi, vj, oi, oj) = ((self.vertices[i], i, false), (self.vertices[j], j, false), (self.outer[i].0, i, true), (self.outer[j].0, j, true));
        let mut best: Option<(f64, [f64; 3], [((f64, f64), usize, bool); 3])> = None;
        for t in [[vi, vj, oj], [vi, oj, oi]] {
            let [a, b, c] = t.map(|c| c.0);
            let area = cross(a, b, c);
            if area.abs() < 1e-12 {
                continue;
            }
            let w = [cross(q, b, c) / area, cross(a, q, c) / area, cross(a, b, q) / area];
            let least = w.iter().cloned().fold(f64::MAX, f64::min);
            if best.as_ref().is_none_or(|b| least > b.0) {
                best = Some((least, w, t));
            }
        }
        let (w, t) = match best {
            Some((_, w, t)) => (w, t),
            None => {
                let ab = (vj.0 .0 - vi.0 .0, vj.0 .1 - vi.0 .1);
                let f = (((q.0 - vi.0 .0) * ab.0 + (q.1 - vi.0 .1) * ab.1) / (ab.0 * ab.0 + ab.1 * ab.1)).clamp(0.0, 1.0);
                ([1.0 - f, f, 0.0], [vi, vj, vj])
            }
        };
        let (mut out, mut lips) = ([0.0; NUM_PARAMS], [0.0; 2]);
        for (w, &(_, k, pushed)) in w.iter().zip(&t) {
            let p = if pushed { &self.outer[k].1 } else { &self.inner[k] };
            for (o, x) in out.iter_mut().zip(p) {
                *o += w * x;
            }
            if pushed {
                lips[0] += w * (self.outer[k].1[LP] - self.inner[k][LP]);
                lips[1] += w * (self.outer[k].1[LD] - self.inner[k][LD]);
            }
        }
        (out, lips)
    }
}

/// Whether a point is within a convex polygon (anticlockwise), on its edges too.
fn inside(polygon: &[(f64, f64)], q: (f64, f64)) -> bool {
    let n = polygon.len();
    (0..n).all(|i| cross(polygon[i], polygon[(i + 1) % n], q) >= -1e-12)
}

fn mean_by<K: PartialEq + Copy, const N: usize>(items: impl Iterator<Item = (K, [f64; N])>) -> Vec<(K, [f64; N])> {
    let mut sums: Vec<(K, [f64; N], f64)> = Vec::new();
    for (k, v) in items {
        match sums.iter_mut().find(|(j, _, _)| *j == k) {
            Some((_, s, n)) => {
                s.iter_mut().zip(v).for_each(|(a, b)| *a += b);
                *n += 1.0;
            }
            None => sums.push((k, v, 1.0)),
        }
    }
    sums.into_iter().map(|(k, s, n)| (k, s.map(|x| x / n))).collect()
}

fn cross(o: (f64, f64), a: (f64, f64), b: (f64, f64)) -> f64 {
    (a.0 - o.0) * (b.1 - o.1) - (a.1 - o.1) * (b.0 - o.0)
}

/// Delaunay's triangulation (Bowyer and Watson's), each triangle anticlockwise.
fn delaunay(points: &[(f64, f64)]) -> Vec<[usize; 3]> {
    let n = points.len();
    let (mut lo, mut hi) = ((f64::MAX, f64::MAX), (f64::MIN, f64::MIN));
    for p in points {
        lo = (lo.0.min(p.0), lo.1.min(p.1));
        hi = (hi.0.max(p.0), hi.1.max(p.1));
    }
    let d = (hi.0 - lo.0).max(hi.1 - lo.1).max(1.0) * 1000.0;
    let mid = ((lo.0 + hi.0) / 2.0, (lo.1 + hi.1) / 2.0);
    let mut p = points.to_vec();
    p.extend([(mid.0 - 2.0 * d, mid.1 - d), (mid.0 + 2.0 * d, mid.1 - d), (mid.0, mid.1 + 2.0 * d)]);
    let anticlockwise = |t: [usize; 3], p: &[(f64, f64)]| if cross(p[t[0]], p[t[1]], p[t[2]]) < 0.0 { [t[0], t[2], t[1]] } else { t };
    let mut triangles = vec![anticlockwise([n, n + 1, n + 2], &p)];
    for i in 0..n {
        let q = p[i];
        let in_circle = |t: &[usize; 3]| {
            let [a, b, c] = t.map(|k| (p[k].0 - q.0, p[k].1 - q.1));
            let det = (a.0 * a.0 + a.1 * a.1) * (b.0 * c.1 - c.0 * b.1) - (b.0 * b.0 + b.1 * b.1) * (a.0 * c.1 - c.0 * a.1) + (c.0 * c.0 + c.1 * c.1) * (a.0 * b.1 - b.0 * a.1);
            det > 0.0
        };
        let (bad, good): (Vec<[usize; 3]>, Vec<[usize; 3]>) = triangles.into_iter().partition(in_circle);
        let edges: Vec<(usize, usize)> = bad.iter().flat_map(|t| [(t[0], t[1]), (t[1], t[2]), (t[2], t[0])]).collect();
        triangles = good;
        for &(a, b) in &edges {
            if edges.iter().filter(|&&(c, d)| (c == a && d == b) || (c == b && d == a)).count() == 1 {
                triangles.push(anticlockwise([a, b, i], &p));
            }
        }
    }
    triangles.retain(|t| t.iter().all(|&k| k < n) && cross(p[t[0]], p[t[1]], p[t[2]]) > 1e-12);
    triangles
}

/// The convex hull, anticlockwise, with no point on an edge between two others (Andrew's monotone chain).
fn hull(points: &[(f64, f64)]) -> Vec<(f64, f64)> {
    let mut p = points.to_vec();
    p.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let mut h: Vec<(f64, f64)> = Vec::new();
    for pass in 0..2 {
        let start = h.len();
        let it: Box<dyn Iterator<Item = &(f64, f64)>> = if pass == 0 { Box::new(p.iter()) } else { Box::new(p.iter().rev()) };
        for &q in it {
            while h.len() >= start + 2 && cross(h[h.len() - 2], h[h.len() - 1], q) <= 1e-12 {
                h.pop();
            }
            h.push(q);
        }
        h.pop();
    }
    h
}

/// A point within the hull, or the hull's nearest point to it.
fn into_hull(hull: &[(f64, f64)], q: (f64, f64)) -> (f64, f64) {
    let n = hull.len();
    if (0..n).all(|i| cross(hull[i], hull[(i + 1) % n], q) >= -1e-12) {
        return q;
    }
    let mut best = (f64::MAX, q);
    for i in 0..n {
        let (a, b) = (hull[i], hull[(i + 1) % n]);
        let ab = (b.0 - a.0, b.1 - a.1);
        let t = (((q.0 - a.0) * ab.0 + (q.1 - a.1) * ab.1) / (ab.0 * ab.0 + ab.1 * ab.1)).clamp(0.0, 1.0);
        let at = (a.0 + t * ab.0, a.1 + t * ab.1);
        let d = (at.0 - q.0).powi(2) + (at.1 - q.1).powi(2);
        if d < best.0 {
            best = (d, at);
        }
    }
    best.1
}

/// Along the rows: the value at a row, linear between the rows on either side of it, the nearest row's beyond them.
fn along(rows: &[(f64, [f64; 2])], row: f64) -> [f64; 2] {
    let (first, last) = (rows[0], rows[rows.len() - 1]);
    if row <= first.0 {
        return first.1;
    }
    if row >= last.0 {
        return last.1;
    }
    let k = rows.iter().position(|r| r.0 >= row).unwrap();
    let (a, b) = (rows[k - 1], rows[k]);
    let f = (row - a.0) / (b.0 - a.0);
    [0, 1].map(|i| a.1[i] + f * (b.1[i] - a.1[i]))
}

impl SpeakerSpace {
    // (Places one within a millionth: on the chart's grid, the same place; each drawn where its first anchor is.)
    fn new(space: &Space, anchors: &[Anchor]) -> Result<SpeakerSpace, String> {
        let mut s = SpeakerSpace {
            chart: space.chart,
            points: Vec::new(),
            triangles: Vec::new(),
            hull: Vec::new(),
            lips: [Vec::new(), Vec::new()],
            rhotic: None,
            ring: None,
            root_cm: space.root_cm,
            hearing: space.hearing,
        };
        let key = |x: f64| (x * 1e6).round() as i64;
        let xy_key = |a: &Anchor| {
            let (x, y) = space.chart(a.place);
            (key(x), key(y))
        };
        let at = mean_by(anchors.iter().map(|a| (xy_key(a), a.params)));
        s.points = at.into_iter().map(|(k, v)| (space.chart(anchors.iter().find(|a| xy_key(a) == k).unwrap().place), v)).collect();
        let xy: Vec<(f64, f64)> = s.points.iter().map(|p| p.0).collect();
        s.hull = hull(&xy);
        if s.hull.len() < 3 {
            return Err(format!("the vowel space: {} anchors at {} places, not a plane's", anchors.len(), xy.len()));
        }
        s.triangles = delaunay(&xy);
        for (r, lips) in s.lips.iter_mut().enumerate() {
            let rounded = r == 1;
            let mut rows = mean_by(anchors.iter().filter(|a| (a.place.rounding >= carry::ROUNDED_FROM) == rounded).map(|a| (key(a.place.row), [a.params[LP], a.params[LD]])));
            rows.sort_by_key(|r| r.0);
            *lips = rows.into_iter().map(|(k, v)| (k as f64 / 1e6, v)).collect();
            if lips.is_empty() {
                return Err(format!("the vowel space: no {} anchor", if rounded { "rounded" } else { "unrounded" }));
            }
        }
        Ok(s)
    }

    /// R-colouring measured: the speaker's rhotic shape, and its place uncoloured (Space::rhotic_place).
    pub fn colour(&mut self, shape: [f64; NUM_PARAMS], uncoloured: Place) {
        self.rhotic = None;
        let plain = self.at(uncoloured.plain());
        self.rhotic = Some(std::array::from_fn(|k| shape[k] - plain[k]));
    }

    /// Whether the speaker's r-colouring is measured: where it is not, a place's rhoticity is passed over.
    pub fn coloured(&self) -> bool {
        self.rhotic.is_some()
    }

    /**
        The speaker's shape at a place: the tongue's parameters from the triangle the place is in (the hull's nearest
        point where it is outside), the lips' along the rows, unrounded and rounded weighed by its rounding; its
        rhoticity's share of the r-colouring added. Where the space is extended (Space::extend), a place beyond the hull
        is made between the hull and its pushed vertices (`Ring::at`), the lips' push added to the rows' lips; the
        pushed polygon where its ray from the hull's centre meets it, where it is beyond that too. */
    // (The triangle the place is most within: on an edge or a hair beyond it, either side's.)
    pub fn at(&self, place: Place) -> [f64; NUM_PARAMS] {
        let mut q = self.chart.xy(place);
        if let Some(ring) = &self.ring {
            q = ring.within(q);
            if !inside(&self.hull, q) {
                let (mut out, push) = ring.at(q);
                self.lips_and_colour(&mut out, place, push);
                return out;
            }
        }
        let q = into_hull(&self.hull, q);
        let mut best = (f64::MIN, [0.0; 3], [0usize; 3]);
        for t in &self.triangles {
            let [a, b, c] = t.map(|k| self.points[k].0);
            let area = cross(a, b, c);
            let w = [cross(q, b, c) / area, cross(a, q, c) / area, cross(a, b, q) / area];
            let least = w.iter().cloned().fold(f64::MAX, f64::min);
            if least > best.0 {
                best = (least, w, *t);
            }
        }
        let (_, w, t) = best;
        let mut out = [0.0; NUM_PARAMS];
        for (k, o) in out.iter_mut().enumerate() {
            if !is_lip(k) {
                *o = (0..3).map(|i| w[i] * self.points[t[i]].1[k]).sum();
            }
        }
        self.lips_and_colour(&mut out, place, [0.0; 2]);
        out
    }

    /**
        The lips along the rows at a place's row, unrounded and rounded weighed by its rounding, with a push added; its
        tongue's root moved; its rhoticity's share of the r-colouring. */
    fn lips_and_colour(&self, out: &mut [f64; NUM_PARAMS], place: Place, push: [f64; 2]) {
        let (u, r) = (along(&self.lips[0], place.row), along(&self.lips[1], place.row));
        let f = place.rounding.clamp(0.0, 1.0);
        out[LP] = u[0] + f * (r[0] - u[0]) + push[0];
        out[LD] = u[1] + f * (r[1] - u[1]) + push[1];
        out[TRX] += place.root * self.root_cm;
        if let Some(d) = &self.rhotic {
            let r = place.rhotic.clamp(0.0, 1.0);
            for (o, d) in out.iter_mut().zip(d) {
                *o += r * d;
            }
        }
    }

    /**
        The speaker's shape at a place, brought to sound there (16 November 2026, adopt design
        1): the space read at the place, the reading moved step by step until the shape made there sounds -- its
        first two resonances on the speaker's own engine -- where the speaker's map puts the place, within
        `heard.cents`. Each step Newton's, its direction from the sounds of two small moves of the reading
        (`heard.probe` across and down the chart, each toward where the space is made), taken whole or halved until it
        sounds nearer; none taken where no move sounds nearer, the reading as far as it came. The reading kept where the
        space is made (`reach`). Where no reading of the space sounds there (a sound its vowels do not make between
        them, or beyond them), the shape read is moved itself: its parameters but its lips' and velum's (the lips its
        rounding's) by the least squares that tune a carried shape (carry::tune: each parameter's move from the shape
        read weighs as a miss, `heard.cents_per_range` its whole range's, so that of the shapes that sound there it
        takes the nearest; a shape narrower than languages/carry.json's share of the speaker's narrowest vowel refused,
        as closing the tract), stopping once within `heard.cents`, kept where it sounds nearer. Brought there uncoloured,
        with its root its own and with the lips the place sounds with (`Place::primary`); what its rhoticity and its root move
        added after, and its lips then turned to its own rounding: an [ɯ] is an [u] said with an [i]'s lips, and sounds as it does. */
    pub fn heard(&self, map: &SoundMap, tract: &mut VocalTract, place: Place) -> Result<Heard, String> {
        self.heard_read(map, tract, place, &mut |tube| carry::resonances_fine(tube, carry::settings().top_hz))
    }

    /// The same, a tube's resonances (Hz) as `read` finds them: on 2.4's engine (`heard`), or on VocalWind's network (still.rs).
    pub fn heard_read(&self, map: &SoundMap, tract: &mut VocalTract, place: Place, read: &mut dyn FnMut(&TractTube) -> Vec<f64>) -> Result<Heard, String> {
        let chart = self.chart;
        let plain = Place { rounding: place.primary, ..place.plain() };
        let (t1, t2) = map.sound(plain);
        let mut soundings = 0;
        let mut off = |tract: &mut VocalTract, q: (f64, f64)| -> Result<[f64; 2], String> {
            soundings += 1;
            let (f1, f2) = sound_read(tract, &self.at(chart.place(q, plain.rounding)), read)?;
            Ok([1200.0 * (f1 / t1).log2(), 1200.0 * (f2 / t2).log2()])
        };
        let h = self.hearing;
        let size = |r: [f64; 2]| r[0].hypot(r[1]);
        let same = |a: (f64, f64), b: (f64, f64)| (a.0 - b.0).abs() < 1e-12 && (a.1 - b.1).abs() < 1e-12;
        let mut q = self.reach(chart.xy(plain));
        let mut r = off(tract, q)?;
        let before = r;
        for _ in 0..h.steps {
            if r[0].abs().max(r[1].abs()) <= h.cents {
                break;
            }
            let toward = |m: (f64, f64)| if same(self.reach((q.0 + m.0, q.1 + m.1)), (q.0 + m.0, q.1 + m.1)) { m } else { (-m.0, -m.1) };
            let (dx, dy) = (toward((h.probe, 0.0)).0, toward((0.0, h.probe)).1);
            let (across, down) = (off(tract, (q.0 + dx, q.1))?, off(tract, (q.0, q.1 + dy))?);
            let j = [[(across[0] - r[0]) / dx, (down[0] - r[0]) / dy], [(across[1] - r[1]) / dx, (down[1] - r[1]) / dy]];
            let det = j[0][0] * j[1][1] - j[0][1] * j[1][0];
            if det == 0.0 || !det.is_finite() {
                break;
            }
            let d = ((j[0][1] * r[1] - j[1][1] * r[0]) / det, (j[1][0] * r[0] - j[0][0] * r[1]) / det);
            let mut nearer = None;
            for k in 0..=h.halvings {
                let t = 0.5f64.powi(k as i32);
                let to = self.reach((q.0 + t * d.0, q.1 + t * d.1));
                if same(to, q) {
                    break;
                }
                let heard = off(tract, to)?;
                if size(heard) < size(r) {
                    nearer = Some((to, heard));
                    break;
                }
            }
            let Some((to, heard)) = nearer else { break };
            (q, r) = (to, heard);
        }
        let at = Place { rhotic: place.rhotic, root: place.root, ..chart.place(q, plain.rounding) };
        let own = self.at(at);
        let mut shape = own;
        let mut tuned = 0;
        if r[0].abs().max(r[1].abs()) > h.cents {
            let start = self.at(at.plain());
            let t = carry::Tuning { formants: 2, steps: h.tune_steps, cents_per_range: h.cents_per_range, ..carry::settings().tune.clone() };
            let narrowest = self.points.iter().map(|p| least_area(tract, &p.1)).fold(f64::INFINITY, f64::min);
            let anchors: Vec<([f64; NUM_PARAMS], Option<f64>)> = self.points.iter().map(|p| (p.1, None)).collect();
            let bounds = carry::reasonable_bounds(&carry::whole_ranges(tract), &anchors, None, &start);
            if let Ok(d) = carry::tune_read(tract, &start, &start, &coils::Asked::default(), &[t1, t2], [t.least_area_share * narrowest; QUADRUPLE], &t, read, &[LP, LD, VS, VO], Some(h.cents), &bounds) {
                if d.cents[0].hypot(d.cents[1]) < size(r) {
                    for k in 0..NUM_PARAMS {
                        shape[k] += d.params[k] - start[k];
                    }
                    (r, tuned) = ([d.cents[0], d.cents[1]], d.steps);
                }
            }
        }
        let weighs = [0.0, r[0].powi(2) + r[1].powi(2)];
        let read = Place { rounding: place.rounding, ..at };
        let lips = self.at(read);
        for k in [LP, LD] {
            shape[k] += lips[k] - own[k];
        }
        Ok(Heard { shape, read, before: before.to_vec(), after: r.to_vec(), soundings, tuned, own, weighs })
    }

    /**
        Where the space makes a point on the chart: the point, where it is within; else the point `at` makes it at
        (where the space is extended, the pushed polygon's edge on its ray from the hull's centre; else the hull's
        nearest point). */
    fn reach(&self, q: (f64, f64)) -> (f64, f64) {
        match &self.ring {
            Some(ring) => ring.within(q),
            None => into_hull(&self.hull, q),
        }
    }

    /**
        How far each vertex of the hull was pushed (Space::extend): its place, its pushed point's (both unrounded), and
        the pushed point's distance from the hull's centre against its own (1 where not pushed); none where the space is
        not extended. */
    pub fn pushes(&self) -> Vec<(Place, Place, f64)> {
        let Some(r) = &self.ring else { return Vec::new() };
        let d = |q: (f64, f64)| (q.0 - r.centre.0).hypot(q.1 - r.centre.1);
        r.vertices.iter().zip(&r.outer).map(|(&v, o)| (self.chart.place(v, 0.0), self.chart.place(o.0, 0.0), d(o.0) / d(v))).collect()
    }

    /// The triangles' area against the hull's: equal where the triangulation covers it.
    pub fn coverage(&self) -> (f64, f64) {
        let area = |p: &[(f64, f64)]| (0..p.len()).map(|i| p[i].0 * p[(i + 1) % p.len()].1 - p[(i + 1) % p.len()].0 * p[i].1).sum::<f64>() / 2.0;
        (self.triangles.iter().map(|t| area(&t.map(|k| self.points[k].0))).sum(), area(&self.hull))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::v24::tract::TCY;

    /*
        (The rhotic hook: r-coloured, its letter where it is; [ɚ] and [ɝ] written in one character, the same.)

        (The chart's corners: the close row twice the open row's width.) */
    #[test]
    fn places_from_ipa() {
        let s = space();
        let p = |x: &str| s.place(x).unwrap();
        let at = |row: f64, column: f64, rounding: f64| s.of_tongue(Place::new(row, column, rounding));
        assert_eq!(p("i"), Place::new(0.0, 0.0, 0.0));
        assert_eq!(p("u"), Place::new(0.0, 2.0, 1.0));
        assert_eq!(p("ɒː"), at(6.0, 2.0, 1.0));
        assert_eq!([p("ɯ"), p("u"), p("ɤ"), p("ʌ"), p("ɑ"), p("ɒ"), p("y"), p("ɨ"), p("ʉ")].map(|p| p.primary), [1.0, 1.0, 1.0, 1.0, 0.0, 0.0, 0.0, 0.5, 0.5]);
        assert_eq!(p("ˈɛ"), p("ɛ"));
        assert_eq!(p("e̞"), at(2.5, 0.0, 0.0));
        assert_eq!(p("ɯ̟"), at(0.0, 1.5, 0.0));
        assert_eq!(p("ä"), p("ä"));
        assert_eq!(p("ä"), Place::new(6.0, 1.0, 0.0));
        assert_eq!(p("o̽"), at(2.5, 1.5, 1.0));
        assert_eq!(p("ɔ̜"), at(4.0, 2.0, 0.5));
        assert_eq!(p("ə˞"), Place { rhotic: 1.0, ..p("ə") });
        assert_eq!(p("ɚ"), p("ə˞"));
        assert_eq!(p("ɝ"), Place { rhotic: 1.0, ..p("ɜ") });
        assert_eq!(p("ɑ˞ː"), Place { rhotic: 1.0, ..p("ɑ") });
        assert_eq!(p("u̹"), p("u"));
        assert!(s.place("aɪ").is_err());
        assert!(s.place("k").is_err());
        assert!(s.place("̞e").is_err());
        assert_eq!(s.chart(p("i")), (0.0, 0.0));
        assert_eq!(s.chart(p("u")), (4.0, 0.0));
        assert_eq!(s.chart(p("a")), (2.0, 3.0));
        assert_eq!(s.chart(p("ɑ")), (4.0, 3.0));
    }

    /*
        (The corners where the chart has them; [e] heard as near [i] as it is: its place near the close row.)

        (The rhotic shape by its sound, its rounding its IPA's: [ɝ] between [i] and [u] and lower, unrounded.)

        (Bark back to hertz, beyond both ends' corrections too; the map back from a place to its sound.) */
    #[test]
    fn anchors_placed_by_their_sound() {
        let s = space();
        let mut anchors: Vec<Anchor> = ["i", "u", "ä", "e"].iter().map(|x| anchor(s, x, 0.0)).collect();
        let sounds = [(275.0, 2320.0), (290.0, 705.0), (645.0, 1135.0), (290.0, 2325.0)];
        let map = s.place_by_sound(&mut anchors, &sounds).unwrap();
        for (a, x) in anchors.iter().zip(["i", "u", "ä"]) {
            let (want, got) = (s.chart(s.place(x).unwrap()), s.chart(a.place));
            assert!((want.0 - got.0).abs() < 1e-9 && (want.1 - got.1).abs() < 1e-9, "{x}: {got:?}");
        }
        assert!(anchors[3].place.row < 0.3 && anchors[3].place.column.abs() < 0.2, "{:?}", anchors[3].place);
        let r = s.rhotic_place(Some(&map), (450.0, 1300.0)).unwrap();
        assert!(r.row > 1.0 && r.column > 0.5 && r.column < 1.8 && r.rounding == 0.0 && r.rhotic == 0.0, "{r:?}");
        assert!((bark(1000.0) - 8.527).abs() < 0.01);
        for f in [80.0, 150.0, 500.0, 2500.0, 7000.0, 9000.0] {
            assert!((hz(bark(f)) / f - 1.0).abs() < 1e-12, "{f} Hz");
        }
        for (a, &(f1, f2)) in anchors.iter().zip(&sounds) {
            let (g1, g2) = map.sound(a.place);
            assert!((g1 / f1 - 1.0).abs() < 1e-9 && (g2 / f2 - 1.0).abs() < 1e-9, "{}: {g1} {g2}", a.name);
        }
    }

    /**
        A language's measured vowels: its corners at the space's corners, the rest where their measured sounds put them
        among them; a clarity moves each one from their centre, as far as its measured most. */
    /*
        (Each farther from the centre as the clarity grows, no farther than the most measured.)

        (A language's letter in IPA with its marks, its measured place displaced; one it has not measured, the chart's.)

        (Lam, Tjaden & Wilding 2012's increases: clear 0.45 of the area, overenunciating 0.79.) */
    #[test]
    fn a_languages_vowels_where_its_speakers_put_them() {
        let (s, p) = (space(), places());
        let near = |a: Place, b: Place| {
            let (x, y) = (s.chart(a), s.chart(b));
            (x.0 - y.0).hypot(x.1 - y.1)
        };
        for (tag, open) in [("en", "ɑ"), ("la", "a")] {
            let l = p.language(tag).unwrap();
            for (letter, corner) in [("i", "i"), ("u", "u"), (open, "ä")] {
                let got = l.place(letter.chars().next().unwrap(), 0.0).unwrap();
                assert!(near(got, s.place(corner).unwrap()) < 1e-9, "{tag} [{letter}] {got:?}");
            }
            let centre = |q: Place| {
                let (x, y) = s.chart(q);
                (x - l.centre.0).hypot(y - l.centre.1)
            };
            for c in l.letters() {
                let (a, b, most, beyond) = (l.place(c, 0.0).unwrap(), l.place(c, 1.0).unwrap(), l.place(c, p.most_clarity()).unwrap(), l.place(c, 9.0).unwrap());
                assert!((centre(b) / centre(a) - (1.0 + l.clear).sqrt()).abs() < 1e-9 && centre(most) > centre(b) && near(most, beyond) < 1e-12, "{tag} [{c}]");
            }
        }
        let la = p.language("la").unwrap();
        let row = |c: char| la.place(c, 0.0).unwrap().row;
        assert!(row('i') < row('e') && row('e') < row('ɛ') && row('ɛ') < row('a') && row('u') < row('o') && row('o') < row('ɔ'));
        assert!(near(s.place_in("iː", "en-us", 0.0).unwrap(), p.language("en").unwrap().place('i', 0.0).unwrap()) < 1e-9);
        assert_eq!(s.place_in("ə", "en", 1.0).unwrap(), s.place("ə").unwrap());
        assert_eq!(s.place_in("ɝ", "en", 0.0).unwrap().rhotic, 1.0);
        assert!(p.language("ko").is_none() && s.place_in("i", "ko", 1.0).unwrap() == s.place("i").unwrap());
        assert!((la.clear - 0.4525).abs() < 1e-9 && (p.most_clarity() - 0.79 / 0.4525).abs() < 1e-9);
    }

    /*
        (The speaker's own shape of the language's own phone where it has it, as the reader says it; else the space at
        its place in the language.)

        (A nearest is not its own: a speaker's /a/ is not its [ɑ] in English.) */
    #[test]
    fn a_vowel_asked_by_its_ipa() {
        let s = space();
        assert_eq!(said_with("æ", "en", 0.0, |n| n == "{"), Ok(Said::Own("{".into())));
        assert_eq!(said_with("æ", "en", 1.0, |_| false), Ok(Said::At(s.place_in("æ", "en", 1.0).unwrap())));
        assert_eq!(said_with("ˈiː", "", 0.0, |n| n == "i"), Ok(Said::Own("i".into())));
        assert_eq!(said_with("ɨ", "en", 0.0, |n| n == "1"), Ok(Said::Own("1".into())));
        assert_eq!(said_with("ɨ", "en", 0.0, |_| false), Ok(Said::At(s.place("ɨ").unwrap())));
        assert!(said_with("aɪ", "en", 0.0, |_| true).is_err() && said_with("k", "", 0.0, |_| true).is_err());
        assert_eq!(s.bounded(Place { rhotic: -1.0, root: 2.0, primary: 1.0, ..Place::new(9.0, -1.0, 2.0) }), Place { root: 1.0, ..Place::new(6.0, 0.0, 1.0) });
    }

    fn anchor(s: &Space, ipa: &str, v: f64) -> Anchor {
        let mut params = [v; NUM_PARAMS];
        params[LP] = 10.0 + v;
        params[LD] = 20.0 + v;
        Anchor { name: ipa.into(), place: s.place(ipa).unwrap(), params }
    }

    /*
        (Each anchor its own, but the tongue at [i] and [y]'s place, their mean, and the lips of the rounded close
        row, [y]'s and [u]'s.)

        ([ɯ]: [u]'s tongue, [i]'s lips; half rounded, halfway to [u]'s lips.)

        ([ɑ], beyond the hull: the hull's nearest point, between [ɔ] and [a].)

        (Uncoloured, rhoticity passed over; coloured, the rhotic shape at its own place, its displacement added
        elsewhere by rhoticity.) */
    #[test]
    fn a_speakers_space_is_its_anchors_between_them() {
        let s = space();
        let anchors: Vec<Anchor> = [("i", 0.0), ("e", 1.0), ("ɛ", 2.0), ("a", 3.0), ("u", 4.0), ("o", 5.0), ("ɔ", 6.0), ("y", 7.0), ("ə", 8.0)].iter().map(|&(x, v)| anchor(s, x, v)).collect();
        let sp = s.speaker(&anchors).unwrap();
        let (tri, hull) = sp.coverage();
        assert!((tri - hull).abs() < 1e-9, "triangles {tri}, hull {hull}");
        for a in &anchors {
            let got = sp.at(a.place);
            let tongue = if matches!(a.name.as_str(), "i" | "y") { 3.5 } else { a.params[0] };
            let lips = if matches!(a.name.as_str(), "u" | "y") { [15.5, 25.5] } else { [a.params[LP], a.params[LD]] };
            assert!((got[0] - tongue).abs() < 1e-9, "{}: {}", a.name, got[0]);
            assert!((got[LP] - lips[0]).abs() < 1e-9 && (got[LD] - lips[1]).abs() < 1e-9, "{}: lips", a.name);
        }
        let m = sp.at(s.place("ɯ").unwrap());
        assert!((m[0] - 4.0).abs() < 1e-9 && (m[LP] - 10.0).abs() < 1e-9);
        let half = sp.at(s.place("ɯ̹").unwrap());
        assert!((half[LP] - (10.0 + 0.5 * (15.5 - 10.0))).abs() < 1e-9, "{}", half[LP]);
        let back = sp.at(s.place("ɑ").unwrap())[0];
        assert!(back > 3.0 && back < 6.0, "{back}");
        let mut sp = sp;
        assert!(!sp.coloured());
        assert_eq!(sp.at(s.place("ɝ").unwrap()), sp.at(s.place("ɜ").unwrap()));
        let own = s.place("ə").unwrap();
        let mut shape = sp.at(own);
        shape[0] += 2.0;
        shape[LP] -= 1.0;
        sp.colour(shape, own);
        assert!(sp.coloured());
        assert!(sp.at(s.place("ə˞").unwrap()).iter().zip(&shape).all(|(a, b)| (a - b).abs() < 1e-9));
        let (plain, half) = (sp.at(s.place("ɑ").unwrap()), sp.at(Place { rhotic: 0.5, ..s.place("ɑ").unwrap() }));
        assert!((half[0] - plain[0] - 1.0).abs() < 1e-9 && (half[LP] - plain[LP] + 0.5).abs() < 1e-9);
    }

    /** A shape found before that has come to be narrower than it may be is opened toward the one it is weighed from, and stops where it is open enough; one that is not too narrow stays
        as it was. */
    #[test]
    fn a_found_shape_too_narrow_is_opened_and_no_further() {
        const RAISED_CM: f64 = 0.05;
        const AS_OPEN_WITHIN: f64 = 0.02;
        let voices = crate::blend::Voices::read(&crate::blend::voices_file()).unwrap();
        let mut tract = crate::v24::speaker::Speaker::read(&voices.file(&crate::blend::synthesis_home(), "JD2").unwrap()).unwrap().tract;
        let sounded = Sounded { space: space().speaker(&space().anchors(|n| tract.shape(n))).unwrap(), map: None, corners: Vec::new() };
        let own = tract.shape("i").unwrap();
        let begin = Begin { shape: None, own: Some(own), rounding: 0.0, held: Vec::new(), coils: Default::default(), stands: Stands::Already, bounds: carry::whole_ranges(&tract) };
        let least = sounded.allowed(&mut tract, &begin);
        let mut on = tract.clone();
        let mut openness = |shape: &[f64; NUM_PARAMS]| least_areas(&mut on, shape).iter().zip(&least).map(|(is, least)| is / least).fold(f64::INFINITY, f64::min);
        let mut narrow = own;
        while openness(&narrow) > HALF {
            narrow[TCY] += RAISED_CM;
        }
        let opened = sounded.opened(&mut tract, &narrow, &begin);
        assert!((1.0..1.0 + AS_OPEN_WITHIN).contains(&openness(&opened)), "{}", openness(&opened));
        assert!((0..NUM_PARAMS).all(|k| k == TCY || opened[k] == own[k]) && opened[TCY] > own[TCY]);
        assert_eq!(sounded.opened(&mut tract, &opened, &begin), opened);
    }

    /*
        (Each vertex pushed half again as far from the hull's centre, its parameters likewise from the centre's,
        as Space::extend pushes them where the engine hears them beyond; [u] not pushed.)

        (Within the hull, as it was.)

        (At [i]'s pushed point, its pushed tongue; halfway out, halfway; beyond it on its ray, the same as at it; [u] at
        its own.)

        (The lips pushed as the tongue is: the rows' lips at the place, plus the pushed point's lips less its vertex's.) */
    #[test]
    fn a_speakers_space_extended_beyond_its_vowels() {
        let s = space();
        let anchors: Vec<Anchor> = [("i", 0.0), ("e", 1.0), ("ɛ", 2.0), ("a", 3.0), ("u", 4.0), ("o", 5.0), ("ɔ", 6.0), ("ə", 8.0)].iter().map(|&(x, v)| anchor(s, x, v)).collect();
        let plain = s.speaker(&anchors).unwrap();
        let mut sp = plain.clone();
        let n = sp.hull.len() as f64;
        let centre = (sp.hull.iter().map(|v| v.0).sum::<f64>() / n, sp.hull.iter().map(|v| v.1).sum::<f64>() / n);
        let from = plain.at(s.chart.place(centre, 0.0));
        let u = s.chart.xy(s.place("u").unwrap());
        let (mut inner, mut outer) = (Vec::new(), Vec::new());
        for &v in &sp.hull {
            let params = sp.points.iter().find(|p| p.0 == v).unwrap().1;
            let k = if v == u { 1.0 } else { 1.5 };
            inner.push(params);
            outer.push(((centre.0 + k * (v.0 - centre.0), centre.1 + k * (v.1 - centre.1)), std::array::from_fn(|j| from[j] + k * (params[j] - from[j]))));
        }
        sp.ring = Some(Ring { centre, vertices: sp.hull.clone(), inner, outer: outer.clone() });
        for ipa in ["i", "e", "ɛ", "a", "u", "o", "ɔ", "ə", "ɨ", "ø", "ɐ"] {
            assert_eq!(sp.at(s.place(ipa).unwrap()), plain.at(s.place(ipa).unwrap()), "[{ipa}]");
        }
        let ring = sp.ring.as_ref().unwrap();
        let k = ring.vertices.iter().position(|&v| v == s.chart.xy(s.place("i").unwrap())).unwrap();
        let (v, (o, pushed)) = (ring.vertices[k], ring.outer[k]);
        let at = |q: (f64, f64)| sp.at(s.chart.place(q, 0.0));
        assert!((at(o)[0] - pushed[0]).abs() < 1e-9, "{} {}", at(o)[0], pushed[0]);
        let half = ((v.0 + o.0) / 2.0, (v.1 + o.1) / 2.0);
        assert!((at(half)[0] - (ring.inner[k][0] + pushed[0]) / 2.0).abs() < 1e-9);
        let far = (centre.0 + 2.0 * (o.0 - centre.0), centre.1 + 2.0 * (o.1 - centre.1));
        assert!((at(far)[0] - pushed[0]).abs() < 1e-9);
        assert_eq!(sp.at(s.place("u").unwrap()), plain.at(s.place("u").unwrap()));
        let lips_pushed = pushed[LP] - ring.inner[k][LP];
        let rows = plain.at(s.chart.place(o, 0.0))[LP];
        assert!((at(o)[LP] - (rows + lips_pushed)).abs() < 1e-9);
    }
}
