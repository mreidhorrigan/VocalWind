/*
    A singer's body between measured speakers (15 November 2026, interpolate among any measured speakers,
    including future additions. Rust implements the blend and reads speaker data and constants from
    configuration). The speakers are files, named
    in voices/speakers.json with what is known of each; a blend weighs any number of them, every number of each file
    (its anatomy, its articulatory parameters' ranges and neutral values, every shape, its glottis's parameters and
    shapes) by its speaker's weight, and is itself a speaker file, which every tool reads as it reads any other. A
    speaker weighed alone is itself. An element only some of the weighed speakers have is weighed among those that have
    it; a word that is not a number is the heaviest speaker's. Children are matched by the attributes the configuration
    names (a shape by its name, a glottis's control parameter by its index, a glottis model by its type), else by their
    order among their kind. A speaker's file is read with the vowel shapes learned for it (its `learned` files: shapes
    carried from a corpus) that it has none of; a vowel shape only some of the weighed speakers have is made for the others
    from their own vowel space (src/vowel_space.rs), where the sound of those that have it puts it among their own vowels,
    weighed at their weights, so the body moves smoothly from a speaker with it to one without (15 November 2026,
    adopt the proposed interpolation); a glide's, which the space has no place for, is their nearest's (src/phones.rs nearest_phone).
    A body made to sing a language says the vowels measured speakers of it were measured saying where those speakers put
    them among their own (languages/vowel-places.json), each made from each speaker's space before the speakers are
    weighed (research/VOCALWIND_LANGUAGES.md, design 4). research/VOCALWIND_CHOIR.md. */
use crate::carry;
use crate::coils;
use crate::corpora::Performer;
use crate::environment;
use crate::inventory::{inventory, phone, Kind};
use crate::pieces::{several, shared};
use crate::resonances::{self, Three};
use crate::rules::rules24;
use crate::segments::said_shape;
use crate::still::Still;
use crate::v24::tract::{LD, LP, TS1, TS2, TS3, TTX, TTY, VO, VS};
use crate::v24::speaker::Speaker;
use crate::v24::tract::{VocalTract, NUM_PARAMS};
use crate::v24::tube::{Fossae, Pocket};
use crate::vowel_space::{places, sound, space, Begin, Heard, Place, Sounded, Stands};
use crate::xml::{self, Node};
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, BTreeSet};
use musebots_registry::arithmetic::{HALF, PAIR, QUADRUPLE};

pub mod mouths;
pub mod prepared;

/**
    voices/speakers.json: where the speakers' files are, how a blend matches their elements, and each speaker.

    `folder`: The speakers' folder, under the synthesis folder (soloist.mjs's `synthesis`).

    `match_children_by`: The attributes that tell apart children of one kind under one element, in the order tried. */
#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Voices {
    pub about: String,
    pub folder: String,
    pub match_children_by: Vec<String>,
    pub speakers: BTreeMap<String, SpeakerEntry>,
}

/**
    A speaker: its file, and what is known of the person it was measured from.

    `first_author` gives the first author's surname in the publication identifying this speaker.

    `walls`: Its walls' tissue as measured of people like it, by its name in acoustics/tract.json's `walls.tissues` (men's or
    women's): what a renderer asks the passive core for where it asks the speakers' own walls (`tissue=`).

    `learned`: Files of shapes learned for it beyond its own, under this crate (including shapes carried from the earlier tract).

    `fossae`: Its two piriform fossae, where they are laid as measured (the file's `about`): what a renderer asks the engine
    for (`Voices::fossae`; sing-score.mjs --fossa measured, vtl-stream fossa=), and what a body made to sing a
    language is made on. The file written keeps each speaker file's own.

    `child`: A child (src/children.rs): a speaker made from the measured speakers and what was measured of children of its
    age and sex, its file made by vtl-child. None: a speaker measured of one person, its file its own. */
#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct SpeakerEntry {
    pub file: String,
    #[serde(default)]
    pub first_author: Option<String>,
    pub described: String,
    pub source: String,
    pub licence: String,
    pub walls: String,
    #[serde(default)]
    pub learned: Vec<String>,
    #[serde(default)]
    pub fossae: Option<[Pocket; PAIR]>,
    #[serde(default)]
    pub child: Option<crate::children::Child>,
}

/**
    What a body is made to sing (vtl-blend's `language=`, `clarity=` and `performer=`): the language whose measured vowels
    it says where measured speakers of it put them among their own (languages/vowel-places.json), spread apart by a clarity
    (0: as measured; src/vowel_space.rs LanguageVowels); and whose recorded sounds it makes, of a language with some, the
    speaker's nearest its size where none is named (resonances.rs). */
#[derive(Clone, Debug, Default)]
pub struct Sung {
    pub language: String,
    pub clarity: f64,
    pub performer: Performer,
}

/**
    The shapes a blend made for its speakers, by speaker: the language's sung, and those other weighed speakers have;
    the language's measured vowels it has no phone of its own for (said by their nearest); whose recorded sounds each speaker
    makes; what of the IPA's chart the body could not be given a shape of, and why; and, by speaker and shape, how far each made shape's first resonances are left
    from those asked (cents; vowel_space::Heard); and, where they were made now, each measured sound's shape as found (mouths.rs). */
#[derive(Clone, Debug, Default, serde::Serialize, serde::Deserialize, PartialEq)]
pub struct Made {
    pub sung: BTreeMap<String, Vec<String>>,
    pub lacking: BTreeMap<String, Vec<String>>,
    pub by_nearest: Vec<String>,
    pub performers: BTreeMap<String, Performer>,
    pub not_said: Vec<String>,
    pub missed: BTreeMap<String, BTreeMap<String, Vec<f64>>>,
    #[serde(skip)]
    pub mouths: BTreeMap<String, BTreeMap<String, mouths::Mouth>>,
}

/// A file of learned shapes: each one's name and its parameters by name.
#[derive(Debug, Deserialize)]
struct Learned {
    shapes: Vec<LearnedShape>,
}

#[derive(Debug, Deserialize)]
struct LearnedShape {
    name: String,
    params: BTreeMap<String, f64>,
}

impl Voices {
    /// Preserve the source ID for file lookup and blends. Composite voices keep their own names.
    pub fn participant_name(&self, id: &str) -> String {
        match self.speakers.get(id).and_then(|s| s.first_author.as_deref()) {
            Some(author) => format!("{author}-{id}"),
            None => id.to_string(),
        }
    }

    pub fn read(path: &str) -> Result<Voices, String> {
        crate::read_json(path)
    }

    /// A speaker's file, under the synthesis folder.
    pub fn file(&self, synthesis: &str, id: &str) -> Result<String, String> {
        let s = self.speakers.get(id).ok_or_else(|| format!("no speaker {id} (voices/speakers.json has {})", self.ids()))?;
        Ok(format!("{synthesis}/{}/{}", self.folder, s.file))
    }

    fn ids(&self) -> String {
        self.speakers.keys().cloned().collect::<Vec<_>>().join(", ")
    }

    /// The speakers' files weighed as asked ("JD2=0.3,W02=0.7"), as a speaker file's text.
    pub fn blend_text(&self, synthesis: &str, asked: &str) -> Result<String, String> {
        self.blend_sung(synthesis, asked, None).map(|(text, _)| text)
    }

    /**
        The speakers' files weighed as asked, made to sing a language where one is given: a speaker file's text, and the
        vowel shapes made from the speakers' spaces. */
    pub fn blend_sung(&self, synthesis: &str, asked: &str, sung: Option<&Sung>) -> Result<(String, Made), String> {
        self.prepare(synthesis, asked, sung, false)
    }

    /// For vtl-stream, the chart may be built as phrases arrive. Other consumers receive a complete standalone speaker.
    pub fn prepare(&self, synthesis: &str, asked: &str, sung: Option<&Sung>, streaming: bool) -> Result<(String, Made), String> {
        let weights = weights(asked)?;
        let mut roots = Vec::new();
        for (id, w) in &weights {
            roots.push((id.clone(), self.speaker(synthesis, id)?, *w));
        }
        let mut made = vowels_made(self, synthesis, &mut roots, sung)?;
        let mut roots: Vec<(Node, f64)> = roots.into_iter().map(|(_, n, w)| (n, w)).collect();
        stand_ins(&mut roots);
        let weighed: Vec<(&Node, f64)> = roots.iter().map(|(n, w)| (n, *w)).collect();
        let mut root = blend(&weighed, &self.match_children_by)?;
        root.attributes.push((WEIGHED.into(), asked.into()));
        if let Some(sung) = sung {
            made.not_said = lay_language(&mut root, &sung.language, self.fossae(&weights), streaming)?;
        }
        Ok((write(&root), made))
    }

    /** A speaker as it says a language: its file's text with the mouth shapes kept of it (mouths.rs) for the variety, or the nearest it has any
    for, so that a German speaker's English is not said with German's; none where it has none, and its own file serves. */
    pub fn spoken(&self, synthesis: &str, id: &str, language: &str) -> Result<Option<String>, String> {
        let kept = mouths::read(id)?.varieties;
        let Some(variety) = crate::varieties::whose(&kept, language) else { return Ok(None) };
        let sung = Sung { language: variety.into(), ..Sung::default() };
        prepared::body(self, synthesis, &format!("{id}=1"), Some(&sung), false).map(|(text, _)| Some(text))
    }

    /// The piriform fossae of a body weighed from speakers, as measured (`SpeakerEntry::fossae`): theirs weighed, none where one of them has none.
    pub fn fossae(&self, weights: &[(String, f64)]) -> Option<Fossae> {
        let each = weights.iter().filter(|(_, w)| *w > 0.0).map(|(id, w)| Some((self.speakers.get(id)?.fossae?, *w))).collect::<Option<Vec<([Pocket; PAIR], f64)>>>()?;
        let whole: f64 = each.iter().map(|(_, w)| w).sum();
        let mean = |of: &dyn Fn(&[Pocket; PAIR]) -> f64| each.iter().map(|(two, w)| w * of(two)).sum::<f64>() / whole;
        (whole > 0.0).then(|| Fossae::Two(std::array::from_fn(|i| Pocket { length_cm: mean(&|two| two[i].length_cm), volume_cm3: mean(&|two| two[i].volume_cm3) })))
    }

    /** What a voice of a body weighed from speakers is asked beside its file: the walls and the airways of the one weighed most, as no walls lie
    between two people's yet, but one duct for airways where one of them is a child, whose own are not laid; and its pockets, the speakers' weighed. */
    pub fn beside(&self, weights: &[(String, f64)]) -> Result<Vec<String>, String> {
        let (most, _) = weights.iter().max_by(|a, b| a.1.total_cmp(&b.1)).ok_or("no speaker weighed")?;
        let walls = &self.speakers.get(most).ok_or_else(|| format!("no speaker {most}"))?.walls;
        let child = weights.iter().any(|(id, w)| *w > 0.0 && self.speakers.get(id).is_some_and(|speaker| speaker.child.is_some()));
        let airways = if child { "duct" } else { walls };
        let pockets = self.fossae(weights).map(|pockets| format!("fossa={}", pockets.told()));
        Ok([format!("tissue={walls}"), format!("airways={airways}")].into_iter().chain(pockets).collect())
    }

    /// What a speaker's file is weighed from, each with its weight: as the file says (`WEIGHED`), else the speaker whose own it is.
    pub fn body(&self, file: &str, root: &Node) -> Result<Vec<(String, f64)>, String> {
        if let Some(asked) = root.attr(WEIGHED) {
            return weights(asked);
        }
        let named = std::path::Path::new(file).file_name().map(|n| n.to_string_lossy().into_owned()).unwrap_or_default();
        let own = self.speakers.iter().find(|(_, s)| s.file == named);
        own.map(|(id, _)| vec![(id.clone(), 1.0)]).ok_or_else(|| format!("{file}: neither a speaker's of voices/speakers.json nor weighed from them (vtl-blend write)"))
    }

    /// How far the speakers measured of one person move their parameters (`Measured`), those whose files are installed.
    fn measured(&self, synthesis: &str) -> Result<Measured, String> {
        let mut out = Measured::default();
        for id in self.speakers.iter().filter(|(_, s)| s.child.is_none()).map(|(id, _)| id) {
            let Ok(text) = self.file(synthesis, id).and_then(|path| std::fs::read_to_string(path).map_err(|e| e.to_string())) else { continue };
            let mut tract = Speaker::parse(&text).map_err(|e| format!("{id}: {e}"))?.tract;
            tract.open_throat();
            let vowels = space().anchors(|n| tract.shape(n));
            for a in &vowels {
                let wide = lips_end(&mut tract, &a.params);
                if wide > out.widest.1 {
                    out.widest = (a.name.clone(), wide);
                }
            }
            let share = |v: &[f64; NUM_PARAMS]| -> [f64; NUM_PARAMS] { std::array::from_fn(|k| (v[k] - tract.param[k].min) / (tract.param[k].max - tract.param[k].min)) };
            out.vowels.extend(vowels.iter().map(|a| (share(&a.params), Some(a.place.rounding))));
        }
        Ok(out)
    }

    /// A speaker's file, with the vowel shapes learned for it that it has none of, each named by the sound it makes (`learned_as`), and its hisses' shapes moved as was found (hisses.rs `Found`).
    // (Its parameters in the order of the speaker's own shapes.)
    pub fn speaker(&self, synthesis: &str, id: &str) -> Result<Node, String> {
        let path = self.file(synthesis, id)?;
        let mut root = xml::parse(&std::fs::read_to_string(&path).map_err(|e| format!("{path}: {e}"))?)?;
        for file in &self.speakers[id].learned {
            let path = format!("{}/{file}", crate::home());
            let learned: Learned = crate::read_json(&path)?;
            let shapes = tract_shapes(&mut root).ok_or_else(|| format!("{id}: no vocal tract shapes"))?;
            let order: Vec<String> = shapes.children.first().map(|s| s.children.iter().filter_map(|p| p.attr("name").map(str::to_string)).collect()).unwrap_or_default();
            for (name, s) in learned.shapes.iter().map(|s| (sounding(&s.name), s)).filter(|(name, _)| is_vowel_shape(name)) {
                if shapes.children.iter().any(|c| c.attr("name") == Some(name)) {
                    continue;
                }
                let mut params = Vec::new();
                for p in &order {
                    let v = s.params.get(p).ok_or_else(|| format!("{path}: /{}/ has no {p}", s.name))?;
                    params.push(Node { name: "param".into(), attributes: vec![("name".into(), p.clone()), ("value".into(), format!("{v}"))], children: Vec::new() });
                }
                shapes.children.push(Node { name: "shape".into(), attributes: vec![("name".into(), name.into())], children: params });
            }
        }
        if let Some(moved) = crate::hisses::Found::open()?.speakers.get(id) {
            let shapes = tract_shapes(&mut root).ok_or_else(|| format!("{id}: no vocal tract shapes"))?;
            let of = |shape: &Node| moved.get(shape.attr("name")?.split('(').next()?);
            shapes.children.iter_mut().filter_map(|shape| of(shape).map(|by| (shape, by))).try_for_each(|(shape, by)| moved_by(shape, by)).map_err(|e| format!("{id}: {e}"))?;
        }
        Ok(root)
    }
}

/// A shape's parameters each moved by what `by` says of it.
fn moved_by(shape: &mut Node, by: &BTreeMap<String, f64>) -> Result<(), String> {
    for (name, x) in by {
        let param = shape.children.iter_mut().find(|p| p.attr("name") == Some(name)).ok_or_else(|| format!("a shape with no {name}"))?;
        let own: f64 = param.attr("value").and_then(|v| v.parse().ok()).ok_or_else(|| format!("a shape whose {name} is no number"))?;
        param.attributes.iter_mut().filter(|(key, _)| key == "value").for_each(|(_, value)| *value = format!("{}", own + x));
    }
    Ok(())
}

/// A speaker file's vocal tract's shapes.
fn tract_shapes(root: &mut Node) -> Option<&mut Node> {
    root.children.iter_mut().find(|c| c.name == "vocal_tract_model")?.children.iter_mut().find(|c| c.name == "shapes")
}

/// The shape of the sound that a learned one makes, by what it was learned as.
fn sounding(learned: &str) -> &str {
    let made = || inventory().phones.values().find(|p| p.learned_as.as_deref() == Some(learned));
    made().and_then(|p| p.vowel_shape()).unwrap_or(learned)
}

/// Whether a shape is the one a vowel or glide of the inventory is made to (languages/phones.json).
pub fn is_vowel_shape(name: &str) -> bool {
    crate::inventory::phone(name).is_some_and(|p| p.vowel_shape() == Some(name))
}

/// Whether a shape is an r-coloured vowel's (its place on the chart: languages/vowel-space.json).
pub fn is_rhotic_shape(name: &str) -> bool {
    vowel_place(name).is_some_and(|place| place.rhotic > 0.0)
}

/// The shape a speaker without a vowel's own makes it to: its nearest phone's (languages/ipa.json's shared nearest).
fn stand_in_shape(name: &str) -> Option<&'static str> {
    if !is_vowel_shape(name) {
        return None;
    }
    crate::phones::nearest_phone(name).and_then(crate::inventory::phone).and_then(|p| p.vowel_shape())
}

/// A vowel's place in the space, where the space has one: a vowel's (not a glide's) phone's IPA's.
pub(crate) fn vowel_place(name: &str) -> Option<Place> {
    let p = phone(name).filter(|p| p.kind == Kind::Vowel && p.vowel_shape() == Some(name))?;
    space().place(p.ipa.first()?).ok()
}

/**
    A vowel shape's rounding, where the space has its place (0 spread, 1 rounded): what its lips are held to when it
    is tuned (carry::reasonable_bounds). */
pub fn vowel_rounding(name: &str) -> Option<f64> {
    vowel_place(name).map(|place| place.rounding)
}

/**
    A language's measured vowels (languages/vowel-places.json) and the shapes it says them with: each letter's own phone's,
    never its nearest's (those letters noted). */
pub fn language_shapes(language: &str, made: &mut Made) -> Result<Vec<(String, String)>, String> {
    let Some(measured) = places().language(language) else { return Ok(Vec::new()) };
    let mut out: Vec<(String, String)> = Vec::new();
    for c in measured.letters() {
        let letter = c.to_string();
        let shape = match crate::phones::phones_in(&letter, language) {
            Some((found, false)) if found.len() == 1 => phone(found[0]).filter(|p| p.kind == Kind::Vowel).and_then(|p| p.vowel_shape()),
            _ => None,
        };
        let Some(shape) = shape else {
            made.by_nearest.push(letter);
            continue;
        };
        if let Some((other, _)) = out.iter().find(|(_, s)| s == shape) {
            return Err(format!("{language}: [{other}] and [{letter}] are said with one shape, /{shape}/"));
        }
        out.push((letter, shape.to_string()));
    }
    Ok(out)
}

/// A streamed file allows lateral release from the start. Keep the original tongue range for deriving each independent shape.
const BEFORE_LATERALS: &str = "before_laterals";

/// Hold the language's contacts on the blended body. Standalone files include the chart. The page has a single consumer that knows the phones of each phrase.
fn lay_language(root: &mut Node, language: &str, fossae: Option<Fossae>, streaming: bool) -> Result<Vec<String>, String> {
    #[cfg(test)]
    let start = std::time::Instant::now();
    let mut tract = VocalTract { mended: true, ..Speaker::parse(&write(root))?.tract };
    tract.open_throat();
    let mut not_said = crate::made::hold(&mut tract, language);
    if streaming {
        root.set(BEFORE_LATERALS, tract.param[TS2].min);
        tract.param[TS2].min = tract.param[TS2].min.min(crate::made::LOWERED);
    } else {
        let mut laid = basis(&tract, fossae)?;
        #[cfg(test)]
        let phones = std::time::Instant::now();
        not_said.extend(crate::made::lay_for(&mut laid, inventory().phones.keys().map(String::as_str)));
        #[cfg(test)]
        let weighing = std::time::Instant::now();
        tract.shapes.extend(laid.shapes.drain(tract.shapes.len()..));
        tract.param[TS2].min = laid.param[TS2].min;
        tract.weights = crate::weights::found(&VocalTract { shapes: tract.shapes.clone(), ..laid })?;
        #[cfg(test)]
        eprintln!("before phones {:?}, lay_for {:?}, found {:?}", phones - start, weighing - phones, weighing.elapsed());
    }
    not_said.extend(crate::made::beside_every_vowel(&mut tract, language));
    let model = root.children.iter_mut().find(|c| c.name == "vocal_tract_model").ok_or("a speaker with no vocal tract")?;
    tract.write_xml(model)?;
    Ok(not_said)
}

fn basis(tract: &VocalTract, fossae: Option<Fossae>) -> Result<VocalTract, String> {
    let mut laid = VocalTract { mended: true, ..tract.clone() };
    laid.anatomy.fossae = fossae.unwrap_or(laid.anatomy.fossae);
    crate::hisses::lay_passages(&mut laid)?;
    Ok(laid)
}

/** Consonants are made on the blended speaker before adapting its anatomy to the singer.
    Only the vowel tier enters the joint weight calculation. All its shapes are already in the file. */
pub struct Chart {
    body: Speaker,
    basis: Option<VocalTract>,
    args: Vec<String>,
    masses: crate::v24::setup::Masses,
}

impl Chart {
    pub fn streamed(body: &Speaker, args: &[String], masses: &crate::v24::setup::Masses) -> Option<Box<Self>> {
        body.root.attr(BEFORE_LATERALS)?;
        Some(Box::new(Self { body: body.clone(), basis: None, args: args.to_vec(), masses: masses.clone() }))
    }

    fn begin(&mut self) -> Result<VocalTract, String> {
        let voices = Voices::read(&voices_file())?;
        let weights = voices.body(&self.args[0], &self.body.root)?;
        let mut raw = self.body.tract.clone();
        raw.param[TS2].min = self.body.root.num(BEFORE_LATERALS)?;
        let mut laid = basis(&raw, voices.fossae(&weights))?;
        let mut weighed = laid.clone();
        weighed.shapes = raw.shapes;
        weighed.param[TS2].min = self.body.tract.param[TS2].min;
        laid.weights = crate::weights::found(&weighed)?;
        Ok(laid)
    }

    /// Reapply the singer's anatomy, lower tract and passages only when the set grows. Existing phrases keep their own tract.
    pub(crate) fn extend<'a>(&mut self, phones: impl Iterator<Item = &'a str>, tract: &mut VocalTract) -> Result<(), String> {
        let first = self.basis.is_none();
        if first {
            self.basis = Some(self.begin()?);
        }
        let laid = self.basis.as_mut().unwrap();
        let before = laid.shapes.len();
        let min = laid.param[TS2].min;
        let missed = crate::made::lay_for(laid, phones);
        laid.param[TS2].min = min;
        if before != laid.shapes.len() {
            let mut singer = self.body.clone();
            singer.tract.shapes.extend_from_slice(&laid.shapes[before..]);
            singer.tract.weights.clone_from(&laid.weights);
            if let Err(why) = crate::v24::setup::lay_body(&mut singer, &self.args, &self.masses, &self.args[0]) {
                laid.shapes.truncate(before);
                if first {
                    self.basis = None;
                }
                return Err(why);
            }
            self.body.tract.shapes.extend_from_slice(&laid.shapes[before..]);
            *tract = singer.tract;
        } else if first {
            tract.weights.clone_from(&laid.weights);
        }
        if missed.is_empty() { Ok(()) } else { Err(missed.join(", ")) }
    }
}

/// A shape set among a speaker's shapes: its parameters' values where it has it, else the shape added.
fn set_shape(shapes: &mut Node, name: &str, params: &[(String, f64)]) {
    let param = |(p, v): &(String, f64)| Node { name: "param".into(), attributes: vec![("name".into(), p.clone()), ("value".into(), format!("{v}"))], children: Vec::new() };
    let children: Vec<Node> = params.iter().map(param).collect();
    match shapes.children.iter_mut().find(|c| c.attr("name") == Some(name)) {
        Some(s) => s.children = children,
        None => shapes.children.push(Node { name: "shape".into(), attributes: vec![("name".into(), name.into())], children }),
    }
}

/// Measured speakers' own vowels, each parameter in shares of its range, with each one's rounding; and the one of them whose lips end the widest, and how wide (`lips_end`) (Voices::measured).
#[derive(Clone, Debug, Default)]
struct Measured {
    vowels: Vec<([f64; NUM_PARAMS], Option<f64>)>,
    widest: (String, f64),
}

/// How near the lips' parting is found that ends them so wide (cm).
const PARTED_WITHIN_CM: f64 = 0.01;

/// How wide a shape's lips end, for its tract's size (cm2 a squared cm of its length).
fn lips_end(tract: &mut VocalTract, shape: &[f64; NUM_PARAMS]) -> f64 {
    tract.calculate(shape);
    let tube = tract.tube();
    tube.area_cm2.last().copied().unwrap_or(0.0) / tube.length_cm.iter().sum::<f64>().powi(2)
}

/// How far apart a shape's lips (LD) end so wide, or the tract's furthest.
fn parted(tract: &mut VocalTract, mut shape: [f64; NUM_PARAMS], wide: f64) -> f64 {
    let (mut near, mut far) = (shape[LD], tract.param[LD].max);
    while far - near > PARTED_WITHIN_CM {
        shape[LD] = HALF * (near + far);
        if lips_end(tract, &shape) <= wide {
            near = shape[LD];
        } else {
            far = shape[LD];
        }
    }
    near
}

impl Measured {
    /**
        Each parameter's bounds on a tract as a shape is made for a language: for a vowel of a rounding what the speakers'
        vowels span (carry::reasonable_bounds), a spread one's lips the spread ones' alone, where a rounded one's may stand
        as open as any (American English's hardly close); for a shape begun from a measurement of its own -- a glide, an
        r-coloured vowel, a lateral -- the tract's whole range, but its lips' and its tongue's sides' the vowels': no
        vowel's or glide's are let down, as only a lateral's are (phones.json `hisses`, `sides_lead`). The lips may part
        as far as has the speaker's own shape of the vowel they were measured the widest in end as wide, for its tract's
        size: the same share of one tract's range opens another's lips less (JD2's [a] 2.52 cm2 at their end where M01's
        opens them 5.40, and an American man's [ɑ] 5.03 on a longer tract: B. Story, I. Titze & E. Hoffman 1996, "Vocal
        tract area functions from magnetic resonance imaging", JASA 100(1), 537-554, doi:10.1121/1.415960). */
    fn bounds(&self, tract: &mut VocalTract, rounding: Option<f64>) -> Vec<(f64, f64)> {
        let whole = carry::whole_ranges(tract);
        let on = |s: &[f64; NUM_PARAMS]| -> [f64; NUM_PARAMS] { std::array::from_fn(|k| whole[k].0 + s[k] * (whole[k].1 - whole[k].0)) };
        let laid: Vec<([f64; NUM_PARAMS], Option<f64>)> = self.vowels.iter().map(|(s, r)| (on(s), *r)).collect();
        let Some((first, _)) = laid.first() else { return whole };
        let mut spanned = carry::reasonable_bounds(&whole, &laid, rounding.filter(|r| *r < carry::ROUNDED_FROM), first);
        if let Some(own) = tract.shape(&self.widest.0) {
            spanned[LD].1 = spanned[LD].1.max(parted(tract, own, self.widest.1));
        }
        (0..NUM_PARAMS).map(|k| if rounding.is_some() || matches!(k, LP | LD | TS1 | TS2 | TS3) { spanned[k] } else { whole[k] }).collect()
    }
}

/// Whether a speaker's shape is a phone's in one of its vowels' contexts, at its own place or one it is drawn to.
fn stands_in(p: &crate::inventory::Phone, shape: &str) -> bool {
    p.oral.iter().chain(p.drawn.values()).any(|oral| shape.strip_prefix(oral.as_str()).is_some_and(|rest| rest.starts_with('(')))
}

/// What a made shape is brought to: a place on the chart, or a measured sound's first resonances (Hz), and from what.
#[derive(Clone, Debug)]
enum Goal {
    Place(Place),
    Sound(Three, Begin),
}

/** The goals' beginnings held as the language's speakers hold their mouths, where they were measured (coils.rs): every vowel's, glide's
and liquid's. What the coils tell -- the tongue, the jaw and the lips -- is kept by them within the tract's own range, no longer
within what the scanned speakers' vowels span. Each is begun twice, from where the coils stand and from where it sounds, the lighter said. `from`: The vowels' own shapes on the speaker's space, which the body's middle place is
told by. */
fn hold(goals: &mut Vec<(String, Goal)>, from: &BTreeMap<String, [f64; NUM_PARAMS]>, language: &str, tract: &mut VocalTract) {
    let Some(measured) = coils::of(language) else { return };
    let own: Vec<(&str, [f64; NUM_PARAMS])> = from.iter().map(|(name, shape)| (name.as_str(), *shape)).collect();
    let Some(middle) = measured.middle(tract, &own) else { return };
    let whole = carry::whole_ranges(tract);
    let mut sounding = Vec::new();
    for (name, goal) in goals.iter_mut() {
        let Goal::Sound(hz, begin) = goal else { continue };
        let Some(from) = measured.stands(name) else { continue };
        begin.coils.at = std::array::from_fn(|k| from.get(k).map(|cm| middle[k] + cm).or(begin.coils.at[k]));
        begin.coils.cents_per_cm = measured.told_apart_by().map(|cm| carry::settings().said.heard_cents / cm);
        coils::TOLD.iter().for_each(|&k| begin.bounds[k] = whole[k]);
        sounding.push((name.clone(), Goal::Sound(*hz, Begin { stands: Stands::Own, ..begin.clone() })));
    }
    goals.extend(sounding);
}

/**
    The shapes a speaker's body is given to say a measured language's sounds (resonances.rs), the speaker's own beside
    them left as they are: each vowel's, glide's and lateral's one and each diphthong's two, under the phone's own name
    (segments::said_shape). A vowel is begun from the speaker's space, its lips the inventory's vowel's; an r-coloured one
    and a glide from the speaker's own shape of it, a glide from its nearest phone's too, whichever comes nearest it: [w]'s
    was learned from a corpus and carried over, where the speaker was scanned holding an [u]; a lateral from the speaker's in each vowel's context, whichever comes
    nearest it, its tongue's tip and sides held where they make it one, its lips as open as beside an open vowel, and the
    rest of the tongue moved: English's [ɫ] is a sound of the whole tongue, its body drawn back (R. Sproat & O. Fujimura
    1993, "Allophonic variation in English /l/ and its implications for phonetic implementation", J. Phonetics 21(3),
    291-311, doi:10.1016/S0095-4470(19)31340-3), where German's goes with its vowel. A clarity spreads the vowels from
    their centre as it does a language's placed on the chart. */
fn said_by(language: &resonances::Language, measured: &Measured, tract: &mut VocalTract, still: &mut Still, sounded: &Sounded, sung: &Sung) -> Result<(Vec<(String, Goal)>, Performer), String> {
    let anchors: BTreeSet<String> = space().anchors(|n| tract.shape(n)).into_iter().map(|a| a.name).collect();
    let mut third = BTreeMap::new();
    for name in language.phones().filter(|name| environment::sound(name) == *name) {
        let own = phone(name).filter(|p| p.kind == Kind::Vowel).and_then(|p| p.vowel_shape()).filter(|s| anchors.contains(*s) && !is_rhotic_shape(s) && *s != rules24().neutral_vowel).and_then(|s| tract.shape(s));
        let Some(shape) = own else { continue };
        tract.calculate(&shape);
        still.forget();
        if let [_, _, f3] = still.resonances(&tract.tube(), 3)[..] {
            third.insert(name.to_string(), f3);
        }
    }
    let (sounds, whose) = language.on(&third, &sung.performer.or_character(&sung.language)).ok_or("no vowel of the language's is the speaker's own: its size among its speakers is not known")?;
    let rounding = |shape: &str| vowel_rounding(shape).unwrap_or(0.0);
    let mut out = Vec::new();
    let mut from_space = Vec::new();
    for (name, ends) in sounds.iter().filter(|(name, _)| environment::shaped(name)) {
        let p = phone(name).ok_or_else(|| format!("{name}: no phone"))?;
        let own = |tract: &VocalTract| crate::segments::vowel_shape_on(name, |x| tract.shape(x).is_some()).and_then(|s| tract.shape(&s)).ok_or_else(|| format!("{name}: no shape of the speaker's to begin from"));
        match (p.kind, &p.shapes, p.vowel_shape()) {
            (Kind::Diphthong, Some(shapes), _) => from_space.extend((0..PAIR).map(|k| (said_shape(name, k + 1), ends[k], rounding(&shapes[k])))),
            (Kind::Vowel, _, Some(shape)) if !is_rhotic_shape(shape) => from_space.push((said_shape(name, 1), ends[0], rounding(shape))),
            (Kind::Vowel | Kind::Glide, _, Some(_)) => {
                let kin = crate::phones::nearest_phone(name).and_then(|n| crate::segments::own_shape_on(n, |x| tract.shape(x).is_some())).and_then(|s| tract.shape(&s));
                for mut shape in std::iter::once(own(tract)?).chain(kin.filter(|_| p.kind == Kind::Glide)) {
                    let bounds = measured.bounds(tract, None);
                    for k in [TS1, TS2, TS3] {
                        shape[k] = shape[k].max(bounds[k].0);
                    }
                    out.push((said_shape(name, 1), Goal::Sound(ends[0], Begin { shape: Some(shape), own: None, rounding: 0.0, held: vec![VS, VO], coils: Default::default(), stands: Stands::Nowhere, bounds })));
                }
            }
            _ => {
                let open = p.oral.iter().find_map(|oral| tract.shape(&format!("{oral}(a)"))).ok_or_else(|| format!("{name}: no shape of the speaker's to begin from"))?;
                let bounds = measured.bounds(tract, None);
                for (_, mut shape) in tract.shapes.iter().filter(|(shape, _)| stands_in(p, shape)).cloned() {
                    [LP, LD].iter().for_each(|&k| shape[k] = open[k]);
                    out.push((said_shape(name, 1), Goal::Sound(ends[0], Begin { shape: Some(shape), own: None, rounding: 0.0, held: vec![LP, LD, TTX, TTY, TS3, VS, VO], coils: Default::default(), stands: Stands::Nowhere, bounds: bounds.clone() })));
                }
            }
        }
    }
    let mut placed = Vec::new();
    for (_, f, rounding) in &from_space {
        placed.push((sounded.map.as_ref().ok_or("no map from a sound to its place")?.place((f[0], f[1]), *rounding), 1.0));
    }
    let (centre, spread) = (space().mean_place(&placed).ok_or("no vowel of the language's")?, places().spread(sung.clarity));
    let from: BTreeMap<String, [f64; NUM_PARAMS]> = from_space.iter().zip(&placed).map(|((name, ..), (at, _))| (name.clone(), sounded.space.at(*at))).collect();
    for ((shape, f, rounding), (at, _)) in from_space.into_iter().zip(placed) {
        let (f1, f2) = if spread == 1.0 { (f[0], f[1]) } else { sounded.map.as_ref().map(|m| m.sound(space().spread(at, centre, spread))).unwrap_or((f[0], f[1])) };
        out.push((shape, Goal::Sound([f1, f2, f[2]], Begin { shape: None, own: None, rounding, held: vec![VS, VO], coils: coils::Asked::wide(coils::throat(&sung.language, at)), stands: Stands::Nowhere, bounds: measured.bounds(tract, Some(rounding)) })));
    }
    hold(&mut out, &from, &sung.language, tract);
    Ok((out, whose))
}

/**
    The vowel shapes each weighed speaker is given from its own vowel space as its engine sounds it (Space::of_speaker;
    research/VOCALWIND_LANGUAGES.md, design 4): the language's sung -- its measured sounds' (`said_by`), or its vowels at
    the places its measured speakers put them (but the space's corners', the speaker's own, so its consonants' shapes in
    their contexts stay its own); and each vowel shape
    another weighed speaker has and it lacks, where the sound of those that have it puts it among their own vowels
    (weighed as they are; its rounding and rhoticity its letter's). Each brought to sound at its place on the speaker's
    own engine (vowel_space::Sounded::heard), each on a thread of its own, once (BroughtBefore). Every shape made from
    the spaces before any is written. */
/*
    (The speakers weighed that have shapes: the body's; saying a language whose speakers' tongues were measured, each has its tongue's root to itself.)

    (Each speaker's space sounded within the scheduled worker limit, its tract mended as every voice that sounds is: unmended, a shape
    a rounding from another can lay another tract, and its resonances leap.)

    (A vowel the language sings is made where its speakers put it, whoever has it: its sound is not sought.)

    (Each speaker's shapes to make: the language's sung, at their places, and those it lacks.)

    (A measured sound still missed is begun again from the shapes brought nearest it, and kept where it weighs less.)

    (Of a shape brought from more than one beginning, the one that came nearest; a lateral's then in every context too, the speaker's own.) */
fn vowels_made(voices: &Voices, synthesis: &str, roots: &mut [(String, Node, f64)], sung: Option<&Sung>) -> Result<Made, String> {
    let s = space();
    let mut made = Made::default();
    let recorded = sung.and_then(|g| resonances::language(&g.language));
    let language = match sung {
        Some(g) if recorded.is_none() => language_shapes(&g.language, &mut made)?,
        _ => Vec::new(),
    };
    let at: Vec<usize> = (0..roots.len()).filter(|&i| roots[i].2 > 0.0 && tract_shapes(&mut roots[i].1).is_some()).collect();
    if sung.is_some_and(|g| crate::coils::of(&g.language).is_some()) {
        for &i in &at {
            root_freed(&mut roots[i].1)?;
        }
    }
    let had: Vec<BTreeSet<String>> = at
        .iter()
        .map(|&i| tract_shapes(&mut roots[i].1).map(|s| s.children.iter().filter_map(|c| c.attr("name")).filter(|n| vowel_place(n).is_some()).map(str::to_string).collect()).unwrap_or_default())
        .collect();
    let mut lacking: BTreeSet<String> = had.iter().flatten().filter(|n| had.iter().any(|h| !h.contains(*n))).cloned().collect();
    let fossae: Vec<Option<Fossae>> = at.iter().map(|&i| voices.fossae(&[(roots[i].0.clone(), 1.0)]).filter(|_| sung.is_some())).collect();
    if language.is_empty() && recorded.is_none() && lacking.is_empty() && fossae.iter().all(Option::is_none) {
        return Ok(made);
    }
    if sung.is_some() {
        lacking.extend(inventory().phones.values().filter_map(|p| p.vowel_shape()).filter(|n| vowel_place(n).is_some() && !had.iter().any(|h| h.contains(*n))).map(str::to_string));
    }
    let texts: Vec<String> = at.iter().map(|&i| write(&roots[i].1)).collect();
    let before = BroughtBefore::read();
    let batch = sung.filter(|_| recorded.is_none() && at.len() <= PAIR && before.file.is_some()).map(|g| {
        let sources: BTreeMap<_, _> = at.iter().enumerate().map(|(k, &i)| {
            let id = &roots[i].0;
            (id, (fnv(FNV_START, texts[k].as_bytes()), fossae[k], tissue(voices, id)))
        }).collect();
        fnv(before.given, format!("{sources:?}{g:?}{language:?}{:?}{:?}", places(), inventory()).as_bytes())
    });
    if let Some(saved) = batch.and_then(|key| before.batches.get(&key)).filter(|v| at.iter().all(|&i| v.shapes.contains_key(&roots[i].0))) {
        for &i in &at {
            let (id, root, _) = &mut roots[i];
            let node = tract_shapes(root).expect("a speaker's shapes");
            for (name, params) in &saved.shapes[id] {
                set_shape(node, name, params);
            }
        }
        return Ok(Made { sung: saved.sung.clone(), lacking: saved.lacking.clone(), missed: saved.missed.clone(), ..made });
    }
    let mended = |tract: VocalTract| {
        let mut tract = VocalTract { mended: true, ..tract };
        crate::hisses::own_anatomy(&mut tract);
        if recorded.is_some() {
            tract.open_throat();
        }
        tract
    };
    let tracts = texts.iter().zip(&at).map(|(text, &i)| Speaker::parse(text).map(|s| mended(s.tract)).map_err(|e| format!("{}: {e}", roots[i].0))).collect::<Result<Vec<_>, _>>()?;
    let mut sounded = Vec::new();
    let spaces = shared(several(tracts.len()), &tracts, || (), |_, tract| {
        let mut tract = tract.clone();
        let sp = s.of_speaker(&mut tract);
        (tract, sp)
    });
    for ((tract, sp), &i) in spaces.into_iter().zip(&at) {
        sounded.push((tract, sp.map_err(|e| format!("{}: {e}", roots[i].0))?));
    }
    let sung_shapes = |sp: &crate::vowel_space::Sounded| -> Vec<(String, String)> { language.iter().filter(|(_, shape)| !sp.corners.contains(shape)).cloned().collect() };
    let mut lacking_at: Vec<(String, Place)> = Vec::new();
    for name in lacking.iter().filter(|n| !language.iter().any(|(_, shape)| shape == *n)) {
        let own = vowel_place(name).expect("a vowel the space places");
        let mut placed = Vec::new();
        for (k, &i) in at.iter().enumerate() {
            let (tract, sp) = &mut sounded[k];
            let Some(shape) = had[k].contains(name).then(|| tract.shape(name)).flatten() else { continue };
            let p = match &sp.map {
                Some(m) => Place { rhotic: own.rhotic, ..m.place(sound(tract, &shape)?, own.rounding) },
                None => own,
            };
            placed.push((p, roots[i].2));
        }
        if let [(_, weight)] = placed.as_mut_slice() {
            *weight = 1.0;
        }
        lacking_at.push((name.clone(), s.mean_place(&placed).unwrap_or(own)));
    }
    let measured = if recorded.is_some() { voices.measured(synthesis)? } else { Measured::default() };
    let mut asked: Vec<Vec<(String, Goal)>> = Vec::new();
    for (k, &i) in at.iter().enumerate() {
        let id = roots[i].0.clone();
        let mut these = Vec::new();
        if let Some(g) = sung {
            for (letter, shape) in sung_shapes(&sounded[k].1) {
                these.push((shape.clone(), Goal::Place(s.place_in(&letter, &g.language, g.clarity)?)));
                made.sung.entry(id.clone()).or_default().push(shape);
            }
            if let Some(language) = recorded {
                let (tract, sp) = &mut sounded[k];
                let (said, whose) = said_by(language, &measured, tract, &mut Still::new(tract, &[tissue(voices, &id)]), sp, g).map_err(|e| format!("{id}: {e}"))?;
                these.extend(said);
                made.performers.insert(id.clone(), whose);
                made.sung.entry(id.clone()).or_default().extend(language.phones().map(str::to_string));
            }
        }
        for (name, p) in &lacking_at {
            if !had[k].contains(name) {
                these.push((name.clone(), Goal::Place(*p)));
                made.lacking.entry(id.clone()).or_default().push(name.clone());
            }
        }
        if let Some(measured) = fossae[k] {
            let tract = &mut sounded[k].0;
            these.extend(own_kept(tract, &mut Still::new(tract, &[tissue(voices, &id)]), &these));
            tract.anatomy.fossae = measured;
        }
        asked.push(these);
    }
    let bodies: Vec<Body> = sounded
        .into_iter()
        .zip(texts)
        .zip(&at)
        .map(|(((tract, sounded), text), &i)| Body { id: roots[i].0.clone(), given: format!("{text}{:?}", tract.anatomy.fossae), tissue: tissue(voices, &roots[i].0), tract, sounded })
        .collect();
    let sought: BTreeMap<String, BTreeMap<String, (Three, crate::coils::At)>> = bodies.iter().zip(&asked).map(|(body, these)| {
        let sounds = these.iter().filter_map(|(name, goal)| if let Goal::Sound(hz, begin) = goal { Some((name.clone(), (*hz, begin.coils.at))) } else { None });
        (body.id.clone(), sounds.collect())
    }).collect();
    let mut standing = Vec::new();
    for (body, these) in bodies.iter().zip(&mut asked) {
        let found = match sung.filter(|_| recorded.is_some()) {
            Some(g) => mouths::standing(body, these, &g.language)?,
            None => BTreeMap::new(),
        };
        these.retain(|(name, _)| !found.get(name).is_some_and(|(_, stands)| *stands == mouths::Standing::Settled));
        standing.push(found);
    }
    let goals: Vec<Vec<Goal>> = asked.iter().map(|these| these.iter().map(|(_, goal)| goal.clone()).collect()).collect();
    let mut brought = bring(&bodies, &goals, &before, batch.is_some())?;
    let again: Vec<Vec<(usize, Goal)>> = goals.iter().zip(&brought).map(|(goals, heard)| from_their_nearest(goals, heard)).collect();
    let anew = bring(&bodies, &again.iter().map(|these| these.iter().map(|(_, goal)| goal.clone()).collect()).collect::<Vec<_>>(), &before, batch.is_some())?;
    for ((heard, these), anew) in brought.iter_mut().zip(&again).zip(anew) {
        for (&(j, _), h) in these.iter().zip(anew) {
            if h.weighs < heard[j].weighs {
                heard[j] = h;
            }
        }
    }
    let mut prepared = BTreeMap::new();
    for (((&i, body), (these, heard)), mut nearest) in at.iter().zip(&bodies).zip(asked.iter().zip(brought)).zip(standing) {
        let mut anew: BTreeMap<String, Heard> = BTreeMap::new();
        for ((name, _), h) in these.iter().zip(heard) {
            if anew.get(name).is_none_or(|other| h.weighs < other.weighs) {
                anew.insert(name.clone(), h);
            }
        }
        for (name, h) in anew {
            if nearest.get(&name).is_none_or(|(found, stands)| stands.gives_way(found, &h)) {
                nearest.insert(name, (h, mouths::Standing::Settled));
            }
        }
        let heard: BTreeMap<String, Heard> = nearest.into_iter().map(|(name, (heard, _))| (name, heard)).collect();
        let (tract, id) = (&body.tract, &body.id);
        let mut shapes: Vec<(String, [f64; NUM_PARAMS])> = heard.iter().map(|(name, h)| (name.clone(), h.shape)).collect();
        for (name, p) in inventory().phones.iter().filter(|(name, _)| crate::segments::is_lateral(name)) {
            for (said, own) in heard.iter().filter(|(said, _)| environment::anywhere(said) == said_shape(name, 1)) {
                shapes.extend(tract.shapes.iter().filter(|(shape, _)| stands_in(p, shape)).filter_map(|(shape, _)| shape.split_once('(')).map(|(oral, of)| (format!("{}({of}", environment::beside(said, oral)), own.shape)));
            }
        }
        if !heard.is_empty() {
            made.missed.insert(id.clone(), heard.iter().map(|(name, h)| (name.clone(), h.after.iter().map(|c| (c * 10.0).round() / 10.0).collect())).collect());
        }
        if recorded.is_some() {
            let sounds = sought[id].iter().filter_map(|(name, (hz, held))| Some((name.clone(), mouths::Mouth::of(tract, hz, *held, heard.get(name)?))));
            made.mouths.insert(id.clone(), sounds.collect());
        }
        let node = tract_shapes(&mut roots[i].1).expect("a speaker's shapes");
        let mut values = Vec::new();
        for (name, v) in shapes {
            let params: Vec<(String, f64)> = tract.param.iter().zip(v).map(|(p, x)| (p.name.clone(), x.clamp(p.min, p.max))).collect();
            set_shape(node, &name, &params);
            if batch.is_some() {
                values.push((name, params));
            }
        }
        if batch.is_some() {
            prepared.insert(id.clone(), values);
        }
    }
    if let Some(key) = batch {
        let vowels = VowelBatch { key, shapes: prepared, sung: made.sung.clone(), lacking: made.lacking.clone(), missed: made.missed.clone() };
        before.append(serde_json::json!({ "vowels": vowels }));
    }
    Ok(made)
}

/// A speaker's file with the tongue's root its own (`VocalTract::free_root`), as it is where no rule ties it.
fn root_freed(root: &mut Node) -> Result<(), String> {
    let mut tract = VocalTract { mended: true, ..Speaker::parse(&write(root))?.tract };
    if tract.anatomy.tongue_root_rule <= 0.0 { return Ok(()) }
    tract.free_root();
    tract.write_xml(root.children.iter_mut().find(|c| c.name == "vocal_tract_model").ok_or("a speaker with no vocal tract")?)
}

/// The switch a speaker's own walls are asked for by (`SpeakerEntry::walls`).
fn tissue(voices: &Voices, id: &str) -> String {
    format!("tissue={}", voices.speakers[id].walls)
}

/**
    A speaker's own vowels but those it is given otherwise (`given`), to sound on its measured fossae as they do on its
    file's: its shapes were made on those, to sound as the speaker does, and larger ones pull their resonances down. */
fn own_kept(tract: &mut VocalTract, still: &mut Still, given: &[(String, Goal)]) -> Vec<(String, Goal)> {
    let own: Vec<(String, [f64; NUM_PARAMS])> = tract.shapes.iter().filter(|(name, _)| vowel_place(name).is_some() && !given.iter().any(|(other, _)| other == name)).cloned().collect();
    let bounds = carry::whole_ranges(tract);
    let kept = |(name, shape): (String, [f64; NUM_PARAMS])| {
        tract.calculate(&shape);
        still.forget();
        let sound: Three = still.resonances(&tract.tube(), 3).try_into().ok()?;
        let begin = Begin { shape: Some(shape), own: None, rounding: vowel_rounding(&name).unwrap_or(0.0), held: vec![VS, VO], coils: Default::default(), stands: Stands::Nowhere, bounds: bounds.clone() };
        Some((name, Goal::Sound(sound, begin)))
    };
    own.into_iter().filter_map(kept).collect()
}

/// A speaker weighed, as its shapes are brought to sound: what is given of it (its file, its fossae), its walls (`tissue`), its tract, and its vowels as they sound.
struct Body {
    id: String,
    given: String,
    tissue: String,
    tract: VocalTract,
    sounded: Sounded,
}

/**
    Each body's shapes brought to their goals (Sounded::heard, Sounded::said), several at once (pieces::shared), a thread with
    a copy of the bodies' tracts as it needs them; those brought before are not brought again (BroughtBefore). Each is kept as
    it is brought, so that a making stopped keeps what it had; in a page, whose threads have no files (public/studio/engines/
    vocalwind-wasi.js), by the program's own once all are, in their order -- and there only where no batch says them all (`whole`). */
fn bring(bodies: &[Body], asked: &[Vec<Goal>], before: &BroughtBefore, whole: bool) -> Result<Vec<Vec<Heard>>, String> {
    let keys: Vec<Vec<u64>> = asked.iter().zip(bodies).map(|(these, body)| these.iter().map(|goal| before.key(&body.given, goal)).collect()).collect();
    let jobs = before.missing(&keys);
    let done = shared(several(jobs.len()), &jobs, BTreeMap::new, |tracts, &(k, j)| {
        let (body, (tract, still)) = (&bodies[k], tracts.entry(k).or_insert_with(|| (bodies[k].tract.clone(), Still::new(&bodies[k].tract, std::slice::from_ref(&bodies[k].tissue)))));
        let heard = match &asked[k][j] {
            Goal::Place(place) => body.sounded.heard(tract, *place),
            Goal::Sound(sound, begin) => body.sounded.said(tract, still, sound, begin),
        };
        if let (false, Ok(shape)) = (cfg!(target_arch = "wasm32"), &heard) {
            before.keep(keys[k][j], shape);
        }
        heard.map_err(|e| format!("{}: {e}", body.id))
    });
    let mut now = BTreeMap::new();
    for ((k, j), heard) in jobs.into_iter().zip(done) {
        let heard = heard?;
        if cfg!(target_arch = "wasm32") && !whole {
            before.keep(keys[k][j], &heard);
        }
        now.insert(keys[k][j], heard);
    }
    Ok(keys.iter().map(|row| row.iter().map(|key| {
        before.get(*key).or_else(|| now.get(key).cloned()).expect("a shape brought")
    }).collect()).collect())
}

/**
    The measured sounds a body misses, each begun again from the shapes brought to the sounds nearest it (languages/
    carry.json `said`: `again_cents`, `again_from`), what it holds, its bounds and the shape its moves are weighed from its own: American English's [ɝ] from its
    [ɹ], which it is held. Only from one that holds the same: a [w] begun from the [l] beside it keeps its tongue's tip up.
    By the goals' places among `goals`. */
fn from_their_nearest(goals: &[Goal], heard: &[Heard]) -> Vec<(usize, Goal)> {
    let said = &carry::settings().said;
    let within = |h: &Heard| h.after.iter().all(|c| c.abs() <= said.again_cents);
    let sounds: Vec<(&Three, &Begin, &Heard)> = goals.iter().zip(heard).filter_map(|(goal, h)| if let Goal::Sound(sound, begin) = goal { Some((sound, begin, h)) } else { None }).collect();
    let apart = |a: &Three, b: &Three| a.iter().zip(b).map(|(x, y)| (x / y).ln().powi(2)).sum::<f64>();
    let mut out = Vec::new();
    for (j, (goal, h)) in goals.iter().zip(heard).enumerate() {
        let Goal::Sound(sound, begin) = goal else { continue };
        if within(h) {
            continue;
        }
        let mut near: Vec<&(&Three, &Begin, &Heard)> = sounds.iter().filter(|(other, its, h)| *other != sound && its.held == begin.held && within(h)).collect();
        near.sort_by(|a, b| apart(a.0, sound).total_cmp(&apart(b.0, sound)));
        for (_, _, other) in near.into_iter().take(said.again_from) {
            let shape = std::array::from_fn(|i| if begin.held.contains(&i) { h.shape[i] } else { other.shape[i].clamp(begin.bounds[i].0, begin.bounds[i].1) });
            out.push((j, Goal::Sound(sound.clone(), Begin { shape: Some(shape), own: Some(h.own), ..begin.clone() })));
        }
    }
    out
}

/** With at most two speakers a missing vowel has at most one donor. Its weight cancels.
    Cache the exact edits per source speaker before blending. More donors require a fresh weighted place.
    Recorded languages also use a wider set of speakers to set their bounds and retain the individual goal cache. */
#[derive(Deserialize, Serialize)]
struct VowelBatch {
    key: u64,
    shapes: BTreeMap<String, Vec<(String, Vec<(String, f64)>)>>,
    sung: BTreeMap<String, Vec<String>>,
    lacking: BTreeMap<String, Vec<String>>,
    missed: BTreeMap<String, BTreeMap<String, Vec<f64>>>,
}

/**
    The vowels brought to their places in blends before (vowel_space::Heard), so that a speaker's are brought once: a file
    of lines, each a vowel's key and what it was brought to, the key a hash (FNV-1a, 64 bits) of everything its bringing
    depends on -- this program's own code, the vowel space's settings and the carry's (as read), the speaker's file and
    the place -- so that one kept is the one that would be brought now. The file MUSEBOTS_VOCALWIND_HEARD names ("none":
    none kept); else the trunk's claude-scratch/vocalwind/heard.jsonl (MUSEBOTS_SCRATCH's), where there is a
    claude-scratch; built to be shipped, else the one in the engine's own folder (crate::SHIPPED_HEARD).

    `given`: This program, the space's and the carry's settings, hashed. */
struct BroughtBefore {
    file: Option<std::path::PathBuf>,
    kept: BTreeMap<u64, Heard>,
    batches: BTreeMap<u64, VowelBatch>,
    given: u64,
}

fn fnv(hash: u64, bytes: &[u8]) -> u64 {
    bytes.iter().fold(hash, |h, &b| (h ^ b as u64).wrapping_mul(0x0000_0100_0000_01b3))
}

const FNV_START: u64 = 0xcbf2_9ce4_8422_2325;

impl BroughtBefore {
    fn file() -> Option<std::path::PathBuf> {
        match std::env::var("MUSEBOTS_VOCALWIND_HEARD") {
            Ok(f) if f == "none" => None,
            Ok(f) if !f.is_empty() => Some(f.into()),
            _ => Self::kept_by_default(),
        }
    }

    #[cfg(not(all(not(target_arch = "wasm32"), feature = "shipped")))]
    fn kept_by_default() -> Option<std::path::PathBuf> {
        let scratch = match std::env::var("MUSEBOTS_SCRATCH") {
            Ok(s) if !s.is_empty() => std::path::PathBuf::from(s),
            _ => std::path::Path::new(crate::home()).join("../../../claude-scratch"),
        };
        scratch.is_dir().then(|| scratch.join("vocalwind").join("heard.jsonl"))
    }

    #[cfg(all(not(target_arch = "wasm32"), feature = "shipped"))]
    fn kept_by_default() -> Option<std::path::PathBuf> {
        Some(std::path::Path::new(crate::home()).join(crate::SHIPPED_HEARD))
    }

    /*
        (Numbers kept as Rust writes them, and read by Rust, which gives back the very number: serde_json's
        reading of a number may land a bit from it.) */
    fn read() -> BroughtBefore {
        let file = Self::file();
        let program = std::env::current_exe().ok().and_then(|p| std::fs::read(p).ok()).map_or(0, |b| fnv(FNV_START, &b));
        let given = fnv(fnv(fnv(FNV_START, &program.to_le_bytes()), format!("{:?}", space()).as_bytes()), format!("{:?}", crate::carry::settings()).as_bytes());
        let mut kept = BTreeMap::new();
        let mut batches = BTreeMap::new();
        if let Some(text) = file.as_ref().and_then(|f| std::fs::read_to_string(f).ok()) {
            for line in text.lines() {
                let Ok(mut v) = serde_json::from_str::<serde_json::Value>(line) else { continue };
                if let Some(batch) = v.get_mut("vowels") {
                    if let Ok(batch) = serde_json::from_value::<VowelBatch>(batch.take()) {
                        batches.insert(batch.key, batch);
                    }
                    continue;
                }
                let numbers = |k: &str| v.get(k).and_then(|x| x.as_array()).map(|a| a.iter().filter_map(|x| x.as_str()?.parse::<f64>().ok()).collect::<Vec<f64>>()).unwrap_or_default();
                let (own, weighs) = (numbers("own"), numbers("weighs"));
                let (Some(key), shape, read, before, after) = (v.get("key").and_then(|k| k.as_str()).and_then(|k| u64::from_str_radix(k, 16).ok()), numbers("shape"), numbers("read"), numbers("before"), numbers("after")) else { continue };
                if shape.len() != NUM_PARAMS || read.len() != QUADRUPLE || own.len() != NUM_PARAMS || weighs.len() != PAIR {
                    continue;
                }
                let whole = |k: &str| v.get(k).and_then(serde_json::Value::as_u64).unwrap_or(0) as usize;
                kept.insert(
                    key,
                    Heard {
                        shape: std::array::from_fn(|k| shape[k]),
                        read: Place { rhotic: read[3], ..Place::new(read[0], read[1], read[2]) },
                        before,
                        after,
                        soundings: whole("soundings"),
                        tuned: whole("tuned"),
                        own: std::array::from_fn(|k| own[k]),
                        weighs: [weighs[0], weighs[1]],
                    },
                );
            }
        }
        BroughtBefore { file, kept, batches, given }
    }

    /// A shape's key: what is given, its speaker's file, what it is brought to (each number written as the very number).
    fn key(&self, speaker: &str, goal: &Goal) -> u64 {
        fnv(fnv(fnv(FNV_START, &self.given.to_le_bytes()), speaker.as_bytes()), format!("{goal:?}").as_bytes())
    }

    /** Every identical goal in this batch shares one exact fit, even the
    first time the score is sung with an empty cache. Keep encounter order. */
    fn missing(&self, keys: &[Vec<u64>]) -> Vec<(usize, usize)> {
        let mut seen = BTreeSet::new();
        let mut jobs = Vec::new();
        for (k, row) in keys.iter().enumerate() {
            for (j, key) in row.iter().enumerate() {
                if !self.kept.contains_key(key) && seen.insert(*key) {
                    jobs.push((k, j));
                }
            }
        }
        jobs
    }

    fn get(&self, key: u64) -> Option<Heard> {
        self.kept.get(&key).cloned()
    }

    /// One brought now kept, a line added to the file (where there is one; where it cannot be written, not kept).
    fn keep(&self, key: u64, h: &Heard) {
        if self.file.is_none() || self.kept.contains_key(&key) {
            return;
        }
        let exact = |xs: &[f64]| xs.iter().map(|x| x.to_string()).collect::<Vec<_>>();
        let line = serde_json::json!({ "key": format!("{key:016x}"), "shape": exact(&h.shape), "read": exact(&[h.read.row, h.read.column, h.read.rounding, h.read.rhotic]), "before": exact(&h.before), "after": exact(&h.after), "soundings": h.soundings, "tuned": h.tuned, "own": exact(&h.own), "weighs": exact(&h.weighs) });
        self.append(line);
    }

    fn append(&self, line: serde_json::Value) {
        use std::io::Write;
        let Some(file) = &self.file else { return };
        let _ = file.parent().map(std::fs::create_dir_all);
        if let Ok(mut f) = std::fs::OpenOptions::new().create(true).append(true).open(file) {
            #[cfg(not(target_arch = "wasm32"))]
            if f.lock().is_err() { return; }
            let _ = f.write_all(format!("{line}\n").as_bytes());
        }
    }
}

/**
    Each vowel or glide shape some of the weighed speakers have and the space did not make, given to each other weighed
    speaker as its own stand-in's. */
fn stand_ins(roots: &mut [(Node, f64)]) {
    let mut names = BTreeSet::new();
    for (root, _) in roots.iter_mut().filter(|(_, w)| *w > 0.0) {
        if let Some(shapes) = tract_shapes(root) {
            names.extend(shapes.children.iter().filter_map(|c| c.attr("name")).filter(|n| stand_in_shape(n).is_some()).map(str::to_string));
        }
    }
    for (root, _) in roots.iter_mut().filter(|(_, w)| *w > 0.0) {
        let Some(shapes) = tract_shapes(root) else { continue };
        for name in &names {
            if shapes.children.iter().any(|c| c.attr("name") == Some(name.as_str())) {
                continue;
            }
            let near = stand_in_shape(name).and_then(|s| shapes.children.iter().find(|c| c.attr("name") == Some(s)));
            if let Some(near) = near.cloned() {
                let mut shape = near;
                shape.attributes.iter_mut().filter(|(k, _)| k == "name").for_each(|(_, v)| *v = name.clone());
                shapes.children.push(shape);
            }
        }
    }
}

/**
    The machine's synthesis folder, as render/synthesis/synthesis-home.mjs finds it: MUSEBOTS_SYNTHESIS_HOME, else
    ~/Library/Application Support/Musebots/synthesis; built to be shipped, else the folder beside the program
    (crate::SHIPPED_SYNTHESIS). */
pub fn synthesis_home() -> String {
    match std::env::var("MUSEBOTS_SYNTHESIS_HOME") {
        Ok(h) if !h.is_empty() => h,
        _ => default_synthesis_home(),
    }
}
#[cfg(not(all(not(target_arch = "wasm32"), feature = "shipped")))]
fn default_synthesis_home() -> String {
    format!("{}/Library/Application Support/Musebots/synthesis", std::env::var("HOME").unwrap_or_default())
}
#[cfg(all(not(target_arch = "wasm32"), feature = "shipped"))]
fn default_synthesis_home() -> String {
    crate::beside_program(crate::SHIPPED_SYNTHESIS)
}

/// The pitch a body weighed from speakers speaks about (Hz): theirs (voices/speaking.json `baseHz`), weighed in semitones.
pub fn speaking_hz(weights: &[(String, f64)]) -> Result<f64, String> {
    let speaking: serde_json::Value = crate::read_json(format!("{}/voices/speaking.json", crate::home()))?;
    let whole: f64 = weights.iter().map(|(_, w)| w).sum();
    let each = weights.iter().map(|(id, w)| speaking["baseHz"][id].as_f64().map(|hz| w * hz.ln()).ok_or_else(|| format!("{id}: no speaking pitch")));
    Ok((each.sum::<Result<f64, String>>()? / whole).exp())
}

/// Who reads a text in a language from a speaker's file: one of voices/speakers.json's own, as it says that language (`Voices::spoken`); any other as it stands.
pub fn speaking(file: &str, language: Option<&str>) -> Result<Speaker, String> {
    let (voices, home) = (Voices::read(&voices_file())?, synthesis_home());
    let real = |file: &str| std::path::Path::new(file).canonicalize().ok();
    let own = voices.speakers.keys().find(|id| real(file).is_some() && voices.file(&home, id).is_ok_and(|its| real(&its) == real(file)));
    let spoken = match (own, language) {
        (Some(id), Some(language)) => voices.spoken(&home, id, language)?,
        _ => None,
    };
    spoken.map_or_else(|| Speaker::read(file), |text| Speaker::parse(&text))
}

/// voices/speakers.json, beside this crate.
pub fn voices_file() -> String {
    format!("{}/voices/speakers.json", crate::home())
}

/// The attribute of a blended speaker's file that says what it is weighed from, as asked ("JD2=0.3,W02=0.7").
const WEIGHED: &str = "weighed";

/// Speakers and their weights as asked: "JD2=0.3,W02=0.7" (any positive numbers, taken in proportion).
pub fn weights(asked: &str) -> Result<Vec<(String, f64)>, String> {
    let mut out = Vec::new();
    for part in asked.split(',').map(str::trim).filter(|s| !s.is_empty()) {
        let (id, w) = part.split_once('=').ok_or_else(|| format!("{part}: not speaker=weight"))?;
        let w: f64 = w.trim().parse().map_err(|_| format!("{part}: its weight is not a number"))?;
        if !(w >= 0.0 && w.is_finite()) {
            return Err(format!("{part}: a weight is a number not below zero"));
        }
        if out.iter().any(|(o, _): &(String, f64)| o == id.trim()) {
            return Err(format!("{}: named twice", id.trim()));
        }
        out.push((id.trim().to_string(), w));
    }
    if out.iter().all(|(_, w)| *w == 0.0) {
        return Err(format!("{asked}: no speaker weighed"));
    }
    Ok(out)
}

/// Speakers' files weighed: each node with its weight (in proportion; those of weight zero left out).
pub fn blend(speakers: &[(&Node, f64)], keys: &[String]) -> Result<Node, String> {
    let weighed: Vec<(&Node, f64)> = speakers.iter().filter(|(_, w)| *w > 0.0).cloned().collect();
    if weighed.is_empty() {
        return Err("no speaker weighed".into());
    }
    let names: Vec<&str> = weighed.iter().map(|(n, _)| n.name.as_str()).collect();
    if names.iter().any(|n| *n != names[0]) {
        return Err(format!("not files of one kind: <{}>", names.join(">, <")));
    }
    Ok(blend_node(&weighed, keys))
}

/// One element of several speakers' files weighed: its attributes, then its children matched.
/*
    (The heaviest speaker's attributes first, in its order; then any only others have.)

    (A matching attribute names its element, a number or not: never weighed.)

    Children: each speaker's keyed by its match, in the heaviest's order, then those only others have. */
fn blend_node(nodes: &[(&Node, f64)], keys: &[String]) -> Node {
    let heaviest = nodes.iter().enumerate().fold(0, |b, (i, (_, w))| if *w > nodes[b].1 { i } else { b });
    let mut out = Node { name: nodes[0].0.name.clone(), ..Node::default() };
    let mut order: Vec<&str> = nodes[heaviest].0.attributes.iter().map(|(k, _)| k.as_str()).collect();
    for (n, _) in nodes {
        for (k, _) in &n.attributes {
            if !order.contains(&k.as_str()) {
                order.push(k);
            }
        }
    }
    for key in order {
        let have: Vec<(&str, f64)> = nodes.iter().filter_map(|(n, w)| n.attr(key).map(|v| (v, *w))).collect();
        let sum: f64 = have.iter().map(|(_, w)| w).sum();
        let value = match keys.iter().any(|k| k == key) {
            false => numbers_weighed(&have, sum),
            true => None,
        };
        let value = value.unwrap_or_else(|| nodes[heaviest].0.attr(key).unwrap_or(have[0].0).to_string());
        out.attributes.push((key.to_string(), value));
    }
    let keyed: Vec<Vec<(String, &Node)>> = nodes.iter().map(|(n, _)| child_keys(n, keys)).collect();
    let mut order: Vec<String> = keyed[heaviest].iter().map(|(k, _)| k.clone()).collect();
    for k in &keyed {
        for (key, _) in k {
            if !order.contains(key) {
                order.push(key.clone());
            }
        }
    }
    for key in order {
        let have: Vec<(&Node, f64)> = keyed.iter().zip(nodes).filter_map(|(k, (_, w))| k.iter().find(|(c, _)| *c == key).map(|(_, n)| (*n, *w))).collect();
        out.children.push(blend_node(&have, keys));
    }
    out
}

/**
    A child's key among its siblings: its kind and the first matching attribute's value, else its kind and its place
    among the unmatched of its kind. */
fn child_keys<'a>(node: &'a Node, keys: &[String]) -> Vec<(String, &'a Node)> {
    let mut seen: BTreeMap<&str, usize> = BTreeMap::new();
    node.children
        .iter()
        .map(|c| {
            let key = match keys.iter().find_map(|k| c.attr(k).map(|v| (k, v))) {
                Some((k, v)) => format!("{}[{k}={v}]", c.name),
                None => {
                    let i = seen.entry(c.name.as_str()).or_insert(0);
                    *i += 1;
                    format!("{}#{}", c.name, *i - 1)
                }
            };
            (key, c)
        })
        .collect()
}

/// Values that are all numbers, or lists of as many numbers, weighed; None where any is not.
// (A speaker alone, or speakers agreeing, keep their own words, to the letter.)
fn numbers_weighed(have: &[(&str, f64)], sum: f64) -> Option<String> {
    let lists: Vec<Vec<f64>> = have.iter().map(|(v, _)| v.split_whitespace().map(|x| x.parse::<f64>().ok()).collect::<Option<Vec<f64>>>()).collect::<Option<Vec<_>>>()?;
    let n = lists[0].len();
    if n == 0 || lists.iter().any(|l| l.len() != n) {
        return None;
    }
    if have.len() == 1 || lists.iter().all(|l| *l == lists[0]) {
        return Some(have[0].0.to_string());
    }
    let weighed: Vec<String> = (0..n).map(|i| format!("{}", lists.iter().zip(have).map(|(l, (_, w))| l[i] * w).sum::<f64>() / sum)).collect();
    Some(weighed.join(" "))
}

/// A speaker file's text from its root: attributes only, as VocalTractLab writes them (src/xml.rs reads them back).
pub fn write(root: &Node) -> String {
    let mut out = String::from("<?xml version=\"1.0\" encoding=\"utf-8\"?>\n");
    write_node(root, 0, &mut out);
    out
}

// (As read: src/xml.rs takes a value between its quotes as it stands, no entity decoded.)
fn write_node(n: &Node, depth: usize, out: &mut String) {
    out.push_str(&"  ".repeat(depth));
    out.push('<');
    out.push_str(&n.name);
    for (k, v) in &n.attributes {
        let q = if v.contains('"') { '\'' } else { '"' };
        out.push_str(&format!(" {k}={q}{v}{q}"));
    }
    if n.children.is_empty() {
        out.push_str("/>\n");
        return;
    }
    out.push_str(">\n");
    for c in &n.children {
        write_node(c, depth + 1, out);
    }
    out.push_str(&"  ".repeat(depth));
    out.push_str(&format!("</{}>\n", n.name));
}

#[cfg(test)]
mod tests {
    use super::*;

    fn keys() -> Vec<String> {
        ["name", "index", "type"].iter().map(|s| s.to_string()).collect()
    }

    const A: &str = r#"<speaker><anatomy><param index="3" name="TCX" min="-1.0" max="2.5"/></anatomy>
        <shapes><shape name="a"><param name="TCX" value="1.0"/></shape><shape name="i"><param name="TCX" value="2.0"/></shape></shapes>
        <glottis rest="120.0" label="his"/></speaker>"#;
    const B: &str = r#"<speaker><anatomy><param index="3" name="TCX" min="-1.0" max="3.5"/></anatomy>
        <shapes><shape name="i"><param name="TCX" value="3.0"/></shape><shape name="a"><param name="TCX" value="0.0"/></shape>
        <shape name="u-raw"><param name="TCX" value="5.0"/></shape></shapes><glottis rest="220.0" label="hers"/></speaker>"#;

    fn find<'a>(n: &'a Node, path: &[(&str, Option<&str>)]) -> &'a Node {
        path.iter().fold(n, |n, (tag, name)| n.children.iter().find(|c| c.name == *tag && name.map_or(true, |m| c.attr("name") == Some(m))).unwrap())
    }

    #[test]
    fn a_speaker_alone_is_itself_to_the_letter() {
        let a = xml::parse(A).unwrap();
        let b = xml::parse(B).unwrap();
        let alone = blend(&[(&a, 1.0), (&b, 0.0)], &keys()).unwrap();
        assert_eq!(write(&alone), write(&a));
        assert_eq!(write(&xml::parse(&write(&alone)).unwrap()), write(&a));
    }

    /** What was found of a hiss's shape is added to the speaker's own of it; a parameter the shape has none of is an error. */
    #[test]
    fn a_shape_is_moved_by_what_was_found() {
        let mut a = xml::parse(A).unwrap();
        let shapes = a.children.iter_mut().find(|c| c.name == "shapes").unwrap();
        let by = |name: &str| BTreeMap::from([(name.to_string(), -0.25)]);
        moved_by(&mut shapes.children[1], &by("TCX")).unwrap();
        assert!(moved_by(&mut shapes.children[0], &by("LD")).is_err());
        let stands = |name: &str| find(&a, &[("shapes", None), ("shape", Some(name)), ("param", Some("TCX"))]).num("value").unwrap();
        assert_eq!((stands("a"), stands("i")), (1.0, 1.75));
    }

    // (Shapes matched by name, whatever their order.)
    #[test]
    fn numbers_are_weighed_in_proportion_and_names_are_not() {
        let (a, b) = (xml::parse(A).unwrap(), xml::parse(B).unwrap());
        let m = blend(&[(&a, 3.0), (&b, 1.0)], &keys()).unwrap();
        let p = find(&m, &[("anatomy", None), ("param", None)]);
        assert_eq!(p.attr("index"), Some("3"));
        assert_eq!(p.attr("min"), Some("-1.0"));
        assert_eq!(p.num("max").unwrap(), 2.75);
        assert_eq!(find(&m, &[("shapes", None), ("shape", Some("a")), ("param", None)]).num("value").unwrap(), 0.75);
        assert_eq!(find(&m, &[("shapes", None), ("shape", Some("i")), ("param", None)]).num("value").unwrap(), 2.25);
        let g = find(&m, &[("glottis", None)]);
        assert_eq!(g.num("rest").unwrap(), 145.0);
        assert_eq!(g.attr("label"), Some("his"));
    }

    // (The heaviest speaker's order first.)
    #[test]
    fn an_element_only_some_have_is_weighed_among_them() {
        let (a, b) = (xml::parse(A).unwrap(), xml::parse(B).unwrap());
        let m = blend(&[(&a, 0.9), (&b, 0.1)], &keys()).unwrap();
        let raw = find(&m, &[("shapes", None), ("shape", Some("u-raw")), ("param", None)]);
        assert_eq!(raw.attr("value"), Some("5.0"));
        let names: Vec<&str> = find(&m, &[("shapes", None)]).children.iter().filter_map(|c| c.attr("name")).collect();
        assert_eq!(names, ["a", "i", "u-raw"]);
    }

    #[test]
    fn weights_are_read_as_asked() {
        assert_eq!(weights("JD2=0.3, W02=0.7").unwrap(), vec![("JD2".to_string(), 0.3), ("W02".to_string(), 0.7)]);
        assert!(weights("JD2=0").is_err());
        assert!(weights("JD2=-1").is_err());
        assert!(weights("JD2").is_err());
        assert!(weights("JD2=1,JD2=2").is_err());
    }

    /// The speakers' files, where this machine has every measured speaker's (a child's is made: src/children.rs).
    fn on_this_machine() -> Option<(Voices, String)> {
        let voices = Voices::read(&voices_file()).unwrap();
        let home = synthesis_home();
        if voices.speakers.iter().filter(|(_, s)| s.child.is_none()).any(|(id, _)| !std::path::Path::new(&voices.file(&home, id).unwrap()).exists()) {
            eprintln!("skipped: the speakers' files are not on this machine ({home})");
            return None;
        }
        Some((voices, home))
    }

    #[test]
    #[ignore = "profile a new singer with the speakers' vowels kept"]
    fn profile_page_singer() {
        let Some((voices, home)) = on_this_machine() else { return };
        let sung = Sung { language: "la".into(), ..Sung::default() };
        let cast = std::env::var("SINGER_PROFILE").unwrap_or_else(|_| "M01=4,W02=3".into());
        let (full, report) = voices.prepare(&home, &cast, Some(&sung), false).unwrap();
        let reference = Speaker::parse(&full).unwrap().tract;
        let start = std::time::Instant::now();
        let (text, _) = voices.prepare(&home, &cast, Some(&sung), true).unwrap();
        eprintln!("warm stream blend {:?}, {} bytes", start.elapsed(), text.len());
        let mut body = Speaker::parse(&text).unwrap();
        body.tract.mended = true;
        let mut chart = Chart::streamed(&body, &["test.speaker".into()], &Default::default()).unwrap();
        let mut tract = body.tract;
        let first = std::time::Instant::now();
        let phrase = ["k", "i", "r", "i", "e"];
        chart.extend(phrase.into_iter(), &mut tract).unwrap();
        eprintln!("first phrase preparation {:?}, {} shapes", first.elapsed(), tract.shapes.len());
        let again = std::time::Instant::now();
        chart.extend(phrase.into_iter(), &mut tract).unwrap();
        eprintln!("same phrase preparation {:?}", again.elapsed());
        let all = chart.extend(inventory().phones.keys().map(String::as_str), &mut tract);
        assert_eq!(all.err().unwrap_or_default(), report.not_said.join(", "));
        assert_eq!(tract.shapes.len(), reference.shapes.len());
        for (name, expected) in &reference.shapes {
            assert_eq!(tract.shape(name).as_ref(), Some(expected), "{name}");
        }
        assert_eq!(tract.weights, reference.weights);
        assert_eq!(tract.param[TS2].min, reference.param[TS2].min);
        eprintln!("{} shapes and {} weights identical", tract.shapes.len(), tract.weights.len());
    }

    /// The speakers whose files this machine has: the measured ones, and each child made here.
    fn here(voices: &Voices, home: &str) -> Vec<String> {
        voices.speakers.keys().filter(|id| std::path::Path::new(&voices.file(home, id).unwrap()).exists()).cloned().collect()
    }

    /**
        A speaker with a learned vowel keeps it alone; one without has none alone, and weighed with one that has it is
        given it from its own vowel space, where the sound of the one with it puts it among that one's own vowels, brought
        to sound there on its own engine (vowel_space::Sounded::heard), at its own weight: a body nearly all the one
        without is nearly that. */
    // (Its first two resonances on the engine where the map of the one without puts the place, as said.)
    #[test]
    fn a_learned_vowel_is_made_for_the_others_from_their_space() {
        use crate::v24::speaker::Speaker;
        let Some((voices, home)) = on_this_machine() else { return };
        let read = |asked: &str| VocalTract { mended: true, ..Speaker::parse(&voices.blend_text(&home, asked).unwrap()).unwrap().tract };
        let ids = here(&voices, &home);
        let (Some(with), Some(without)) = (ids.iter().find(|id| read(&format!("{id}=1")).shape("V").is_some()), ids.iter().find(|id| read(&format!("{id}=1")).shape("V").is_none())) else {
            eprintln!("skipped: no speaker with /V/ and one without");
            return;
        };
        assert!(read(&format!("{without}=1,{with}=0")).shape("V").is_none(), "{without} alone has no /V/");
        let (mut w, mut wo) = (read(&format!("{with}=1")), read(&format!("{without}=1")));
        let s = space();
        let (v, own) = (w.shape("V").unwrap(), vowel_place("V").unwrap());
        let map = s.of_speaker(&mut w).unwrap().map.unwrap();
        let at = Place { rhotic: own.rhotic, ..map.place(sound(&mut w, &v).unwrap(), own.rounding) };
        let sounded = s.of_speaker(&mut wo).unwrap();
        let heard = sounded.heard(&mut wo, at).unwrap();
        let made = heard.shape;
        let (f, goal) = (sound(&mut wo, &made).unwrap(), sounded.map.as_ref().unwrap().sound(at));
        let off = [1200.0 * (f.0 / goal.0).log2(), 1200.0 * (f.1 / goal.1).log2()];
        assert!((0..2).all(|k| (off[k] - heard.after[k]).abs() < 1e-6 && off[k].abs() <= heard.before[k].abs()), "/V/ on {without}: {off:?}, said {:?}, read {:?}", heard.after, heard.before);
        let m = read(&format!("{without}=0.99,{with}=0.01")).shape("V").unwrap();
        for k in 0..NUM_PARAMS {
            let expect = 0.99 * made[k].clamp(wo.param[k].min, wo.param[k].max) + 0.01 * v[k];
            assert!((m[k] - expect).abs() < 1e-9, "/V/'s {}: {} against {expect}", wo.param[k].name, m[k]);
        }
    }

    /**
        A body made to sing a language says the vowels its measured speakers were measured saying from each speaker's
        space where they put them, brought to sound there on its own engine and its measured fossae; the space's corners and
        the vowels not measured sound there as the speaker's own do on its file's; English's [æ] is a shape of its own, not [ɛ]'s, and none of its vowels or glides
        lets the tongue's sides down, as only a lateral does. */
    #[test]
    fn a_body_made_to_sing_a_language_says_its_vowels_where_measured() {
        use crate::v24::speaker::Speaker;
        const KEPT_CENTS: f64 = 50.0;
        let Some((voices, home)) = on_this_machine() else { return };
        let id = voices.speakers.keys().next().unwrap();
        let own = Speaker::parse(&voices.blend_text(&home, &format!("{id}=1")).unwrap()).unwrap().tract;
        let sung = |language: &str| voices.blend_sung(&home, &format!("{id}=1"), Some(&Sung { language: language.into(), ..Sung::default() })).unwrap();
        let (text, made) = sung("la");
        let latin = Speaker::parse(&text).unwrap().tract;
        assert!(made.by_nearest.is_empty() && made.not_said.is_empty(), "{:?}", made.not_said);
        assert!(!made.lacking[id].is_empty() && made.lacking[id].iter().all(|name| own.shape(name).is_none() && latin.shape(name).is_some()));
        let mut shapes = made.sung[id].clone();
        shapes.sort();
        assert_eq!(shapes, ["E", "O", "e", "o"]);
        let mut tract = VocalTract { mended: true, ..own.clone() };
        crate::hisses::own_anatomy(&mut tract);
        let sp = space().of_speaker(&mut tract).unwrap();
        let filed = tract.clone();
        tract.anatomy.fossae = voices.fossae(&[(id.clone(), 1.0)]).unwrap();
        for (letter, shape) in [("e", "e"), ("ɛ", "E"), ("o", "o"), ("ɔ", "O")] {
            let heard = sp.heard(&mut tract, space().place_in(letter, "la", 0.0).unwrap()).unwrap();
            let want = heard.shape;
            assert_eq!(made.missed[id][shape], heard.after.iter().map(|c| (c * 10.0).round() / 10.0).collect::<Vec<f64>>(), "[{letter}] /{shape}/ as said");
            let got = latin.shape(shape).unwrap();
            for k in 0..NUM_PARAMS {
                assert!((got[k] - want[k].clamp(own.param[k].min, own.param[k].max)).abs() < 1e-12, "[{letter}] /{shape}/ {}", own.param[k].name);
            }
        }
        let says = |on: &VocalTract, made: &VocalTract, shape: &str| {
            let mut on = on.clone();
            on.calculate(&made.shape(shape).unwrap());
            Still::new(&on, &[tissue(&voices, id)]).resonances(&on.tube(), 3)
        };
        for shape in ["a", "i", "u", "@", "3`"] {
            let off: Vec<f64> = says(&filed, &own, shape).iter().zip(says(&tract, &latin, shape)).map(|(was, is)| 1200.0 * (is / was).log2()).collect();
            println!("/{shape}/ the speaker's own, on its measured fossae: {off:.0?} cents from as its file has it");
            assert!(off.iter().all(|cents| cents.abs() < KEPT_CENTS), "/{shape}/ {off:?}");
        }
        assert_eq!(crate::phones::phones_in("æ", "en"), Some((vec!["{"], false)));
        let (text, made) = sung("en");
        let english = Speaker::parse(&text).unwrap().tract;
        assert!(made.sung[id].iter().any(|s| s == "{") && made.by_nearest.is_empty());
        assert_ne!(english.shape("{"), english.shape("E"));
        assert!(made.missed[id]["w(1)"].iter().all(|cents| cents.abs() < 50.0), "[w] {:?}", made.missed[id]["w(1)"]);
        for (name, shape) in english.shapes.iter().filter(|(name, _)| ["(1)", "(2)"].iter().any(|end| name.ends_with(end)) && !name.starts_with("l(") && !name.starts_with("l/")) {
            assert!(![TS2, TS3].iter().any(|&side| VocalTract::side_lowered(shape[side])), "[{name}]'s tongue lets its sides down");
        }
    }

    /**
        The kept rhotic shapes (languages/espy-wilson-2000-*.json, carried and tuned by vtl-carry-area) stand within
        reasonable bounds (24 November 2026, keep fit parameters within plausible
        limits): each tuned parameter within what its speaker's other vowels span and where the carrying put
        it, the lips within its own rounding's (carry::reasonable_bounds), its velum the carried shape's, as the tool's
        tuning holds them. */
    #[test]
    fn the_kept_rhotic_shapes_stand_within_reasonable_bounds() {
        use crate::carry;
        use crate::v24::tract::VO;
        const NEAR: f64 = 1e-9;
        let Some((voices, home)) = on_this_machine() else { return };
        let (mut read, mut outside) = (0, Vec::new());
        for (id, entry) in &voices.speakers {
            for file in entry.learned.iter().filter(|f| f.contains("espy-wilson-2000")) {
                let path = format!("{}/{file}", crate::home());
                let kept: serde_json::Value = serde_json::from_str(&std::fs::read_to_string(&path).unwrap()).unwrap();
                let tract = Speaker::parse(&voices.blend_text(&home, &format!("{id}=1")).unwrap()).unwrap().tract;
                for shape in kept["shapes"].as_array().unwrap() {
                    let name = shape["name"].as_str().unwrap();
                    let at = |of: &serde_json::Value| -> [f64; NUM_PARAMS] { std::array::from_fn(|k| of[&tract.param[k].name].as_f64().unwrap()) };
                    let (params, carried) = (at(&shape["params"]), at(&shape["tuned"]["carried"]));
                    let vowels: Vec<([f64; NUM_PARAMS], Option<f64>)> = tract.shapes.iter().filter(|(n, _)| is_vowel_shape(n) && n.as_str() != name).map(|(n, p)| (*p, vowel_rounding(n))).collect();
                    let bounds = carry::reasonable_bounds(&carry::whole_ranges(&tract), &vowels, vowel_rounding(name), &carried);
                    for (k, p) in tract.param.iter().enumerate() {
                        let (lo, hi) = if k == VO { (carried[k], carried[k]) } else { bounds[k] };
                        if params[k] < lo - NEAR || params[k] > hi + NEAR {
                            outside.push(format!("{id}'s /{name}/ {} at {:.4}, outside {:.4} to {:.4}", p.name, params[k], lo, hi));
                        }
                    }
                    read += 1;
                }
            }
        }
        assert!(read > 0 && outside.is_empty(), "{read} read; {}", outside.join("; "));
    }

    /**
        The speakers named in voices/speakers.json, where this machine has them: each alone, through a blend, plays as
        itself to the bit (every shape's tube), its shapes for the hisses moved as was found for it (hisses.rs `Found`)
        and nothing else of it, and an even blend of all reads back as a speaker whose shapes, drawn twice, are drawn the
        same. */
    /// A speaker's root let go of 2.4's rule leaves every shape where the rule had it, and is a setting of its own: moved, it moves the throat. One already free is as it was.
    #[test]
    fn a_root_let_go_stands_where_the_rule_laid_it() {
        use crate::v24::tract::TRX;
        const APART_CM2: f64 = 1e-6;
        let voices = Voices::read(&voices_file()).unwrap();
        for id in ["JD2", "M01"] {
            let mut root = xml::parse(&std::fs::read_to_string(voices.file(&synthesis_home(), id).unwrap()).unwrap()).unwrap();
            let laid = |root: &Node| VocalTract { mended: true, ..Speaker::parse(&write(root)).unwrap().tract };
            let mut before = laid(&root);
            root_freed(&mut root).unwrap();
            let mut after = laid(&root);
            assert_eq!(after.anatomy.tongue_root_rule, 0.0);
            let ruled = before.anatomy.tongue_root_rule > 0.0;
            for name in before.shapes.iter().map(|(name, _)| name.clone()).collect::<Vec<_>>() {
                let (was, mut is) = (before.shape(&name).unwrap(), after.shape(&name).unwrap());
                before.calculate(&was);
                after.calculate(&is);
                let (had, has) = (before.tube(), after.tube());
                let apart = had.area_cm2.iter().zip(&has.area_cm2).map(|(x, y)| (x - y).abs()).fold(0.0, f64::max);
                assert!(apart < APART_CM2, "{id} [{name}]: {apart} cm2 apart");
                if name == "a" && ruled {
                    is[TRX] += 0.5;
                    before.calculate(&std::array::from_fn::<f64, NUM_PARAMS, _>(|m| if m == TRX { was[m] + 0.5 } else { was[m] }));
                    after.calculate(&is);
                    assert!(before.tube().area_cm2 == had.area_cm2 && after.tube().area_cm2 != has.area_cm2, "{id}: the root of its own moves nothing");
                }
            }
        }
    }

    // (Its tongue root partly ruled where the speakers differ in it, every shape drawn again the same.)
    #[test]
    fn the_speakers_weighed_alone_are_themselves() {
        use crate::v24::speaker::Speaker;
        let Some((voices, home)) = on_this_machine() else { return };
        let found = crate::hisses::Found::open().unwrap();
        for id in &here(&voices, &home) {
            let own = Speaker::read(&voices.file(&home, id).unwrap()).unwrap();
            let made = Speaker::parse(&voices.blend_text(&home, &format!("{id}=1")).unwrap()).unwrap();
            let (mut a, mut b) = (own.tract.clone(), made.tract.clone());
            for (name, v) in &own.tract.shapes {
                let mut v = *v;
                for (param, by) in found.speakers.get(id).and_then(|moved| moved.get(name.split('(').next()?)).into_iter().flatten() {
                    v[own.tract.param.iter().position(|p| p.name == *param).unwrap()] += by;
                }
                a.calculate(&v);
                b.calculate(&made.tract.shape(name).unwrap());
                assert_eq!(a.tube().area_cm2, b.tube().area_cm2, "{id} /{name}/");
                assert_eq!(a.tube().length_cm, b.tube().length_cm, "{id} /{name}/");
            }
        }
        let all: Vec<String> = here(&voices, &home).iter().map(|id| format!("{id}=1")).collect();
        let even = Speaker::parse(&voices.blend_text(&home, &all.join(",")).unwrap()).unwrap();
        let mut t = even.tract.clone();
        for (_, v) in &even.tract.shapes {
            t.calculate(v);
            let once = t.tube().area_cm2.clone();
            t.calculate_all();
            assert_eq!(t.tube().area_cm2, once);
        }
    }
}
