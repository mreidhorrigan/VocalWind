/*
    The phones VocalWind's segment rules make, each defined once (languages/phones.json): its name in the segment files,
    the IPA sounds it is, its kind, and what the rules make of it. The rules (src/segments.rs, 2.3's; src/v24/segments.rs,
    2.4's) ask it for a phone's class, shapes and numbers instead of holding lists of their own, and the shared IPA table
    (src/phones.rs) is its sounds: a phone learned from one language is any language's that has its sound (the owner, 15
    November 2026). A phone may be defined `like` another, taking every field it does not give from it; and a mark of the
    IPA's makes a phone of any it is written on (src/marks.rs). Read once, checked as it is read; a file of the same name
    in $MUSEBOTS_VOCALWIND_LANGUAGES is read in place of the one built in. */
use crate::environment::{self, Environment};
use crate::marks::{self, Mark};
use crate::v24::flesh::FASTEST_CM_PER_S;
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;
use std::sync::OnceLock;
use musebots_registry::arithmetic::{FOUR, PAIR, TRIPLE, TWO};

/// `Glide`: An approximant made as a vowel is: a vowel gesture to its own shape.
#[derive(Clone, Copy, Debug, Deserialize, PartialEq, Eq)]
#[serde(rename_all = "kebab-case")]
pub enum Kind {
    Vowel,
    Diphthong,
    Glide,
    Consonant,
}

#[derive(Clone, Copy, Debug, Deserialize, PartialEq, Eq, Serialize)]
#[serde(rename_all = "kebab-case")]
pub enum Manner {
    Plosive,
    Fricative,
    Affricate,
    Nasal,
    Lateral,
    Approximant,
    Tap,
    Trill,
    GlottalStop,
    GlottalFricative,
}

/// A second constriction, of a sound made at two places at once: its articulator, its shape, which shares of the first one's time it stands from and until, and the shape it is let go into, where that is none of the sounds beside it; and where the tongue's sides alone let it go so, how long they take (s), what draws on its air drawing on.
#[derive(Clone, Debug, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct Second {
    pub articulator: Articulator,
    pub shape: String,
    pub from: f64,
    pub until: f64,
    #[serde(default)]
    pub into: Option<String>,
    #[serde(default)]
    pub hisses_s: Option<f64>,
}

/// What moves a sound's air beside the lungs, or in their place: the larynx, by so much (cm; up), the folds shut over it or swinging; and how hard the muscles of the throat's walls, the mouth's, and those between two closures press on it (cm H2O; drawn out under 0).
#[derive(Clone, Copy, Debug, Default, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct Airstream {
    #[serde(default)]
    pub larynx_cm: f64,
    #[serde(default)]
    pub shut: bool,
    #[serde(default)]
    pub presses_cm_h2o: [f64; TRIPLE],
}

impl Airstream {
    /// The same of a sound shut by `articulator`: the mouth's walls press on the air shut in where they lie behind what shuts it, and behind a tongue's back lie the throat's alone.
    pub fn behind(self, articulator: Option<Articulator>) -> Airstream {
        let [throat, mouth, between] = self.presses_cm_h2o;
        Airstream { presses_cm_h2o: [throat, if articulator == Some(Articulator::TongueBody) { 0.0 } else { mouth }, between], ..self }
    }

    /// Whether what it moves is shut in between two closures.
    pub fn between(&self) -> bool {
        let [_, _, between] = self.presses_cm_h2o;
        between != 0.0
    }
}

/// The articulator a consonant's closing or narrowing gesture is made with: its tier in the gestural score.
#[derive(Clone, Copy, Debug, Deserialize, PartialEq, Eq, PartialOrd, Ord)]
#[serde(rename_all = "kebab-case")]
pub enum Articulator {
    Lips,
    TongueTip,
    TongueBody,
    Glottis,
}

/// How near a creaky voice's folds are pressed (languages/phones.json `phonation`): so much of the way to the glottal stop on which a voice stops as they shut.
#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Phonations {
    #[allow(dead_code)]
    about: String,
    pub creaky: f64,
}

/// How the folds of a sound with a voice are held where not as its body's own voice: apart as they stand in an [h], or pressed together.
#[derive(Clone, Copy, Debug, Deserialize, PartialEq, Eq)]
#[serde(rename_all = "kebab-case")]
pub enum Phonation {
    Breathy,
    Creaky,
}

/// Where a phone draws the phones of its own articulator beside it: those before it, and those after.
#[derive(Clone, Debug, Default, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Draws {
    #[serde(default)]
    pub before: Option<String>,
    #[serde(default)]
    pub after: Option<String>,
}

/**
    `ipa`: The IPA sounds it is (marks languages/ipa.json drops left out).

    `shape`: A vowel's shape (the speaker's, by name).

    `shapes`: A diphthong's two shapes.

    `voiced`: A consonant's voicing (vowels and diphthongs are voiced).

    `alveolar`: Made on the ridge: in a cluster with a phone that `draws` it, made at that one's place, where it is `drawn` so, its
    place by its shape there; others there (an [s]) stay, and let it through to the next.

    `closure`: A plosive's or nasal's closing shape.

    `oral`: A fricative's, lateral's or approximant's oral shape; a tap's or a trill's between its contacts.

    `strike`: The shape a tap's or a trill's articulator is thrown toward at each contact.

    `second`: Its second constriction; `airstream`: what moves its air beside the lungs.

    `glottal`: Its glottal shape.

    `phonation`: How its folds are held, a sound's with a voice; none, as the body's own.

    `parts`: An affricate's plosive and fricative, and the plosive's share of its length.

    `shut_s`: How long it is shut whoever says it, where such sounds were measured and those who time a language's say none (s).

    `released_into`: Phones a plosive is released into at its segment's end.

    `lateral_release`: A plosive's glottal gesture shortened before a lateral.

    `unreleased`: A plosive's closure kept until the mouth is next moved.

    `source`: Where it was learned (a key of the inventory's `sources`).

    `learned_as`: What it is called there, where that is another sound's name. */
#[derive(Clone, Debug, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Phone {
    pub ipa: Vec<String>,
    pub kind: Kind,
    #[serde(default)]
    pub shape: Option<String>,
    #[serde(default)]
    pub shapes: Option<[String; 2]>,
    #[serde(default)]
    pub manner: Option<Manner>,
    #[serde(default)]
    pub articulator: Option<Articulator>,
    #[serde(default)]
    pub voiced: Option<bool>,
    #[serde(default)]
    pub alveolar: bool,
    #[serde(default)]
    pub draws: Draws,
    #[serde(default)]
    pub drawn: BTreeMap<String, String>,
    #[serde(default)]
    pub closure: Option<String>,
    #[serde(default)]
    pub oral: Option<String>,
    #[serde(default)]
    pub strike: Option<String>,
    #[serde(default)]
    pub second: Option<Second>,
    #[serde(default)]
    pub airstream: Option<Airstream>,
    #[serde(default)]
    pub shut_s: Option<f64>,
    #[serde(default)]
    pub glottal: Option<String>,
    #[serde(default)]
    pub phonation: Option<Phonation>,
    #[serde(default)]
    pub parts: Option<[String; 2]>,
    #[serde(default)]
    pub plosive_share: Option<f64>,
    #[serde(default)]
    pub released_into: Vec<String>,
    #[serde(default)]
    pub lateral_release: bool,
    #[serde(default)]
    pub unreleased: bool,
    #[serde(default)]
    pub rules: PhoneRules,
    pub source: String,
    #[serde(default)]
    pub learned_as: Option<String>,
}

/// A rule set's own numbers for a phone.
#[derive(Clone, Debug, Default, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct PhoneRules {
    #[serde(rename = "2.3", default)]
    pub v23: Option<Phone23>,
    #[serde(rename = "2.4", default)]
    pub v24: Option<Phone24>,
}

#[derive(Clone, Debug, Default, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Phone23 {
    #[serde(default)]
    pub vot_s: Option<f64>,
    #[serde(default)]
    pub vot_before_fricative_s: Option<f64>,
    #[serde(default)]
    pub lungs_fall_before_end_s: Option<f64>,
}

/**
    `glottal`: The glottal shape where 2.4's is not the phone's.

    `vot_regression`: vot = a x^2 + b x, x the segment's length up to `vot_limit_s`. */
#[derive(Clone, Debug, Default, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Phone24 {
    #[serde(default)]
    pub glottal: Option<String>,
    #[serde(default)]
    pub vot_s: Option<f64>,
    #[serde(default)]
    pub vot_regression: Option<[f64; 2]>,
    #[serde(default)]
    pub vot_limit_s: Option<f64>,
    #[serde(default)]
    pub onset_tau_s: Option<f64>,
    #[serde(default)]
    pub offset_tau_s: Option<f64>,
    #[serde(default)]
    pub short_release_before: Vec<String>,
    #[serde(default)]
    pub velic_target: Option<f64>,
    #[serde(default)]
    pub velic_extension_s: Option<f64>,
}

/**
    How an articulator goes from a consonant to what comes next: its greatest speed, so much (`least_cm_s`) and so much more
    over each centimetre of its way (`more_per_s`); how far it is pressed past where its closure parts, and so comes back
    before that opens (`pressed_cm`); and the share of its way it has gone when a sound the breath has passed all along, a nasal
    or a lateral, is heard to end (`passed`). */
#[derive(Clone, Copy, Debug, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct Movement {
    least_cm_s: f64,
    more_per_s: f64,
    pub pressed_cm: f64,
    #[serde(default)]
    pub passed: Option<f64>,
}

impl Movement {
    /// The movement out of a closure, or out of a sound the breath has passed (`passed`).
    pub fn out_of(self, passed: bool) -> Movement {
        Movement { passed: self.passed.filter(|_| passed), ..self }
    }

    /// The same of what muscles pull away from all along: held as firmly as a closure is made, against them, and thrown off as fast as flesh goes at all.
    pub fn thrown(self) -> Movement {
        Movement { least_cm_s: FASTEST_CM_PER_S, more_per_s: 0.0, pressed_cm: inventory().made.pressed_cm, ..self }
    }

    /// The time constant (s) of the approach every tier takes in which it goes so long a way (cm) at the speed measured of it.
    pub fn tau_s(&self, way_cm: f64) -> f64 {
        crate::parting::fastest() * way_cm / (self.least_cm_s + self.more_per_s * way_cm)
    }
}

/// Each articulator's movement as it lets go (languages/phones.json `releases`).
#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Releases {
    #[allow(dead_code)]
    about: String,
    pub movements: BTreeMap<Articulator, Movement>,
}

/// What the breath does in the middle of a hiss: its pressure under the folds and what of it they take (dPa), and the flow (cm3/s).
#[derive(Clone, Copy, Debug, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Blown {
    pub breath_dpa: f64,
    pub across_folds_dpa: f64,
    pub flow_cm3_s: f64,
}

/// The hisses' breath as measured, by phone, what goes through the folds of a sound they alone make (`at_folds`, cm3/s a centimetre of their length), and which measured one each other is taken as (`like`); how many times sooner than its middle the tongue's sides come to one, and later leave it; and how near its place a constriction is judged to stand.
#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Hisses {
    #[allow(dead_code)]
    about: String,
    pub source: String,
    pub measured: BTreeMap<String, Blown>,
    pub at_folds: BTreeMap<String, f64>,
    pub like: BTreeMap<String, String>,
    pub sides_lead: f64,
    pub stands_within_cm: f64,
    pub alone: Alone,
}

/// How a hiss's own noise is kept the one heard (languages/phones.json `hisses`): how far over any other its breath makes (dB), and by how much at a time and at most its tongue is moved for it (cm).
#[derive(Clone, Copy, Debug, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Alone {
    pub over_others_db: f64,
    pub by_cm: f64,
    pub at_most_cm: f64,
}

/// What a tongue let down at its sides leaves open beside it, both together (cm2; languages/phones.json `laterals`).
#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Laterals {
    #[allow(dead_code)]
    about: String,
    pub source: String,
    pub beside_cm2: f64,
}

/// How near a made shape's articulator comes, and what its sides do: pressed shut; as far past touching as walls that have met and come apart are short of it, for a trill's strike, which so closes half way in its movement; a hiss's channel along it; a glide's passage, which holds half the breath's pressure up; an approximant's open one; one as open where its walls have met, for a trill's between its strikes; shut with a side let down, for a lateral, or let down no further than a hiss's passage; and shut with its sides raised, a channel opening along it, for a click's that is let go of slowly.
#[derive(Clone, Copy, Debug, Deserialize, PartialEq, Eq)]
#[serde(rename_all = "kebab-case")]
pub enum Degree {
    Closure,
    Struck,
    Hiss,
    Glide,
    Open,
    Apart,
    Lateral,
    LateralHiss,
    Leak,
}

/// What a body's own anatomy says of where a place lies: at its uvula.
#[derive(Clone, Copy, Debug, Deserialize, PartialEq, Eq)]
#[serde(rename_all = "kebab-case")]
pub enum Landmark {
    Uvula,
}

/// Where along the tract a place lies: a share of its length from the lips' end, as measured, or by a landmark.
#[derive(Clone, Copy, Debug, Deserialize)]
#[serde(untagged)]
pub enum Spot {
    Share(f64),
    Of(Landmark),
}

/// Where a place lies that none of the speaker's own shapes has, and the tract's parameter that takes the articulator there.
#[derive(Clone, Debug, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Along {
    pub by: String,
    pub at: Spot,
}

/**
    A place consonants are made at, as a speaker's shape of it is made: `from` one the speaker has, its own in each context
    or, named with its context, that one in all, or, none named, from the vowel of each; `by` the parameter its articulator
    closes by, and `or` another, where a speaker's does not by that; `along`, where it lies, if not where that one is; and the places `before` and `behind` it, nearer the lips and
    nearer the folds, by the same articulator. */
#[derive(Clone, Debug, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct MadePlace {
    #[serde(default)]
    pub from: Option<String>,
    pub by: String,
    #[serde(default)]
    pub or: Option<String>,
    #[serde(default)]
    pub along: Option<Along>,
    #[serde(default)]
    pub before: Option<String>,
    #[serde(default)]
    pub behind: Option<String>,
}

/// The places shapes are made at where a speaker has none of them (crate::made), what an approximant's passage and a closure's press are there, and the shape whose tongue's back a click's front closure is made before.
#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Made {
    #[allow(dead_code)]
    about: String,
    pub open_cm2: f64,
    pub glide_cm2: f64,
    pub pressed_cm: f64,
    pub clicked_over: String,
    pub places: BTreeMap<String, MadePlace>,
}

/// How a tap and a trill touch: how often a trill's articulator does (Hz), and what share of each round it is shut for; how long a tap is shut (s); and the time constant either is thrown in (s).
#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Strikes {
    #[allow(dead_code)]
    about: String,
    pub hz: BTreeMap<Articulator, f64>,
    pub closed_share: f64,
    pub tap_closed_s: f64,
    pub tau_s: f64,
}

/// How the airstreams beside the lungs' go (src/airstreams.rs): how long after its release an ejective's folds open, by its articulator (s); in how many of its time constants a larynx or a tongue has its place by the release; and the time constant it goes back in (s).
#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Airstreams {
    #[allow(dead_code)]
    about: String,
    pub shut_s: BTreeMap<Articulator, f64>,
    pub there_in_taus: f64,
    pub back_tau_s: f64,
}

/**
    How the lungs' pressure rises as an utterance begins (languages/phones.json `breath`): how long after it begins it is at
    its peak (s), and what share of the peak it has come to at a share of that time (`risen`); what share it has come to
    as each kind of first sound is first heard -- a voiceless hiss, a plosive's burst, and a vowel, let go by shut folds; and
    how long after any other first sound is first heard its voice is there (s), and the longest after the breath begins that any first sound's was. */
#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Breath {
    #[allow(dead_code)]
    about: String,
    pub source: String,
    pub peak_s: f64,
    pub rise: [f64; PAIR],
    pub hiss_at: f64,
    pub burst_at: f64,
    pub vowel_at: f64,
    pub voice_after_s: f64,
    pub voice_latest_s: f64,
}

impl Breath {
    /// The share of its peak the pressure has come to after the share `x` of the time to it.
    pub fn risen(&self, x: f64) -> f64 {
        (self.rise[0] + self.rise[1] * x) * x
    }

    /// How long after it begins to rise the pressure has come to `share` of its peak (s).
    pub fn takes_s(&self, share: f64) -> f64 {
        let [first, second] = self.rise;
        self.peak_s * ((first * first + FOUR * second * share).sqrt() - first) / (TWO * second)
    }
}

/// `by_ipa`: Each IPA sound and the phone it is; `defined`: each phone's fields as they are read, for the marks to make others of.
#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Inventory {
    #[allow(dead_code)]
    about: String,
    pub sources: BTreeMap<String, String>,
    pub releases: Releases,
    pub hisses: Hisses,
    pub laterals: Laterals,
    pub made: Made,
    pub strikes: Strikes,
    pub airstreams: Airstreams,
    pub breath: Breath,
    pub phonation: Phonations,
    pub marks: BTreeMap<String, Mark>,
    pub environments: BTreeMap<String, Environment>,
    pub phones: BTreeMap<String, Phone>,
    #[serde(skip)]
    by_ipa: BTreeMap<String, String>,
    #[serde(skip)]
    pub(crate) defined: serde_json::Map<String, serde_json::Value>,
}

impl Phone {
    /// The shape a vowel's or a glide's one gesture approaches.
    pub fn vowel_shape(&self) -> Option<&str> {
        match self.kind {
            Kind::Vowel | Kind::Glide => self.shape.as_deref(),
            _ => None,
        }
    }

    /// The shapes a consonant is made with, each of which a speaker has in a vowel's contexts: its closure's or its passage's, its contacts', its second constriction's, and its parts'.
    pub fn mouth_shapes(&self) -> Vec<&str> {
        let second = self.second.iter().flat_map(|s| [Some(&s.shape), s.into.as_ref()]).flatten();
        let own = [&self.closure, &self.oral, &self.strike].into_iter().flatten().chain(second).map(String::as_str);
        own.chain(self.parts.iter().flatten().filter_map(|part| phone(part)).flat_map(|part| part.mouth_shapes())).collect()
    }
}

/// The folder read in place of the languages/ built in, where one is given: $MUSEBOTS_VOCALWIND_LANGUAGES.
pub(crate) fn languages_instead() -> Option<std::path::PathBuf> {
    std::env::var_os("MUSEBOTS_VOCALWIND_LANGUAGES").map(Into::into)
}

/// A configuration file of languages/: the one in the folder given (`languages_instead`) where there is one, else the one built in.
pub(crate) fn language_file(name: &str, built_in: &'static str) -> String {
    match languages_instead() {
        Some(dir) => {
            let path = dir.join(name);
            if path.exists() {
                return std::fs::read_to_string(&path).unwrap_or_else(|e| panic!("{}: {e}", path.display()));
            }
            built_in.to_string()
        }
        None => built_in.to_string(),
    }
}

/// `over` laid on `under`: an object's fields one by one, all the way down, and anything else in its place.
pub(crate) fn laid(under: &serde_json::Value, over: &serde_json::Value) -> serde_json::Value {
    match (under.as_object(), over.as_object()) {
        (Some(under), Some(over)) => {
            let mut both = under.clone();
            for (key, value) in over {
                let value = under.get(key).map_or_else(|| value.clone(), |own| laid(own, value));
                both.insert(key.clone(), value);
            }
            both.into()
        }
        _ => over.clone(),
    }
}

impl Inventory {
    /**
        The inventory from its JSON, each phone defined `like` another given that one's fields (but its IPA, its own), then
        checked. */
    pub fn parse(text: &str) -> Result<Inventory, String> {
        let mut doc: serde_json::Value = serde_json::from_str(text).map_err(|e| format!("phones: {e}"))?;
        let phones = doc.get_mut("phones").and_then(|p| p.as_object_mut()).ok_or("phones: no `phones`")?;
        let raw = phones.clone();
        for (name, p) in phones.iter_mut() {
            let mut seen = vec![name.clone()];
            while let Some(base) = p.as_object_mut().and_then(|o| o.remove("like")) {
                let base = base.as_str().ok_or_else(|| format!("{name}: `like` names a phone"))?.to_string();
                if seen.contains(&base) {
                    return Err(format!("{name}: `like` goes round ({})", seen.join(", ")));
                }
                let mut from = raw.get(&base).cloned().ok_or_else(|| format!("{name}: like {base}: no such phone"))?;
                from.as_object_mut().and_then(|o| o.remove("ipa"));
                *p = laid(&from, p);
                seen.push(base);
            }
        }
        let mut inv: Inventory = serde_json::from_value(doc.clone()).map_err(|e| format!("phones: {e}"))?;
        inv.defined = doc["phones"].as_object().cloned().unwrap_or_default();
        inv.check()?;
        for (name, p) in &inv.phones {
            for s in &p.ipa {
                if let Some(other) = inv.by_ipa.insert(s.clone(), name.clone()) {
                    return Err(format!("phones: [{s}] is both {other} and {name}"));
                }
            }
        }
        Ok(inv)
    }

    /// Every hiss is a fricative, and every phone is whole.
    fn check(&self) -> Result<(), String> {
        let hisses = &self.hisses;
        if let Some(source) = [&hisses.source, &self.laterals.source].into_iter().find(|source| !self.sources.contains_key(*source)) {
            return Err(format!("hisses, laterals: source {source} is not among the sources"));
        }
        if let Some(n) = hisses.measured.keys().chain(hisses.like.keys()).find(|n| self.phones.get(*n).is_none_or(|p| !matches!(p.manner, Some(Manner::Fricative | Manner::GlottalFricative)))) {
            return Err(format!("hisses: {n} is no fricative"));
        }
        if let Some(n) = hisses.like.values().find(|n| !hisses.measured.contains_key(*n) && !hisses.at_folds.contains_key(*n)) {
            return Err(format!("hisses: like {n}, which is not measured"));
        }
        self.phones.iter().try_for_each(|(name, p)| self.whole(name, p))
    }

    /// Whether a phone has what its kind and manner need, and names only phones and sources there are.
    pub(crate) fn whole(&self, name: &str, p: &Phone) -> Result<(), String> {
        let known = |n: &String| self.phones.contains_key(n) || self.unmarked(n).is_some();
        let fail = |what: &str| Err(format!("phone {name}: {what}"));
        if !self.sources.contains_key(&p.source) {
            return fail(&format!("source {} is not among the sources", p.source));
        }
        match p.kind {
            Kind::Vowel | Kind::Glide if p.shape.is_none() => return fail("a vowel or glide with no shape"),
            Kind::Glide if p.oral.is_some() && p.articulator.is_none() => return fail("a glide with a passage and no articulator to make it"),
            Kind::Diphthong if p.shapes.is_none() => return fail("a diphthong with no shapes"),
            Kind::Consonant => {
                let (Some(manner), Some(_), Some(_)) = (p.manner, p.articulator, p.voiced) else {
                    return fail("a consonant needs its manner, articulator and voicing");
                };
                let need = |field: &Option<String>, what: &str| if field.is_none() { fail(what) } else { Ok(()) };
                match manner {
                    Manner::Plosive => {
                        need(&p.closure, "a plosive with no closure")?;
                        need(&p.glottal, "a plosive with no glottal shape")?;
                    }
                    Manner::Nasal => need(&p.closure, "a nasal with no closure")?,
                    Manner::Fricative => {
                        need(&p.oral, "a fricative with no oral shape")?;
                        need(&p.glottal, "a fricative with no glottal shape")?;
                    }
                    Manner::Lateral | Manner::Approximant => need(&p.oral, "a lateral or an approximant with no oral shape")?,
                    Manner::Tap | Manner::Trill => {
                        need(&p.oral, "a tap or a trill with no oral shape")?;
                        need(&p.strike, "a tap or a trill with no strike")?;
                        if manner == Manner::Trill && !p.articulator.is_some_and(|a| self.strikes.hz.contains_key(&a)) {
                            return fail("a trill whose articulator has no rate");
                        }
                    }
                    Manner::GlottalStop | Manner::GlottalFricative => need(&p.glottal, "a glottal consonant with no glottal shape")?,
                    Manner::Affricate => {
                        let Some(parts) = &p.parts else { return fail("an affricate with no parts") };
                        if !parts.iter().all(known) {
                            return fail("an affricate's parts are not phones");
                        }
                        if !p.plosive_share.is_some_and(|r| (0.0..=1.0).contains(&r)) {
                            return fail("an affricate's plosive share is not between 0 and 1");
                        }
                    }
                }
            }
            _ => {}
        }
        let v24 = p.rules.v24.as_ref();
        for n in p.released_into.iter().chain(v24.map(|r| &r.short_release_before).into_iter().flatten()) {
            if !known(n) {
                return fail(&format!("names {n}, not a phone"));
            }
        }
        if p.manner == Some(Manner::Plosive) {
            let Some(r) = v24 else { return fail("a plosive with no 2.4 numbers") };
            if r.vot_s.is_some() == r.vot_regression.is_some() || (r.vot_regression.is_some() && r.vot_limit_s.is_none()) {
                return fail("2.4: a voice onset time or its regression (and its limit), one of them");
            }
            if r.onset_tau_s.is_none() || r.offset_tau_s.is_none() {
                return fail("2.4: a plosive's time constants");
            }
            if !p.rules.v23.as_ref().is_some_and(|r| r.vot_s.is_some()) {
                return fail("2.3: a plosive's voice onset time");
            }
        }
        if p.manner == Some(Manner::Nasal) {
            let Some(r) = v24 else { return fail("a nasal with no 2.4 numbers") };
            if r.velic_target.is_none() || r.velic_extension_s.is_none() || r.onset_tau_s.is_none() || r.offset_tau_s.is_none() {
                return fail("2.4: a nasal's velic target, extension and time constants");
            }
        }
        Ok(())
    }

    /// The IPA sounds and the phone each is (the table every language looks a sound up in after its own).
    pub fn ipa(&self) -> &BTreeMap<String, String> {
        &self.by_ipa
    }
}

pub fn inventory() -> &'static Inventory {
    static INVENTORY: OnceLock<Inventory> = OnceLock::new();
    INVENTORY.get_or_init(|| Inventory::parse(&language_file("phones.json", include_str!("../languages/phones.json"))).unwrap_or_else(|e| panic!("languages/phones.json: {e}")))
}

/// A phone by its name, wherever in a word it stands (environment.rs): one defined, or one a mark makes (marks.rs).
pub fn phone(name: &str) -> Option<&'static Phone> {
    let name = environment::sound(name);
    inventory().phones.get(name).or_else(|| marks::made(name).map(|(_, p)| p))
}

pub fn manner(name: &str) -> Option<Manner> {
    phone(name).and_then(|p| p.manner)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_built_in_inventory_reads() {
        let inv = inventory();
        assert!(inv.phones.len() >= 76);
        assert_eq!(phone("tS").and_then(|p| p.parts.clone()), Some(["t".to_string(), "S".to_string()]));
        assert_eq!(inv.ipa().get("ʃ").map(String::as_str), Some("S"));
    }

    /** The breath's rise is a rise, whole at its peak; and it takes to a share as long as it says it has come to it after. */
    #[test]
    fn a_breath_rises_to_its_peak() {
        let breath = &inventory().breath;
        let shares: Vec<f64> = (0..=10).map(|k| breath.risen(k as f64 / 10.0)).collect();
        assert!(shares[0] == 0.0 && (shares[10] - 1.0).abs() < 1e-9 && shares.windows(2).all(|w| w[0] < w[1]), "{shares:?}");
        for share in [breath.hiss_at, breath.burst_at, breath.vowel_at] {
            assert!((breath.risen(breath.takes_s(share) / breath.peak_s) - share).abs() < 1e-9);
        }
    }

    /** An articulator let go is as fast at its fastest, over its way, as its line says people's are; and a lower lip over 1.47 cm within a fifth of as fast as three others measured saying one word (Poort 1995). */
    #[test]
    fn what_is_let_go_goes_as_fast_as_peoples() {
        let fastest = |by: Articulator, way_cm: f64| crate::parting::fastest() * way_cm / inventory().releases.movements[&by].tau_s(way_cm);
        for (by, goes) in &inventory().releases.movements {
            for way_cm in [0.28, 0.87, 1.467] {
                let (is, asked) = (fastest(*by, way_cm), goes.least_cm_s + goes.more_per_s * way_cm);
                assert!((is - asked).abs() < 0.02 * asked, "{by:?} over {way_cm} cm: {is:.2} for {asked:.2} cm/s");
            }
        }
        let poorts = 18.9;
        assert!((fastest(Articulator::Lips, 1.467) - poorts).abs() < 0.2 * poorts);
    }

    #[test]
    fn a_phone_like_another_takes_its_fields() {
        let text = r#"{"about": "", "sources": {"x": ""}, "releases": {"about": "", "movements": {}}, "hisses": {"about": "", "source": "x", "measured": {}, "at_folds": {}, "like": {}, "sides_lead": 1.0, "stands_within_cm": 0.4, "alone": {"over_others_db": 6.0, "by_cm": 0.04, "at_most_cm": 0.24}}, "laterals": {"about": "", "source": "x", "beside_cm2": 0.4}, "made": {"about": "", "open_cm2": 0.3, "glide_cm2": 0.05, "pressed_cm": 0.5, "clicked_over": "", "places": {}}, "strikes": {"about": "", "hz": {}, "closed_share": 0.5, "tap_closed_s": 0.02, "tau_s": 0.002}, "airstreams": {"about": "", "shut_s": {}, "there_in_taus": 8.0, "back_tau_s": 0.03}, "phonation": {"about": "", "creaky": 0.5}, "breath": {"about": "", "source": "x", "peak_s": 0.2, "rise": [1.5, -0.5], "hiss_at": 0.3, "burst_at": 0.4, "vowel_at": 0.9, "voice_after_s": 0.01, "voice_latest_s": 0.3}, "marks": {}, "environments": {}, "phones": {
            "p": {"ipa": ["p"], "kind": "consonant", "manner": "plosive", "articulator": "lips", "voiced": false,
                  "closure": "ll-labial-closure", "glottal": "voiceless-plosive", "source": "x",
                  "rules": {"2.3": {"vot_s": 0.047}, "2.4": {"vot_s": 0.0, "onset_tau_s": 0.008, "offset_tau_s": 0.014}}},
            "p*": {"like": "p", "ipa": ["p͈"], "glottal": "tense-plosive"}}}"#;
        let inv = Inventory::parse(text).unwrap();
        let tense = &inv.phones["p*"];
        assert_eq!(tense.closure.as_deref(), Some("ll-labial-closure"));
        assert_eq!(tense.glottal.as_deref(), Some("tense-plosive"));
        assert_eq!(tense.ipa, vec!["p͈".to_string()]);
        assert!(Inventory::parse(&text.replace("\"like\": \"p\"", "\"like\": \"q\"")).is_err());
    }

    #[test]
    fn a_phone_missing_what_its_manner_needs_is_refused() {
        let text = r#"{"about": "", "sources": {"x": ""}, "releases": {"about": "", "movements": {}}, "hisses": {"about": "", "source": "x", "measured": {}, "at_folds": {}, "like": {}, "sides_lead": 1.0, "stands_within_cm": 0.4, "alone": {"over_others_db": 6.0, "by_cm": 0.04, "at_most_cm": 0.24}}, "laterals": {"about": "", "source": "x", "beside_cm2": 0.4}, "made": {"about": "", "open_cm2": 0.3, "glide_cm2": 0.05, "pressed_cm": 0.5, "clicked_over": "", "places": {}}, "strikes": {"about": "", "hz": {}, "closed_share": 0.5, "tap_closed_s": 0.02, "tau_s": 0.002}, "airstreams": {"about": "", "shut_s": {}, "there_in_taus": 8.0, "back_tau_s": 0.03}, "phonation": {"about": "", "creaky": 0.5}, "breath": {"about": "", "source": "x", "peak_s": 0.2, "rise": [1.5, -0.5], "hiss_at": 0.3, "burst_at": 0.4, "vowel_at": 0.9, "voice_after_s": 0.01, "voice_latest_s": 0.3}, "marks": {}, "environments": {}, "phones": {
            "s": {"ipa": ["s"], "kind": "consonant", "manner": "fricative", "articulator": "tongue-tip", "voiced": false, "source": "x"}}}"#;
        assert!(Inventory::parse(text).unwrap_err().contains("no oral shape"));
    }
}
