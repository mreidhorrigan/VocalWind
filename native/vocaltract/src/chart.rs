/*!
    The International Phonetic Alphabet's chart asked of a voice, so that it is known where among the world's sounds the voice
    does not go (languages/ipa-chart.json; vtl-chart; the maps it made, research/VOCALWIND_IPA_MAP.md).

    Each letter is said in the chart's frames, a consonant between two of one vowel and a vowel alone and between two [b]s,
    and each mark on the chart's own examples; and it is the voice's own, whatever language its body has shapes of. What became of it is told by the first of these that went otherwise than the
    letter says: what the reader made of it, a phone of its own or only the nearest there is (phones.rs); what the mouth did, as
    the engine's own record of its breath has it (`v24::passive::Breath`), its passage shut or not, once or beating, its nose's
    port open or not; whether the voice was heard; what the mouth's air was driven by, as an ejective's is by a rising larynx
    and a click's by the tongue; and what a listener takes it for, which another program says of the sounds kept here. What a
    letter asks of each is in the chart's `manners`, by what the manner's name means, and holds nothing of how a voice is made. */
use crate::hisses;
use crate::inventory::{inventory, language_file, phone};
use crate::laws::median;
use crate::made;
use crate::manner::Manner;
use crate::marks::is_mark;
use crate::measures::{self, Break, Course, Part, Resonances, Segment};
use crate::phones::phones_in;
use crate::pieces::Work;
use crate::rules::rules24;
use crate::segments::{self, said_of};
use crate::ssml::{self, Reading, Settings};
use crate::still::{Noise, Still};
use crate::v24::constants::{AMBIENT_DENSITY_CGS, AUDIO_SAMPLING_RATE_HZ};
use crate::v24::gestural::{held_beside, CURVE_SAMPLING_RATE, NUM_CHUNK_SAMPLES};
use crate::v24::glottis::FREQUENCY;
use crate::v24::passive::{Breath, JetSources, Trace};
use crate::v24::performed::Performed;
use crate::v24::swings::{self, Swung};
use crate::v24::tds::LIPS_JET;
use crate::v24::tract::VocalTract;
use crate::v24::tube::MIN_AREA_CM2;
use crate::v24::voice::Voice;
use musebots_registry::arithmetic::{HALF, PAIR, QUARTER, TRIPLE};
use musebots_registry::units::DPA_PER_CM_H2O;
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;
use std::ops::Range;
use std::path::Path;
use std::sync::OnceLock;

pub mod map;

/// Where a frame has the letter asked, and the mark of stress before a syllable.
const HERE: char = '·';
const STRESS: char = 'ˈ';
/// What the chart's sayings are kept by.
const PIECE: &str = "said";

#[derive(Clone, Copy, Debug, Deserialize, Eq, PartialEq, Serialize)]
#[serde(rename_all = "lowercase")]
pub enum Class {
    Consonant,
    Vowel,
}

/// A letter of the chart: a consonant by its voice, its place and its manner, a vowel by how high and how far forward the tongue is and whether the lips are rounded.
#[derive(Clone, Debug, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Letter {
    pub ipa: String,
    pub class: Class,
    pub voiced: Option<bool>,
    pub place: Option<String>,
    pub manner: Option<String>,
    pub height: Option<String>,
    pub backness: Option<String>,
    pub rounded: Option<bool>,
}

/// A mark of the chart: what it means, and the letters it is asked on.
#[derive(Clone, Debug, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Mark {
    pub means: String,
    pub on: Vec<Marked>,
}

#[derive(Clone, Debug, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Marked {
    pub ipa: String,
    pub class: Class,
}

/// The frames each letter is said in, the letter where `HERE` stands; a marked one is said in the first of them that has sounds beside it.
#[derive(Clone, Debug, Deserialize)]
#[serde(deny_unknown_fields)]
struct Frames {
    consonant: Vec<String>,
    vowel: Vec<String>,
}

/**
    What a manner's name asks of the mouth: how many times its passage is shut, at least and, where that is asked, at most;
    whether the nose's port is open; what its air is driven by where that is not the lungs alone; and whether it `hisses`, which its
    place says how (`Hissing`). */
#[derive(Clone, Debug, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Asks {
    pub shuts: (usize, Option<usize>),
    pub nose: bool,
    #[serde(default)]
    pub air: Option<Air>,
    #[serde(default)]
    pub hisses: Option<Along>,
}

/// Which way the tongue leaves the air of a hiss.
#[derive(Clone, Copy, Debug, Deserialize, Eq, PartialEq)]
#[serde(rename_all = "lowercase")]
pub enum Along {
    Middle,
    Sides,
}

/// Which of the breath's passages a noise is made in.
#[derive(Clone, Copy, Debug, Deserialize, Eq, PartialEq, Serialize)]
#[serde(rename_all = "lowercase")]
pub enum Passage {
    Folds,
    Tongue,
    Lips,
}

/// What a hiss has of the upper teeth: its passage ends at their edge, and the air is forced through between it and them (`At`); or its jet leaves a passage behind them, crosses the gap and strikes them (`Struck`).
#[derive(Clone, Copy, Debug, Deserialize, Eq, PartialEq, Serialize)]
#[serde(rename_all = "lowercase")]
pub enum Teeth {
    At,
    Struck,
}

/**
    How a consonant's hiss is made by its place, whoever says it and in whatever accent: by which passage, and what it has of the
    teeth, where that is known. An accent, a voice or a neighbour may move the mouth, never this. */
#[derive(Clone, Copy, Debug, Deserialize, Eq, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct Hissing {
    pub by: Passage,
    #[serde(default)]
    pub teeth: Option<Teeth>,
}

#[derive(Clone, Copy, Debug, Deserialize, Eq, PartialEq)]
#[serde(rename_all = "lowercase")]
/// Held over the folds above the breath under them, thinned there, or thinned between two closures.
pub enum Air {
    Out,
    In,
    Pocket,
}

#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Chart {
    #[allow(dead_code)]
    about: String,
    pub source: String,
    frames: Frames,
    places: Vec<String>,
    heights: Vec<String>,
    backnesses: Vec<String>,
    manners: BTreeMap<String, Asks>,
    hisses: BTreeMap<String, Hissing>,
    at_teeth_cm: f64,
    opens_over_s: f64,
    told: map::Told,
    pub letters: Vec<Letter>,
    pub marks: Vec<Mark>,
}

/// One saying asked of a voice: a letter, or a letter with a mark on it (`means`), in a frame.
#[derive(Clone, Debug)]
pub struct Asked {
    pub ipa: String,
    pub class: Class,
    pub means: Option<String>,
    pub frame: String,
}

impl Asked {
    /// The frame with the letter in it, as it is written.
    pub fn written(&self) -> String {
        self.frame.replace(HERE, &self.ipa)
    }

    /// Whether the frame has sounds beside the letter.
    fn framed(&self) -> bool {
        self.frame.chars().any(|c| c != HERE && c != STRESS)
    }
}

pub fn chart() -> &'static Chart {
    static CHART: OnceLock<Chart> = OnceLock::new();
    CHART.get_or_init(|| serde_json::from_str(&language_file("ipa-chart.json", include_str!("../languages/ipa-chart.json"))).unwrap_or_else(|e| panic!("languages/ipa-chart.json: {e}")))
}

impl Chart {
    /// Every saying of the chart in its order: each letter in each of its frames, then each mark on each of its letters.
    pub fn asked(&self) -> Vec<Asked> {
        let frames = |class: Class| if class == Class::Vowel { &self.frames.vowel } else { &self.frames.consonant };
        let letter = |l: &Letter| -> Vec<Asked> { frames(l.class).iter().map(|f| Asked { ipa: l.ipa.clone(), class: l.class, means: None, frame: f.clone() }).collect() };
        let marked = |m: &Mark| -> Vec<Asked> {
            let one = |on: &Marked| frames(on.class).iter().map(|f| Asked { ipa: on.ipa.clone(), class: on.class, means: Some(m.means.clone()), frame: f.clone() }).find(Asked::framed);
            m.on.iter().filter_map(one).collect()
        };
        self.letters.iter().flat_map(letter).chain(self.marks.iter().flat_map(marked)).collect()
    }

    /// Its consonants' manners, in the order its letters come in.
    fn manners_in_order(&self) -> Vec<&str> {
        let mut out: Vec<&str> = Vec::new();
        self.letters.iter().filter_map(|l| l.manner.as_deref()).for_each(|m| if !out.contains(&m) { out.push(m) });
        out
    }

    /// Every letter, then every marked one, which has no features of its own.
    fn each(&self) -> impl Iterator<Item = (&str, Option<&Letter>)> {
        self.letters.iter().map(|l| (l.ipa.as_str(), Some(l))).chain(self.marks.iter().flat_map(|m| &m.on).map(|on| (on.ipa.as_str(), None)))
    }

    /// What a letter's manner asks of the mouth; none of a vowel.
    pub fn asks(&self, letter: &Letter) -> Option<&Asks> {
        self.manners.get(letter.manner.as_deref()?)
    }

    /**
        How a consonant's sound is made, in words, by what its manner and its place ask: the register of each letter's mechanism, which no
        accent changes. None of a vowel. */
    pub fn mechanism(&self, letter: &Letter) -> Option<String> {
        let (asks, place) = (self.asks(letter)?, letter.place.as_deref()?);
        let shut = match asks.shuts {
            (0, _) => "narrowed and never shut",
            (1, _) => "shut once",
            _ => "beaten shut again and again by the breath",
        };
        let air = asks.air.map(|air| match air {
            Air::Out => "its air pressed out by the closed folds rising",
            Air::In => "its air thinned by the folds sinking",
            Air::Pocket => "a pocket of air between two closures thinned by the tongue",
        });
        let nose = asks.nose.then_some("the breath let out through the nose");
        let hiss = self.hissing(letter).map(|how| match (how.by, how.teeth, asks.hisses) {
            (Passage::Folds, _, _) => "noise made by the breath between the open folds",
            (_, _, Some(Along::Sides)) => "noise made by the air forced past the tongue's sides",
            (Passage::Tongue, Some(Teeth::At), _) => "noise made by the air forced between the tongue's tip and the upper teeth",
            (Passage::Tongue, Some(Teeth::Struck), _) => "noise made by a jet from behind the teeth striking them",
            (Passage::Lips, Some(Teeth::At), _) => "noise made by the air forced between the lower lip and the upper teeth",
            (Passage::Lips, _, _) => "noise made by the air forced between the lips",
            (Passage::Tongue, None, _) => "noise made by the air forced through between the tongue and what it is raised to",
        });
        let voice = if letter.voiced == Some(true) { "the folds swinging" } else { "the folds still" };
        Some([Some(format!("{place}, {shut}")), nose.map(Into::into), air.map(Into::into), hiss.map(Into::into), Some(voice.into())].into_iter().flatten().collect::<Vec<String>>().join("; "))
    }

    /// The letter of the chart a phone is, or is a marked one of; none of a vowel, a pause or a phone that is no letter's.
    pub fn letter_of(&self, name: &str) -> Option<&Letter> {
        let ipa = &phone(name)?.ipa;
        let plain = |ipa: &str| ipa.chars().filter(|c| !is_mark(*c)).collect::<String>();
        let is = |as_written: &dyn Fn(&str) -> String| self.letters.iter().find(|l| l.class == Class::Consonant && ipa.iter().any(|own| as_written(own) == l.ipa));
        is(&str::to_string).or_else(|| is(&plain))
    }

    /// How a letter's hiss is made; none of one that has none, or whose place is two at once and says of neither which it is.
    pub fn hissing(&self, letter: &Letter) -> Option<Hissing> {
        let along = self.asks(letter)?.hisses?;
        let hissing = self.hisses.get(letter.place.as_deref()?).copied()?;
        Some(Hissing { teeth: hissing.teeth.filter(|_| along == Along::Middle), ..hissing })
    }
}

/**
    Where a sound's noise was made, by the engine's own jets: the passage whose drove the air the most, or, held still, whose is heard
    the most; how strongly it drove it, and how strongly the next of them did, the tongue's other passage too (the root of the mean square, dPa); and for the tongue's,
    what share of its force reached the teeth (0 to 1) and how far behind their edge its passage ended (cm; nothing where it reached
    them, less than nothing where it began in front of them). */
#[derive(Clone, Copy, Debug, Deserialize, PartialEq, Serialize)]
pub struct Hissed {
    pub by: Passage,
    pub dpa: f64,
    pub next_dpa: f64,
    pub on_teeth: f64,
    pub behind_teeth_cm: Option<f64>,
}

impl Hissed {
    /// By the jets over some of its steps; none where there are none.
    fn over(jets: &[JetSources]) -> Option<Hissed> {
        if jets.is_empty() {
            return None;
        }
        let mut each = [(Passage::Folds, JetSources::rms(jets, |j| j.exit + j.wall)), (Passage::Tongue, JetSources::rms(jets, |j| j.tongue)), (Passage::Lips, JetSources::rms(jets, |j| j.lips))];
        each.sort_by(|a, b| b.1.total_cmp(&a.1));
        let outward = [JetSources::rms(jets, |j| j.outward[0]), JetSources::rms(jets, |j| j.outward[1])];
        let stronger = usize::from(outward[1] >= outward[0]);
        let by_tongue = each[0].0 == Passage::Tongue;
        let aimed = JetSources::aimed(jets, stronger).map(|(jet, _)| jet).filter(|_| by_tongue);
        let its_other = if by_tongue { outward[1 - stronger] } else { 0.0 };
        Some(Hissed { by: each[0].0, dpa: each[0].1, next_dpa: each[1].1.max(its_other), on_teeth: aimed.map_or(0.0, |jet| jet.on_teeth), behind_teeth_cm: aimed.map(|jet| jet.apart_cm) })
    }

    /// Where and how a mouth held so makes its noise, by each of its jets as it is heard, the loudest first (`Still::noises`); none where nothing in it is narrow enough to. How strongly is of a natural-log band under each noise's corner.
    fn held(each: &[Noise]) -> Option<Hissed> {
        let Noise { kind, dpa, stands, .. } = *each.first()?;
        let by = if kind == LIPS_JET { Passage::Lips } else { Passage::Tongue };
        let on_teeth = stands.filter(|_| by == Passage::Tongue).map_or(0.0, |jet| jet.on_teeth);
        Some(Hissed { by, dpa, next_dpa: each.get(1).map_or(0.0, |next| next.dpa), on_teeth, behind_teeth_cm: stands.map(|jet| jet.apart_cm) })
    }
}

/// One of a voice's own shapes of a hiss, held, the lungs' whole breath over its folds: the letter it is of (the voiceless of two that share it), what makes its noise, how much louder that is heard than any other the same breath makes in the mouth (dB), what share of the breath's pressure is left for it (0 to 1), and whether it is made with that and as its place makes it (`Hissing`).
#[derive(Clone, Debug)]
pub struct Held {
    pub shape: String,
    pub letter: &'static str,
    pub hiss: Option<Hissed>,
    pub over_others_db: f64,
    pub left: f64,
    pub its_own: bool,
}

/**
    Every hiss of the chart's that a voice has a shape of, held still and blown, in each context it was made for and beside each vowel its language's body says, as a score holds it there
    (`held_beside`): whether each keeps its own way of making its noise, whatever speaker, accent or fit the voice was made of. */
pub fn hisses_held(tract: &VocalTract) -> Vec<Held> {
    let (mut still, mut on) = (Still::new(tract, &[]), tract.clone());
    let hissing: Vec<(&str, &Letter)> = inventory().phones.iter().filter_map(|(name, p)| Some((p.oral.as_deref()?, chart().letter_of(name)?))).filter(|(_, letter)| chart().hissing(letter).is_some()).collect();
    let letters: BTreeMap<&str, &Letter> = [true, false].into_iter().flat_map(|voiced| hissing.iter().copied().filter(move |(_, letter)| (letter.voiced == Some(true)) == voiced)).collect();
    let said: Vec<&str> = tract.shapes.iter().map(|(name, _)| name.as_str()).filter(|name| said_of(name).is_some()).collect();
    let mut all = Vec::new();
    for (oral, letter) in letters {
        let made = made::CONTEXTS.iter().map(|context| format!("{oral}({context})")).filter_map(|shape| Some((tract.shape(&shape)?, shape)));
        let beside = said.iter().filter_map(|vowel| Some((held_beside(tract, oral, vowel)?, format!("{oral} beside {vowel}"))));
        for (stands, shape) in made.chain(beside) {
            on.calculate(&stands);
            let noises = still.noises(&on.tube(), rules24().lungs.pressure_dpa);
            let hiss = Hissed::held(&noises);
            let left = noises.first().map_or(0.0, |own| own.left);
            let its_own = left >= hisses::left_at_least() && chart().hissing(letter).is_some_and(|asked| hiss.is_some_and(|did| map::hissed(&asked, chart().at_teeth_cm, &did)));
            let over_others_db = noises.get(1).map_or(f64::INFINITY, |next| noises[0].heard_db - next.heard_db);
            all.push(Held { shape, letter: &letter.ipa, hiss, over_others_db, left, its_own });
        }
    }
    all
}

/**
    What a mouth and its air did over a sound.

    `middle_cm2`: How wide the passage from the folds to the lips stood where it was narrowest, about the sound's middle.

    `narrowed`: Where the mouth was narrowed for it, none of a sound with nothing beside it.

    `shut_s`: How long the passage was shut each time (s), from the middle of a vowel before it to the middle of one after it,
    beside anything else from edge to edge of its own; and `cycle_s` how long a cycle of the voice is there: what is shut for less than half of one, the voice's own swing shuts
    and opens in walls that all but touch, and nobody closed it.

    `port_cm2`: How wide the nose's port stood about its middle, and `folds_cm2` how far apart the folds; `folds_shut_s`, how
    long at the longest they stood shut meanwhile, letting no more through than a passage does that is shut: a voice's own
    swing shuts them for less than its cycle.

    `over_cm_h2o`: What the air over the folds was held at against the air outside, and `under_cm_h2o` under them: over the last
    half of its longest closure, where it is shut, else about its middle; and `thinnest_cm_h2o` where it stood lowest anywhere
    between the folds and the lips, a click's pocket between its two closures.

    `swing`: How much of each third of it its folds swing in as loud as a voice, by the breath through them and by what of it
    leaves the body (`v24::swings` `in_thirds`); `swings_s` and `stands_s`, how long they swung where they were laid to stand
    and stood where they were laid to swing; `voiced`: how much of each third a pitch is heard in, which a trill's strikes
    break though its folds go on, and folds that hardly swing still have.

    `levels_db`: How loud it is in each of `measures::BANDS_HZ` over each third, against the vowels beside it.

    `release_s`: When a closure is heard let go, from its beginning; none where no burst is heard.

    `hiss`: Where its noise was made: a hiss's about its middle, whatever shuts as it ends; another's, where it is shut, from when it is let go until it ends.

    `parts_cm2`: How wide the passage came to stand, where it was narrowest, between this sound's middle and the next one's, where that is a consonant too, or where that one,
    shut, is let go before: two that are made in one movement never part wider than the more open of them, and a vowel is heard between two that do.

    `opens_cm2_s`: How fast its longest closure opens, where the passage is narrowest, over the first `opens_over_s`.

    `resonances_hz`: Its first three resonances about its middle, as heard. */
#[derive(Clone, Debug, Deserialize, PartialEq, Serialize)]
pub struct Did {
    pub middle_cm2: f64,
    pub narrowed: Option<Narrowed>,
    pub shut_s: Vec<f64>,
    pub cycle_s: f64,
    pub port_cm2: f64,
    pub folds_cm2: f64,
    pub folds_shut_s: f64,
    pub over_cm_h2o: f64,
    pub under_cm_h2o: f64,
    pub thinnest_cm_h2o: f64,
    pub swing: [[f64; TRIPLE]; PAIR],
    pub voiced: [f64; TRIPLE],
    pub swings_s: f64,
    pub stands_s: f64,
    pub levels_db: Option<Course>,
    pub release_s: Option<f64>,
    #[serde(default)]
    pub hiss: Option<Hissed>,
    #[serde(default)]
    pub parts_cm2: Option<f64>,
    #[serde(default)]
    pub opens_cm2_s: Option<f64>,
    pub resonances_hz: Option<[f64; TRIPLE]>,
}

/// What is heard of a whole sound, read once for all of its `sounds`.
struct Heard {
    resonances: Vec<Resonances>,
    voicing: Vec<[f64; TRIPLE]>,
    courses: Vec<Option<Course>>,
    breaks: Vec<Option<Break>>,
}

impl Heard {
    fn of(sound: &[f64], sounds: &[Segment]) -> Result<Heard, String> {
        let hz = f64::from(AUDIO_SAMPLING_RATE_HZ);
        Ok(Heard { resonances: measures::formants(sound, hz, sounds)?, voicing: measures::voicing(sound, hz, sounds)?, courses: measures::courses(sound, hz, sounds)?, breaks: measures::breaks(sound, hz, sounds)? })
    }
}

/**
    Where a mouth is narrowed for a sound, against the vowels beside it: how far from the lips the slice of its tract is that
    is narrowed the most, out of how long the tract is (cm), how wide that slice stands (cm2), and what share of its width in
    those vowels that is. */
#[derive(Clone, Copy, Debug, Deserialize, PartialEq, Serialize)]
pub struct Narrowed {
    pub from_lips_cm: f64,
    pub of_cm: f64,
    pub area_cm2: f64,
    pub share: f64,
}

impl Narrowed {
    /// By the tract as it stands about the middle of the sound `k` of a performed saying's `sounds` and of those beside it.
    fn over(tract: &mut VocalTract, frames: &[(Vec<f64>, Vec<f64>)], sounds: &[Segment], k: usize) -> Option<Narrowed> {
        let mut at = |s: &Segment| -> Vec<(f64, f64)> {
            let frame = (HALF * (s.begin_s + s.end_s) * f64::from(AUDIO_SAMPLING_RATE_HZ) / NUM_CHUNK_SAMPLES as f64) as usize;
            tract.calculate(&frames[frame.min(frames.len() - 1)].0);
            tract.tube_section.iter().map(|t| (t.area.max(MIN_AREA_CM2), t.length)).collect()
        };
        let beside = |j: Option<usize>| j.and_then(|j| sounds.get(j)).filter(|s| !s.phone.is_empty());
        let (before, after) = (at(beside(k.checked_sub(1))?), at(beside(Some(k + 1))?));
        let own = at(&sounds[k]);
        let share = |i: usize| own[i].0 / (before[i].0 * after[i].0).sqrt();
        let most = (0..own.len()).min_by(|a, b| share(*a).total_cmp(&share(*b)))?;
        let length = |some: &[(f64, f64)]| some.iter().map(|(_, length)| length).sum::<f64>();
        Some(Narrowed { from_lips_cm: length(&own[most + 1..]) + HALF * own[most].1, of_cm: length(&own), area_cm2: own[most].0, share: share(most) })
    }
}

/// What a letter came to: the phones it was read as, `nearest` where they are none of its own; when it was said on its sound's own line (s); what was warned of; and what the mouth did. Or why it was not said.
#[derive(Clone, Debug, Deserialize, Serialize)]
pub struct Said {
    pub ipa: String,
    pub written: String,
    pub phones: Vec<String>,
    pub nearest: bool,
    pub span_s: [f64; PAIR],
    pub warnings: Vec<String>,
    pub refused: Option<String>,
    pub did: Option<Did>,
}

/// Which phones of the voice a letter is, and whether they are only the nearest it has; none where it is not read at all.
pub fn read_as(ipa: &str) -> Option<(Vec<&'static str>, bool)> {
    phones_in(ipa, "")
}

/// The runs of `shut` steps, each from its first to past its last.
fn spells(shut: impl Iterator<Item = bool>) -> Vec<Range<usize>> {
    let mut out: Vec<Range<usize>> = Vec::new();
    for (at, _) in shut.enumerate().filter(|(_, is)| *is) {
        match out.last_mut() {
            Some(last) if last.end == at => last.end = at + 1,
            _ => out.push(at..at + 1),
        }
    }
    out
}

impl Did {
    /// What was done over the sound `k` of `sounds`, on their own time, by the record of the breath and its jets, `rate` of it a second, by what is heard of the whole sound, and by its folds' swings beside what was laid for them.
    fn over(sounds: &[Segment], k: usize, (breath, jets, rate): (&[Breath], &[JetSources], f64), heard: &Heard, folds: (f64, f64), narrowed: Option<Narrowed>, hz: f64) -> Did {
        let middle = |s: &Segment| HALF * (s.begin_s + s.end_s);
        let at = |s: f64| ((s * rate).max(0.0) as usize).min(breath.len());
        let own = &sounds[k];
        let quarter = QUARTER * (own.end_s - own.begin_s);
        let inside = at(own.begin_s + quarter)..at(own.end_s - quarter);
        let about = &breath[inside.clone()];
        let beside = |j: Option<usize>, edge: f64| j.and_then(|j| sounds.get(j)).filter(|s| s.part == Part::Nucleus).map_or(edge, middle);
        let wide = &breath[at(beside(k.checked_sub(1), own.begin_s))..at(beside(Some(k + 1), own.end_s))];
        let whole = at(own.begin_s)..at(own.end_s);
        let let_go = breath[whole.clone()].iter().rposition(|b| b.least <= MIN_AREA_CM2).filter(|_| !segments::is_fricative(&own.phone)).map(|last| whole.start + last + 1);
        let shut = spells(wide.iter().map(|b| b.least <= MIN_AREA_CM2));
        let longest = shut.iter().max_by_key(|run| run.len());
        let held = longest.map_or(about, |run| &wide[run.start + run.len() / PAIR..run.end]);
        let over_s = chart().opens_over_s;
        let of = |of: fn(&Breath) -> f64| median(about.iter().map(of).collect());
        let mean = |of: fn(&Breath) -> f64| held.iter().map(of).sum::<f64>() / held.len().max(1) as f64 / DPA_PER_CM_H2O;
        let through_shut = |b: &Breath| MIN_AREA_CM2 * (PAIR as f64 * (b.under - b.over).abs() / AMBIENT_DENSITY_CGS).sqrt();
        let folds_shut = spells(wide.iter().map(|b| b.flow <= through_shut(b)));
        let next = sounds.get(k + 1).filter(|s| s.part == Part::Consonant).map(|next| {
            let stands = at(next.begin_s)..at(middle(next));
            let last_shut = breath[stands.clone()].iter().rposition(|b| b.least <= MIN_AREA_CM2).map(|last| stands.start + last);
            at(middle(own))..last_shut.unwrap_or(stands.end)
        });
        Did {
            middle_cm2: of(|b| b.least),
            narrowed,
            shut_s: shut.iter().map(|run| run.len() as f64 / rate).collect(),
            cycle_s: 1.0 / hz,
            port_cm2: of(|b| b.port),
            folds_cm2: of(|b| b.gap),
            folds_shut_s: folds_shut.iter().map(Range::len).max().unwrap_or_default() as f64 / rate,
            over_cm_h2o: mean(|b| b.over),
            under_cm_h2o: mean(|b| b.under),
            thinnest_cm_h2o: mean(|b| b.thinnest),
            swing: swings::in_thirds(&swings::swings(breath, rate, |_| hz), sounds, k),
            voiced: heard.voicing[k],
            swings_s: folds.0,
            stands_s: folds.1,
            levels_db: heard.courses[k],
            release_s: heard.breaks[k].as_ref().and_then(|b| b.release_s),
            hiss: Hissed::over(jets.get(let_go.map_or(inside, |from| from..whole.end)).unwrap_or_default()),
            parts_cm2: next.and_then(|until| breath.get(until)).map(|between| between.iter().map(|b| b.least).fold(0.0, f64::max)),
            opens_cm2_s: longest.and_then(|run| wide.get(run.end + (over_s * rate) as usize)).map(|then| then.least / over_s),
            resonances_hz: heard.resonances[k][1].map(|peaks| peaks.map(|p| p.hz)),
        }
    }
}

/// Which of a saying's sounds are the letter asked: all between the first and the last where its frame has sounds beside it, else all; none where the letter was read together with one of those.
fn asked_among(sounds: &[Segment], framed: bool) -> Option<Range<usize>> {
    let said: Vec<usize> = (0..sounds.len()).filter(|&k| !sounds[k].phone.is_empty()).collect();
    match (framed, said.as_slice()) {
        (true, [_, first, .., last]) => Some(*first..*last),
        (false, [first, .., last]) => Some(*first..last + 1),
        (false, [only]) => Some(*only..only + 1),
        _ => None,
    }
}

/// A performed utterance as it sounded: its mouth's frames, and the engine's own record of its breath and its jets, `rate` of it a second, and of its folds' swings.
struct Sounded<'a> {
    one: &'a Performed,
    frames: Vec<(Vec<f64>, Vec<f64>)>,
    sound: Vec<f64>,
    breath: Vec<Breath>,
    jets: Vec<JetSources>,
    rate: f64,
    swung: Vec<Swung>,
}

impl<'a> Sounded<'a> {
    fn of(voice: &Voice, reading: &Reading, one: &'a Performed, tract: &VocalTract) -> Result<Sounded<'a>, String> {
        let (sound, mut synth) = voice.sound_performed(tract, reading, one, Trace::breath().with_sources(), None);
        let (breath, jets) = synth.passive.as_mut().map(|passive| (passive.trace.take_breath(), passive.trace.take_sources().unwrap_or_default())).unwrap_or_default();
        if breath.is_empty() {
            return Err("the chart is read off the passive core's record of the breath: acoustics=vocalwind is asked for".into());
        }
        let rate = f64::from(AUDIO_SAMPLING_RATE_HZ) * voice.steps() as f64;
        let swung = one.swung(&breath, rate)?;
        Ok(Sounded { one, frames: one.score.frames_of(&one.curves), sound, breath, jets, rate, swung })
    }

    /// What the mouth and its air did over each of `runs` of its sounds, in their order, each run taken for one sound.
    fn did(&self, tract: &mut VocalTract, runs: &[Range<usize>]) -> Result<Vec<(Segment, Did)>, String> {
        let (all, mut sounds, mut at, mut from) = (&self.one.sounds, Vec::new(), Vec::new(), 0);
        for run in runs {
            sounds.extend_from_slice(&all[from..run.start]);
            at.push(sounds.len());
            sounds.push(Segment { end_s: all[run.end - 1].end_s, ..all[run.start].clone() });
            from = run.end;
        }
        sounds.extend_from_slice(&all[from..]);
        let heard = Heard::of(&self.sound, &sounds)?;
        let pitch = &self.one.curves.glottis[FREQUENCY];
        let mut one = |run: &Range<usize>, k: usize| {
            let own = sounds[k].clone();
            let folds = self.swung[run.clone()].iter().fold((0.0, 0.0), |(swings, stands), x| (swings + x.swings_s, stands + x.stands_s));
            let hz = pitch[((HALF * (own.begin_s + own.end_s) * CURVE_SAMPLING_RATE as f64) as usize).min(pitch.len() - 1)];
            let narrowed = Narrowed::over(tract, &self.frames, &sounds, k);
            let did = Did::over(&sounds, k, (&self.breath, &self.jets, self.rate), &heard, folds, narrowed, hz);
            (own, did)
        };
        Ok(runs.iter().zip(at).map(|(run, k)| one(run, k)).collect())
    }
}

/// A consonant of something said: when, what the mouth did over it, and what of that is not as its letter asks.
pub struct Told {
    pub sound: Segment,
    pub did: Did,
    pub astray: Vec<map::Astray>,
}

/**
    Every consonant of a document as `voice` says it, each judged by what its letter asks, as the chart's sayings are (`map::astray`): in running
    speech a sound may be shortened, drawn to its neighbour's place or never let go, and is still made as its kind is made. */
pub fn consonants(voice: &Voice, settings: &Settings, tail_s: f64, document: &str) -> Result<Vec<Told>, String> {
    let mut reading = ssml::read(document, settings)?;
    if let Some(manner) = &settings.manner {
        reading.retime(manner);
    }
    let mut tract = voice.speaker.tract.clone();
    let mut told = Vec::new();
    for one in voice.perform(&mut reading, settings, &mut tract, tail_s)? {
        let letters: Vec<Option<&Letter>> = one.sounds.iter().map(|s| chart().letter_of(&s.phone)).collect();
        let runs: Vec<Range<usize>> = letters.iter().enumerate().filter(|(_, letter)| letter.is_some()).map(|(k, _)| k..k + 1).collect();
        let did = Sounded::of(voice, &reading, &one, &tract)?.did(&mut tract, &runs)?;
        told.extend(letters.iter().flatten().zip(did).map(|(letter, (sound, did))| Told { astray: map::astray_from(letter, &did), sound, did }));
    }
    Ok(told)
}

/// A saying asked of `voice` in a language, sounded, and written to `file` (32-bit floats from its score's start): what it came to.
fn say(voice: &Voice, settings: &Settings, tail_s: f64, language: &str, asked: &Asked, file: &Path) -> Result<Said, String> {
    let (phones, nearest) = read_as(&asked.ipa).map_or((Vec::new(), true), |(p, nearest)| (p.iter().map(|p| p.to_string()).collect(), nearest));
    let written = asked.written();
    let refused = |why: String| Said { ipa: asked.ipa.clone(), written: written.clone(), phones: phones.clone(), nearest, span_s: [0.0; PAIR], warnings: Vec::new(), refused: Some(why), did: None };
    let document = format!("<speak xml:lang=\"{language}\"><phoneme alphabet=\"ipa\" ph=\"{written}\">ah</phoneme></speak>");
    let mut reading = match ssml::read(&document, settings) {
        Ok(reading) => reading,
        Err(why) => return Ok(refused(why)),
    };
    if let Some(manner) = &settings.manner {
        reading.retime(manner);
    }
    let mut tract = voice.speaker.tract.clone();
    let performed = voice.perform(&mut reading, settings, &mut tract, tail_s)?;
    let [one]: [Performed; 1] = performed.try_into().map_err(|all: Vec<Performed>| format!("{written}: {} utterances", all.len()))?;
    let Some(range) = asked_among(&one.sounds, asked.framed()) else {
        return Ok(refused(format!("read together with what is beside it: {}", one.sounds.iter().map(|s| s.phone.as_str()).collect::<Vec<_>>().join(" "))));
    };
    let sounded = Sounded::of(voice, &reading, &one, &tract)?;
    let Some((own, did)) = sounded.did(&mut tract, &[range])?.pop() else { return Ok(refused("nothing was said".into())) };
    std::fs::write(file, sounded.sound.iter().flat_map(|x| (*x as f32).to_le_bytes()).collect::<Vec<u8>>()).map_err(|e| format!("{}: {e}", file.display()))?;
    Ok(Said { ipa: asked.ipa.clone(), written, phones, nearest, span_s: [own.begin_s, own.end_s], warnings: reading.warnings.clone(), refused: None, did: Some(did) })
}

/// The sound kept of the chart's saying `at` in `folder`.
fn sound_of(folder: &Path, at: usize) -> std::path::PathBuf {
    folder.join(format!("{PIECE}-{at}.f32"))
}

/// The whole chart, or those of its sayings `only` names, said by a voice with its own mouth's shapes and in a language's times, each kept with its sound in the work's folder; a letter the chart has voiced is voiced throughout, however much of it the language's speakers let go.
pub fn said(voice: &Voice, settings: &Settings, tail_s: f64, language: &str, work: &Work, only: &dyn Fn(&Asked) -> bool) -> Result<Vec<Said>, String> {
    let folder = work.kept.as_ref().ok_or("kept= names the folder its sounds are kept in")?;
    let asked: Vec<(usize, (usize, Asked))> = chart().asked().into_iter().enumerate().filter(|(_, a)| only(a)).map(|(at, a)| (at, (at, a))).collect();
    let voiced = Settings { manner: Some(Manner { voicing: 1.0, ..settings.manner.clone().unwrap_or_default() }), ..settings.clone() };
    let own = voice.of_no_language();
    work.some(PIECE, &asked, |(at, a)| say(&own, &voiced, tail_s, language, a, &sound_of(folder, *at)))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_chart_is_whole_and_every_manner_says_what_it_asks() {
        let chart = chart();
        let consonants: Vec<&Letter> = chart.letters.iter().filter(|l| l.class == Class::Consonant).collect();
        assert!(consonants.iter().all(|l| chart.asks(l).is_some() && l.voiced.is_some() && l.place.is_some()), "{:?}", consonants.iter().filter(|l| chart.asks(l).is_none()).map(|l| (&l.ipa, &l.manner)).collect::<Vec<_>>());
        assert!(chart.letters.iter().filter(|l| l.class == Class::Vowel).all(|l| l.height.is_some() && l.backness.is_some() && l.rounded.is_some()));
        let mut letters: Vec<&str> = chart.letters.iter().map(|l| l.ipa.as_str()).collect();
        letters.sort_unstable();
        letters.dedup();
        assert_eq!(letters.len(), chart.letters.len(), "a letter twice");
        assert!(chart.asked().iter().all(|a| a.written().contains(&a.ipa) && !a.written().contains(HERE)));
        assert!(chart.asked().iter().filter(|a| a.means.is_some()).all(Asked::framed));
    }

    /** Each hiss a voice has a shape of is made where and how its own place makes it, beside every vowel, in every voice as the maker leaves
        it for American English (blend.rs): "th" forced through between the tongue and the teeth, "s" thrown at them from behind, "f" let
        through between the lip and them. */
    #[test]
    fn every_hiss_keeps_its_own_way_of_making_its_noise() {
        const ENGLISH: [&str; 4] = ["f", "θ", "s", "ʃ"];
        let (voices, home) = (crate::blend::Voices::read(&crate::blend::voices_file()).unwrap(), crate::blend::synthesis_home());
        for id in ["JD2", "M01", "W02"] {
            if !Path::new(&voices.file(&home, id).unwrap()).exists() {
                eprintln!("skipped: {id}'s file is not on this machine");
                continue;
            }
            let found = voices.blend_text(&home, &format!("{id}=1")).unwrap();
            let mut tract = VocalTract { mended: true, ..crate::v24::speaker::Speaker::parse(&found).unwrap().tract };
            tract.open_throat();
            made::hold(&mut tract, "en-us");
            made::beside_every_vowel(&mut tract, "en-us");
            hisses::lay_passages(&mut tract).unwrap();
            let held = hisses_held(&tract);
            assert!(held.iter().any(|h| h.letter == "θ") && held.iter().any(|h| h.letter == "s"));
            let lost: Vec<&Held> = held.iter().filter(|h| !h.its_own).collect();
            assert!(lost.is_empty(), "{id}: {lost:#?}");
            let hardly: Vec<&Held> = held.iter().filter(|h| ENGLISH.contains(&h.letter) && h.over_others_db < inventory().hisses.alone.over_others_db).collect();
            assert!(hardly.is_empty(), "{id}, hardly heard over the rest of its breath: {hardly:#?}");
        }
    }

    #[test]
    fn a_passages_shuttings_are_told_one_by_one() {
        let shut = [false, true, true, false, true, false, false, true, true, true];
        assert_eq!(spells(shut.into_iter()), [1..3, 4..5, 7..10]);
        assert!(spells([false, false].into_iter()).is_empty());
    }

    #[test]
    fn a_letter_read_with_its_neighbour_is_not_taken_for_itself() {
        let sounds = |names: &[&str]| -> Vec<Segment> { names.iter().enumerate().map(|(k, n)| Segment::of(n, 0, k as f64, k as f64 + 1.0)).collect() };
        assert_eq!(asked_among(&sounds(&["a", "t", "h", "a", ""]), true), Some(1..3));
        assert_eq!(asked_among(&sounds(&["a:6", "a"]), true), None);
        assert_eq!(asked_among(&sounds(&["", "a"]), false), Some(1..2));
    }
}
