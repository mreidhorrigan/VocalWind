/*!
    The IPA's sounds a speaker's file has no shape of, made from those it has (languages/phones.json `made`;
    research/VOCALWIND_LANGUAGES.md, "The IPA's chart").

    A speaker's MRI gives its places: where its own lips, its tongue's tip and its tongue's body come to. What the other
    sounds of a place differ in is how near they come and what the tongue's sides do there. So a shape's name is its
    place's and its degree's, `tb-velar-closure`, and it is made from the speaker's own of its place, in each context: the
    one parameter that brings its articulator there is moved until it just touches, its sides sealed, and from there as its
    degree has it -- on, as far as the speaker's own closures are pressed; or held there, a hiss's channel kept open along
    it; or back, to an approximant's passage; or on, with its sides let down. A place the speaker has no shape of is
    reached by a second parameter, until the touching lies where it was measured, or where the body's own anatomy has it;
    and one between two others, as a mark on a letter puts it (marks.rs), from the shapes of both.

    The tongue's body closes the mouth as it rises, and the throat behind it as it goes back: a closing by the one is
    looked for in the mouth, behind the tongue's tip, by the other in the throat; and a sound made in the mouth by the
    tongue's body leaves both the throat and the tip open. A click's front closure is made with its back one there: a tip
    that shuts under a low tongue may not under a raised one; and that back one is pressed no less than holds the breath. */
use crate::coils;
use crate::gestural::consonant_in_context;
use crate::varieties::found;
use crate::hisses;
use crate::inventory::{self, inventory, language_file, phone, Along, Degree, Landmark, MadePlace, Spot};
use crate::leans::upright;
use crate::marks::{self, Moves};
use crate::pieces::{several, shared};
use crate::rules::rules24;
use crate::segments::{is_lateral, said_of, said_shape, vowel_shape_on};
use crate::still::Still;
use crate::v24::gestural::{held_beside, of_the_body, TONGUE};
use crate::v24::tract::{TractTube, VocalTract, LD, NUM_PARAMS, TBY, TCY, TRX, TS2, TS3, TTY};
use crate::v24::tube::{Articulator, NUM_PHARYNX_SECTIONS};
use serde::Deserialize;
use std::collections::{BTreeMap, BTreeSet};
use std::sync::OnceLock;
use musebots_registry::arithmetic::TWO;
use musebots_registry::units::DB_AMPLITUDE;

/// The contexts a speaker's consonants have their shapes in, each a vowel's.
pub const CONTEXTS: [&str; 3] = ["a", "i", "u"];
/// The parameters an articulator closes by as they fall, where the others close as they rise: the lips' opening, and the tongue's body toward the pharynx's wall.
const CLOSE_FALLING: [&str; 2] = [LIPS_BY, ROOT_BY];
/// The parameter of the lips' opening, and of the tongue's tip's height: the lower lip's constriction, and the tip's; every other parameter's is the tongue's.
const LIPS_BY: &str = "LD";
const TIP_BY: &str = "TTY";
const BODY_BY: &str = "TCY";
const ROOT_BY: &str = "TCX";
/// What the name of a shape that shuts the mouth ends with.
const CLOSURE: &str = "closure";
/// What the name of a place ends with where the tongue's back is shut behind it.
const CLICKED: &str = "-click";
/// The parameter the tongue's tip goes along the palate by; and the one the lips go forward by.
const TIP_ALONG: &str = "TTX";
const LIPS_ALONG: &str = "LP";
/// What the name of a place says of the teeth: the tongue's tip, or the lower lip, on them.
const ON_TEETH: &str = "dental";
/// The tongue's sides that a constriction leans on, the tip's by itself, the body's with the blade's before it.
const TIP_SIDES: &[usize] = &[TS3];
const BODY_SIDES: &[usize] = &[TS2, TS3];
/// The step a parameter is moved by until its articulator touches, or lets go, of its range; the coarser one along the tract; and how often either is then halved.
const SOUGHT_BY: f64 = 0.02;
const ALONG_BY: f64 = 0.04;
pub(crate) const HALVINGS: usize = 10;
/// An area no wider than this is a closure (cm2).
const TOUCHED_CM2: f64 = 1e-3;
/// The vowel whose context another gives way toward where an articulator cannot come to its place in that one, and the steps it does so by.
const GIVES_WAY_TO: &str = "a";
const GIVES_WAY_BY: f64 = 0.125;
/// How near its place a touching comes, a share of the tract's length.
const PLACED_WITHIN: f64 = 0.025;
/// A constriction is as long as its area is within this of its least (cm2).
const CONSTRICTED_CM2: f64 = 0.05;
/// A tongue's side sealed, one braced to keep a hiss's channel, one raised all the way, and one let down.
const SEALED: f64 = 0.0;
const BRACED: f64 = 0.5;
const RAISED: f64 = 1.0;
pub(crate) const LOWERED: f64 = -1.0;

pub type Shape = [f64; NUM_PARAMS];

/// How near a shape's articulator comes, as its name ends.
const DEGREES: [(&str, Degree); 9] = [
    ("lateral-fricative", Degree::LateralHiss),
    (CLOSURE, Degree::Closure),
    ("strike", Degree::Struck),
    ("fricative", Degree::Hiss),
    ("glide", Degree::Glide),
    ("approximant", Degree::Open),
    ("apart", Degree::Apart),
    ("lateral", Degree::Lateral),
    ("leak", Degree::Leak),
];

/// How one shape is made: from the speaker's of its place, or of two and so far between them, begun with these of the tract's parameters moved so far, the tongue's back held as in another (`over`), closed by its place's parameter as near as its degree is.
#[derive(Clone, Debug)]
pub struct MadeShape {
    pub place: MadePlace,
    pub toward: Option<(String, f64)>,
    pub moved: BTreeMap<String, f64>,
    pub over: Option<&'static str>,
    pub degree: Degree,
}

/// A consonant's shape's name parted: its place, and what its degree is called.
pub fn parted(shape: &str) -> Option<(&str, &str)> {
    DEGREES.iter().find_map(|(ends, _)| Some((shape.strip_suffix(ends)?.strip_suffix('-')?, *ends)))
}

/// Whether a shape is a click's front one, made before a tongue whose back is shut.
pub fn clicked(shape: &str) -> bool {
    parted(shape).is_some_and(|(place, _)| place.ends_with(CLICKED))
}

/// Whether a shape is what a click's front is let go into, by the tongue's sides alone.
pub fn leaks(shape: &str) -> bool {
    clicked(shape) && !shape.ends_with(CLOSURE)
}

/// A shape's name with its place's marks left off: a hiss moved a little is blown as the one it is moved from is.
pub fn plain(shape: &str) -> String {
    fn unmarked(place: &str) -> &str {
        marks::off_place(place).map_or(place, |(on, _)| unmarked(on))
    }
    parted(shape).map_or(shape.to_string(), |(place, degree)| format!("{}-{degree}", unmarked(place)))
}

impl MadeShape {
    /// One closed by a parameter to a degree where it is.
    pub fn closed_by(by: &str, degree: Degree) -> MadeShape {
        MadeShape { place: MadePlace { from: None, by: by.into(), or: None, along: None, before: None, behind: None }, toward: None, moved: BTreeMap::new(), over: None, degree }
    }

    /// How a shape of this name is made: at a place of languages/phones.json `made`, beside one as a mark has it, or at one before a tongue whose back is shut, as a click's is (`CLICKED`).
    pub fn named(name: &str) -> Option<MadeShape> {
        let (place, ends) = parted(name)?;
        let degree = DEGREES.iter().find(|(called, _)| *called == ends)?.1;
        let places = &inventory().made.places;
        if let Some(own) = places.get(place) {
            return Some(MadeShape { place: own.clone(), toward: None, moved: BTreeMap::new(), over: None, degree });
        }
        if let Some(on) = place.strip_suffix(CLICKED) {
            return Some(MadeShape { over: Some(&inventory().made.clicked_over), ..MadeShape::named(&format!("{on}-{ends}"))? });
        }
        let (on, mark) = marks::off_place(place)?;
        MadeShape::named(&format!("{on}-{ends}"))?.beside(mark.moves.as_ref()?)
    }

    /// The same moved by a mark; none where its articulator has no place that way.
    fn beside(mut self, by: &Moves) -> Option<MadeShape> {
        let toward = |to: &Option<String>, share: f64| Some((inventory().made.places.get(to.as_ref()?)?.from.clone()?, share));
        self.toward = match (by.before, by.behind) {
            (Some(share), _) => Some(toward(&self.place.before, share)?),
            (_, Some(share)) => Some(toward(&self.place.behind, share)?),
            _ => self.toward,
        };
        self.place.by = by.by.clone().unwrap_or(self.place.by);
        self.moved.extend(by.moved.clone());
        Some(self)
    }

    /// The speaker's shape it is made from in a vowel's `context`.
    fn begun(&self, tract: &VocalTract, context: &str) -> Result<Shape, String> {
        let own = |from: Option<&String>| {
            let from = from.map_or(context.to_string(), |from| if from.ends_with(')') { from.clone() } else { format!("{from}({context})") });
            tract.shape(&from).ok_or_else(|| format!("the speaker has no {from}"))
        };
        let mut shape = own(self.place.from.as_ref())?;
        if let Some((toward, share)) = &self.toward {
            let there = own(Some(toward))?;
            shape.iter_mut().zip(there).for_each(|(x, there)| *x += share * (there - *x));
        }
        for (name, by) in &self.moved {
            let k = parameter(tract, name)?;
            shape[k] = (shape[k] + by).clamp(tract.param[k].min, tract.param[k].max);
        }
        if let Some(over) = self.over {
            let back = own(Some(&over.to_string()))?;
            (0..NUM_PARAMS).filter(|&k| of_the_body(k)).for_each(|k| shape[k] = back[k]);
        }
        Ok(shape)
    }
}

/// The part of the tract a closing is looked for in: the lower lip's; the tongue's tip's; its body's, in the mouth behind the tip's; all of the tongue's in the mouth; and its body's and its root's, in the throat.
#[derive(Clone, Copy, PartialEq)]
enum Part {
    Lip,
    Tip,
    Body,
    Mouth,
    Throat,
}

/// What closes a made shape: its parameter, which way it closes, and the part of the tract it closes; and whether its walls have met there, and leave what flesh that has does (v24::flesh).
#[derive(Clone, Copy)]
struct Closing {
    by: usize,
    way: f64,
    part: Part,
    met: bool,
}

impl Closing {
    fn of(tract: &VocalTract, name: &str) -> Result<Closing, String> {
        let part = match name {
            LIPS_BY => Part::Lip,
            TIP_BY => Part::Tip,
            BODY_BY => Part::Body,
            ROOT_BY => Part::Throat,
            _ => Part::Mouth,
        };
        Ok(Closing { by: parameter(tract, name)?, way: if CLOSE_FALLING.contains(&name) { -1.0 } else { 1.0 }, part, met: false })
    }

    /// The tongue's sides it leans on.
    fn sides(&self) -> &'static [usize] {
        match self.part {
            Part::Lip => &[],
            Part::Tip => TIP_SIDES,
            Part::Body | Part::Mouth | Part::Throat => BODY_SIDES,
        }
    }

    fn least(&self, tube: &TractTube) -> f64 {
        if !self.met {
            return self.part.least(tube);
        }
        let mut met = tube.clone();
        met.area_cm2.iter_mut().zip(&tube.clings_cm2).for_each(|(open, clings)| *open -= clings);
        self.part.least(&met)
    }

    /// Open against the closing direction, keeping the same contact assumption throughout the search.
    fn opened(self, on: &mut VocalTract, mut shape: Shape, open_cm2: f64) -> Shape {
        let mut open = |on: &mut VocalTract, shape: &Shape| Some(self.least(&tube(on, shape)) >= open_cm2);
        if open(on, &shape) == Some(false) {
            shape[self.by] = sought(on, &shape, self.by, -self.way * SOUGHT_BY, false, &mut open).unwrap_or(shape[self.by]);
        }
        shape
    }

    /// How far on past touching it holds the breath, signed as it closes: where its articulator's closure is measured to part (languages/phones.json `releases`).
    fn holds(&self) -> f64 {
        let by = match self.part {
            Part::Lip => inventory::Articulator::Lips,
            Part::Tip => inventory::Articulator::TongueTip,
            Part::Body | Part::Mouth | Part::Throat => inventory::Articulator::TongueBody,
        };
        self.way * inventory().releases.movements.get(&by).map_or(0.0, |own| own.pressed_cm)
    }

    /// How far from the lips' end its closure begins, or the middle of its narrowest passage lies, a share of the tract's length: a tongue's body's as far into the throat as it goes on there.
    fn from_lips(&self, tube: &TractTube, degree: Degree) -> f64 {
        let whole: f64 = tube.length_cm.iter().sum();
        let least = self.least(tube);
        let within = least + if degree == Degree::Closure { TOUCHED_CM2 } else { CONSTRICTED_CM2 };
        let throat = if self.part == Part::Body { Part::Throat.bounded(tube) } else { Vec::new() };
        let on = throat.iter().rposition(|s| s.2 > within).map_or(0, |k| k + 1);
        let narrow: Vec<_> = throat[on..].iter().copied().chain(self.part.bounded(tube)).filter(|s| s.2 <= within).collect();
        let (from, to) = (narrow.first().map_or(0.0, |s| s.0), narrow.last().map_or(0.0, |s| s.1));
        (whole - if degree == Degree::Closure { to } else { (from + to) / 2.0 }) / whole
    }
}

impl Part {
    /// Where it bounds a tube, from the glottis (cm), and how wide it leaves it there (cm2): the tongue's tip, its last 2.2 cm.
    fn bounded(self, tube: &TractTube) -> Vec<(f64, f64, f64)> {
        let mut end = 0.0;
        let mut some: Vec<(f64, f64, f64)> = Vec::new();
        for (i, ((area, length), by)) in tube.area_cm2.iter().zip(&tube.length_cm).zip(&tube.articulator).enumerate() {
            let from = end;
            end += length;
            let its = match self {
                Part::Lip => *by == Articulator::LowerLip,
                Part::Tip => *by == Articulator::Tongue,
                Part::Body | Part::Mouth => *by == Articulator::Tongue && i >= NUM_PHARYNX_SECTIONS,
                Part::Throat => *by == Articulator::Tongue && i < NUM_PHARYNX_SECTIONS,
            };
            if its {
                some.push((from, end, *area));
            }
        }
        if matches!(self, Part::Tip | Part::Body) {
            let tip = some.last().map_or(0.0, |s| s.1) - rules24().closing.tongue_tip_region_cm;
            some.retain(|(from, to, _)| ((from + to) / 2.0 > tip) == (self == Part::Tip));
        }
        some
    }

    /// The narrowest it leaves a tube (cm2).
    fn least(self, tube: &TractTube) -> f64 {
        self.bounded(tube).iter().map(|s| s.2).fold(f64::INFINITY, f64::min)
    }

    /// A shape with this part no narrower than `open_cm2`: moved by `by`, up or down its range (`way`), until it is, where it can be.
    fn opened(self, on: &mut VocalTract, shape: Shape, by: usize, way: f64, open_cm2: f64) -> Shape {
        Closing { part: self, by, way: -way, met: false }.opened(on, shape, open_cm2)
    }
}

impl Spot {
    /// How far from the lips' end it is on a tract as it stands, a share of its length: the uvula hangs before the nose's port, by its own width.
    fn from_lips(self, on: &VocalTract, tube: &TractTube) -> f64 {
        let whole: f64 = tube.length_cm.iter().sum();
        let port = || whole - tube.length_cm[..NUM_PHARYNX_SECTIONS].iter().sum::<f64>();
        match self {
            Spot::Share(share) => share,
            Spot::Of(Landmark::Uvula) => (port() - on.anatomy.uvula_width_cm) / whole,
        }
    }
}

/// One speaker's consonant held: which sound, by whom it was measured, how far along the tract from the lips' end it is made, and how long the tract is (cm).
#[derive(Clone, Debug, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Place {
    pub sound: String,
    pub source: String,
    pub from_lips_cm: f64,
    pub tract_cm: f64,
}

/// Where a language's speakers hold a shape of the tongue's tip's (languages/consonant-places.json), and whether it is a closure or a hiss; `between_teeth`, whether each of them holds the tip there, under the upper incisors.
#[derive(Clone, Debug, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Held {
    pub degree: Degree,
    #[serde(default)]
    pub between_teeth: bool,
    pub measured: Vec<Place>,
}

impl Held {
    /// Where a speaker who holds it at `own`, a share of the tract's length from its lips' end, holds it in this language: there, where its speakers were measured on either side of it, else as the nearest of them does.
    pub fn share(&self, own: f64) -> f64 {
        let shares = || self.measured.iter().map(|p| p.from_lips_cm / p.tract_cm);
        own.clamp(shares().fold(f64::INFINITY, f64::min), shares().fold(0.0, f64::max))
    }
}

/// A shape of the lips' that shuts, let off until they stand `cm2` apart.
pub(crate) fn lips_let_off(on: &mut VocalTract, shape: Shape, cm2: f64, met: bool) -> Shape {
    Closing { by: LD, way: -1., part: Part::Lip, met }.opened(on, shape, cm2)
}

/// Every variety's shapes measured held (languages/consonant-places.json), by name.
fn places() -> &'static BTreeMap<String, BTreeMap<String, Held>> {
    #[derive(Deserialize)]
    #[serde(deny_unknown_fields)]
    struct File {
        #[allow(dead_code)]
        about: String,
        languages: BTreeMap<String, BTreeMap<String, Held>>,
    }
    static ALL: OnceLock<BTreeMap<String, BTreeMap<String, Held>>> = OnceLock::new();
    ALL.get_or_init(|| {
        let text = language_file("consonant-places.json", include_str!("../languages/consonant-places.json"));
        let file: File = serde_json::from_str(&text).unwrap_or_else(|e| panic!("languages/consonant-places.json: {e}"));
        file.languages
    })
}

/// The shapes a language's speakers were measured holding, by name; none for a language nobody was.
pub fn held(language: &str) -> Option<&'static BTreeMap<String, Held>> {
    found(places(), language)
}

/// The variety whose speakers `held` gives for a tag.
pub fn variety(tag: &str) -> Option<&'static str> {
    crate::varieties::whose(places(), tag)
}

/// The parameter `by` moved `way` from where it stands until `there` holds, or no longer does where it did: the last place on the far side; none where its range ends first.
fn sought(on: &mut VocalTract, shape: &Shape, by: usize, step: f64, first: bool, mut there: impl FnMut(&mut VocalTract, &Shape) -> Option<bool>) -> Option<f64> {
    let (least, most) = (on.param[by].min, on.param[by].max);
    let mut shape = *shape;
    let step = step * (most - least);
    loop {
        let (from, to) = (shape[by], shape[by] + step);
        if !(least..=most).contains(&to) {
            return None;
        }
        shape[by] = to;
        if there(on, &shape)? != first {
            let (mut near, mut far) = (from, to);
            for _ in 0..HALVINGS {
                shape[by] = near + (far - near) / 2.0;
                *(if there(on, &shape)? == first { &mut near } else { &mut far }) = shape[by];
            }
            return Some(far);
        }
    }
}

fn tube(on: &mut VocalTract, shape: &Shape) -> TractTube {
    on.calculate(shape);
    on.tube()
}

/// Where a closing's parameter narrows its passage to `cm2`, sought from where it is: closing where it is wider, opening where it is not.
fn narrowed(on: &mut VocalTract, shape: &Shape, closing: Closing, cm2: f64) -> Option<f64> {
    let narrow = |on: &mut VocalTract, shape: &Shape| Some(closing.least(&tube(on, shape)) <= cm2);
    let first = narrow(on, shape)?;
    let way = if first { -closing.way } else { closing.way };
    sought(on, shape, closing.by, way * SOUGHT_BY, first, narrow)
}

/// The parameter of a name.
fn parameter(tract: &VocalTract, name: &str) -> Result<usize, String> {
    tract.param.iter().position(|p| p.name == name).ok_or_else(|| format!("{name}: no parameter of the tract's"))
}

/// A shape touching by its closing, its place taken `along` until it is where that is, or as far that way as it goes, where that is near enough: farther from the lips as the parameter falls. Each touching sought from the last.
fn placed(on: &mut VocalTract, mut shape: Shape, closing: Closing, along: &Along) -> Result<Shape, String> {
    let moved = parameter(on, &along.by)?;
    let mut last = shape[closing.by];
    let mut touching = |on: &mut VocalTract, shape: &Shape| {
        let mut shape = *shape;
        shape[closing.by] = last;
        last = narrowed(on, &shape, closing, TOUCHED_CM2)?;
        shape[closing.by] = last;
        let tube = tube(on, &shape);
        Some((last, closing.from_lips(&tube, Degree::Hiss) - along.at.from_lips(on, &tube)))
    };
    if let Some((at, _)) = touching(on, &shape).filter(|(_, astray_by)| astray_by.abs() <= PLACED_WITHIN) {
        shape[closing.by] = at;
        return Ok(shape);
    }
    let astray = || "its articulator does not close where its place is".to_string();
    let mut behind = |on: &mut VocalTract, shape: &Shape| Some(touching(on, shape).is_none_or(|at| at.1 > 0.0));
    let way = if behind(on, &shape) == Some(true) { 1.0 } else { -1.0 };
    let (least, most) = (on.param[moved].min, on.param[moved].max);
    let first = behind(on, &shape).ok_or_else(astray)?;
    shape[moved] = sought(on, &shape, moved, way * ALONG_BY, first, &mut behind).unwrap_or(if way > 0.0 { most } else { least });
    let mut touches = touching(on, &shape);
    if touches.is_none() {
        shape[moved] -= way * ALONG_BY * (most - least) / TWO.powi(HALVINGS as i32);
        touches = touching(on, &shape);
    }
    let (at, astray_by) = touches.ok_or_else(astray)?;
    shape[closing.by] = at;
    if astray_by.abs() <= PLACED_WITHIN { Ok(shape) } else { Err(format!("{}, but {astray_by:+.3} of the tract farther from the lips", astray())) }
}

/// A shape made in the mouth by the tongue's body, its throat no narrower than an approximant's passage: the tongue's root brought forward until it is, where it can be.
pub fn cleared(on: &mut VocalTract, shape: Shape) -> Shape {
    Part::Throat.opened(on, shape, TRX, 1.0, inventory().made.open_cm2)
}

/// The least of what a shape's own articulator bounds of a tube (cm2), by the shape's name, wherever else the tube is narrower: its lower lip's, its tongue's tip's, or its tongue's body's in the mouth; none for another's.
pub fn own_least(name: &str, tube: &TractTube) -> Option<f64> {
    own_part(name).map(|part| part.least(tube))
}

/// Whether a shape's own articulator, by its name, bounds a tube so far from the glottis (cm): in the throat, where it is the tongue's root.
pub fn at_its_own(name: &str, tube: &TractTube, at_cm: f64) -> bool {
    own_part(name).unwrap_or(Part::Throat).bounded(tube).iter().any(|(from, to, _)| (*from..=*to).contains(&at_cm))
}

/// The part of the tract a shape's own articulator closes, by its name: its lower lip's, its tongue's tip's, or its tongue's body's in the mouth; none for another's.
fn own_part(name: &str) -> Option<Part> {
    Some(match closes_by(name)? {
        LIPS_BY => Part::Lip,
        TIP_BY => Part::Tip,
        _ => Part::Mouth,
    })
}

/// Whether a shape, by its name, is made by the tongue's body in the mouth.
pub fn by_the_body(name: &str) -> bool {
    closes_by(name) == Some(BODY_BY)
}

/// One shape made in one context from the speaker's own `shape`; or one it has, its other parts moved, closed as `how` has it again.
pub fn made(on: &mut VocalTract, how: &MadeShape, mut shape: Shape) -> Result<Shape, String> {
    let settings = &inventory().made;
    let closing = Closing::of(on, &how.place.by)?;
    let lay_sides = |shape: &mut Shape, side: f64| closing.sides().iter().for_each(|s| shape[*s] = side);
    lay_sides(&mut shape, SEALED);
    if how.over.is_some() {
        let back = Closing::of(on, BODY_BY)?;
        let touches = narrowed(on, &shape, back, TOUCHED_CM2).ok_or("its tongue's back does not shut the mouth")?;
        shape[back.by] = shape[back.by].max(touches + back.holds());
    }
    if let Some(along) = &how.place.along {
        shape = placed(on, shape, closing, along)?;
    }
    let met = Closing { met: true, ..closing };
    let mut to = |closing: Closing, cm2: f64| narrowed(on, &shape, closing, cm2).ok_or(format!("its articulator does not come to {cm2} cm2"));
    let (at, side) = match how.degree {
        Degree::Open => (to(closing, settings.open_cm2)?, SEALED),
        Degree::Glide => (to(closing, settings.glide_cm2)?, SEALED),
        Degree::Apart => (to(met, settings.open_cm2)?, SEALED),
        Degree::Hiss if closing.sides().is_empty() => (to(closing, settings.open_cm2)?, SEALED),
        Degree::Hiss => (to(closing, TOUCHED_CM2)?, BRACED),
        Degree::Closure => (to(closing, TOUCHED_CM2)? + closing.way * settings.pressed_cm, SEALED),
        Degree::Struck => (TWO * (to(closing, TOUCHED_CM2)? + closing.holds()) - to(met, settings.open_cm2)?, SEALED),
        Degree::Lateral | Degree::LateralHiss => (to(closing, TOUCHED_CM2)? + closing.way * settings.pressed_cm, LOWERED),
        Degree::Leak => (to(closing, TOUCHED_CM2)? + closing.way * settings.pressed_cm, RAISED),
    };
    shape[closing.by] = at.clamp(on.param[closing.by].min, on.param[closing.by].max);
    lay_sides(&mut shape, side);
    if closing.part == Part::Body {
        shape = Part::Tip.opened(on, shape, TTY, -1.0, inventory().made.open_cm2);
    }
    Ok(if matches!(closing.part, Part::Body | Part::Mouth) { cleared(on, shape) } else { shape })
}

/// One shape made in one context from the speaker's own there, `at(0)`, or, where its articulator cannot come to it so, from the nearest to that on the way to [a]'s, `at(1)`: a tongue raised for an [i] is not curled back as it stands.
fn made_giving_way(on: &mut VocalTract, how: &MadeShape, at: impl Fn(f64) -> Shape) -> Result<Shape, String> {
    let other = how.place.or.as_ref().map(|by| MadeShape { place: MadePlace { by: by.clone(), or: None, ..how.place.clone() }, ..how.clone() });
    let first = made(on, how, at(0.0)).or_else(|why| other.and_then(|other| made(on, &other, at(0.0)).ok()).ok_or(why));
    let ways = (1..=(1.0 / GIVES_WAY_BY) as usize).map(|k| k as f64 * GIVES_WAY_BY);
    first.or_else(|why| ways.map(|way| made(on, how, at(way))).find_map(Result::ok).ok_or(why))
}

/// The parameter that closes a consonant's shape, by its articulator: the lower lip's, the tongue's tip's or its body's.
fn closes_by(shape: &str) -> Option<&'static str> {
    match shape.split('-').next()? {
        "ll" => Some(LIPS_BY),
        "tt" => Some(TIP_BY),
        "tb" => Some(BODY_BY),
        _ => None,
    }
}

/// Whether a shape, by its name, is made on the upper teeth.
pub fn on_teeth(name: &str) -> bool {
    name.split('-').nth(1) == Some(ON_TEETH)
}

/// The parts of the mouth a consonant's shape keeps where they are as it leans: what closes it, laid anew for the others; where along the palate its tongue's tip is, which is its language's (`held`); and how far forward the lips are of a lip's on the teeth, which sent on with a rounded vowel meets the other lip instead.
pub fn keeps(tract: &VocalTract, shape: &str) -> Vec<usize> {
    let by = closes_by(shape);
    let along = by.and_then(|by| match by {
        TIP_BY => Some(TIP_ALONG),
        LIPS_BY if on_teeth(shape) => Some(LIPS_ALONG),
        _ => None,
    });
    by.into_iter().chain(along).filter_map(|name| parameter(tract, name).ok()).collect()
}

/// The parameter that shuts a shape that is a closure; none for another.
fn shuts_by(name: &str) -> Option<&'static str> {
    let own = name.split('(').next().unwrap_or(name);
    closes_by(own).filter(|_| own.ends_with(CLOSURE))
}

/// A speaker's own `shape` as it is; or, for a closure its file leaves open -- one man's lips beside an [u], .04 cm2 --, pressed as a made one is.
pub fn shut(on: &mut VocalTract, name: &str, shape: Shape) -> Result<Shape, String> {
    let Some(by) = shuts_by(name) else { return Ok(shape) };
    let part = Closing::of(on, by)?.part;
    if (if part == Part::Body { Part::Mouth } else { part }).least(&tube(on, &shape)) <= TOUCHED_CM2 {
        return Ok(shape);
    }
    made(on, &MadeShape::closed_by(by, Degree::Closure), shape).map_err(|e| format!("{name}: {e}"))
}

/**
    A consonant's own `shape` in one context, the parts of its mouth it does not keep (`keeps`) moved so far: its closure pressed as
    firmly as it was, its articulator following the rest; its hiss's passage as wide as its flow has it (`hisses::lay_passage`).
    Moved by less than flesh is told apart by, it is moved and no more. */
pub fn leaning(on: &mut VocalTract, name: &str, shape: Shape, by: impl Iterator<Item = (usize, f64)>) -> Result<Shape, String> {
    const TOLD_APART_CM: f64 = 1e-6;
    let (kept, mut leant, mut most) = (keeps(on, name), shape, 0f64);
    for (m, by) in by.filter(|(m, _)| !kept.contains(m)) {
        leant[m] = (shape[m] + by).clamp(on.param[m].min.min(shape[m]), on.param[m].max.max(shape[m]));
        most = most.max((leant[m] - shape[m]).abs());
    }
    if most < TOLD_APART_CM {
        return Ok(leant);
    }
    if name.ends_with(CLOSURE) {
        let closing = Closing::of(on, closes_by(name).ok_or_else(|| format!("{name}: closed by nothing"))?)?;
        let mut touches = |shape: &Shape| narrowed(on, shape, closing, TOUCHED_CM2).ok_or_else(|| format!("{name}: its articulator does not close"));
        leant[closing.by] = shape[closing.by] + touches(&leant)? - touches(&shape)?;
    }
    hisses::lay_passage(on, name, &mut leant)?;
    Ok(leant)
}

/// A shape with the tongue's tip between the teeth: its middle under the front of the upper incisors' edge, and touching it.
fn between_teeth(on: &mut VocalTract, mut shape: Shape) -> Result<Shape, String> {
    on.calculate(&shape);
    let (along, height, edge) = (parameter(on, TIP_ALONG)?, parameter(on, TIP_BY)?, on.upper_edge());
    shape[along] = edge.x.clamp(on.param[along].min, on.param[along].max);
    shape[height] = (edge.y - on.anatomy.tongue_tip_radius_cm).clamp(on.param[height].min, on.param[height].max);
    Ok(shape)
}

/// A speaker's own `shape` of the tongue's tip's made where a language's speakers hold it: between the teeth where they do; else as it is where it lies among them, or the tip taken along the palate until its closure, as pressed, or its hiss lies as the nearest's.
fn held_there(on: &mut VocalTract, held: &Held, mut shape: Shape) -> Result<Shape, String> {
    if held.between_teeth {
        return between_teeth(on, shape);
    }
    let how = MadeShape::closed_by(TIP_BY, held.degree);
    let (closing, along) = (Closing::of(on, TIP_BY)?, parameter(on, TIP_ALONG)?);
    let there = |on: &mut VocalTract, shape: &Shape| {
        let stands = made(on, &how, *shape).ok()?;
        Some((stands, closing.from_lips(&tube(on, &stands), held.degree)))
    };
    let own = there(on, &shape).ok_or("the tongue's tip does not make its own shape")?.1;
    let share = held.share(own);
    if share == own {
        return Ok(shape);
    }
    let astray = || format!("the tongue's tip does not come to {share:.3} of the tract from the lips");
    let mut before = |on: &mut VocalTract, shape: &Shape| Some(there(on, shape)?.1 < share);
    let way = if own < share { -1.0 } else { 1.0 };
    shape[along] = sought(on, &shape, along, way * ALONG_BY, own < share, &mut before).ok_or_else(astray)?;
    there(on, &shape).map(|(stands, _)| stands).ok_or_else(astray)
}

/// One of a tract's own shapes, by its name, held where a language's speakers were measured holding it (`held`); as it is where none were.
pub fn held_in(on: &mut VocalTract, language: &str, name: &str, shape: Shape) -> Result<Shape, String> {
    held(language).and_then(|by_name| by_name.get(name)).map_or(Ok(shape), |held| held_there(on, held, shape))
}

/// Where a language's speakers have the rest of the mouth in its consonants (`coils.rs`), as a body can: how they have it beside any sound, the body's own middle place, and the room its vowels leave.
struct Rest {
    measured: &'static coils::Measured,
    middle: coils::Held,
    room: coils::Room,
}

impl Rest {
    /// A tract's, by its own shapes as they are; none for a language whose speakers were not tracked.
    fn of(tract: &mut VocalTract, language: &str) -> Option<Rest> {
        let measured = coils::of(language)?;
        let own = tract.shapes.clone();
        let named: Vec<(&str, Shape)> = own.iter().map(|(name, shape)| (name.as_str(), *shape)).collect();
        let spoken: Vec<Shape> = named.iter().filter(|(name, _)| crate::blend::vowel_place(name).is_some()).map(|(_, shape)| *shape).collect();
        Some(Rest { measured, middle: measured.middle(tract, &named)?, room: coils::Room::among(tract, &spoken) })
    }
}

/**
    A consonant's own `shape` beside a context's vowel with the rest of the mouth where a language's speakers have it there (coils.rs `beside`), what makes it made again; a hiss's tongue as far down from
    there, or from where it is where nobody was tracked, as leaves its own noise the one heard (`hisses::alone`), and the root of one its body makes as far forward, off the throat's wall. */
fn settled(on: &mut VocalTract, still: &mut Still, rest: Option<&Rest>, (name, context): (&str, &str), shape: Shape) -> Result<Shape, String> {
    let (kept, vowel) = (keeps(on, name), on.shape(context));
    let there = rest.zip(vowel).and_then(|(rest, vowel)| rest.measured.beside(on, &rest.middle, (name, &kept), &vowel, &shape, &rest.room)).unwrap_or(shape);
    let put = |on: &mut VocalTract, down_cm: f64| {
        let by = |m: usize| match m {
            TTY | TBY | TCY => -down_cm,
            TRX if by_the_body(name) => down_cm,
            _ => 0.0,
        };
        leaning(on, name, shape, (0..NUM_PARAMS).map(|m| (m, there[m] - shape[m] + by(m))))
    };
    hisses::alone(on, still, name, put)
}

/// A tract's own shapes of consonants, in every context, held where a language's speakers were measured holding them: what makes each (`held`), then the rest of the mouth (`settled`); those it could not, and why, left the speaker's. Held on the tract's own anatomy (`hisses::own_anatomy`).
pub fn hold(tract: &mut VocalTract, language: &str) -> Vec<String> {
    hisses::own_anatomy(tract);
    let (contacts, rest) = (held(language), Rest::of(tract, language));
    let own = tract.shapes.clone();
    let shapes: Vec<(usize, &str, &str)> = own.iter().enumerate().filter_map(|(at, (name, _))| Some((at, name.strip_suffix(')')?.split_once('(')?))).map(|(at, (name, context))| (at, name, context))
        .filter(|(_, name, context)| CONTEXTS.contains(context) && (contacts.is_some_and(|all| all.contains_key(*name)) || rest.as_ref().is_some_and(|rest| rest.measured.goes.contains_key(*name)))).collect();
    let each = shared(several(shapes.len()), &shapes, || (tract.clone(), Still::new(tract, &[])), |(on, still), &(at, name, context)| {
        let shape = contacts.and_then(|all| all.get(name)).map_or(Ok(own[at].1), |held| held_there(on, held, own[at].1));
        let shape = match shape {
            Ok(shape) => shape,
            Err(why) => return (own[at].1, Some(why)),
        };
        match rest.as_ref().map_or(Ok(shape), |rest| settled(on, still, Some(rest), (name, context), shape)) {
            Ok(settled) => (settled, None),
            Err(why) => (shape, Some(why)),
        }
    });
    let mut not_held = Vec::new();
    for ((at, name, context), (shape, why)) in shapes.iter().zip(each) {
        tract.shapes[*at].1 = shape;
        not_held.extend(why.map(|why| format!("{name}({context}): {why}")));
    }
    not_held
}

/// The name of a consonant's shape made beside one of its language's own vowels (`segments::said_shape`), its context that vowel and which of its ends, whether or not the vowel leans; none beside another shape.
pub fn beside_name(consonant: &str, vowel: &str) -> Option<String> {
    let (sound, which) = said_of(upright(vowel))?;
    Some(format!("{consonant}({sound}/{which})"))
}

/// The narrowest passage any hiss of the mouth's was measured to be made in (cm2): what is no wider elsewhere in the mouth hisses there, or shuts it.
fn least_passage() -> f64 {
    inventory().phones.values().filter_map(|p| hisses::passage(p.oral.as_deref()?)).map(|(area, _)| area).fold(f64::INFINITY, f64::min)
}

/**
    By how much more than is asked a consonant of the mouth's laid in this shape is made at its own place and nowhere else, less than nothing where it is not: a hiss heard over all else its breath does
    (`hisses::spared_db`); any other with the mouth and the throat elsewhere wider than the narrowest passage a hiss is made in (as its jet's force would go, dB). None of one that is shut in two places. */
fn spared_db(on: &mut VocalTract, still: &mut Still, name: &str, shape: &Shape) -> Option<f64> {
    if let Some(hiss) = hisses::spared_db(on, still, name, shape) {
        return Some(hiss);
    }
    let elsewhere: &[Part] = match closes_by(name).filter(|_| !clicked(name))? {
        LIPS_BY => &[Part::Mouth, Part::Throat],
        TIP_BY => &[Part::Lip, Part::Body, Part::Throat],
        _ => &[Part::Lip, Part::Throat],
    };
    let tube = tube(on, shape);
    let least = elsewhere.iter().map(|part| part.least(&tube)).fold(f64::INFINITY, f64::min);
    Some(DB_AMPLITUDE * (least / least_passage()).log10())
}

/**
    Every consonant a tract has shapes of, made for each of its language's own vowels beside which it would not be made at its own place alone (`spared_db`), as it is for [a], [i] and [u] (`settled`); and those
    for which it cannot be; but for one that is not so where it was made, a [q] whose closure goes on into the throat, and a lateral drawn as vowels are. A score lays a consonant beside any other vowel between those three,
    its tongue going with what of the vowel is none of them, and leaves a lips' consonant's tongue to the vowel (v24/gestural.rs); and a tongue bunched for an [r] or high for an [i], or a throat narrow for an "ar",
    may so be left where the breath is stopped or spent before it comes there. One made so (`made_beside`) is laid as it is, its tongue with it (`beside_name`). */
pub fn beside_every_vowel(tract: &mut VocalTract, language: &str) -> Vec<String> {
    hisses::own_anatomy(tract);
    let rest = Rest::of(tract, language);
    let vowels: Vec<String> = tract.shapes.iter().map(|(name, _)| name.clone()).filter(|name| said_of(name).is_some()).collect();
    let judged = judged(tract);
    let mut not_kept = Vec::new();
    for (beside, scanned) in [(CONTEXTS.map(str::to_string).to_vec(), true), (vowels, false)] {
        let pairs: Vec<(&str, &str)> = judged.iter().filter(|name| !scanned || closes_by(name) != Some(LIPS_BY)).flat_map(|name| beside.iter().map(move |vowel| (*name, vowel.as_str()))).collect();
        let made = shared(several(pairs.len()), &pairs, || (tract.clone(), Still::new(tract, &[])), |(on, still), &pair| made_beside(on, still, rest.as_ref(), pair));
        for (shape, lost) in made.into_iter().flatten() {
            shape.map(|(named, shape)| laid_as(tract, &named, Some(shape)));
            not_kept.extend(lost);
        }
        hisses::own_anatomy(tract);
    }
    not_kept
}

/**
    A consonant made for one vowel, where as a score lays it beside that vowel it is not made at its own place alone (`spared_db`): with its name, where it is then made the better; and, where it is still lost, what of it. It begins as
    it is laid, its larynx and its lips the vowel's; and where its tongue let down from there does not make it -- a throat narrow for an "ar" is not opened so --, with its tongue as its own shapes have it between [a], [i] and [u]. */
fn made_beside(on: &mut VocalTract, still: &mut Still, rest: Option<&Rest>, (name, vowel): (&str, &str)) -> Option<(Option<(String, Shape)>, Option<String>)> {
    let spared = |on: &mut VocalTract, still: &mut Still| {
        let laid = held_beside(on, name, vowel)?;
        spared_db(on, still, name, &laid).map(|spared_db| (laid, spared_db))
    };
    let (laid, before) = spared(on, still).filter(|(_, spared_db)| *spared_db < 0.0)?;
    let (mut own, mut between) = (laid, laid);
    consonant_in_context(on, name, vowel, &mut between);
    TONGUE.iter().for_each(|&m| own[m] = between[m]);
    let named = beside_name(name, vowel).unwrap_or_else(|| format!("{name}({vowel})"));
    let (mut best, mut heard, mut why) = (None, before, None);
    for begun in [laid, own] {
        let shape = match settled(on, still, rest, (name, vowel), begun) {
            Ok(shape) => shape,
            Err(not_made) => {
                why = Some(not_made);
                continue;
            }
        };
        let was = laid_as(on, &named, Some(shape));
        let after = spared(on, still).map_or(f64::NEG_INFINITY, |(_, spared_db)| spared_db);
        laid_as(on, &named, was);
        if after > heard {
            (best, heard) = (Some(shape), after);
        }
        if heard >= 0.0 {
            break;
        }
    }
    let lost = heard < -inventory().hisses.alone.over_others_db;
    Some((best.map(|shape| (named, shape)), lost.then(|| format!("{name} beside {vowel}: {}", why.as_deref().unwrap_or("its breath is stopped or spent elsewhere")))))
}

/// A shape of this name laid on a tract, or taken from it where it is none; and what it was there.
fn laid_as(tract: &mut VocalTract, name: &str, shape: Option<Shape>) -> Option<Shape> {
    let at = tract.shapes.iter().position(|(own, _)| own == name);
    match (at, shape) {
        (Some(at), Some(shape)) => Some(std::mem::replace(&mut tract.shapes[at].1, shape)),
        (Some(at), None) => Some(tract.shapes.remove(at).1),
        (None, Some(shape)) => {
            tract.shapes.push((name.to_string(), shape));
            None
        }
        (None, None) => None,
    }
}

/// The shapes of a tract's that some phone asks for, and that `beside_every_vowel` tells whether they are made at their own place alone: every hiss's, and of the others' those that are so beside [a], [i] and [u].
fn judged(tract: &VocalTract) -> Vec<&'static str> {
    let drawn_as_a_vowel = |phone: &str| is_lateral(phone) && tract.shape(&said_shape(phone, 1)).is_some();
    let asked: BTreeSet<&str> = inventory().phones.iter().filter(|(phone, _)| !drawn_as_a_vowel(phone)).flat_map(|(_, p)| p.mouth_shapes().into_iter().chain(p.drawn.values().map(String::as_str))).collect();
    let (mut on, mut still) = (tract.clone(), Still::new(tract, &[]));
    let mut alone = |name: &str| CONTEXTS.iter().all(|context| tract.shape(&format!("{name}({context})")).and_then(|shape| spared_db(&mut on, &mut still, name, &shape)).is_some_and(|spared_db| spared_db >= 0.0));
    asked.into_iter().filter(|name| tract.shape(&format!("{name}(a)")).is_some() && (hisses::passage(name).is_some() || alone(name))).collect()
}

/// Whether a tract has a consonant's shape by this name, in any vowel's context.
fn had(tract: &VocalTract, name: &str) -> bool {
    tract.shapes.iter().any(|(n, _)| n.split('(').next() == Some(name))
}

/// Every shape these phones are made with put among a tract's: a marked vowel's among its own vowels', the others as `lay` does, several at once; and what of them it could not make.
pub fn lay_for<'a>(tract: &mut VocalTract, phones: impl IntoIterator<Item = &'a str>) -> Vec<String> {
    let phones: BTreeSet<&str> = phones.into_iter().collect();
    let mut not_made = lay_vowels(tract, &phones).unwrap_or_else(|why| vec![why]);
    let names: BTreeSet<&str> = phones.into_iter().filter_map(phone).flat_map(|p| p.mouth_shapes()).collect();
    let missing: Vec<_> = names.into_iter().filter(|name| !had(tract, name)).filter_map(|name| Some((name, MadeShape::named(name)?))).collect();
    let each = shared(several(missing.len()), &missing, || (), |_, (name, how)| contexts(tract, name, how));
    for made in each {
        match made {
            Ok((shapes, min)) => {
                tract.shapes.extend(shapes);
                tract.param[TS2].min = tract.param[TS2].min.min(min);
            }
            Err(why) => not_made.push(why),
        }
    }
    not_made
}

/// The shape of each marked vowel or glide among these that a tract has none of, made among its own vowels (vowel_space.rs) and counting as its letter's; and what of them it could not make.
fn lay_vowels(tract: &mut VocalTract, phones: &BTreeSet<&str>) -> Result<Vec<String>, String> {
    let placed = |name: &str| inventory().unmarked(name).is_some() && phone(name).and_then(|p| p.vowel_shape()) == Some(name);
    let names: Vec<&str> = phones.iter().copied().filter(|name| placed(name) && tract.shape(name).is_none()).collect();
    if names.is_empty() {
        return Ok(Vec::new());
    }
    let among = crate::vowel_space::space().of_speaker(tract)?;
    let mut not_made = Vec::new();
    for name in names {
        match among.marked(tract, name) {
            Ok(shape) => {
                let weight = vowel_shape_on(marks::letter(name), |shape| tract.shape(shape).is_some()).map_or(1.0, |shape| tract.weight(&shape));
                tract.shapes.push((name.to_string(), shape));
                tract.weights.insert(name.to_string(), weight);
            }
            Err(why) => not_made.push(why),
        }
    }
    Ok(not_made)
}

/// Whether a tract has every shape a phone's consonant is made with.
pub fn says(tract: &VocalTract, name: &str) -> bool {
    phone(name).is_some_and(|p| p.mouth_shapes().iter().all(|shape| had(tract, shape)))
}

/**
    The shapes of `name` (its closure's or its passage's, languages/phones.json) put among a tract's where it has none and
    they are among those made: in every context, a hiss's then given its passage as the speaker's own are (crate::hisses).
    The tongue's body lets its sides down as its tip does, where 2.4's parameter of them ends at flat. */
pub fn lay(tract: &mut VocalTract, name: &str) -> Result<(), String> {
    let Some(how) = MadeShape::named(name) else { return Ok(()) };
    if had(tract, name) {
        return Ok(());
    }
    let (shapes, min) = contexts(tract, name, &how)?;
    tract.param[TS2].min = min;
    tract.shapes.extend(shapes);
    Ok(())
}

/// Each worker returns only the new shapes and their tongue range. Its geometry stays local.
fn contexts(tract: &VocalTract, name: &str, how: &MadeShape) -> Result<(Vec<(String, Shape)>, f64), String> {
    let mut on = tract.clone();
    if matches!(how.degree, Degree::Lateral | Degree::LateralHiss) {
        on.param[TS2].min = LOWERED;
    }
    let mut laid = Vec::new();
    let own = |on: &VocalTract, context: &str| how.begun(on, context).map_err(|e| format!("{name}: {e}"));
    let open = own(&on, GIVES_WAY_TO)?;
    for context in CONTEXTS {
        let there = own(&on, context)?;
        let at = |way: f64| std::array::from_fn(|k| there[k] + way * (open[k] - there[k]));
        laid.push((format!("{name}({context})"), made_giving_way(&mut on, how, at).map_err(|e| format!("{name}({context}): {e}"))?));
    }
    for (name, shape) in &mut laid {
        hisses::lay_passage(&mut on, name, shape)?;
    }
    Ok((laid, on.param[TS2].min))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::v24::speaker::Speaker;
    use musebots_registry::arithmetic::PAIR;

    /** A German speaker's tongue's tip held among where Americans hold theirs, a share of the tract's length from the lips:
        a closure on the teeth's back brought to the ridge, still shut; a "th" between the teeth, its passage under them; and a
        hiss with its own place among theirs, like what no American was measured holding, left as it was. */
    #[test]
    fn a_body_holds_a_languages_consonants_where_its_speakers_do() {
        let file = crate::blend::Voices::read(&crate::blend::voices_file()).unwrap().file(&crate::blend::synthesis_home(), "JD2").unwrap();
        if !std::path::Path::new(&file).exists() {
            eprintln!("skipped: JD2's file is not on this machine");
            return;
        }
        let mut tract = VocalTract { mended: true, ..Speaker::read(&file).unwrap().tract };
        let own = tract.clone();
        assert!(hold(&mut tract, "en-us").is_empty());
        let mut on = tract.clone();
        for (name, held) in held("en-us").unwrap() {
            for context in CONTEXTS {
                let shape = tract.shape(&format!("{name}({context})")).unwrap();
                let closing = Closing::of(&on, TIP_BY).unwrap();
                let laid = tube(&mut on, &shape);
                let (share, least) = (closing.from_lips(&laid, held.degree), closing.least(&laid));
                assert!((share - held.share(share)).abs() < 0.02, "{name}({context}) at {share}, for {}", held.share(share));
                assert_eq!(least <= TOUCHED_CM2, held.degree == Degree::Closure, "{name}({context}): {least} cm2");
            }
        }
        for (name, stays) in [("tb-velar-closure(a)", true), ("tt-postalveolar-fricative(u)", true), ("tt-alveolar-closure(i)", false)] {
            assert_eq!(tract.shape(name) == own.shape(name), stays, "{name}");
        }
        assert!(hold(&mut tract, "la").is_empty() && held("la").is_none());
    }

    /** The rest of the mouth put where a language's speakers have it shuts the tract nowhere but where the consonant does, and leaves the air
        behind it no narrower a way than the consonant's own shape and its vowel's have. */
    #[test]
    fn a_consonants_tongue_shuts_nowhere_else() {
        const SHUT_CM2: f64 = 1e-3;
        for id in ["JD2", "M01", "W02"] {
            let file = crate::blend::Voices::read(&crate::blend::voices_file()).unwrap().file(&crate::blend::synthesis_home(), id).unwrap();
            if !std::path::Path::new(&file).exists() {
                eprintln!("skipped: {id}'s file is not on this machine");
                continue;
            }
            let mut tract = VocalTract { mended: true, ..Speaker::read(&file).unwrap().tract };
            tract.open_throat();
            let (own, mut on) = (tract.clone(), tract.clone());
            hold(&mut tract, "en-us");
            let mut shut = |shape: &Shape| {
                let laid = tube(&mut on, shape);
                let closed: Vec<bool> = laid.area_cm2.iter().map(|area| *area < SHUT_CM2).collect();
                (closed.iter().enumerate().filter(|(i, is)| **is && !(*i > 0 && closed[i - 1])).count(), crate::carry::least_closable_areas(&laid))
            };
            for name in coils::of("en-us").unwrap().goes.keys() {
                for context in CONTEXTS {
                    let named = format!("{name}({context})");
                    let ((places, behind), (was, open), (_, beside)) = (shut(&tract.shape(&named).unwrap()), shut(&own.shape(&named).unwrap()), shut(&own.shape(context).unwrap()));
                    assert!(places <= was.max(1), "{id} {named}: shut in {places} places");
                    for (at, place) in [(1, "behind its tip"), (3, "below its tongue")] {
                        let floor = crate::carry::settings().said.least_area_share * open[at].min(beside[at]);
                        assert!(behind[at] >= floor - SHUT_CM2, "{id} {named}: {:.3} cm2 {place}, for {floor:.3}", behind[at]);
                    }
                }
            }
        }
    }

    /** Every closure of a speaker's and of a child's is shut once its shapes are laid, the lips of the man whose file leaves
        them open beside an [u] too; one that is shut in the file is as it was. */
    #[test]
    fn every_closure_of_a_speaker_is_shut() {
        let voices = crate::blend::Voices::read(&crate::blend::voices_file()).unwrap();
        for speaker in voices.speakers.keys() {
            let file = voices.file(&crate::blend::synthesis_home(), speaker).unwrap();
            if !std::path::Path::new(&file).exists() {
                eprintln!("skipped: {speaker}'s file is not on this machine");
                continue;
            }
            let own = VocalTract { mended: true, ..Speaker::read(&file).unwrap().tract };
            let mut on = own.clone();
            hisses::lay_passages(&mut on).unwrap();
            let laid: Vec<(String, Shape)> = on.shapes.iter().filter(|(name, _)| hisses::asked_for(name) && shuts_by(name).is_some()).cloned().collect();
            assert!(!laid.is_empty(), "{speaker}");
            for (name, shape) in &laid {
                let closing = Closing::of(&on, shuts_by(name).unwrap()).unwrap();
                let was = own.shape(name).unwrap();
                let [least, before] = [*shape, was].map(|shape| tube(&mut on, &shape)).map(|laid| own_least(name, &laid).unwrap_or_else(|| closing.least(&laid)));
                assert!(least <= TOUCHED_CM2 && (before > TOUCHED_CM2 || was == *shape), "{speaker}'s {name}: {before} cm2, laid {least}");
            }
        }
    }

    /**
        A click's mouth is shut twice at once, in front and by the tongue's back, whatever its neighbours, on a woman's body as on
        two men's, and the muscles that draw its air out draw on what lies between the two; as far, where the tongue's sides alone
        let the front go; and to the tongue's end where nothing holds it any more, from the same back on. */
    #[test]
    fn a_clicks_air_is_shut_in_between_two_closures() {
        let clicks: Vec<(&String, &inventory::Second)> = inventory().phones.iter().filter(|(_, p)| p.airstream.is_some_and(|by| by.between())).filter_map(|(name, p)| Some((name, p.second.as_ref()?))).collect();
        let voices = crate::blend::Voices::read(&crate::blend::voices_file()).unwrap();
        for speaker in ["JD2", "M01", "W02"] {
            let file = voices.file(&crate::blend::synthesis_home(), speaker).unwrap();
            if !std::path::Path::new(&file).exists() {
                eprintln!("skipped: {speaker}'s file is not on this machine");
                continue;
            }
            let mut tract = VocalTract { mended: true, ..Speaker::read(&file).unwrap().tract };
            hisses::own_anatomy(&mut tract);
            assert_eq!(lay_for(&mut tract, clicks.iter().map(|(name, _)| name.as_str())), Vec::<String>::new());
            let mut on = tract.clone();
            let mut drawn = |name: &str, context: &str| -> Option<(usize, usize)> {
                let shape = tract.shape(&format!("{name}({context})")).unwrap();
                on.calculate(&[&shape[..], &[0.0, 0.0, 0.0, -1.0]].concat());
                let out: Vec<usize> = on.tube().pressed_in_dpa.iter().enumerate().filter(|(_, x)| **x < 0.0).map(|(i, _)| i).collect();
                Some((*out.first()?, *out.last()?))
            };
            for context in CONTEXTS {
                let let_go = drawn(&inventory().made.clicked_over, context).unwrap_or_else(|| panic!("{speaker}'s [k] beside {context} draws nothing out"));
                for (name, second) in clicks.iter().filter(|(_, second)| second.shape.starts_with("tt")) {
                    let said = |out: Option<(usize, usize)>| out.unwrap_or_else(|| panic!("{speaker}'s {name} beside {context} draws nothing out"));
                    let shut = said(drawn(&second.shape, context));
                    let leaks = second.into.as_ref().map_or(shut, |into| said(drawn(into, context)));
                    eprintln!("{speaker}'s {name} beside {context}: sections {shut:?} shut in, {leaks:?} as it leaks, {let_go:?} let go");
                    assert!([shut.0, leaks.0].iter().all(|from| from.abs_diff(let_go.0) <= PAIR), "{speaker}'s {name} beside {context}");
                }
            }
        }
    }

    /** A consonant whose mouth leans is shut again as firmly as it was, or its passage held no wider, its tongue's tip kept
        where its language holds it; one that leans by nothing to speak of is as it was. */
    #[test]
    fn a_consonant_leans_and_is_shut_again() {
        const BY: [(&str, f64); 9] = [("JA", 1.0), ("LP", 0.2), ("LD", -0.2), ("TCX", 0.3), ("TCY", 0.2), ("TBX", -0.2), ("TBY", 0.2), ("TTX", 0.2), ("TTY", -0.3)];
        let file = crate::blend::Voices::read(&crate::blend::voices_file()).unwrap().file(&crate::blend::synthesis_home(), "JD2").unwrap();
        if !std::path::Path::new(&file).exists() {
            eprintln!("skipped: JD2's file is not on this machine");
            return;
        }
        let mut tract = VocalTract { mended: true, ..Speaker::read(&file).unwrap().tract };
        hisses::lay_passages(&mut tract).unwrap();
        let mut on = tract.clone();
        let by = BY.map(|(name, by)| (parameter(&tract, name).unwrap(), by));
        for name in ["tb-velar-closure", "tt-alveolar-closure", "ll-labial-closure", "tt-alveolar-fricative"] {
            let closing = Closing::of(&on, closes_by(name).unwrap()).unwrap();
            for context in CONTEXTS {
                let own = tract.shape(&format!("{name}({context})")).unwrap();
                let leant = leaning(&mut on, name, own, by.into_iter()).unwrap();
                if name.ends_with(CLOSURE) {
                    let pressed = [own, leant].map(|shape| shape[closing.by] - narrowed(&mut on, &shape, closing, TOUCHED_CM2).unwrap());
                    assert!((pressed[0] - pressed[1]).abs() < 1e-2 && closing.least(&tube(&mut on, &leant)) <= TOUCHED_CM2, "{name}({context}): pressed {pressed:?}");
                } else {
                    let least = [own, leant].map(|shape| closing.least(&tube(&mut on, &shape)));
                    assert!(least[1] > 0.0 && least[1] < 1.1 * least[0], "{name}({context}): {least:?} cm2");
                }
                let kept = keeps(&tract, name);
                by.iter().filter(|(m, _)| *m != closing.by).for_each(|(m, _)| assert_eq!(leant[*m] == own[*m], kept.contains(m), "{name}({context}) {}", tract.param[*m].name));
                assert_eq!(leaning(&mut on, name, own, by.into_iter().map(|(m, by)| (m, 1e-9 * by))).unwrap()[closing.by], own[closing.by]);
            }
        }
    }
}
