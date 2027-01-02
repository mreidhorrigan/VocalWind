/*!
    How a language's speakers hold the tongue, the jaw, the lips and the throat in each sound (languages/coils.json,
    written by vtl-speech `coils` from an articulograph's record): how far each stands from where that speaker has it on the whole.
    A sound's three resonances leave the rest of a mouth free, and a speaker's own scan, of whatever language, is no measure of
    this one: the long German [o] and [u] of the scans are held with the tongue's tip drawn back by 15 mm, an American's "oh"
    by 2 (research/VOICE_ACCENTS_AND_LAUGH_PLAN.md, "Diphthongs"). On a voice each setting is put where its own coils stand as
    far from its own middle place as theirs do, the coils read off its tract as it stands (ema.rs). And as its shape is then
    brought to the sound, each coil's distance from there is a miss beside its resonances' (`misses`): one as far as the
    language's sounds lie from one another there weighs as the least miss of a resonance that is heard. The sound comes
    first, and what it leaves open is told by those who speak the language, never by the scan of one who speaks another.

    And how far the tongue and the jaw go with the sounds beside a consonant, and where they stand between two that hold them
    in the middle: the scans are of consonants held, and a tongue that holds one stands nearly where it does beside any vowel;
    one that says it is on its way between its neighbours (`goes`). A consonant's shape in each of its contexts has the
    parts of the mouth that do not make it put where the language's speakers have them beside that vowel (`Measured::beside`;
    made.rs `hold`).

    And how two consonants in a row go together that different parts of the mouth make (`Together`; joined.rs). */
use crate::carry;
use crate::environment;
use crate::inventory::{language_file, Articulator};
use crate::laws::{nearest_sums, Terms};
use crate::mouthful::Mouthful;
use crate::segments::{diphthong_shapes_on, said_of, said_shape, vowel_shape_on};
use crate::timing::Next;
use crate::v24::ema::{self, EmaPoint};
use crate::v24::tract::{TractTube, VocalTract, HX, JA, LD, LP, NUM_PARAMS, TBX, TBY, TCX, TCY, TRX, TRY, TTX, TTY};
use crate::varieties;
use crate::vowel_space::{least_areas, space, Place};
use musebots_registry::arithmetic::{HALF, PAIR, QUADRUPLE, TRIPLE};
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;
use std::sync::OnceLock;

const COILED: usize = 9;

/** How many places of a mouth carry a coil (`Six`). */
const COILS: usize = 6;

/// The slope, a row's step, at the third of five rows and midway from the second to the third, by those about it, to the fourth order.
const AT_A_ROW: [f64; 5] = [1.0 / 12.0, -2.0 / 3.0, 0.0, 2.0 / 3.0, -1.0 / 12.0];
const BETWEEN_ROWS: [f64; 5] = [1.0 / 24.0, -9.0 / 8.0, 9.0 / 8.0, -1.0 / 24.0, 0.0];

/// The settings a mouth is held by, whose places the coils tell; the throat's alone is `HX`.
pub const TOLD: [usize; 9] = [JA, TCX, TCY, TTX, TTY, TBX, TBY, LP, LD];

/// The tongue's root, which no coil tells, and which goes where the rest of the tongue leaves it to (`Mouthful`).
const ROOT: [usize; 2] = [TRX, TRY];

/** Where the coils stand (cm): the jaw's height; the tongue's tip's place to the front, and its height; how far out the lips are, the two
together; how far apart they are; and the tongue's middle's and its back's places to the front, and heights. */
pub type Held = [f64; COILED];

/// Where a body is to be held: its coils (cm) and, last, its throat's width (cm2, on a tract of `Throat`'s length); none where nothing tells it.
pub type At = [Option<f64>; COILED + 1];

/** Where a body is to be held, how many cents of a resonance's miss a centimetre of each coil's weighs, and, of one moved from where it
stood, the mouth whose air it keeps. */
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Asked {
    pub at: At,
    pub cents_per_cm: Held,
    pub keeps: Option<Mouthful>,
}

/// The six places of a mouth, each to the front and up (cm): the tongue's tip, middle and back, the upper lip, the lower and the jaw.
pub type Six = [[f64; PAIR]; COILS];

/// What six places tell.
pub fn held([tip, middle, back, upper, lower, jaw]: &Six) -> Held {
    [jaw[1], tip[0], tip[1], (upper[0] + lower[0]) * HALF, upper[1] - lower[1], middle[0], middle[1], back[0], back[1]]
}

/** How a record is read: where in a vowel, and in a diphthong's two ends (shares of its length), the fewest sayings of a speaker's that
tell how they hold a sound, how far beyond a consonant's labels its closure may lie, which are set so far astray (s), and how far a coil
has to go for half its way to be read (cm); and of a part let go, how long after its consonant it may still be on its way (s), and the least speed told apart, a coil's place being
known to so much a row (cm/s). */
#[derive(Clone, Debug, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Read {
    pub middle: f64,
    pub ends: [f64; PAIR],
    pub fewest: usize,
    pub fewest_beside: usize,
    pub astray_s: f64,
    pub moves_cm: f64,
    pub goes_s: f64,
    least_cm_s: f64,
}

/** How a part of the mouth comes away from what it shut or stood at: how far it has come back from its highest as the sound opens, how far it
goes in all (cm), and how fast at its fastest (cm/s). */
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Away {
    pub gone_cm: f64,
    pub way_cm: f64,
    pub fastest_cm_s: f64,
}

/// Where a part of the mouth that shuts it stands, to the front and up (cm): the tongue's tip, its back, or the lower lip less the upper, by their heights alone.
fn shuts_at(six: &Six, by: Articulator) -> Option<[f64; PAIR]> {
    match by {
        Articulator::TongueTip => Some(six[0]),
        Articulator::TongueBody => Some(six[PAIR]),
        Articulator::Lips => Some([0.0, six[4][1] - six[3][1]]),
        Articulator::Glottis => None,
    }
    .filter(|at| at.iter().all(|cm| !cm.is_nan()))
}

/// How far up the coil stands that tells how near shut a part of the mouth is (cm): the lower lip's, the tongue's tip's or its back's.
fn raised(six: &Six, by: Articulator) -> Option<f64> {
    let [tip, _, back, _, lower, _] = six;
    let coil = match by {
        Articulator::TongueTip => tip,
        Articulator::TongueBody => back,
        Articulator::Lips => lower,
        Articulator::Glottis => return None,
    };
    Some(coil[1]).filter(|cm| !cm.is_nan())
}

/** Two consonants in a row that different parts of the mouth make, the first of them shut: how long after the first is in its place the second
is in its own, by what the second is (`next_s`); when the first has gone half way from there to the vowel after, counted from the second's
beginning (`gone_s`), and, for one that a vowel follows at once, from its own end (`alone_s`); each the median of the speakers' medians, and
how many sayings tell them. */
#[derive(Clone, Debug, Deserialize, PartialEq, Serialize)]
#[serde(deny_unknown_fields)]
pub struct Together {
    pub next_s: BTreeMap<Next, f64>,
    pub gone_s: f64,
    pub alone_s: f64,
    pub sayings: usize,
}

/// A speaker's pairs of consonants -- what the second is, how long after the first it is half way to its place, and when the first is half gone from its own --, and when their single ones are.
#[derive(Clone, Debug, Default)]
pub struct Pairs {
    pub next_s: Vec<(Next, f64)>,
    pub gone_s: Vec<f64>,
    pub alone_s: Vec<f64>,
}

impl Together {
    /// Of speakers' sayings, each kind of second told by those who said it `fewest` times. None where nobody said any.
    pub fn of(speakers: &[Pairs], fewest: usize) -> Option<Together> {
        let of = |each: &dyn Fn(&Pairs) -> Vec<f64>| median(speakers.iter().map(each).filter(|said| said.len() >= fewest).filter_map(median).collect());
        let after = |next: Next| of(&|s| s.next_s.iter().filter(|(of, _)| *of == next).map(|(_, s)| *s).collect());
        let next_s: BTreeMap<Next, f64> = [Next::Closure, Next::Hiss, Next::Lateral].into_iter().filter_map(|next| Some((next, after(next)?))).collect();
        let sayings = speakers.iter().map(|s| s.next_s.len()).sum();
        Some(Together { next_s, gone_s: of(&|s| s.gone_s.clone())?, alone_s: of(&|s| s.alone_s.clone())?, sayings })
    }
}

/// The parts whose way with a consonant's neighbours is told -- the tongue's tip, middle and back, and the jaw --, by their place in `Six`, each with those of `Held` it is, to the front and up.
const PARTS: [(usize, [Option<usize>; PAIR]); 4] = [(0, [Some(1), Some(2)]), (1, [Some(5), Some(6)]), (2, [Some(7), Some(8)]), (5, [None, Some(0)])];

/// A place for each of `PARTS`, or how far it goes with a consonant's neighbours (0 not at all, 1 all the way), to the front and up.
pub type Parts = [[f64; PAIR]; PARTS.len()];

/// Whether every coil was read.
fn whole(six: &Six) -> bool {
    six.iter().flatten().all(|cm| !cm.is_nan())
}

/**
    Of the places a mouth goes through in a consonant, by its shape's name, those where what shuts it is nearest to shut: the
    lips nearest each other, the tongue's tip or its back highest. A closure of 50 ms is somewhere in what is labelled so,
    seldom in its middle. */
pub fn nearest_shut(shape: &str, through: impl Iterator<Item = Six>) -> Option<Six> {
    let open = |[tip, _, back, upper, lower, _]: &Six| match shape.split('-').next() {
        Some("tt") => -tip[1],
        Some("tb") => -back[1],
        _ => upper[1] - lower[1],
    };
    through.filter(whole).min_by(|a, b| open(a).total_cmp(&open(b)))
}

/**
    Where a mouth goes in a glide or a liquid, each part's place the furthest it comes from half way between the two sounds
    beside it: the lips and the tongue are not there at one time, and in its middle they are on their way. In the middle of an
    American [w] the lips stand 3.4 to 4.1 mm over where they meet, and at their nearest 1.6 to 2.7, in the median of each of three speakers. */
pub fn most_itself(through: impl Iterator<Item = Six>, before: &Six, after: &Six) -> Option<Six> {
    let mut out: Option<Six> = None;
    for six in through.filter(whole) {
        let furthest = out.get_or_insert(six);
        for (place, way) in (0..six.len()).flat_map(|place| [(place, 0), (place, 1)]) {
            let half_way = (before[place][way] + after[place][way]) * HALF;
            if (six[place][way] - half_way).abs() > (furthest[place][way] - half_way).abs() {
                furthest[place][way] = six[place][way];
            }
        }
    }
    out
}

/// A vowel beside a consonant: where its speaker has it in the median, and where it was this time.
#[derive(Clone, Copy, Debug)]
pub struct Neighbour {
    pub own: Six,
    pub said: Six,
}

/// A consonant said between two vowels, where it is nearest to shut.
#[derive(Clone, Copy, Debug)]
pub struct Between {
    pub before: Neighbour,
    pub at: Six,
    pub after: Neighbour,
}

/// A speaker's middle place, and their sayings of a consonant.
pub type Sayings = (Six, Vec<Between>);

impl Read {
    /**
        When the part of a mouth that makes a consonant is half way between where it is in a vowel, at `vowel_s`, and where it stands highest
        over `raised_s`: on its way up from a vowel before, and on its way down into one after, no sooner than `lets_go_s`; `rows` the record,
        each row's time (s) and places. None where its coil was not read all along, or went less than `moves_cm`. */
    pub fn half_way(&self, rows: &[(f64, Six)], by: Articulator, vowel_s: f64, raised_s: (f64, f64), lets_go_s: f64) -> Option<f64> {
        let during = (vowel_s.min(raised_s.0), vowel_s.max(raised_s.1));
        let course: Vec<(f64, f64)> = rows.iter().filter(|(s, _)| (during.0..=during.1).contains(s)).map(|(s, six)| Some((*s, raised(six, by)?))).collect::<Option<_>>()?;
        let up = if vowel_s < raised_s.0 { 1.0 } else { -1.0 };
        let vowel = if up > 0.0 { course.first()? } else { course.last()? }.1;
        let top = course.iter().filter(|(s, _)| (raised_s.0..=raised_s.1).contains(s)).map(|(_, cm)| *cm).fold(f64::NEG_INFINITY, f64::max);
        if top - vowel < self.moves_cm {
            return None;
        }
        let level = HALF * (vowel + top);
        let from_s = if up > 0.0 { vowel_s } else { lets_go_s };
        let passes = |[a, b]: &&[(f64, f64); PAIR]| a.0 >= from_s && (a.1 - level) * up <= 0.0 && (b.1 - level) * up > 0.0;
        course.array_windows().find(passes).map(|[a, b]| a.0 + (level - a.1) / (b.1 - a.1) * (b.0 - a.0))
    }

    /**
        How the part of a mouth that makes a consonant comes away (`Away`): from where it stands highest over `stands_s`, by the instant `opens_s` its
        sound opens, and on to where it stands lowest before `until_s`. Its speed is read between each two of the record's rows and at each, by the
        four about it. None where its coil was not read all along, went down less than `moves_cm` or was not over its highest as the sound opened. */
    pub fn away(&self, rows: &[(f64, Six)], by: Articulator, stands_s: (f64, f64), opens_s: f64, until_s: f64) -> Option<Away> {
        let path: Vec<(f64, [f64; PAIR])> = rows.iter().filter(|(s, _)| *s >= stands_s.0 && *s <= until_s).map(|(s, six)| Some((*s, shuts_at(six, by)?))).collect::<Option<_>>()?;
        let highest = (0..path.len()).take_while(|&k| path[k].0 <= stands_s.1).max_by(|&a, &b| path[a].1[1].total_cmp(&path[b].1[1]))?;
        let lowest = (highest..path.len()).min_by(|&a, &b| path[a].1[1].total_cmp(&path[b].1[1]))?;
        let (top, bottom) = (path[highest], path[lowest]);
        let far = |at: [f64; PAIR]| (at[0] - top.1[0]).hypot(at[1] - top.1[1]);
        let opens = path.array_windows().find(|[a, b]| (a.0..=b.0).contains(&opens_s)).map(|[a, b]| {
            let share = (opens_s - a.0) / (b.0 - a.0);
            std::array::from_fn(|way| a.1[way] + share * (b.1[way] - a.1[way]))
        })?;
        if top.1[1] - bottom.1[1] < self.moves_cm || opens_s < top.0 || opens_s > bottom.0 {
            return None;
        }
        let speed = |weights: &[f64], k: usize| {
            let about: &[(f64, [f64; PAIR])] = path.get(k..k + weights.len())?;
            let step_s = about[1].0 - about[0].0;
            let over = |way: usize| weights.iter().zip(about).map(|(w, at)| w * at.1[way]).sum::<f64>() / step_s;
            Some(over(0).hypot(over(1)))
        };
        let fastest_cm_s = (highest.saturating_sub(PAIR)..lowest).flat_map(|k| [AT_A_ROW, BETWEEN_ROWS].map(|weights| speed(&weights, k))).flatten().fold(0.0, f64::max);
        Some(Away { gone_cm: far(opens), way_cm: far(bottom.1), fastest_cm_s })
    }

    /// How fast a part goes at its fastest: so much (cm/s), and so much more over each centimetre of its way, nearest all that were seen.
    pub fn goes_by(&self, seen: &[Away]) -> Option<(f64, f64)> {
        let terms: Vec<Terms> = seen.iter().map(|away| vec![(0, 1.0), (1, away.way_cm)]).collect();
        let (x, _) = nearest_sums(&terms, &seen.iter().map(|away| away.fastest_cm_s).collect::<Vec<_>>(), &[0.0; PAIR], self.least_cm_s)?;
        Some((x[0], x[1]))
    }

    /**
        How far a consonant's parts go with its neighbours, by each speaker's sayings of it, and where they stand, from
        their speaker's middle place, between two neighbours that stand there. The share is how much further the consonant
        lies with the vowels' own places over how much further the vowels lay with them: by which vowels they are, never by
        where they happened to be, as a tongue held back through a whole word, or a coil's own drift, draws both alike
        and is no following; and as a vowel said in passing goes less than all the way to its own place, less is asked of
        the consonant beside it (an instrumental variable, the vowels' names the instrument). */
    pub fn goes(&self, speakers: &[Sayings]) -> Option<(Parts, Parts)> {
        let sayings = || speakers.iter().filter(|(_, all)| all.len() >= self.fewest);
        if sayings().map(|(_, all)| all.len()).sum::<usize>() < self.fewest_beside {
            return None;
        }
        let (mut share, mut stands) = (Parts::default(), Parts::default());
        for (part, (place, _)) in PARTS.iter().enumerate() {
            for way in 0..PAIR {
                let on = |six: &Six| six[*place][way];
                let beside = |x: &Between, which: fn(&Neighbour) -> &Six| HALF * (on(which(&x.before)) + on(which(&x.after)));
                let (mut followed, mut gone, mut means) = (0.0, 0.0, Vec::new());
                for (middle, all) in sayings() {
                    let three = |x: &Between| [beside(x, |n| &n.own), beside(x, |n| &n.said), on(&x.at)];
                    let mean: [f64; TRIPLE] = std::array::from_fn(|k| all.iter().map(|x| three(x)[k]).sum::<f64>() / all.len() as f64);
                    for x in all {
                        let [own, said, at] = three(x);
                        followed += (own - mean[0]) * (at - mean[PAIR]);
                        gone += (own - mean[0]) * (said - mean[1]);
                    }
                    means.push((mean[1] - on(middle), mean[PAIR] - on(middle)));
                }
                share[part][way] = Some(followed / gone).filter(|share| share.is_finite())?;
                stands[part][way] = median(means.iter().map(|(said, at)| at - share[part][way] * said).collect())?;
            }
        }
        Some((share, stands))
    }
}

/** How the settings are brought to their coils, and the throat's to its width: the share of its range each one's slope is read over; how
far (cm, or cm2 of the throat's) off its place a coil may be left to spare a move of a setting's whole range; how much of a tongue (cm3) lost or
found weighs as a coil a centimetre off its place, little, since none can be; and how many times the throat's is brought. */
#[derive(Clone, Debug, Deserialize)]
#[serde(deny_unknown_fields)]
struct Put {
    times: usize,
    slope_share: f64,
    cm_per_range: f64,
    cm3_per_cm: f64,
}

/// A sound as it is held: from how many sayings, and how far its coils stand from their speaker's middle place, a diphthong's at both ends.
#[derive(Clone, Debug, Deserialize, PartialEq, Serialize)]
#[serde(deny_unknown_fields)]
pub struct Stands {
    pub sayings: usize,
    pub held: Vec<Held>,
}

/// How far a consonant of a shape goes with its neighbours, where it stands between two in the middle place (cm from there), and by how many sayings.
#[derive(Clone, Debug, Deserialize, PartialEq, Serialize)]
#[serde(deny_unknown_fields)]
pub struct Beside {
    pub sayings: usize,
    pub share: Parts,
    pub stands: Parts,
}

/// A language's: whose record, how far apart (cm) its speakers hold each coil in one sound, each sound's, each consonant's shape's way with its neighbours, and two consonants' with each other.
#[derive(Clone, Debug, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct Measured {
    pub corpus: String,
    pub apart: Held,
    pub sounds: BTreeMap<String, Stands>,
    pub goes: BTreeMap<String, Beside>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub together: Option<Together>,
}

/** How wide the throat over the larynx tube stands (cm2): its mean over the stretch `from` (shares of the tract's length from the folds),
on a tract `tract_cm` long; each language's vowels, by their IPA. */
#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
struct Throat {
    #[allow(dead_code)]
    about: String,
    #[allow(dead_code)]
    source: String,
    from: [f64; PAIR],
    tract_cm: f64,
    languages: BTreeMap<String, BTreeMap<String, f64>>,
}

impl Throat {
    /// A tube's own.
    fn read(&self, tube: &TractTube) -> f64 {
        let whole: f64 = tube.length_cm.iter().sum();
        let (mut at, mut long, mut volume) = (0.0, 0.0, 0.0);
        for (length, area) in tube.length_cm.iter().zip(&tube.area_cm2) {
            let share = (at + length * HALF) / whole;
            if share >= self.from[0] && share < self.from[1] {
                (long, volume) = (long + length, volume + length * area);
            }
            at += length;
        }
        volume / long * (self.tract_cm / whole).powi(2)
    }
}

/// How wide the speakers of the variety a tag asks for hold the throat in a vowel at a place on the chart: between the vowels measured, each weighed by the inverse square of how far off it is.
pub fn throat(tag: &str, at: Place) -> Option<f64> {
    let vowels = varieties::found(&file().throat.languages, tag)?;
    let (mut weights, mut sum) = (0.0, 0.0);
    for (ipa, cm2) in vowels {
        let apart = space().apart(space().place(ipa).ok()?, at);
        if apart == 0.0 {
            return Some(*cm2);
        }
        let weight = apart.recip().powi(2);
        (weights, sum) = (weights + weight, sum + weight * cm2);
    }
    Some(sum / weights)
}

#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
struct File {
    #[allow(dead_code)]
    about: String,
    #[allow(dead_code)]
    replicate: serde_json::Value,
    read: Read,
    put: Put,
    throat: Throat,
    languages: BTreeMap<String, Measured>,
}

fn file() -> &'static File {
    static FILE: OnceLock<File> = OnceLock::new();
    FILE.get_or_init(|| serde_json::from_str(&language_file("coils.json", include_str!("../languages/coils.json"))).unwrap_or_else(|e| panic!("languages/coils.json: {e}")))
}

pub fn read() -> &'static Read {
    &file().read
}

/// How the speakers of the variety a tag asks for, or of the nearest it takes from, hold their mouths.
pub fn of(tag: &str) -> Option<&'static Measured> {
    varieties::found(&file().languages, tag)
}

/// The variety whose speakers' `throat` is given for a tag.
pub fn throats(tag: &str) -> Option<&'static str> {
    varieties::whose(&file().throat.languages, tag)
}

/// The variety whose record `of` gives for a tag.
pub fn variety(tag: &str) -> Option<&'static str> {
    varieties::whose(&file().languages, tag)
}

fn median(mut xs: Vec<f64>) -> Option<f64> {
    xs.sort_by(f64::total_cmp);
    xs.get(xs.len() / PAIR).copied()
}

/// The median of each of the six places'.
pub fn middle_of(all: &[Six]) -> Option<Six> {
    let mut out = Six::default();
    for (place, way) in (0..out.len()).flat_map(|place| [(place, 0), (place, 1)]) {
        out[place][way] = median(all.iter().map(|six| six[place][way]).collect())?;
    }
    Some(out)
}

/// The median of each setting's.
pub fn medians(all: &[Held]) -> Option<Held> {
    let each: Vec<f64> = (0..COILED).map(|k| median(all.iter().map(|held| held[k]).collect())).collect::<Option<_>>()?;
    each.try_into().ok()
}

/// How far apart speakers hold each coil in one sound: the median, over the sounds, of the standard deviation between them.
pub fn apart(sounds: &[Vec<Held>]) -> Option<Held> {
    let deviation = |all: &Vec<Held>| -> Held {
        let n = all.len() as f64;
        std::array::from_fn(|k| {
            let mean = all.iter().map(|held| held[k]).sum::<f64>() / n;
            (all.iter().map(|held| (held[k] - mean).powi(2)).sum::<f64>() / (n - 1.0)).sqrt()
        })
    };
    medians(&sounds.iter().filter(|all| all.len() >= PAIR).map(deviation).collect::<Vec<_>>())
}

/// How far (cents) a tract's coils, as it stands, are from where they are asked: one for each that is.
pub fn misses(tract: &VocalTract, asked: &Asked) -> Vec<f64> {
    if !asked.tells() {
        return Vec::new();
    }
    let now = Coils(ema::coils()).standing(tract);
    let air = asked.keeps.iter().map(|mouth| mouth.astray_cm3(tract) / file().put.cm3_per_cm);
    (0..COILED).filter_map(|k| Some(asked.cents_per_cm[k] * (now[k] - asked.at[k]?))).chain(air).collect()
}

/// A tract's own coils and throat, where it stands.
struct Coils(Vec<EmaPoint>);

impl Coils {
    fn on(&self, tract: &mut VocalTract, shape: &[f64; NUM_PARAMS]) -> Held {
        tract.calculate(shape);
        self.standing(tract)
    }

    fn standing(&self, tract: &VocalTract) -> Held {
        let at = |name: &str| self.0.iter().find(|p| p.name == name).map(|p| tract.ema_point_coord(p)).map(|p| [p.x, p.y]).unwrap_or_default();
        held(&["tongue tip", "tongue middle", "tongue back", "upper lip", "lower lip", "jaw"].map(at))
    }

}

impl Measured {
    /// How far (cm) the language's sounds lie from one another in each coil: their standard deviation.
    pub fn told_apart_by(&self) -> Held {
        let all: Vec<&Held> = self.sounds.values().flat_map(|sound| &sound.held).collect();
        let n = all.len() as f64;
        std::array::from_fn(|k| {
            let mean = all.iter().map(|held| held[k]).sum::<f64>() / n;
            (all.iter().map(|held| (held[k] - mean).powi(2)).sum::<f64>() / n).sqrt()
        })
    }

    /// How far (cm) each coil of a body stands, in each of the language's sounds, from where its speakers have it: on the shape the body says it with, its own of the language or, where it has none, the one it falls back on.
    pub fn astray(&self, body: &VocalTract) -> Option<Vec<(String, Held)>> {
        let named = self.said_on(body);
        let named: Vec<&str> = named.iter().map(|(name, _)| name.as_str()).collect();
        let off = |(name, now): (String, Held)| self.stands(&name).map(|from| (name.clone(), std::array::from_fn(|k| now[k] - from[k])));
        Some(self.standing(body, &|name| named.contains(&name))?.into_iter().filter_map(off).collect())
    }

    /// How far (cm) each coil stands from a body's own middle place in each of its shapes that are asked for by name, and in the language's own.
    pub fn standing(&self, body: &VocalTract, asked: &dyn Fn(&str) -> bool) -> Option<Vec<(String, Held)>> {
        let mut tract = VocalTract { mended: true, ..body.clone() };
        tract.open_throat();
        let said = self.said_on(body);
        let named: Vec<(&str, [f64; NUM_PARAMS])> = said.iter().map(|(name, shape)| (name.as_str(), *shape)).collect();
        let (middle, coils) = (self.middle(&mut tract, &named)?, Coils(ema::coils()));
        let others = body.shapes.iter().filter(|(name, _)| !named.iter().any(|(said, _)| said == name)).map(|(name, shape)| (name.as_str(), *shape));
        let all: Vec<(&str, [f64; NUM_PARAMS])> = named.iter().copied().chain(others).filter(|(name, _)| asked(name)).collect();
        Some(all.into_iter().map(|(name, shape)| (name.to_string(), coils.on(&mut tract, &shape))).map(|(name, now)| (name, std::array::from_fn(|k| now[k] - middle[k]))).collect())
    }

    /// The shape a body says each of the language's sounds with, under its name.
    fn said_on(&self, body: &VocalTract) -> Vec<(String, [f64; NUM_PARAMS])> {
        let has = |name: &str| body.shape(name).is_some();
        let said = |sound: &str, end: usize| {
            let plain = environment::sound(sound);
            let falls = || diphthong_shapes_on(plain, has).map(|two| two[end].clone()).or_else(|| vowel_shape_on(plain, has));
            let name = said_shape(sound, end + 1);
            let shape = body.shape(&name).or_else(|| body.shape(&falls()?))?;
            Some((name, shape))
        };
        self.sounds.iter().flat_map(|(sound, stands)| (0..stands.held.len()).filter_map(move |end| said(sound, end))).collect()
    }

    /// How far from its speaker's middle place a language's body's shape (segments::said_shape) is held: as its sound is where it stands, else as it is anywhere.
    pub fn stands(&self, shape: &str) -> Option<&Held> {
        let (sound, which) = said_of(shape)?;
        self.sounds.get(sound).or_else(|| self.sounds.get(environment::sound(sound)))?.held.get(which - 1)
    }

    /// A consonant's `shape` with the parts of the mouth that do not make it (all but `kept`) put where the language's speakers have them beside a sound the body holds as `neighbour`, in the `room` its vowels leave and no narrower than it and that sound are; none where nobody was measured saying one.
    pub fn beside(&self, tract: &mut VocalTract, middle: &Held, (name, kept): (&str, &[usize]), neighbour: &[f64; NUM_PARAMS], shape: &[f64; NUM_PARAMS], room: &Room) -> Option<[f64; NUM_PARAMS]> {
        let measured = self.goes.get(name)?;
        let there = Coils(ema::coils()).on(tract, neighbour);
        let mut at = At::default();
        for ((_, of), (share, stands)) in PARTS.iter().zip(measured.share.iter().zip(&measured.stands)) {
            for (way, k) in of.iter().enumerate().filter_map(|(way, k)| Some((way, (*k)?))) {
                at[k] = Some(middle[k] + stands[way] + share[way] * (there[k] - middle[k]));
            }
        }
        let between = Room { floor: least_areas(tract, neighbour), ..room.clone() };
        Some(put(tract, shape, &at, kept, &between))
    }

    /** A body's own middle place: the one its shapes, by their names, agree on best, each less what its sound is measured to stand from it. */
    pub fn middle(&self, tract: &mut VocalTract, own: &[(&str, [f64; NUM_PARAMS])]) -> Option<Held> {
        let coils = Coils(ema::coils());
        let less: Vec<Held> = own.iter().filter_map(|(name, shape)| Some((self.stands(name)?, coils.on(tract, shape)))).map(|(from, now)| std::array::from_fn(|k| now[k] - from[k])).collect();
        medians(&less)
    }
}

impl Asked {
    /// A body held by its throat's width alone.
    pub fn wide(throat_cm2: Option<f64>) -> Asked {
        Asked { at: std::array::from_fn(|k| throat_cm2.filter(|_| k == COILED)), cents_per_cm: [0.0; COILED], keeps: None }
    }

    /** Whether a shape sought when it was asked to be held as `was` was asked for what it is now: no coil asked elsewhere by more than would be
    a miss of `again_cents` (carry.json), nor the throat by more than a slope of it is read over, and nothing told that was not. */
    pub fn as_asked(&self, was: &At) -> bool {
        let near = carry::settings().said.again_cents;
        self.at.iter().zip(was).enumerate().all(|(k, pair)| match pair {
            (None, None) => true,
            (Some(now), Some(was)) if k < COILED => (now - was).abs() * self.cents_per_cm[k] <= near,
            (Some(now), Some(was)) => (now - was).abs() <= file().put.slope_share * was,
            _ => false,
        })
    }

    /// Whether any coil is told its place.
    pub fn tells(&self) -> bool {
        self.at[..COILED].iter().any(Option::is_some)
    }
}

/** The room a mouth has to be put in: each setting's range, and how narrow its tongue's tip, the tongue behind it, its lips and teeth
and the throat below may come (cm2, `carry::least_closable_areas`), so that no tongue is thrown to an end of its range nor shuts where it is not asked to. */
#[derive(Clone, Debug)]
pub struct Room {
    pub bounds: Vec<(f64, f64)>,
    pub floor: [f64; QUADRUPLE],
}

impl Room {
    /// What a body's own vowels leave: the span of each setting over them, and the narrowest any of them comes in each place.
    pub fn among(tract: &mut VocalTract, vowels: &[[f64; NUM_PARAMS]]) -> Room {
        let bounds = (0..NUM_PARAMS).map(|m| vowels.iter().map(|v| v[m]).fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), x| (lo.min(x), hi.max(x)))).collect();
        let floor = vowels.iter().map(|v| least_areas(tract, v)).fold([f64::INFINITY; QUADRUPLE], |least, one| std::array::from_fn(|k| least[k].min(one[k])));
        Room { bounds, floor }
    }

    /// The same with one more shape in it, which may stay as it is.
    pub fn with(&self, tract: &mut VocalTract, shape: &[f64; NUM_PARAMS]) -> Room {
        let own = least_areas(tract, shape);
        Room { bounds: self.bounds.iter().zip(shape).map(|(&(lo, hi), &x)| (lo.min(x), hi.max(x))).collect(), floor: std::array::from_fn(|k| self.floor[k].min(own[k])) }
    }
}

/** A shape with the settings the coils tell put where its coils stand `at`, those in `kept` left as they are: all together by least
squares, since each moves the others' coils -- a tip gone forward takes the tongue's back with it --, every coil's distance from there
weighed against each setting's move from where it began (`cm_per_range`), so that one its coil hardly answers to, as a tip already
under the blade's edge, stays about where it was, the tongue keeping its size and its root going where that takes it, and all in the `room` it has, no narrower than carry.json's `least_area_share` of the narrowest there.
Then the throat, which no coil's setting moves, as near its place as leaves it that open. As it was where the coils cannot be read. */
pub fn put(tract: &mut VocalTract, shape: &[f64; NUM_PARAMS], at: &At, kept: &[usize], room: &Room) -> [f64; NUM_PARAMS] {
    let room = room.with(tract, shape);
    let floor = room.floor.map(|least| carry::settings().said.least_area_share * least);
    let by = &file().put;
    let mut shape = *shape;
    tract.calculate(&shape);
    let asked = Asked { at: *at, cents_per_cm: [1.0; COILED], keeps: Some(Mouthful::of(tract)) };
    if asked.tells() {
        let held: Vec<usize> = (0..NUM_PARAMS).filter(|m| kept.contains(m) || !TOLD.contains(m) && !ROOT.contains(m)).collect();
        let how = carry::Tuning { formants: 0, difference_share: by.slope_share, cents_per_range: by.cm_per_range, ..carry::settings().tune.clone() };
        shape = carry::tune_read(tract, &shape, &shape, &asked, &[], floor, &how, &mut |_| Vec::new(), &held, None, &room.bounds).map_or(shape, |put| put.params);
    }
    let Some(wide) = at[COILED].filter(|_| !kept.contains(&HX)) else { return shape };
    let (least, most, began) = (tract.param[HX].min, tract.param[HX].max, shape[HX]);
    let at = |shape: &[f64; NUM_PARAMS], to: f64| -> [f64; NUM_PARAMS] { std::array::from_fn(|m| if m == HX { to } else { shape[m] }) };
    let mut read = |shape: &[f64; NUM_PARAMS]| {
        tract.calculate(shape);
        let tube = tract.tube();
        (file().throat.read(&tube), carry::least_closable_areas(&tube).iter().zip(&floor).all(|(is, least)| is >= least))
    };
    for _ in 0..by.times {
        let step = by.slope_share * (most - least) * if shape[HX] > (least + most) * HALF { -1.0 } else { 1.0 };
        let (now, _) = read(&shape);
        let slope = (read(&at(&shape, shape[HX] + step)).0 - now) / step;
        let weight = (by.cm_per_range / (most - least)).powi(2);
        let to = (shape[HX] + (slope * (wide - now) - weight * (shape[HX] - began)) / (slope * slope + weight)).clamp(room.bounds[HX].0, room.bounds[HX].1);
        let Some(open) = [to, HALF * (to + shape[HX])].into_iter().find(|to| read(&at(&shape, *to)).1) else { break };
        shape[HX] = open;
    }
    shape
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::v24::speaker::Speaker;

    fn own(speaker: &str) -> VocalTract {
        let voices = crate::blend::Voices::read(&crate::blend::voices_file()).unwrap();
        Speaker::read(&voices.file(&crate::blend::synthesis_home(), speaker).unwrap()).unwrap().tract
    }

    fn body() -> VocalTract {
        own("JD2")
    }

    /** A shape's settings are put where its coils and its throat stand as asked, and stay where they already do, its tongue keeping its size. What is
    asked is where the same tongue, as large, stands when it is put toward another shape of the mouth's, a tenth of each setting's range away, so that
    there is one that stands there. */
    #[test]
    fn settings_are_put_where_the_coils_stand() {
        let mut tract = body();
        tract.free_root();
        tract.open_throat();
        let coils = Coils(ema::coils());
        let read = |tract: &mut VocalTract, shape: &[f64; NUM_PARAMS]| -> [f64; COILED + 1] {
            let held = coils.on(tract, shape);
            std::array::from_fn(|k| held.get(k).copied().unwrap_or_else(|| file().throat.read(&tract.tube())))
        };
        let o = tract.shape("o").unwrap();
        let stands = read(&mut tract, &o);
        let elsewhere = std::array::from_fn(|m| {
            let (least, most) = (tract.param[m].min, tract.param[m].max);
            let step = if TOLD.contains(&m) { 0.1 * (most - least) } else { 0.0 };
            if o[m] + step < most { o[m] + step } else { o[m] - step }
        });
        let free = Room { bounds: carry::whole_ranges(&tract), floor: [0.0; QUADRUPLE] };
        let toward = coils.on(&mut tract, &elsewhere);
        let there = put(&mut tract, &o, &std::array::from_fn(|k| toward.get(k).copied()), &[], &free);
        let mut asked = read(&mut tract, &there);
        asked[COILED] = 0.5 * stands[COILED];
        let furthest = asked.iter().zip(&stands).take(COILED).map(|(x, y)| (x - y).abs()).fold(0.0, f64::max);
        assert!(furthest > 0.3, "{furthest:.2} cm: hardly elsewhere");
        tract.calculate(&o);
        let mouth = Mouthful::of(&tract);
        let moved = put(&mut tract, &o, &asked.map(Some), &[], &free);
        let now = read(&mut tract, &moved);
        assert!(now.iter().zip(&asked).all(|(x, y)| (x - y).abs() < 0.05), "{now:.3?} for {asked:.3?}");
        let only_the_coils = put(&mut tract, &o, &std::array::from_fn(|k| asked.get(k).copied().filter(|_| k < COILED)), &[], &free);
        tract.calculate(&only_the_coils);
        assert!(mouth.astray_cm3(&tract).abs() < 1.0, "{:.2} cm3 of a tongue lost", mouth.astray_cm3(&tract));
        assert!(moved[HX] < 0.0, "a throat narrower than any scanned is drawn in: {:.2}", moved[HX]);
        assert_eq!(put(&mut tract, &o, &stands.map(Some), &[], &free), o);
        let i = tract.shape("i").unwrap();
        let mut lower = coils.on(&mut tract, &i);
        lower[2] -= 0.3;
        let only = std::array::from_fn(|k| (k == 2).then(|| lower[k]));
        assert!(put(&mut tract, &i, &only, &[], &free)[TTY] > tract.param[TTY].min + 1.0, "a tip its coil no longer answers to is not run to its end");
    }

    /// A part let go as the engine lets it go is read to come away as far, and as fast, as it was laid to; and one that hardly moves is not read.
    #[test]
    fn a_part_is_read_as_it_comes_away() {
        let (way_cm, tau_s, opens_s) = (0.8, 0.0125, 0.14);
        let gone = |t: f64| {
            let x = ((t - 0.103) / tau_s).max(0.0);
            1.0 - (-x).exp() * (1.0 + x + x.powi(2) / 2.0 + x.powi(3) / 6.0 + x.powi(4) / 24.0)
        };
        let tip = |t: f64, way_cm: f64| -> (f64, Six) { (t, std::array::from_fn(|k| if k == 0 { [0.6, -0.8].map(|way| way * way_cm * gone(t)) } else { [0.0; PAIR] })) };
        let read = |way_cm: f64, by: Articulator| {
            let rows: Vec<(f64, Six)> = (0..40).map(|k| tip(k as f64 * 0.01, way_cm)).collect();
            read().away(&rows, by, (0.05, 0.12), opens_s, 0.35)
        };
        let away = read(way_cm, Articulator::TongueTip).unwrap();
        let fastest_cm_s = crate::parting::fastest() * way_cm / tau_s;
        assert!((away.way_cm - way_cm).abs() < 0.01 && (away.gone_cm - way_cm * gone(opens_s)).abs() < 0.01 && (away.fastest_cm_s - fastest_cm_s).abs() < 0.04 * fastest_cm_s, "{away:?}, {fastest_cm_s}");
        assert!(read(0.2, Articulator::TongueTip).is_none() && read(way_cm, Articulator::Lips).is_none());
    }

    /// A mouth was asked for what it is now while no coil's place has moved by what is heard of it, nor its throat's, nor one more is told.
    #[test]
    fn what_was_asked_is_what_is_asked_until_it_moves() {
        let near = carry::settings().said.again_cents;
        let mut at = At::default();
        (at[1], at[COILED]) = (Some(1.0), Some(2.0));
        let now = Asked { at, cents_per_cm: [100.0; COILED], keeps: None };
        let moved = |k: usize, to: Option<f64>| { let mut was = at; was[k] = to; now.as_asked(&was) };
        assert!(now.as_asked(&at) && moved(1, Some(1.0 + 0.009 * near)) && !moved(1, Some(1.0 + 0.011 * near)));
        assert!(!moved(COILED, Some(2.1)) && !moved(2, Some(0.0)) && !moved(1, None));
    }

    /// A coil away from where it is asked is a miss of so many cents a centimetre, and one nothing tells is none; speakers lie as far apart as they do in the middlemost sound.
    #[test]
    fn a_coil_off_its_place_is_a_miss() {
        let mut tract = body();
        let shape = tract.shape("a").unwrap();
        let stands = Coils(ema::coils()).on(&mut tract, &shape);
        let mut asked = Asked { cents_per_cm: [100.0; COILED], ..Asked::default() };
        assert!(misses(&tract, &asked).is_empty() && !asked.tells());
        for (at, cm) in asked.at.iter_mut().zip(stands) {
            *at = Some(cm - 0.5);
        }
        let missed = misses(&tract, &asked);
        assert!(missed.len() == COILED && missed.iter().all(|cents| (cents - 50.0).abs() < 1e-9), "{missed:?}");
        let apart = apart(&[vec![[0.0; COILED], [2.0; COILED]], vec![[1.0; COILED], [3.0; COILED]], vec![[9.0; COILED]]]).unwrap();
        assert!(apart.iter().all(|cm| (cm - 2.0f64.sqrt()).abs() < 1e-9), "{apart:?}");
    }

    /// A consonant that stands a share of the way its neighbours do is read as going so far with them, whoever says it, though they go half their way and its coils drift with theirs; too few sayings tell nothing.
    #[test]
    fn a_consonant_s_way_with_its_neighbours_is_read() {
        let six = |x: f64| -> Six { [[x, -x]; 6] };
        let half_way = |stands: f64, drift: f64, own: f64| Neighbour { own: six(own), said: six(HALF * (stands + own) + drift) };
        let between = |stands: f64, drift: f64, (a, b): (f64, f64)| Between {
            before: half_way(stands, drift, a),
            at: six(0.2 * stands + 0.7 + 0.8 * HALF * (stands + HALF * (a + b)) + drift),
            after: half_way(stands, drift, b),
        };
        let owns = |stands: f64| (0..20).map(move |n| (stands + (n * 7 % 11) as f64 / 10.0, stands + (n * 5 % 13) as f64 / 10.0));
        let said = |stands: f64| -> Sayings { (six(stands), owns(stands).flat_map(|pair| [-0.4, 0.4].map(|drift| between(stands, drift, pair))).collect()) };
        let (share, stands) = read().goes(&[said(0.0), said(3.0)]).unwrap();
        assert!(share.iter().flatten().all(|share| (share - 0.8).abs() < 0.01), "{share:?}");
        assert!(stands.iter().all(|[front, up]| (front - 0.7).abs() < 0.02 && (up + 0.7).abs() < 0.02), "{stands:?}");
        assert!(read().goes(&[(six(0.0), said(0.0).1[..10].to_vec())]).is_none());
    }

    /// A closure is read where it shuts, and a glide's every part where it is furthest from its neighbours, whenever that is.
    #[test]
    fn a_consonant_is_read_where_it_is_itself() {
        let at = |tip: f64, apart: f64| -> Six { [[0.0, tip], [0.0; PAIR], [0.0, -tip], [0.0, apart], [0.0, 0.0], [0.0; PAIR]] };
        let through = [at(0.1, 1.0), at(0.9, 0.6), at(0.4, 0.2), at(f64::NAN, 0.0)];
        assert_eq!(nearest_shut("tt-alveolar-closure", through.into_iter()), Some(through[1]));
        assert_eq!(nearest_shut("tb-velar-closure", through.into_iter()), Some(through[0]));
        assert_eq!(nearest_shut("ll-labial-closure", through.into_iter()), Some(through[2]));
        assert_eq!(most_itself(through.into_iter(), &at(0.0, 1.0), &at(0.2, 1.2)), Some(at(0.9, 0.2)));
        assert_eq!(most_itself([].into_iter(), &through[0], &through[0]), None);
    }

    /// The throat is read as measured at a measured vowel's place, and between two between them.
    #[test]
    fn a_throat_is_read_between_the_vowels_measured() {
        let place = |ipa: &str| space().place(ipa).unwrap();
        let [i, a] = ["i", "ɑ"].map(|ipa| throat("en-us", place(ipa)).unwrap());
        assert!(i > 2.0 * a, "{i} {a}");
        let between = Place::new(0.5 * (place("i").row + place("ɪ").row), 0.5 * (place("i").column + place("ɪ").column), 0.0);
        let there = throat("en-us", between).unwrap();
        assert!(there < i && there > throat("en-us", place("ɪ")).unwrap(), "{there}");
    }

    /** A lip that rises from 0 to 1 cm over the 100 ms from .1 s, stays, and falls over the 100 from .3 is half up at .15 and half down at
        .35; one that goes 2 mm is not read, nor one that is away for a moment. The medians are of the speakers', each of their own. */
    #[test]
    fn two_consonants_are_timed_by_the_parts_that_make_them() {
        let course = |cm: f64| -> Vec<(f64, Six)> {
            let up = |ms: u32| f64::from(ms.saturating_sub(100).min(100)) - f64::from(ms.saturating_sub(300).min(100));
            let lip = |ms: u32| [[0.0; PAIR], [0.0; PAIR], [0.0; PAIR], [0.0; PAIR], [0.0, cm * up(ms) / 100.0], [0.0; PAIR]];
            (0..=500).step_by(5).map(|ms| (f64::from(ms) / 1000.0, lip(ms))).collect()
        };
        let half_ways = |rows: &[(f64, Six)]| [0.05, 0.45].map(|vowel_s| read().half_way(rows, Articulator::Lips, vowel_s, (0.1, 0.35), 0.25));
        let [up, down] = half_ways(&course(1.0)).map(Option::unwrap);
        assert!((up - 0.15).abs() < 1e-9 && (down - 0.35).abs() < 1e-9, "{up} {down}");
        assert_eq!(half_ways(&course(0.2)), [None; PAIR]);
        let mut lost = course(1.0);
        lost[40].1[4][1] = f64::NAN;
        assert_eq!(half_ways(&lost), [None; PAIR]);
        let said = |next: &[(Next, f64)], gone_s: &[f64], alone_s: &[f64]| Pairs { next_s: next.to_vec(), gone_s: gone_s.to_vec(), alone_s: alone_s.to_vec() };
        let speakers = [
            said(&[(Next::Closure, 0.01), (Next::Closure, 0.02), (Next::Closure, 0.03), (Next::Lateral, 0.04)], &[0.02, 0.03, 0.04], &[-0.01]),
            said(&[(Next::Closure, 0.05)], &[0.06], &[0.0, 0.01, 0.02]),
            said(&[(Next::Closure, 0.0)], &[0.0], &[-0.02]),
        ];
        let next_s = BTreeMap::from([(Next::Closure, 0.02), (Next::Lateral, 0.04)]);
        assert_eq!(Together::of(&speakers, 1), Some(Together { next_s, gone_s: 0.03, alone_s: -0.01, sayings: 6 }));
        assert_eq!(Together::of(&[said(&[], &[], &[0.0])], 1), None);
    }

    /// A body whose sounds stand as the speakers' do, all a way off, has its middle place that way off.
    #[test]
    fn a_middle_place_is_the_one_its_sounds_agree_on() {
        let mut tract = body();
        let coils = Coils(ema::coils());
        let own = [("a(1)", tract.shape("a").unwrap()), ("o(1)", tract.shape("o").unwrap()), ("u(1)", tract.shape("u").unwrap())];
        let sounds = own.iter().map(|(name, shape)| (said_of(name).unwrap().0.to_string(), Stands { sayings: 1, held: vec![coils.on(&mut tract, shape).map(|cm| cm - 1.0)] })).collect();
        let middle = Measured { corpus: String::new(), apart: [1.0; COILED], sounds, goes: BTreeMap::new(), together: None }.middle(&mut tract, &own).unwrap();
        assert!(middle.iter().all(|cm| (cm - 1.0).abs() < 1e-9), "{middle:?}");
    }
}
