/*
    VocalTractLab 2.4's rules for making a gestural score of a segment sequence (GesturalScore::createFromSegmentSequence
    and createPitchGestures), 2.3's (src/segments.rs) as 2.4 rewrote them. The sequence made plain SAMPA (pauses joined,
    100 ms of pause at each end, affricates split); lung pressure for each run of phones between pauses, rising before
    it by its first phone's kind and falling so that it reaches 200, 150 or 100 Pa as its last phone (voiced, a plosive,
    a fricative) ends; modal phonation and a schwa beneath; each vowel's gesture and each diphthong's two timed from its
    neighbours (Birkholz's regressions on the previous vowel and the consonants between); a fricative's oral and glottal
    gestures, /h/'s and the glottal stop's, the lateral's; then the plosives and nasals, their closing gestures and the
    nasals' velic openings placed by 2.4's searches -- each boundary moved 2.5 ms at a time, the score's curves and the
    tract's geometry computed at each, until the closure (the port's opening) begins and ends where the segment says,
    a release's time constant shortened until it opens on time. F0 from the segments' own f0_20%_Hz, f0_50%_Hz and
    f0_80%_Hz where any is given (a glottal stop a dip), else the tier as it was. Each expression in the C++'s order.
    The phones and their classes are languages/phones.json's (src/inventory.rs), each phone's own numbers its `rules`
    "2.4"; the rules' numbers languages/rules-2.4.json (src/rules.rs). */
use super::gestural::{moved, put, time_to_step_response_value_s, way_cm, GesturalScore, CURVE_SAMPLING_RATE, DEFAULT_TIME_CONSTANT_S, MIN_GESTURE_DURATION_S, VELIC_CLOSING_TIME_CONSTANT_S, VELIC_OPENING_TIME_CONSTANT_S};
use super::gestural::{F0, GLOTTAL_SHAPE, LIP, LUNG_PRESSURE, TONGUE_BODY, TONGUE_TIP, VELIC, VOWEL};
use super::flesh::{follows_s, stands_by};
use super::tissue::muscled_per_s;
use super::tract::{VocalTract, NUM_PARAMS, SETTLES, VO};
use super::tube::{self, Articulator, Tube};
use crate::crossings::{Crossing, CROSSES};
use crate::environment;
use crate::gestural::{f0_hz, f0_st, Gesture};
use crate::hisses;
use crate::inventory::{inventory, manner, phone, Airstream, Breath, Kind, Manner, Movement, Phonation, Phone, Second};
use crate::joined::Joined;
use crate::leans::{upright, Leans, Lever};
use crate::made;
use crate::parting::{BREATH, HALF_WAY_TAUS};
use crate::rules::rules24;
use crate::segments::{atof, is_alveolar, is_diphthong, is_fricative, is_lateral, is_nucleus, is_plosive, is_voiced, is_voiceless_oral_plosive, is_vowel, tier_of, diphthong_shapes_on, said_shape, vowel_shape_on, Segment};
use musebots_registry::arithmetic::{HALF, PAIR, TWO};

fn gesture(duration_s: f64, d_val: f64, s_val: &str, tau_s: f64, neutral: bool) -> Gesture {
    Gesture { duration_s, d_val, slope: 0.0, s_val: s_val.to_string(), tau_s, neutral }
}

/// The plain sequence: names, durations, what breaks their voice, how each is gone to and whether it is stressed, with SegmentSequence's times (sums in order; 0 for an index out of it).
#[derive(Default)]
struct Plain {
    name: Vec<String>,
    duration: Vec<f64>,
    breaks: Vec<Breaks>,
    goes: Vec<Option<Goes>>,
    nose_s: Vec<Option<f64>>,
    joined: Vec<Joined>,
    leans: Vec<Leans>,
    stress: Vec<u8>,
    crosses: Vec<Option<Crossing>>,
}

/// The shape a language's body has of its own for a lateral as the vowels beside it have theirs, where it has one.
fn drawn_as(name: &str, has: impl Fn(&str) -> bool) -> Option<String> {
    Some(said_shape(name, 1)).filter(|own| is_lateral(name) && has(own))
}

/// The shapes of the sounds that lean, laid on the tract beside their own, under their own names (`Leans::named`); a consonant's in each of its contexts, shut again as it was (`made::leaning`), or left its own where it cannot be.
fn lean(sq: &Plain, vt: &mut VocalTract) {
    let mut on: Option<VocalTract> = None;
    for (name, leans) in sq.name.iter().zip(&sq.leans).filter(|(_, leans)| leans.mouth().next().is_some()) {
        let has = |x: &str| vt.shape(x).is_some();
        let one = drawn_as(name, has).or_else(|| vowel_shape_on(name, has));
        let shapes: Vec<String> = one.map(|shape| vec![shape]).or_else(|| diphthong_shapes_on(name, has).map(Vec::from)).unwrap_or_default();
        for shape in shapes {
            let (own, weight) = (leans.named(&shape), vt.weights.get(&shape).copied());
            let Some(mut stands) = vt.shape(&shape).filter(|_| vt.shape(&own).is_none()) else { continue };
            leans.mouth().for_each(|(m, by)| stands[m] = (stands[m] + by).clamp(vt.param[m].min, vt.param[m].max));
            weight.map(|w| vt.weights.insert(own.clone(), w));
            vt.shapes.push((own, stands));
        }
        let consonant = phone(name).filter(|p| matches!(p.manner, Some(Manner::Plosive | Manner::Nasal | Manner::Fricative)));
        for shape in consonant.iter().flat_map(|p| p.closure.iter().chain(&p.oral).chain(p.drawn.values())) {
            let beside: Vec<(String, _)> = vt.shapes.iter().filter_map(|(name, stands)| Some((name.strip_prefix(shape.as_str()).filter(|rest| rest.starts_with('(') && hisses::asked_for(rest))?.to_string(), *stands))).collect();
            for (beside, stands) in beside {
                let own = leans.named(shape) + &beside;
                if vt.shape(&own).is_some() { continue }
                if let Ok(leant) = made::leaning(on.get_or_insert_with(|| vt.clone()), shape, stands, leans.mouth()) {
                    vt.shapes.push((own, leant));
                }
            }
        }
    }
}

/// The name of a consonant's shape as the segment `i` leans, where its tract has it so in every context; its own where not.
fn leant(sq: &Plain, vt: &VocalTract, i: usize, shape: &str) -> String {
    let own = sq.leans[i].named(shape);
    if made::CONTEXTS.iter().all(|context| vt.shape(&format!("{own}({context})")).is_some()) { own } else { shape.to_string() }
}

/**
    Where each segment is drawn to by another of its articulator's in its cluster, as far as three phones off with nothing but phones
    of the ridge between; by the later of two. The tip cannot be in two places at once, and goes where the next sound needs it: in
    three Americans, a [t], [d] or [n] stands as far forward before a [θ] or [ð] as that does, and before an [ʃ] or an [ɹ] as
    far back as the speaker's own [ʃ] (the articulograph of USC-TIMIT; research/VOICE_RUNNING_SPEECH.md, "Places"). */
fn drawn(sq: &Plain) -> Vec<Option<&'static str>> {
    let mut drawn = vec![None; sq.len()];
    for (i, name) in sq.name.iter().enumerate() {
        let Some(draws) = phone(name).map(|p| &p.draws) else { continue };
        let to = [(&draws.before, (0..i).rev().collect::<Vec<usize>>()), (&draws.after, (i + 1..sq.len()).collect())];
        for (place, beside) in to {
            let Some(place) = place else { continue };
            beside.into_iter().take(3).take_while(|&k| is_alveolar(&sq.name[k])).for_each(|k| drawn[k] = Some(place.as_str()));
        }
    }
    drawn
}

/// A phone's shape where it stands: at the place it is drawn to, where it is drawn so and the tract has it there; else its own.
fn placed<'a>(vt: &VocalTract, ph: &'a Phone, own: &'a Option<String>, drawn: Option<&str>) -> &'a str {
    let there = drawn.and_then(|place| ph.drawn.get(place)).filter(|shape| made::CONTEXTS.iter().all(|context| vt.shape(&format!("{shape}({context})")).is_some()));
    there.or(own.as_ref()).map_or("", String::as_str)
}

/// The label of how long before a nasal the nose is half open for it (nasals.rs; s).
const NOSE: &str = "nose_half_open_s";

/// When the nose is half open for a nasal, as its segment's labels.
pub fn nose_labels(half_s: Option<f64>) -> Vec<(String, String)> {
    half_s.map(|s| (NOSE.to_string(), s.to_string())).into_iter().collect()
}

/**
    How recorded speakers break their voice for a consonant (timing.rs; s), given a segment by its labels: how long after
    its beginning the voice stops and how long after its end the voice is back; a plosive's voice onset time, from its
    release until then, where a voice follows; how long a plosive's or an affricate's closure is held, where none does; how
    long after a phrase's last voiced sound's end the voice stops, or after its last plosive's or hiss's end the breath behind
    it has fallen by half; and how much of a voiced fricative is voiced (0 to 1): its beginning after a voiced sound, its end
    after another. `arrives_s` is the body's own: how long after the breath of a run of sounds begins to rise the voice in its
    first sound, or after it, is there, and `waits_cm` how far beyond the modal gap the folds wait for one in the first
    (crate::parting, `Returns::arrives`). */
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Breaks {
    pub stops_s: f64,
    pub back_s: f64,
    pub onset_s: Option<f64>,
    pub closed_s: Option<f64>,
    pub fades_s: Option<f64>,
    pub breath_s: Option<f64>,
    pub voiced: Option<f64>,
    pub arrives_s: Option<f64>,
    pub waits_cm: Option<f64>,
}

impl Breaks {
    const STOPS: &'static str = "voice_stops_s";
    const BACK: &'static str = "voice_back_s";
    const ONSET: &'static str = "voice_onset_s";
    const CLOSED: &'static str = "closed_s";
    const FADES: &'static str = "voice_fades_s";
    const BREATH: &'static str = "breath_halves_s";
    const VOICED: &'static str = "voiced_share";
    const ARRIVES: &'static str = "voice_arrives_s";
    const WAITS: &'static str = "folds_wait_cm";

    /// As a segment's labels.
    pub fn labels(&self) -> Vec<(String, String)> {
        let label = |key: &str, x: f64| (key.to_string(), x.to_string());
        let given = [(Self::STOPS, Some(self.stops_s)), (Self::BACK, Some(self.back_s)), (Self::ONSET, self.onset_s), (Self::CLOSED, self.closed_s), (Self::FADES, self.fades_s), (Self::BREATH, self.breath_s), (Self::VOICED, self.voiced), (Self::ARRIVES, self.arrives_s), (Self::WAITS, self.waits_cm)];
        given.into_iter().filter_map(|(key, x)| Some(label(key, x?))).collect()
    }

    /// A closure and a voice onset time as many times as long, with the sound they are of; how fast the voice stops and comes back is the body's.
    pub fn stretched(self, times: f64) -> Breaks {
        Breaks { onset_s: self.onset_s.map(|s| times * s), closed_s: self.closed_s.map(|s| times * s), ..self }
    }

    /**
        The same with `voicing` of what a voiced fricative has voiceless (0 to 1) voiced too; and voiced throughout where
        what is left of that is less than half of the shortest a voice can be gone (`gone_s`): its speakers' law is a mean
        over many, and folds that cannot stop so briefly go on or stop for longer, whichever is nearer. */
    pub fn voiced_for(self, voicing: f64, lasts_s: f64, gone_s: f64) -> Breaks {
        let whole = |share: f64| {
            let gone = (1.0 - voicing) * (1.0 - share);
            if gone * lasts_s < HALF * gone_s { 1.0 } else { 1.0 - gone }
        };
        Breaks { voiced: self.voiced.map(whole), ..self }
    }

    fn of(segment: &Segment) -> Breaks {
        let read = |key: &str| segment.label(key).and_then(|x| x.parse().ok());
        Breaks { stops_s: read(Self::STOPS).unwrap_or(0.0), back_s: read(Self::BACK).unwrap_or(0.0), onset_s: read(Self::ONSET), closed_s: read(Self::CLOSED), fades_s: read(Self::FADES), breath_s: read(Self::BREATH), voiced: read(Self::VOICED), arrives_s: read(Self::ARRIVES), waits_cm: read(Self::WAITS) }
    }
}

/**
    How recorded speakers go from one voiced sound to the next (crate::resonances `Moves`; s), given a segment by its
    labels: the time constant they go in, how long after its beginning they are half way to it, and of its second part, a
    diphthong's, how long after its beginning they are half way to that and in which time constant. */
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Goes {
    pub tau_s: f64,
    pub half_s: f64,
    pub second: Option<(f64, f64)>,
}

impl Goes {
    const TAU: &'static str = "goes_tau_s";
    const HALF: &'static str = "goes_half_s";
    const SECOND: &'static str = "goes_second_s";
    const SECOND_TAU: &'static str = "goes_second_tau_s";

    /// As a segment's labels.
    pub fn labels(&self) -> Vec<(String, String)> {
        let given = [(Self::TAU, Some(self.tau_s)), (Self::HALF, Some(self.half_s)), (Self::SECOND, self.second.map(|x| x.0)), (Self::SECOND_TAU, self.second.map(|x| x.1))];
        given.into_iter().filter_map(|(key, x)| Some((key.to_string(), x?.to_string()))).collect()
    }

    fn of(segment: &Segment) -> Option<Goes> {
        let read = |key: &str| segment.label(key).and_then(|x| x.parse().ok());
        Some(Goes { tau_s: read(Self::TAU)?, half_s: read(Self::HALF)?, second: read(Self::SECOND).zip(read(Self::SECOND_TAU)) })
    }

}

impl Plain {
    /// A sound put in at i, its voice broken and its stress as the segment it is of says; or a pause, of none.
    fn insert(&mut self, i: usize, name: &str, duration_s: f64, of: Option<&Segment>) {
        self.name.insert(i, name.to_string());
        self.duration.insert(i, duration_s);
        self.breaks.insert(i, of.map(Breaks::of).unwrap_or_default());
        self.goes.insert(i, of.and_then(Goes::of));
        self.nose_s.insert(i, of.and_then(|s| s.label(NOSE)).and_then(|x| x.parse().ok()));
        self.joined.insert(i, of.map(Joined::of).unwrap_or_default());
        self.leans.insert(i, of.map(Leans::of).unwrap_or_default());
        self.stress.insert(i, of.and_then(|s| s.label("stress")).and_then(|x| x.parse().ok()).unwrap_or_default());
        self.crosses.insert(i, of.and_then(|s| s.label(CROSSES)).and_then(Crossing::of));
    }
    fn remove(&mut self, i: usize) {
        self.name.remove(i);
        self.duration.remove(i);
        self.breaks.remove(i);
        self.goes.remove(i);
        self.nose_s.remove(i);
        self.joined.remove(i);
        self.leans.remove(i);
        self.stress.remove(i);
        self.crosses.remove(i);
    }
    fn len(&self) -> usize {
        self.name.len()
    }
    fn begin(&self, i: i64) -> f64 {
        let mut t = 0.0;
        if i >= 0 && (i as usize) < self.len() {
            for k in 0..i as usize {
                t += self.duration[k];
            }
        }
        t
    }
    fn end(&self, i: i64) -> f64 {
        let mut t = 0.0;
        if i >= 0 && (i as usize) < self.len() {
            for k in 0..=i as usize {
                t += self.duration[k];
            }
        }
        t
    }
    /// When the voice of the last sound of a run ends, or its own hiss where it has none.
    fn fades_s(&self, i: usize) -> f64 {
        self.end(i as i64) + self.breaks[i].fades_s.unwrap_or(0.0)
    }

    fn total(&self) -> f64 {
        let mut t = 0.0;
        for d in &self.duration {
            t += d;
        }
        t
    }
    /// How much of the sound at i is voiced (s): of a voiced fricative what its speakers voice (`Breaks::voiced`), of a voiceless sound nothing.
    fn voiced_s(&self, i: usize) -> f64 {
        if is_voiced(&self.name[i]) { self.breaks[i].voiced.unwrap_or(1.0) * self.duration[i] } else { 0.0 }
    }
    /// Whether the sound at i hisses, at the mouth or at the folds.
    fn hisses(&self, i: usize) -> bool {
        matches!(manner(&self.name[i]), Some(Manner::Fricative | Manner::GlottalFricative))
    }
    /// Whether some of the sound at i is a consonant without voice, its folds apart: not shut, as a glottal stop's and an ejective's are.
    fn silent(&self, i: usize) -> bool {
        let breath = phone(&self.name[i]).is_some_and(|p| p.kind == Kind::Consonant && p.manner != Some(Manner::GlottalStop) && !shut(p));
        breath && self.voiced_s(i) < self.duration[i]
    }
    /// The voice onset time of the plosive at i, `ph` (s): as its speakers', or as long as its folds are shut over the air it moves; else by the rules, Birkholz's regression on its segment's duration, bounded, or as given; a voiceless one's times `aspirated`.
    fn onset_s(&self, i: usize, ph: &Phone, aspirated: f64) -> f64 {
        let v = ph.rules.v24.as_ref().expect("a plosive's 2.4 numbers");
        let by_rule = || match (v.vot_regression, v.vot_limit_s) {
            (Some([a, b]), Some(limit)) => {
                let x = (self.end(i as i64) - self.begin(i as i64)).min(limit);
                a * x * x + b * x
            }
            _ => v.vot_s.unwrap_or(0.0),
        };
        let shut_s = ph.articulator.filter(|_| shut(ph)).and_then(|a| inventory().airstreams.shut_s.get(&a)).copied();
        let onset_s = shut_s.or(self.breaks[i].onset_s).unwrap_or_else(by_rule);
        if ph.voiced == Some(true) { onset_s } else { onset_s * aspirated }
    }
    /// When the plosive at i lets go as its speakers do: `onset_s` before their voice is back, or held as long as they hold it; none where they do not say.
    fn lets_go_s(&self, i: usize, onset_s: f64) -> Option<f64> {
        let own = self.breaks[i];
        match (own.onset_s, own.closed_s) {
            (Some(_), _) => Some(self.end(i as i64) + own.back_s - onset_s),
            (None, closed) => closed.map(|s| self.begin(i as i64) + s),
        }
    }
    /**
        How the sound at i, a run's first, begins: a vowel, or the end of a glottal stop, a hiss, and a plosive's release each
        first heard where the breath has come to what it is measured at there; and the breath sooner where the voice wanted in
        it, or after it, would else come too late, which arrives so long after the breath begins. */
    fn first_heard(&self, i: usize, aspirated: f64, breath: &Breath) -> FirstHeard {
        let (name, begin, end) = (self.name[i].as_str(), self.begin(i as i64), self.end(i as i64));
        let (ph, by) = (phone(name), manner(name));
        if by == Some(Manner::GlottalStop) || is_nucleus(name) {
            return FirstHeard { at_s: if is_nucleus(name) { begin } else { end }, led_s: breath.takes_s(breath.vowel_at), shut: true, voice_s: None };
        }
        let after = self.get(i as i64 + 1).filter(|next| is_voiced(next));
        let (heard_s, share, voice_s) = match ph {
            Some(ph) if by == Some(Manner::Plosive) => {
                let onset_s = self.onset_s(i, ph, aspirated);
                let let_go_s = self.lets_go_s(i, onset_s).unwrap_or(end - onset_s).min(end);
                (let_go_s, breath.burst_at, after.map(|_| let_go_s + onset_s))
            }
            _ if self.silent(i) && is_voiced(name) => (begin, breath.hiss_at, Some((end - self.voiced_s(i)).max(begin + breath.voice_after_s))),
            _ if self.silent(i) => (begin, breath.hiss_at, after.map(|_| end + self.breaks[i].back_s)),
            _ => (begin, 0.0, Some(begin + breath.voice_after_s)),
        };
        let led_s = voice_s.map_or(0.0, |voice_s| heard_s - voice_s + self.breaks[i].arrives_s.unwrap_or(0.0));
        FirstHeard { at_s: heard_s, led_s: led_s.max(breath.takes_s(share)), shut: false, voice_s: voice_s.filter(|_| is_voiced(name)) }
    }
    /// How the consonant at i lets go: as its articulator is measured to go; where that was not measured, in `tau` (s).
    fn release(&self, i: usize, tau: f64) -> Release {
        let by = phone(&self.name[i]).and_then(|p| inventory().releases.movements.get(&p.articulator?));
        let passed = matches!(manner(&self.name[i]), Some(Manner::Nasal | Manner::Lateral));
        by.map_or(Release::Within(tau), |by| Release::Measured(by.out_of(passed)))
    }
    /// The name at i, None out of the sequence.
    fn get(&self, i: i64) -> Option<&str> {
        if i >= 0 && (i as usize) < self.len() {
            Some(self.name[i as usize].as_str())
        } else {
            None
        }
    }
}

/**
    What a reading asks of the rules beyond 2.4's own (`Laying::default`, nothing).

    `onset`: A factor on each voiceless plosive's voice onset time (a manner's aspiration).

    `breath_lead`: How long before each run of sounds its lung pressure begins (s), whatever the run's first sound and no
    sooner than the score's start or the run before allows, in the place of the rules' own leads, which are made for a
    glottis that swings by formula (crate::manner, "the breath's lead").

    `breath_hold`: How long after each run's last sound has ended its lung pressure begins to fall (s), in the place of the
    rules' fall: a sigh's.

    `breath_ends`: How long before the end of each run's voice (`Run::fades_s`) its lung pressure is let go (s), where
    `breath_hold` states nothing, in the place of the rules' fall: as long as the body's voice takes to end so
    (crate::parting, `Returns::ends_s`), so that the lungs keep what they have left. A run that ends on a plosive or a hiss is
    let go so that its pressure has fallen by half when its speaker's is measured to have (`Breaks::breath_s`): a last
    plosive has its breath behind it until after its burst.

    `rising`: Each run's lung pressure rising as people's is measured to at an utterance's beginning (languages/phones.json
    `breath`), in the place of the rules' step, full before the first sound: begun as long before a first hiss, a first
    plosive's release and a first vowel as it takes to come to what it is measured at there, the folds shut over it until
    that vowel; and before any sound's voice as long as this body's takes to arrive on it (`Breaks::arrives_s`); but once the
    run before has ended, and quicker where that is late.

    `standing`: A run's last vowel held until its last sound is let go (`vowels`). Each fricative's and lateral's constriction
    standing from its segment's beginning to its end, placed by the
    search that places a plosive's closure, in the place of the rules' gesture about the segment's bounds: that one stands
    70 ms before the segment and lets go 60 ms before its end, so that of a segment of 60 ms it reaches two thirds of its
    way, and the sound is a vowel's with its breath let through. And each constriction let go as its articulator is measured
    to go (languages/phones.json `releases`): from where it was stopped, not from what its muscles aim it at beyond that, and
    in its own time, in the place of the rules' time constants, which open a [b] or [g] between open vowels several times as fast.
    And the nose as open from a nasal into an [h], which needs it shut no more than a vowel does, where the rules shut it as for a hiss of the mouth's.

    `parted`: The folds left modal through every plosive and hiss, for whoever lays their partings on the curves
    (crate::parting), in the place of the rules' gestures, made for a glottis that swings by formula. */
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Laying {
    pub onset: f64,
    pub breath_lead: Option<f64>,
    pub breath_hold: Option<f64>,
    pub breath_ends: Option<f64>,
    pub rising: bool,
    pub standing: bool,
    pub parted: bool,
}

impl Default for Laying {
    fn default() -> Laying {
        Laying { onset: 1.0, breath_lead: None, breath_hold: None, breath_ends: None, rising: false, standing: false, parted: false }
    }
}

/**
    A stretch of plosives and fricatives without voice, [h] among them, as the rules laid it, on the score's own time (s):
    when the voice stops in its first -- as the breath begins, where it begins a run of sounds -- and when it is back after
    its last, none where it ends the run; where its last is a plosive, its voice onset time, and an [h] or another the breath goes freely through, which is a plosive's
    breath with no release before it, how long that breath lasts, as after the release of one that ends the run, until its
    speaker's is measured to have halved; what hisses in it; whether its first shuts the mouth; and whether the breath
    goes freely through the mouth or the nose in any of it, as in an [h] and a voiceless nasal. */
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Stretch {
    pub stops_s: f64,
    pub back_s: Option<f64>,
    pub onset_s: Option<f64>,
    pub hisses: Vec<String>,
    pub shuts: bool,
    pub open: bool,
}

impl Stretch {
    /// Whether the breath goes freely through the mouth or the nose as its folds part: before a mouth that shuts, and in what never narrows it.
    pub fn begins_freely(&self) -> bool {
        self.shuts || self.open
    }
}

/// A hiss with a voice in it, a voiced fricative, an [ɦ], or a sound held breathy: what of it is voiced, on the score's own time (s); and where it begins a run, when its voice is there, the folds together until then, since parted ones that would go on swinging do not begin to.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Breathy {
    pub name: String,
    pub begin_s: f64,
    pub end_s: f64,
    pub voice_s: Option<f64>,
}

/// A run of sounds between two pauses, on the score's own time (s): when its breath begins, how long it takes to its peak where it rises as people's (`Laying::rising`), when it is let go, when its voice, or its last voiceless sound's hiss, ends, how long a mouth shut for its last voiced plosive has been so by then, and where its first sound has a voice, how far beyond the modal gap its folds wait for it (cm) and until when.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Run {
    pub breath_s: f64,
    pub rises_s: f64,
    pub let_go_s: f64,
    pub fades_s: f64,
    pub shut_s: Option<f64>,
    pub waits: Option<(f64, f64)>,
}

/// How a run's first sound begins (s): when it is first heard, on the score's own time, how long before that its breath begins to rise, whether the folds are shut over it until then, and when its own voice is to be there, where the breath is to set that going.
struct FirstHeard {
    at_s: f64,
    led_s: f64,
    shut: bool,
    voice_s: Option<f64>,
}

/**
    A run whose mouth is set before its breath begins: its first and last sounds, when the last run's end leaves the mouth
    free, when its own breath begins, and when it is first heard, on the score's own time (s). Speakers who know what they
    will say have their mouths set for it 300 to 500 ms before they begin (S. Tilsen, P. Spincemaille, B. Xu, P. Doerschuk,
    W.-M. Luh, E. Feldman & Y. Wang 2016, "Anticipatory posturing of the vocal tract reveals dissociation of speech movement
    plans from linguistic units", PLoS ONE 11(1), e0146813, doi:10.1371/journal.pone.0146813); one that moves under the
    breath, its lips or tongue shut, presses the air there up over the lungs' own. */
#[derive(Clone, Copy, Debug)]
struct Posed {
    first: usize,
    last: usize,
    free_s: f64,
    breath_s: f64,
    heard_s: f64,
}

impl Posed {
    /// When the movement to the run's first posture begins and when it is there (s): there as the breath begins, `longest_s` after it began; where the last run leaves less, in `lead_s` from its end, or by when it is heard; the first run's stands from the score's beginning.
    fn moves(&self, lead_s: f64, longest_s: f64) -> (f64, f64) {
        let from = if self.free_s > 0.0 { (self.breath_s - longest_s).max(self.free_s) } else { 0.0 };
        (from, self.breath_s.max((from + lead_s).min(self.heard_s)))
    }
}

/**
    A silence, as the mouth moves in it (s, the score's): from when it is free, the sounds before it let go and faded; and by
    when it is set for those after it, as their breath begins, none where none come after. */
#[derive(Clone, Copy, Debug)]
struct Rest {
    free_s: f64,
    set_s: Option<f64>,
}

/// The longest one movement of the mouth takes where nothing hurries it (s).
pub(crate) const UNHURRIED_S: f64 = 0.5;

/// How near the slowest pace that is in time a movement in a silence is taken at (s).
const UNHURRIED_WITHIN_S: f64 = 0.001;

/// The time constant of a movement that takes so long (s).
fn unhurried_tau_s(takes_s: f64) -> f64 {
    takes_s.min(UNHURRIED_S) / rules24().closing.return_taus
}

/// The folds shut over a sound, a glottal stop or an ejective, on the score's own time (s): when the voice stops for it, and when it is back.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Shut {
    pub stops_s: f64,
    pub back_s: f64,
}

/// A sound whose air something moves beside the lungs, on the score's own time (s): what does, while its mouth is shut, or narrowed: from when, and until when; and when its walls' muscles let go, with its folds where those are shut.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Moved {
    pub by: Airstream,
    pub begin_s: f64,
    pub until_s: f64,
    pub lets_go_s: f64,
}

/// What the rules laid that is then laid on the curves: for the folds' partings (crate::parting), each stretch of voiceless sounds, each hiss with a voice in it, each run, each time they are shut, and each creaky sound, from when until when; and each sound's air moved beside the lungs' (crate::airstreams).
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Laid {
    pub stretches: Vec<Stretch>,
    pub breathy: Vec<Breathy>,
    pub runs: Vec<Run>,
    pub shut: Vec<Shut>,
    pub creaky: Vec<(f64, f64)>,
    pub moved: Vec<Moved>,
}

impl Laid {
    /// Which run `s` lies in (s, the score's), or in the silence after: the last whose breath has begun.
    pub fn run_at(&self, s: f64) -> Option<usize> {
        self.runs.iter().rposition(|run| run.breath_s <= s)
    }

    /// The share of its peak a run's breath has come to at `s` (s, the score's): all of it but while it rises.
    pub fn risen(&self, s: f64) -> f64 {
        let rising = self.runs.iter().find(|run| s >= run.breath_s && s < run.breath_s + run.rises_s);
        rising.map_or(1.0, |run| inventory().breath.risen((s - run.breath_s) / run.rises_s))
    }
}

/// Whether a sound's folds are shut over the air it moves.
fn shut(p: &Phone) -> bool {
    p.airstream.is_some_and(|a| a.shut)
}

/// Whether a consonant's shape shuts the mouth: not a hiss's or an approximant's, nor the lip on the teeth, whose gaps it leaves (crate::hisses).
fn shuts(shape: &str) -> bool {
    upright(shape).split('(').next().is_some_and(|name| name.ends_with("closure"))
}

/// How a closing gesture lets go of its closure: in a time constant (s), quickened until it opens by the closure's end; or as its articulator is measured to go (languages/phones.json `releases`).
#[derive(Clone, Copy)]
enum Release {
    Within(f64),
    Measured(Movement),
    Unhurried(f64, Option<Movement>),
}

impl Release {
    /// The same into a silence: let go at its end and drawn away in one movement as slow as that gives it time for.
    fn into_rest(self, rest: Option<Rest>) -> Release {
        let Some(rest) = rest else { return self };
        let tau_s = unhurried_tau_s(rest.set_s.map_or(UNHURRIED_S, |s| s - rest.free_s));
        match self {
            Release::Within(tau) | Release::Unhurried(tau, _) => Release::Unhurried(tau_s.max(tau), None),
            Release::Measured(by) => Release::Unhurried(tau_s, Some(by)),
        }
    }
}

/// How near a constriction's instants are found (s), a fifth of what lies between two samples of its curves; how near its place on its way (a share of it); and how near the time constant it is let go in (s).
const INSTANT_S: f64 = 0.2 / CURVE_SAMPLING_RATE as f64;
const PLACE: f64 = 1.0 / 256.0;
const PACE_S: f64 = 0.0001;

/// How many straight lines the breath's rise is laid in (languages/phones.json `breath`).
const RISE_LINES: usize = 4;

/// A constriction is reached where its area is within this of its narrowest.
const REACHED_WITHIN: f64 = 0.02;

/// Where a constriction stands from an instant on (s, the score's): the share of its way from the vowel about it to its shape, no further past what stops its articulator than people press theirs.
#[derive(Clone, Copy)]
struct Held {
    from_s: f64,
    share: f64,
}

/// What a constriction is held to: no wider than this (cm2), near where it is made, so far behind the teeth (cm), or anywhere its articulator is.
#[derive(Clone, Copy)]
struct Narrow {
    cm2: f64,
    at: Look,
    shuts: bool,
}

impl Narrow {
    /// Where it is looked for as it is let go: where its walls meet, as flesh that has met leaves it.
    fn left(&self) -> Look {
        Look { met: self.shuts, ..self.at }
    }
}

/**
    Where a constriction is looked for: near where it is made, so far behind the teeth (cm), or anywhere its articulator is;
    and as what: where the score asks its walls to be, or (`walls`) where they stand as they follow it; and whether they have
    met, and it is as open as flesh that has leaves it (v24::flesh). */
#[derive(Clone, Copy, Default)]
struct Look {
    behind_teeth_cm: Option<f64>,
    walls: bool,
    met: bool,
}

/// The furthest from `from` towards `to` that `holds` does, which does at the one and not at the other, to `within`.
fn furthest((mut from, mut to): (f64, f64), within: f64, mut holds: impl FnMut(f64) -> bool) -> f64 {
    while (to - from).abs() > within {
        let middle = HALF * (from + to);
        *(if holds(middle) { &mut from } else { &mut to }) = middle;
    }
    from
}

/// The narrowest section at the articulator of `tier` (`GesturalScore::narrowest`) of a tract shaped by each of `asked` with its weight, and placed as by the last.
fn bounded_by(vt: &mut VocalTract, tier: usize, asked: &[(f64, [f64; NUM_PARAMS])], look: Look) -> (f64, f64) {
    let (mut t, mut incisor_cm) = (Tube::new(), 0.0);
    let mut stands = [0.0; tube::NUM_PHARYNX_MOUTH_SECTIONS];
    for (weight, params) in asked {
        vt.calculate(params);
        let geometry = vt.tube();
        t.set_from_tract(&geometry);
        incisor_cm = geometry.incisor_pos_cm;
        let shut = |ts: &tube::Section| if look.met { ts.pressed_cm2 + ts.clings_cm2 } else { ts.pressed_cm2 / SETTLES };
        stands.iter_mut().zip(&t.section[tube::FIRST_PHARYNX_SECTION..]).for_each(|(open, ts)| *open += weight * (ts.area_cm2 - shut(ts)));
    }
    let sections = &t.section[tube::FIRST_PHARYNX_SECTION..tube::FIRST_PHARYNX_SECTION + tube::NUM_PHARYNX_MOUTH_SECTIONS];
    let mut tip = 0.0;
    for ts in sections {
        if ts.articulator == Articulator::Tongue {
            tip = ts.pos_cm + ts.length_cm;
        }
    }
    let region = tip - rules24().closing.tongue_tip_region_cm;
    let held = |ts: &tube::Section| {
        let pos = ts.pos_cm + HALF * ts.length_cm;
        match tier {
            LIP => ts.articulator == Articulator::LowerLip,
            TONGUE_TIP => ts.articulator == Articulator::Tongue && pos > region,
            _ => ts.articulator == Articulator::Tongue && pos < region,
        }
    };
    let bounded = sections.iter().zip(stands).filter(|(ts, _)| held(ts)).map(|(ts, open)| (open.max(tube::MIN_AREA_CM2), incisor_cm - ts.pos_cm - HALF * ts.length_cm));
    let near = |place: f64| look.behind_teeth_cm.map_or(0.0, |made| (place - made).abs());
    let nearest = bounded.clone().map(|(_, place)| near(place)).fold(f64::INFINITY, f64::min);
    let reach = nearest.max(inventory().hisses.stands_within_cm);
    bounded.filter(|(_, place)| near(*place) <= reach).fold((f64::INFINITY, 0.0), |least, one| if one.0 < least.0 { one } else { least })
}

/// The tract closed, as the rules have it: narrower than so many times the tube's least area, wherever its articulator is.
fn closed() -> Narrow {
    Narrow { cm2: rules24().closing.closed_area_factor * tube::MIN_AREA_CM2, at: Look::default(), shuts: true }
}

/// Whether a sound needs no shut nose: a vowel, a glide, an [l], and an [h] or a glottal stop, which the folds make whatever stands open above them.
fn leaves_the_nose(name: &str) -> bool {
    is_nucleus(name) || is_lateral(name) || matches!(manner(name), Some(Manner::GlottalFricative | Manner::GlottalStop)) || phone(name).is_some_and(|p| p.kind == Kind::Glide)
}

/**
    When the nose begins to open for the nasal at `i`, and how wide it stands (cm^2) until the mouth shuts: half open
    `half_s` before it, going there in the port's own time, but no sooner than the last sound before it that needs the nose
    shut has ended, nor than one the soft palate has no room to come down in (nasals.rs `beside`). None where the sound just
    before it is such. */
fn nose_opens(sq: &Plain, vt: &VocalTract, i: usize, half_s: f64, whole: f64) -> Option<(f64, f64)> {
    let has = |name: &str| vt.shape(name).is_some();
    let begin = sq.begin(i as i64);
    let (opening_s, open) = (HALF_WAY_TAUS * VELIC_OPENING_TIME_CONSTANT_S, time_to_step_response_value_s(rules24().velic.open_cm2 / whole, VELIC_OPENING_TIME_CONSTANT_S));
    let asked = begin - half_s - (opening_s - open);
    let (mut from, mut widest) = (None, whole);
    for k in (1..i).rev() {
        let name = sq.name[k].as_str();
        let shapes = diphthong_shapes_on(name, has).map(Vec::from).or_else(|| vowel_shape_on(name, has).map(|shape| vec![shape])).unwrap_or_default();
        let Some(beside) = Some(widest).filter(|_| leaves_the_nose(name)).and_then(|w| crate::nasals::beside(vt, &shapes, w)) else { break };
        (from, widest) = (Some(sq.begin(k as i64).max(asked)), beside);
        if sq.begin(k as i64) <= asked {
            break;
        }
    }
    from.map(|begin_s| (begin_s, widest))
}

impl GesturalScore {
    /**
        The score for a segment sequence, as 2.4 makes it (createFromSegmentSequence); its F0 tier the segments' where
        they give any F0, else as it was. The tract is the speaker's, its geometry computed by the searches. */
    pub fn from_segments(&mut self, original: &[Segment], vt: &mut VocalTract) {
        let _ = self.from_segments_with(original, vt, &mut |_, _| {}, &Laying::default());
    }

    /**
        `from_segments`, its vowels given to `vowels_laid` once they are laid and before any consonant is placed: what
        changes a vowel's target there (a manner's reach, crate::manner) is the vowel each closure is then sought in, so
        that every closure still closes when its segment says; and what the reading asks beyond the rules (`Laying`). With a
        hook that changes nothing and nothing asked, the score 2.4 makes. -> what it laid that a manner's folds read. */
    /*
        Plain SAMPA: anything else a pause, the affricates split into their plosive and fricative.

        Pauses in a row made one; 100 ms of pause at least at the start, and exactly at the end.

        /d t n l/ next to /S Z/ in a cluster (three phones either way) are made postalveolar (`drawn`).

        Lung pressure: none throughout, then 800 Pa over each run of phones between pauses.

        (Where the breath is free to begin: the score's start, then the end of the run before. And each run's first and
        last sounds with where its breath began, for the folds' partings.)

        Modal phonation, neutral consonantal and velic tiers, and a schwa, throughout. */
    pub fn from_segments_with(&mut self, original: &[Segment], vt: &mut VocalTract, vowels_laid: &mut dyn FnMut(&mut GesturalScore, &mut VocalTract), asked: &Laying) -> Laid {
        self.from_segments_spoken(original, vt, &mut |score, vt, _| vowels_laid(score, vt), asked)
    }

    /// Keep the actual movement intervals with their nuclei, including both targets of a diphthong.
    pub(crate) fn from_segments_spoken(&mut self, original: &[Segment], vt: &mut VocalTract, vowels_laid: &mut dyn FnMut(&mut GesturalScore, &mut VocalTract, &[crate::manner::Spoken]), asked: &Laying) -> Laid {
        if original.is_empty() {
            return Laid::default();
        }
        for t in [VOWEL, LIP, TONGUE_TIP, TONGUE_BODY, VELIC, GLOTTAL_SHAPE, LUNG_PRESSURE] {
            self.seq[t].gestures.clear();
        }
        let r = rules24();
        self.pitch_gestures(original);
        let mut sq = Plain::default();
        for seg in original {
            let (n, d, at) = (seg.name.as_str(), seg.duration_s, sq.len());
            let Some(ph) = phone(n) else {
                sq.insert(at, "", d, Some(seg));
                continue;
            };
            if let (Some(Manner::Affricate), Some([a, b]), Some(ratio)) = (ph.manner, &ph.parts, ph.plosive_share) {
                let closed_s = Breaks::of(seg).closed_s;
                let closed = closed_s.map_or(ratio * d, |s| s.min(d));
                sq.insert(at, a, closed, Some(seg));
                sq.insert(at + 1, b, closed_s.map_or((1.0 - ratio) * d, |_| d - closed), Some(seg));
                sq.joined[at + 1].sooner_s = 0.0;
            } else {
                sq.insert(at, n, d, Some(seg));
            }
        }
        let mut i = 0;
        while i + 1 < sq.len() {
            if sq.name[i].is_empty() && sq.name[i + 1].is_empty() {
                sq.duration[i] += sq.duration[i + 1];
                sq.remove(i + 1);
            } else {
                i += 1;
            }
        }
        let pause = r.start_end_pause_s;
        if !sq.name[0].is_empty() {
            sq.insert(0, "", pause, None);
        } else if sq.duration[0] < pause {
            sq.duration[0] = pause;
        }
        let last = sq.len() - 1;
        if !sq.name[last].is_empty() {
            sq.insert(last + 1, "", pause, None);
        } else {
            sq.duration[last] = pause;
        }
        let n = sq.len();
        let drawn = drawn(&sq);
        let l = &r.lungs;
        self.seq[LUNG_PRESSURE].gestures.push(gesture(sq.total(), 0.0, "", l.offset_tau_s, false));
        let mut breath_free = 0.0;
        let mut runs: Vec<(usize, usize, Run)> = Vec::new();
        let mut poses: Vec<Posed> = Vec::new();
        let mut held: Vec<Shut> = Vec::new();
        let mut i = 0;
        while i < n {
            while i < n && sq.name[i].is_empty() {
                i += 1;
            }
            let first = i;
            while i < n && !sq.name[i].is_empty() {
                i += 1;
            }
            let last = i as i64 - 1;
            if first < n && last < n as i64 {
                let (first_name, last_name) = (sq.name[first].clone(), sq.name[last as usize].clone());
                let mut begin = sq.begin(first as i64);
                let mut end = sq.end(last);
                let (mut rises_s, mut waits) = (0.0, None);
                if asked.rising {
                    let breath = &inventory().breath;
                    let FirstHeard { at_s: heard_s, led_s, shut, voice_s } = sq.first_heard(first, asked.onset, breath);
                    waits = sq.breaks[first].waits_cm.zip(voice_s);
                    let quicker = ((heard_s - breath_free) / led_s).clamp(RISE_LINES as f64 * MIN_GESTURE_DURATION_S / breath.peak_s, 1.0);
                    (begin, rises_s) = (heard_s - quicker * led_s, quicker * breath.peak_s);
                    poses.push(Posed { first, last: last as usize, free_s: breath_free, breath_s: begin, heard_s });
                    held.extend(shut.then_some(Shut { stops_s: begin, back_s: heard_s }));
                } else if let Some(lead) = asked.breath_lead {
                    begin = (begin - lead).max(breath_free);
                } else if manner(&first_name) == Some(Manner::GlottalFricative) {
                    begin -= l.lead_taus_glottal_fricative * l.onset_tau_s;
                } else if is_plosive(&first_name) && !is_voiced(&first_name) {
                    begin = 0.5 * (sq.begin(first as i64) + sq.end(first as i64)) - l.lead_taus_voiceless_plosive_from_middle * l.onset_tau_s;
                } else if is_fricative(&first_name) {
                    begin -= l.lead_taus_fricative * l.onset_tau_s;
                } else {
                    begin -= l.lead_taus_other * l.onset_tau_s;
                }
                let target = if is_fricative(&last_name) {
                    l.end_dpa_fricative
                } else if is_plosive(&last_name) {
                    l.end_dpa_plosive
                } else {
                    l.end_dpa_other
                };
                let falls = |dpa: f64| time_to_step_response_value_s(dpa / l.pressure_dpa, l.offset_tau_s);
                end = match (asked.breath_hold, asked.breath_ends) {
                    (Some(hold), _) => (end + hold).min(sq.total()),
                    (None, Some(ends_s)) => sq.breaks[last as usize].breath_s.map_or(sq.fades_s(last as usize) - ends_s, |s| end + s - falls(HALF * l.pressure_dpa)),
                    (None, None) => end - falls(l.pressure_dpa - target),
                };
                let duration = end - begin;
                if duration > r.min_gesture_s {
                    let fades_s = sq.fades_s(last as usize);
                    let shuts = is_voiced(&last_name) && matches!(manner(&last_name), Some(Manner::Plosive | Manner::Affricate));
                    let run = Run { breath_s: begin, rises_s, let_go_s: end, fades_s, shut_s: shuts.then(|| fades_s - sq.begin(last)), waits };
                    if asked.rising {
                        self.breathe(&run);
                    } else {
                        put(&mut self.seq[LUNG_PRESSURE], gesture(duration, l.pressure_dpa, "", l.onset_tau_s, false), begin);
                    }
                    breath_free = if asked.rising { run.fades_s.max(end) } else { end };
                    runs.push((first, last as usize, run));
                }
            }
        }
        self.seq[GLOTTAL_SHAPE].gestures.push(gesture(sq.total(), 0.0, &r.phonation, DEFAULT_TIME_CONSTANT_S, false));
        for t in [LIP, TONGUE_TIP, TONGUE_BODY, VELIC] {
            self.seq[t].gestures.push(gesture(sq.total(), 0.0, "", DEFAULT_TIME_CONSTANT_S, true));
        }
        self.seq[VOWEL].gestures.push(gesture(sq.total(), 0.0, &r.neutral_vowel, DEFAULT_TIME_CONSTANT_S, false));
        lean(&sq, vt);
        let mut rests: Vec<Option<Rest>> = vec![None; n];
        for run in &poses {
            rests[run.first - 1] = Some(Rest { free_s: run.free_s, set_s: Some(run.breath_s) });
        }
        if let Some(run) = poses.last() {
            rests[run.last + 1] = Some(Rest { free_s: breath_free, set_s: None });
        }
        let spoken = self.vowels(&sq, vt, &poses, &rests, asked.standing);
        vowels_laid(self, vt, &spoken);
        let mut laid = Laid { shut: held, ..Laid::default() };
        self.fricatives_and_laterals(&sq, (&drawn, &rests), vt, asked, &mut laid);
        let onsets = self.plosives_and_nasals(&sq, (&drawn, &rests), vt, asked, &mut laid);
        laid.shut.sort_by(|a, b| a.stops_s.total_cmp(&b.stops_s));
        laid.shut.dedup_by(|next, before| {
            let one = next.stops_s <= before.back_s;
            if one {
                before.back_s = before.back_s.max(next.back_s);
            }
            one
        });
        let mut stretches: Vec<Stretch> = Vec::new();
        let mut breathy: Vec<Breathy> = Vec::new();
        let mut within = false;
        for i in 0..n {
            let silent = sq.silent(i);
            let voiced_s = sq.voiced_s(i);
            if sq.hisses(i) && voiced_s > 0.0 {
                let (begin, end) = (sq.begin(i as i64), sq.end(i as i64));
                let first = sq.get(i as i64 - 1).is_some_and(is_voiced);
                let begins = asked.rising && sq.get(i as i64 - 1).is_none_or(str::is_empty);
                let voice_s = begins.then(|| (end - voiced_s).max(begin + inventory().breath.voice_after_s));
                breathy.push(Breathy { name: sq.name[i].clone(), begin_s: if first { begin } else { end - voiced_s }, end_s: if first { begin + voiced_s } else { end }, voice_s });
            }
            let lasts = (sq.begin(i as i64), sq.end(i as i64));
            match phone(&sq.name[i]).and_then(|p| p.phonation) {
                Some(Phonation::Breathy) => breathy.push(Breathy { name: BREATH.into(), begin_s: lasts.0, end_s: lasts.1, voice_s: None }),
                Some(Phonation::Creaky) => laid.creaky.push(lasts),
                None => (),
            }
            if silent {
                let breaks = sq.breaks[i];
                let begun = runs.iter().find(|run| run.0 == i).map(|run| run.2.breath_s);
                let late_s = if within || begun.is_some() { voiced_s } else { 0.0 };
                let shuts = matches!(manner(&sq.name[i]), Some(Manner::Plosive | Manner::Affricate));
                let freely = !shuts && manner(&sq.name[i]) != Some(Manner::Fricative);
                if !within {
                    stretches.push(Stretch { stops_s: begun.unwrap_or(sq.begin(i as i64) + breaks.stops_s + voiced_s), shuts, ..Stretch::default() });
                }
                let stretch = stretches.last_mut().expect("a stretch begun");
                stretch.open |= freely;
                stretch.back_s = (!runs.iter().any(|run| run.1 == i)).then_some(sq.end(i as i64) + breaks.back_s - late_s);
                let falls_s = sq.end(i as i64) + breaks.back_s - sq.begin(i as i64);
                let released = !is_voiced(&sq.name[i]) && matches!(manner(&sq.name[i]), Some(Manner::Plosive));
                let outlasts_s = || Some(sq.end(i as i64) + breaks.breath_s.filter(|_| released)? - sq.begin(i as i64) - breaks.closed_s?);
                stretch.onset_s = onsets[i].or_else(|| freely.then_some(falls_s)).or_else(outlasts_s);
                if sq.hisses(i) {
                    stretch.hisses.push(sq.name[i].clone());
                }
            }
            within = silent;
        }
        let runs = runs.into_iter().map(|(_, _, run)| run).collect();
        Laid { stretches, breathy, runs, ..laid }
    }

    /**
        A run's lung pressure as people's rises (languages/phones.json `breath`), in straight lines from point to point of its
        rise, then held until it is let go. (Each line's slope is past the tier's range, which is 2.4's for a score drawn by
        hand.) */
    fn breathe(&mut self, run: &Run) {
        let (tier, breath) = (&mut self.seq[LUNG_PRESSURE], &inventory().breath);
        let (tau_s, full, line_s) = (tier.min_tau_s, rules24().lungs.pressure_dpa, run.rises_s / RISE_LINES as f64);
        let risen = |k: usize| full * breath.risen(k.min(RISE_LINES) as f64 / RISE_LINES as f64);
        for k in 0..=RISE_LINES {
            let from = run.breath_s + k as f64 * line_s;
            if run.let_go_s - from < MIN_GESTURE_DURATION_S {
                break;
            }
            let until = if k < RISE_LINES { run.let_go_s.min(from + line_s) } else { run.let_go_s };
            let at = put(tier, gesture(until - from, risen(k), "", tau_s, false), from);
            tier.gestures[at].slope = (risen(k + 1) - risen(k)) / line_s;
        }
    }

    /**
        A vowel's movement: when it begins, when it is there, and its time constant. From the vowel before and what lies
        between by the rules, no sooner than the last movement is there; right after another, where its speakers' own way
        to it is known (`Goes`), in that, once the last has begun (`last`: when it began, and when it was there); and so across
        consonants, where they were seen to go (`Crossing`). A run's first
        that would move before anything of the run is heard is there as its breath begins (`posed`). */
    fn into_vowel(sq: &Plain, i: usize, prev_vowel: i64, last: (f64, f64), posed: &[Posed]) -> (f64, f64, f64) {
        let v = &rules24().vowels;
        let begin = sq.begin(i as i64);
        let (mut t1, t2);
        if prev_vowel == -1 {
            let lead_s = v.lead_taus_first * DEFAULT_TIME_CONSTANT_S;
            let before = posed.iter().find(|run| (run.first..=run.last).contains(&i) && begin - lead_s < run.heard_s);
            (t1, t2) = before.map_or((begin - lead_s, begin), |run| run.moves(lead_s, UNHURRIED_S));
        } else if let (true, Some(goes)) = (prev_vowel == i as i64 - 1, &sq.goes[i]) {
            let begins = (begin + goes.half_s - HALF_WAY_TAUS * goes.tau_s).max(last.0 + MIN_GESTURE_DURATION_S);
            return (begins, begins, goes.tau_s);
        } else if prev_vowel == i as i64 - 1 {
            t1 = begin - v.around_taus_after_vowel * DEFAULT_TIME_CONSTANT_S;
            t2 = begin + v.around_taus_after_vowel * DEFAULT_TIME_CONSTANT_S;
        } else {
            let pb = sq.begin(prev_vowel);
            let pe = sq.end(prev_vowel);
            let pd = pe - pb;
            let cd = begin - pe;
            if let Some(by) = &sq.crosses[i] {
                let tau = by.tau_s.at(pd, cd);
                let begins = (pe + by.half_s.at(pd, cd) - HALF_WAY_TAUS * tau).max(last.0 + MIN_GESTURE_DURATION_S);
                return (begins, begins, tau);
            }
            t1 = pe - v.onset_a_s + v.onset_b * cd - v.onset_c * pd;
            let mut x2 = begin + v.target_d_s - v.target_e * cd;
            if t1 < pe - v.onset_earliest_before_previous_end_s {
                t1 = pe - v.onset_earliest_before_previous_end_s;
            }
            if t1 < pb + v.onset_after_fraction_of_previous * pd {
                t1 = pb + v.onset_after_fraction_of_previous * pd;
            }
            if x2 > begin + v.target_latest_after_begin_s {
                x2 = begin + v.target_latest_after_begin_s;
            }
            if x2 - t1 > v.longest_movement_s {
                t1 = x2 - v.longest_movement_s;
            }
            t2 = x2;
        }
        if t1 < last.1 {
            t1 = last.1;
        }
        if t1 < 0.0 {
            t1 = 0.0;
        }
        (t1, t2, v.tau_fraction_of_movement * (t2 - t1))
    }

    /**
        Each vowel's gesture, and each diphthong's two, timed from the previous vowel and what lies between: a diphthong's second
        half way there when its speakers' is, where that is known (`Goes`). `standing`: a vowel is held until the next one's
        gesture begins, and a run's last until its last sound has been let go; theirs goes to rest as the vowel ends, so that
        in a long [f] the tongue sets out for a rest it has nothing to do with, and the throat, widening behind a last [g]
        still shut, draws the pressure over the folds under the air's outside. In a silence (`rests`) the mouth then goes to
        the next run's first vowel in one movement, as slow as the silence and `UNHURRIED_S` let it, with no rest in between;
        after the last run it goes to rest as slowly. */
    // (A vowel's or glide's shape, or its nearest's where the speaker has no shape of it.)
    fn vowels(&mut self, sq: &Plain, vt: &VocalTract, posed: &[Posed], rests: &[Option<Rest>], standing: bool) -> Vec<crate::manner::Spoken> {
        let mut spoken = Vec::new();
        let (dp, v) = (&rules24().diphthongs, &rules24().vowels);
        let n = sq.len();
        let has = |x: &str| vt.shape(x).is_some();
        let drawn = |name: &str| drawn_as(name, has);
        let shaped = |name: &str| is_vowel(name) || is_diphthong(name) || drawn(name).is_some();
        let leant = |shape: String, i: usize| Some(sq.leans[i].named(&shape)).filter(|own| has(own)).unwrap_or(shape);
        let mut prev_vowel: i64 = -1;
        let mut last = (0.0, 0.0);
        for i in 0..n {
            let name = sq.name[i].as_str();
            let (begin, end) = (sq.begin(i as i64), sq.end(i as i64));
            if name.is_empty() {
                if standing && prev_vowel != -1 {
                    let tau_s = rests[i].map_or(v.tau_fraction_of_movement * v.longest_movement_s, |_| unhurried_tau_s(UNHURRIED_S));
                    put(&mut self.seq[VOWEL], gesture(end - begin, 0.0, &rules24().neutral_vowel, tau_s, false), begin);
                }
                prev_vowel = -1;
                continue;
            }
            if !shaped(name) {
                continue;
            }
            let closes = (i + 1..n).find(|&k| sq.name[k].is_empty() || shaped(&sq.name[k])).filter(|_| standing);
            let held_s = closes.map_or(end, |k| sq.begin(k as i64));
            let movement = |begin_s| crate::manner::Spoken { begin_s, end_s: held_s, nucleus: is_nucleus(name), stress: sq.stress[i] };
            let diphthong = diphthong_shapes_on(name, has).map(|two| two.map(|shape| leant(shape, i)));
            if let Some(shape) = drawn(name).or_else(|| vowel_shape_on(name, has)).map(|shape| leant(shape, i)) {
                let (t1, t2, tau) = Self::into_vowel(sq, i, prev_vowel, last, posed);
                spoken.push(movement(t1));
                put(&mut self.seq[VOWEL], gesture(held_s - t1, 0.0, &shape, tau, false), t1);
                last = (t1, t2);
            } else if let (Some([d0, d1]), Some((second_s, second_tau_s))) = (&diphthong, sq.goes[i].and_then(|goes| goes.second)) {
                let (t1, _, tau) = Self::into_vowel(sq, i, prev_vowel, last, posed);
                spoken.push(movement(t1));
                let t2 = (begin + second_s - HALF_WAY_TAUS * second_tau_s).max(t1 + MIN_GESTURE_DURATION_S);
                put(&mut self.seq[VOWEL], gesture(t2 - t1, 0.0, d0, tau, false), t1);
                put(&mut self.seq[VOWEL], gesture(held_s - t2, 0.0, d1, second_tau_s, false), t2);
                last = (t2, t2);
            } else if let Some([d0, d1]) = diphthong {
                let duration = end - begin;
                let middle = begin + 0.5 * duration;
                let transition = dp.transition_a_s + dp.transition_b * duration;
                let mut t2 = middle - 0.5 * transition;
                let mut t3 = middle + 0.5 * transition;
                let mut t1;
                if prev_vowel == -1 {
                    t1 = t2 - dp.lead_taus * DEFAULT_TIME_CONSTANT_S;
                    let alternative = begin + dp.first_alternative_after_begin_s - dp.lead_taus * DEFAULT_TIME_CONSTANT_S;
                    if alternative < t1 {
                        t1 = alternative;
                    }
                } else if prev_vowel == i as i64 - 1 {
                    t1 = t2 - dp.lead_taus * DEFAULT_TIME_CONSTANT_S;
                    let prev_middle = 0.5 * (sq.begin(prev_vowel) + sq.end(prev_vowel));
                    if t1 < prev_middle {
                        t1 = prev_middle;
                    }
                } else {
                    t1 = sq.end(prev_vowel) - dp.onset_before_previous_end_s;
                    if t2 - t1 > dp.longest_movement_s {
                        t1 = t2 - dp.longest_movement_s;
                    }
                }
                t1 = t1.max(0.0);
                t2 = t2.max(0.0);
                t3 = t3.max(0.0);
                if t1 < last.1 {
                    t1 = last.1;
                }
                let mut tau = dp.tau_fraction_of_movement * (t2 - t1);
                if tau > DEFAULT_TIME_CONSTANT_S {
                    tau = DEFAULT_TIME_CONSTANT_S;
                }
                spoken.push(movement(t1));
                put(&mut self.seq[VOWEL], gesture(t2 - t1, 0.0, &d0, tau, false), t1);
                put(&mut self.seq[VOWEL], gesture(held_s - t2, 0.0, &d1, dp.tau_fraction_of_movement * (t3 - t2), false), t2);
                last = (t2, t3);
            }
            prev_vowel = i as i64;
        }
        spoken
    }

    /**
        The fricatives' oral and glottal gestures, /h/'s and the glottal stop's, and the lateral's and the approximant's, a
        tap's and a trill's among them, struck; `asked.standing`: each constriction from its segment's beginning to its
        end; `asked.parted`: a hiss's folds left modal, and where they are shut, for a glottal stop or a breath the
        larynx's own, that said (`laid`). */
    // (/j/'s glottis modal.)
    fn fricatives_and_laterals(&mut self, sq: &Plain, (drawn, rests): (&[Option<&str>], &[Option<Rest>]), vt: &mut VocalTract, asked: &Laying, laid: &mut Laid) {
        let (r, standing) = (rules24(), asked.standing);
        let n = sq.len();
        let mut before = String::new();
        for i in 1..n - 1 {
            let name = sq.name[i].as_str();
            let mut begin = sq.begin(i as i64);
            let mut end = sq.end(i as i64);
            if i == 1 {
                begin = 0.0;
            } else if i == n - 2 {
                end = sq.total();
            } else if sq.name[i - 1].is_empty() {
                begin = rests[i - 1].and_then(|rest| rest.set_s).unwrap_or(HALF * (sq.begin(i as i64 - 1) + sq.end(i as i64 - 1)));
            } else if sq.name[i + 1].is_empty() {
                end = rests[i + 1].map_or(HALF * (sq.begin(i as i64 + 1) + sq.end(i as i64 + 1)), |rest| rest.free_s);
            }
            let (from, into) = (rests[i - 1].filter(|_| i > 1), rests[i + 1].filter(|_| i < n - PAIR));
            let next = sq.get(i as i64 + 1).unwrap_or("").to_string();
            let mut next_audible = next.clone();
            if next_audible.is_empty() {
                next_audible = sq.get(i as i64 + 2).unwrap_or("").to_string();
            }
            let ph = phone(name);
            let fricative: Option<(usize, &str, &str)> = ph.filter(|p| p.manner == Some(Manner::Fricative)).map(|p| (tier_of(p.articulator), p.oral.as_deref().unwrap_or(""), p.glottal.as_deref().unwrap_or("")));
            let stood = std::mem::take(&mut before);
            if let Some((tier, oral, glottal)) = fricative {
                let own = leant(sq, vt, i, oral);
                let f = &r.fricatives;
                let tau = DEFAULT_TIME_CONSTANT_S;
                let transition = f.transition_taus * tau;
                let half = 0.5 * transition;
                let mut oral_begin = begin - half - f.oral_lead_s;
                let mut oral_end = end - half;
                oral_begin = oral_begin.max(0.0);
                oral_end = oral_end.max(0.0);
                let articulator = |s: &str| phone(s).and_then(|p| p.articulator);
                if is_plosive(&next) && articulator(name) != articulator(&next) {
                    oral_end += f.oral_held_before_plosive_elsewhere_s;
                }
                if standing {
                    self.add_standing_gesture(vt, tier, &own, (begin - sq.joined[i].sooner_s, end), tau, (from, sq.release(i, tau).into_rest(into)), (stood == oral, false));
                    before = oral.to_string();
                } else {
                    put(&mut self.seq[tier], gesture(oral_end - oral_begin, 0.0, &own, tau, false), oral_begin);
                    put(&mut self.seq[tier], gesture(transition, 0.0, &own, tau, true), oral_end);
                }
                let mut glottal_begin = begin - half;
                let mut glottal_end = end - half;
                if !is_voiced(name) && is_voiceless_oral_plosive(&next_audible) {
                    glottal_end += f.glottis_held_before_voiceless_plosive_s;
                }
                glottal_begin = glottal_begin.max(0.0);
                glottal_end = glottal_end.max(0.0);
                if !asked.parted {
                    put(&mut self.seq[GLOTTAL_SHAPE], gesture(glottal_end - glottal_begin, 0.0, glottal, tau, false), glottal_begin);
                } else if ph.is_some_and(shut) {
                    laid.shut.push(Shut { stops_s: begin, back_s: end });
                }
                if let Some(second) = ph.and_then(|p| p.second.as_ref()) {
                    self.second(vt, second, (tier, (begin, end)), asked);
                }
                laid.moved.extend(ph.and_then(|p| Some(p.airstream?.behind(p.articulator))).map(|by| Moved { by, begin_s: begin, until_s: end, lets_go_s: end }));
            }
            let Some(ph) = ph else { continue };
            if let (Kind::Glide, Some(oral), true) = (ph.kind, &ph.oral, standing) {
                let middle = HALF * (sq.begin(i as i64) + sq.end(i as i64));
                let release = sq.release(i, DEFAULT_TIME_CONSTANT_S).into_rest(into);
                self.add_standing_gesture(vt, tier_of(ph.articulator), &leant(sq, vt, i, oral), (middle, middle), DEFAULT_TIME_CONSTANT_S, (from, release), (false, false));
                continue;
            }
            if ph.manner == Some(Manner::GlottalStop) && asked.parted {
                laid.shut.push(Shut { stops_s: begin, back_s: end });
            } else if matches!(ph.manner, Some(Manner::GlottalStop | Manner::GlottalFricative)) && !asked.parted {
                let gb = (begin - r.glottal.lead_s).max(0.0);
                let ge = (end - r.glottal.lead_s).max(0.0);
                put(&mut self.seq[GLOTTAL_SHAPE], gesture(ge - gb, 0.0, ph.glottal.as_deref().unwrap_or(""), DEFAULT_TIME_CONSTANT_S, false), gb);
            }
            if matches!(ph.manner, Some(Manner::Lateral | Manner::Approximant | Manner::Tap | Manner::Trill)) {
                let (transition, tier) = (r.lateral.transition_s, tier_of(ph.articulator));
                let t1 = (begin - 0.5 * transition).max(0.0);
                let t2 = (end - 0.5 * transition).max(0.0);
                let t3 = (end + 0.5 * transition).max(0.0);
                let oral = placed(vt, ph, &ph.oral, drawn[i]);
                let placed = Some(environment::beside(name, oral)).filter(|own| vt.shape(&format!("{own}(a)")).is_some());
                let oral = placed.as_deref().unwrap_or(oral);
                let tau = r.lateral.tau_fraction_of_transition * transition;
                if standing {
                    self.add_standing_gesture(vt, tier, oral, (begin - sq.joined[i].sooner_s, end), tau, (from, sq.release(i, tau).into_rest(into)), (stood == oral, ph.manner == Some(Manner::Trill)));
                    before = oral.to_string();
                } else {
                    put(&mut self.seq[tier], gesture(t2 - t1, 0.0, oral, tau, false), t1);
                    put(&mut self.seq[tier], gesture(t3 - t2, 0.0, "", tau, true), t2);
                }
                if let Some(strike) = &ph.strike {
                    let hz = ph.articulator.filter(|_| ph.manner == Some(Manner::Trill)).and_then(|a| inventory().strikes.hz.get(&a)).copied();
                    self.struck(tier, (oral, strike), (sq.begin(i as i64), sq.end(i as i64)), hz);
                }
            }
        }
    }

    /**
        A tap's one contact, or as many as a trill's rate has in its time, no fewer than one: the articulator thrown from its
        passage toward its strike and back (languages/phones.json `strikes`), in less time than a tier's range leaves a score
        drawn by hand, shut about the middle of its share of the time. */
    fn struck(&mut self, tier: usize, (open, strike): (&str, &str), (begin, end): (f64, f64), hz: Option<f64>) {
        let s = &inventory().strikes;
        let count = hz.map_or(1.0, |hz| (hz * (end - begin)).round().max(1.0));
        let (round, closed_s) = ((end - begin) / count, hz.map_or(s.tap_closed_s, |hz| s.closed_share / hz));
        let thrown = |k: usize| begin + (k as f64 + HALF) * round - HALF * closed_s - HALF_WAY_TAUS * s.tau_s;
        let seq = &mut self.seq[tier];
        let mut throw = |lasts_s: f64, toward: &str, from_s: f64| {
            let k = put(seq, gesture(lasts_s, 0.0, toward, s.tau_s, false), from_s);
            seq.gestures[k].tau_s = s.tau_s;
        };
        throw((end - thrown(0)).max(closed_s), open, thrown(0));
        (0..count as usize).for_each(|k| throw(closed_s, strike, thrown(k)));
    }

    /// A sound's second constriction, for its shares of the first one's time `during` (s), which its tier `first` makes: shut as a closure is and let go as one, into the shape it names where it does, or slowly into it (`let_leak`); or standing, as a hiss's or an approximant's.
    fn second(&mut self, vt: &mut VocalTract, second: &Second, (first, during): (usize, (f64, f64)), asked: &Laying) {
        let tier = tier_of(Some(second.articulator));
        let at = |share: f64| during.0 + share * (during.1 - during.0);
        let tau = DEFAULT_TIME_CONSTANT_S;
        if !shuts(&second.shape) {
            return self.add_standing_gesture(vt, tier, &second.shape, (at(second.from), at(second.until)), tau, (None, Release::Within(tau)), (false, false));
        }
        let thrown = |by: Movement| if made::clicked(&second.shape) { by.thrown() } else { by };
        let release = inventory().releases.movements.get(&second.articulator).filter(|_| asked.standing).map_or(Release::Within(tau), |by| Release::Measured(thrown(by.out_of(false))));
        self.add_closing_gesture(vt, tier, &second.shape, (closed(), closed()), at(second.from), at(second.until), tau, (None, release), false);
        let let_go_s = at(second.until);
        match (&second.into, second.hisses_s) {
            (Some(into), Some(hisses_s)) => self.let_leak(vt, tier, (&second.shape, into), at(second.from), (let_go_s, let_go_s + hisses_s), (first, during.1)),
            (Some(into), None) => {
                put(&mut self.seq[tier], gesture(at(1.0) - let_go_s, 0.0, into, rules24().closing.release_tau_least_s, false), let_go_s);
            }
            _ => {}
        }
    }

    /**
        A second closure let go of slowly, by the tongue's sides alone: its front stays as it is pressed (`shut`, from `shut_s` on),
        and what they do (`into`) opens it at the first of `leaks` (s) and is whole at the last; so they begin as long before,
        though not before it is shut, and go as much slower than a gesture tried first, as takes them there so. Then it leaves
        at once, as late as lets the closure before it, its tier's and when that ends (`first`), and itself be open by then. */
    #[allow(clippy::too_many_arguments)]
    fn let_leak(&mut self, vt: &mut VocalTract, tier: usize, (shut, into): (&str, &str), shut_s: f64, leaks: (f64, f64), first: (usize, f64)) {
        let c = &rules24().closing;
        let stored = self.seq[tier].gestures.clone();
        let share = stored.iter().rev().find(|g| g.s_val == shut).map_or(0.0, |g| g.d_val);
        let leaves = |of: &mut Self, (begins_s, tau): (f64, f64), at_s: f64| {
            of.seq[tier].gestures = stored.clone();
            put(&mut of.seq[tier], gesture(at_s - begins_s, share, into, tau, false), begins_s);
            put(&mut of.seq[tier], gesture(c.return_taus * c.release_tau_least_s, 0.0, "", c.release_tau_least_s, true), at_s);
        };
        let tried = (shut_s, DEFAULT_TIME_CONSTANT_S);
        let last_s = tried.0 + c.return_taus * tried.1;
        leaves(self, tried, last_s);
        let mut wide = |at_s: f64| self.bounded(vt, tier, at_s, closed().left()).0;
        let whole_cm2 = wide(last_s) * (1.0 - REACHED_WITHIN);
        let opens_s = furthest((tried.0, last_s), INSTANT_S, |at_s| wide(at_s) < closed().cm2);
        let whole_s = furthest((opens_s, last_s), INSTANT_S, |at_s| wide(at_s) < whole_cm2);
        let slower = (leaks.1 - leaks.0) / (whole_s - opens_s).max(INSTANT_S);
        let laid = ((leaks.0 - slower * (opens_s - tried.0)).max(shut_s), slower * tried.1);
        let leaves_s = furthest(leaks, INSTANT_S, |at_s| {
            leaves(self, laid, at_s);
            let mut open = |tier: usize, cm2: f64| self.bounded(vt, tier, first.1, closed().left()).0 >= cm2;
            open(first.0, closed().cm2) && open(tier, inventory().made.open_cm2)
        });
        leaves(self, laid, leaves_s);
    }

    /**
        The plosives and nasals: their closing gestures (and the nasals' velic openings) placed by the searches, the
        plosives' glottal gestures from their voice onset times (Birkholz's regressions on the segment's duration). */
    /*
        (Each phone's numbers languages/phones.json's: a plosive's voice onset time Birkholz's regression on
        its segment's duration, bounded, or as given; a nasal's velic opening and its extension.)

        (The speakers' own onset, where the segment says it, in the place of the regression's, its closure let go so long
        before their voice is back, or held as long as they hold it; and a manner's aspiration: a voiceless plosive's onset
        by its factor. Returned: each plosive's onset, s.)

        (Released into a fricative made at the same place: a short release.)

        (Released into a homorganic nasal or lateral.) */
    fn plosives_and_nasals(&mut self, sq: &Plain, (drawn, rests): (&[Option<&str>], &[Option<Rest>]), vt: &mut VocalTract, asked: &Laying, laid: &mut Laid) -> Vec<Option<f64>> {
        let mut onsets = vec![None; sq.len()];
        let r = rules24();
        let (pl, na) = (&r.plosives, &r.nasals);
        let n = sq.len();
        let mut prev_oral = String::new();
        for i in 1..n - 1 {
            let name = sq.name[i].as_str();
            let (begin, end) = (sq.begin(i as i64), sq.end(i as i64));
            let (mut mod_begin, mut mod_end) = (begin, end);
            if i == 1 {
                mod_begin = 0.0;
            } else if i == n - 2 {
                mod_end = sq.total();
            } else if sq.name[i - 1].is_empty() {
                mod_begin = rests[i - 1].and_then(|rest| rest.set_s).unwrap_or(HALF * (sq.begin(i as i64 - 1) + sq.end(i as i64 - 1)));
            } else if sq.name[i + 1].is_empty() {
                mod_end = rests[i + 1].map_or(HALF * (sq.begin(i as i64 + 1) + sq.end(i as i64 + 1)), |rest| rest.free_s);
            }
            let (from, into) = (rests[i - 1].filter(|_| i > 1), rests[i + 1].filter(|_| i < n - PAIR));
            let prev_name = sq.get(i as i64 - 1).unwrap_or("").to_string();
            let mut prev_audible = prev_name.clone();
            if prev_audible.is_empty() {
                prev_audible = sq.get(i as i64 - 2).unwrap_or("").to_string();
            }
            let next = sq.get(i as i64 + 1).unwrap_or("").to_string();
            let mut next_audible = next.clone();
            if next_audible.is_empty() {
                next_audible = sq.get(i as i64 + 2).unwrap_or("").to_string();
            }
            let (mut plosive, mut nasal) = (false, false);
            let mut oral = String::new();
            let mut glottal = "";
            let mut vot = 0.0;
            let mut tier = LIP;
            let (mut onset_tau, mut offset_tau) = (DEFAULT_TIME_CONSTANT_S, DEFAULT_TIME_CONSTANT_S);
            let (mut velic_target, mut velic_extension) = (0.0, 0.0);
            let (mut short_release, mut said, mut held) = (false, None, false);
            let ph = phone(name);
            let release = |tau: f64| if asked.standing { sq.release(i, tau) } else { Release::Within(tau) };
            if let Some(ph) = ph.filter(|p| matches!(p.manner, Some(Manner::Plosive | Manner::Nasal))) {
                let v = ph.rules.v24.as_ref().expect("a plosive's or nasal's 2.4 numbers");
                tier = tier_of(ph.articulator);
                oral = placed(vt, ph, &ph.closure, drawn[i]).to_string();
                onset_tau = v.onset_tau_s.unwrap_or(DEFAULT_TIME_CONSTANT_S);
                offset_tau = v.offset_tau_s.unwrap_or(DEFAULT_TIME_CONSTANT_S);
                if ph.manner == Some(Manner::Plosive) {
                    plosive = true;
                    glottal = v.glottal.as_deref().or(ph.glottal.as_deref()).unwrap_or("");
                    vot = sq.onset_s(i, ph, asked.onset);
                    held = ph.unreleased || sq.joined[i].held;
                    onsets[i] = Some(vot).filter(|_| !held);
                    said = sq.lets_go_s(i, vot);
                    short_release = v.short_release_before.iter().any(|x| *x == environment::sound(&next));
                } else {
                    nasal = true;
                    velic_target = v.velic_target.expect("a nasal's velic target") * sq.leans[i].by(Lever::NoseWider).exp2();
                    velic_extension = v.velic_extension_s.expect("a nasal's velic extension");
                }
            }
            let own = leant(sq, vt, i, &oral);
            if plosive {
                if vot < 0.0 {
                    vot = 0.0;
                }
                if short_release {
                    vot = pl.short_release_vot_s;
                    offset_tau = pl.short_release_offset_tau_s;
                }
                let ph = ph.expect("a plosive's phone");
                let closure_begin = (mod_begin - sq.joined[i].sooner_s).max(0.0);
                let mut closure_end = if held { mod_end } else { said.map_or(end - vot, |s| s.min(end)) };
                if closure_end - closure_begin < pl.min_closure_s {
                    closure_end = closure_begin + pl.min_closure_s;
                }
                let glottal_begin = closure_begin - pl.glottis_lead_s;
                let mut glottal_end = mod_end - pl.glottis_end_before_end_s;
                if glottal_end - glottal_begin < pl.glottis_min_s {
                    glottal_end = glottal_begin + pl.glottis_min_s;
                }
                if is_voiced(name) {
                    glottal_end = end - pl.voiced_glottis_end_before_end_s;
                }
                if is_fricative(&next_audible) && is_voiced(&next_audible) {
                    glottal_end -= pl.glottis_shortened_before_voiced_fricative_s;
                }
                if ph.released_into.iter().any(|x| *x == environment::sound(&next)) {
                    closure_end = end;
                    glottal_end = end - pl.released_glottis_end_before_end_s;
                }
                if is_lateral(&next) && ph.lateral_release {
                    glottal_end = end - pl.lateral_release_glottis_end_before_end_s;
                }
                if glottal_end < glottal_begin + pl.min_glottal_gesture_s {
                    glottal_end = glottal_begin + pl.min_glottal_gesture_s;
                }
                let connect = oral == prev_oral;
                self.add_closing_gesture(vt, tier, &own, (closed(), closed()), closure_begin, closure_end, onset_tau, (from, release(offset_tau)), connect);
                let glottal_begin = glottal_begin.max(0.0);
                let glottal_end = if shut(ph) { closure_end + vot } else { glottal_end.max(0.0) };
                if !asked.parted {
                    put(&mut self.seq[GLOTTAL_SHAPE], gesture(glottal_end - glottal_begin, 0.0, glottal, DEFAULT_TIME_CONSTANT_S, false), glottal_begin);
                } else if shut(ph) {
                    laid.shut.push(Shut { stops_s: closure_begin, back_s: glottal_end });
                }
                if let Some(second) = &ph.second {
                    self.second(vt, second, (tier, (closure_begin, closure_end)), asked);
                }
                let until = |by: &Airstream| ph.second.as_ref().filter(|_| by.between()).map_or(1.0, |s| s.until);
                let from = |by: &Airstream| ph.second.as_ref().filter(|_| by.between()).map_or(0.0, |s| s.from);
                let at = |share: f64| closure_begin + share * (closure_end - closure_begin);
                let hisses_s = |by: &Airstream| ph.second.as_ref().filter(|_| by.between()).and_then(|s| s.hisses_s).unwrap_or(0.0);
                let lets_go = |by: &Airstream| if by.shut { glottal_end } else { at(until(by)) + hisses_s(by) };
                laid.moved.extend(ph.airstream.map(|by| Moved { by: by.behind(ph.articulator), begin_s: at(from(&by)), until_s: at(until(&by)), lets_go_s: lets_go(&by) }));
            } else if nasal {
                let closure_begin = (mod_begin - sq.joined[i].sooner_s).max(0.0);
                let closure_end = mod_end;
                let mut velic_begin = mod_begin - velic_extension;
                let mut velic_end = mod_end + velic_extension;
                if is_plosive(&prev_audible) {
                    velic_begin = mod_begin - na.velic_lead_after_plosive_s;
                }
                if is_plosive(&next_audible) {
                    velic_end = mod_end;
                }
                let shuts_the_nose = |name: &str| is_fricative(name) && !(asked.standing && leaves_the_nose(name));
                if shuts_the_nose(&prev_audible) {
                    velic_begin = mod_begin - na.velic_beside_fricative_s;
                }
                if shuts_the_nose(&next_audible) {
                    velic_end = mod_end + na.velic_beside_fricative_s;
                }
                if is_lateral(&prev_audible) {
                    velic_begin = mod_begin - na.velic_beside_lateral_s;
                }
                if is_lateral(&next_audible) {
                    velic_end = mod_end + na.velic_beside_lateral_s;
                }
                let mut opened = Vec::new();
                if let Some((begin_s, beside_cm2)) = sq.nose_s[i].and_then(|half_s| nose_opens(sq, vt, i, half_s, velic_target)).filter(|opens| opens.0 < velic_begin) {
                    velic_begin = begin_s;
                    opened.push((closure_begin, beside_cm2));
                }
                let velic_begin = velic_begin.max(0.0);
                let connect = oral == prev_oral;
                if shuts(&oral) {
                    self.add_closing_gesture(vt, tier, &own, (closed(), closed()), closure_begin, closure_end, onset_tau, (from, release(offset_tau).into_rest(into)), connect);
                } else {
                    self.add_standing_gesture(vt, tier, &own, (closure_begin, closure_end), onset_tau, (from, release(onset_tau).into_rest(into)), (connect, false));
                }
                let next_nasal = phone(&next_audible).is_some_and(|p| p.manner == Some(Manner::Nasal));
                let mut closes_tau = VELIC_CLOSING_TIME_CONSTANT_S;
                if let Some(rest) = into {
                    if next_nasal {
                        velic_end = sq.begin((i + PAIR) as i64);
                    } else {
                        closes_tau = unhurried_tau_s(rest.set_s.map_or(UNHURRIED_S, |s| s - rest.free_s)).max(closes_tau);
                    }
                }
                self.add_velic_opening_gesture(vt, velic_begin, velic_end, (velic_target, closes_tau), &opened);
                if let Some(second) = ph.and_then(|p| p.second.as_ref()) {
                    self.second(vt, second, (tier, (closure_begin, closure_end)), asked);
                }
            } else if let Some(target) = ph.and_then(|p| p.rules.v24.as_ref()).and_then(|v| v.velic_target) {
                self.add_velic_opening_gesture(vt, begin, end, (target, VELIC_CLOSING_TIME_CONSTANT_S), &[]);
            }
            prev_oral = oral;
        }
        onsets
    }

    /**
        The F0 tier from the segments' f0_20%_Hz, f0_50%_Hz and f0_80%_Hz (createPitchGestures): their nodes, those
        missing filled between the given (or held), a glottal stop's dip (its middle falling 100 st/s of its length, to
        50 st at least, its edges no higher than their neighbours), each node a target reached by a line from the last.
        Left as it was where no segment gives an F0. */
    fn pitch_gestures(&mut self, original: &[Segment]) {
        struct Node {
            name: String,
            percent: i32,
            time_s: f64,
            f0_hz: f64,
        }
        let p = &rules24().pitch;
        let min_f0_hz = p.least_f0_hz;
        let glottal_stop = |s: &str| manner(s) == Some(Manner::GlottalStop);
        let value = |seg: &Segment, key: &str| -> f64 { seg.label(key).map(atof).unwrap_or(0.0) };
        let mut nodes: Vec<Node> = Vec::new();
        let mut start = 0.0;
        for seg in original {
            let d = seg.duration_s;
            if glottal_stop(&seg.name) {
                for (percent, at) in [(0, start), (50, start + 0.5 * d), (100, start + d)] {
                    nodes.push(Node { name: seg.name.clone(), percent, time_s: at, f0_hz: 0.0 });
                }
            } else if !seg.name.is_empty() {
                for (percent, key, r) in [(20, "f0_20%_Hz", 0.2), (50, "f0_50%_Hz", 0.5), (80, "f0_80%_Hz", 0.8)] {
                    nodes.push(Node { name: seg.name.clone(), percent, time_s: start + r * d, f0_hz: value(seg, key) });
                }
            }
            start += d;
        }
        if !nodes.iter().any(|x| x.f0_hz >= min_f0_hz) {
            return;
        }
        self.seq[F0].gestures.clear();
        let count = nodes.len();
        for i in 0..count {
            if nodes[i].f0_hz < min_f0_hz {
                let mut left = i;
                while left > 0 && nodes[left].f0_hz < min_f0_hz {
                    left -= 1;
                }
                let mut right = i;
                while right < count - 1 && nodes[right].f0_hz < min_f0_hz {
                    right += 1;
                }
                let (lf, rf, lt, rt) = (nodes[left].f0_hz, nodes[right].f0_hz, nodes[left].time_s, nodes[right].time_s);
                nodes[i].f0_hz = if lf >= min_f0_hz && rf >= min_f0_hz {
                    let mut diff = rt - lt;
                    if diff < p.least_interval_s {
                        diff = p.least_interval_s;
                    }
                    lf + (rf - lf) * (nodes[i].time_s - lt) / diff
                } else if lf >= min_f0_hz {
                    lf
                } else if rf >= min_f0_hz {
                    rf
                } else {
                    min_f0_hz
                };
            }
        }
        for i in 1..count.saturating_sub(1) {
            if glottal_stop(&nodes[i].name) {
                if nodes[i].percent == 0 {
                    if nodes[i].f0_hz > nodes[i - 1].f0_hz {
                        nodes[i].f0_hz = nodes[i - 1].f0_hz;
                    }
                } else if nodes[i].percent == 100 {
                    if nodes[i].f0_hz > nodes[i + 1].f0_hz {
                        nodes[i].f0_hz = nodes[i + 1].f0_hz;
                    }
                } else if nodes[i].percent == 50 {
                    let length = nodes[i + 1].time_s - nodes[i - 1].time_s;
                    let mut st = f0_st(nodes[i].f0_hz) - length * p.glottal_stop_dip_st_per_s;
                    if st < p.glottal_stop_floor_st {
                        st = p.glottal_stop_floor_st;
                    }
                    nodes[i].f0_hz = f0_hz(st);
                }
            }
        }
        let epsilon = p.least_interval_s;
        let mut prev_st = 0.0;
        for i in 0..count {
            let st = f0_st(nodes[i].f0_hz);
            let mut g = gesture(0.0, 0.0, "", p.tau_s, false);
            if i == 0 {
                g.duration_s = nodes[i].time_s - p.first_node_lead_s;
                if g.duration_s < epsilon {
                    g.duration_s = epsilon;
                }
                g.d_val = st;
            } else {
                g.duration_s = nodes[i].time_s - nodes[i - 1].time_s;
                if g.duration_s < epsilon {
                    g.duration_s = epsilon;
                }
                g.d_val = prev_st;
                g.slope = (st - prev_st) / g.duration_s;
            }
            self.seq[F0].gestures.push(g);
            prev_st = st;
        }
    }

    /**
        A constriction's gesture placed so that the tract stands narrowed to it over `during` (s): no wider at either
        bound than so many times the narrowest it comes to in the segment's middle, held (languages/rules-2.4.json
        `closing.closed_area_factor`, as a closure's over the tube's least area); or all the way there from its beginning on
        (`at_once`), as a trill's, thrown from it. */
    #[allow(clippy::too_many_arguments)]
    fn add_standing_gesture(&mut self, vt: &mut VocalTract, tier: usize, name: &str, during: (f64, f64), tau: f64, release: (Option<Rest>, Release), (connect, at_once): (bool, bool)) {
        let c = &rules24().closing;
        let middle = HALF * (during.0 + during.1);
        let (narrowest, behind_teeth_cm) = self.narrowest(vt, tier, name, (middle - c.return_taus * tau).max(0.0), middle + c.min_closure_s, tau, tau, middle, Look::default(), &[]);
        let narrow = |factor: f64| Narrow { cm2: factor * narrowest.max(tube::MIN_AREA_CM2), at: Look { behind_teeth_cm: Some(behind_teeth_cm), ..Look::default() }, shuts: false };
        let reached = 1.0 + REACHED_WITHIN;
        self.add_closing_gesture(vt, tier, name, (narrow(if at_once { reached } else { c.closed_area_factor }), narrow(reached)), during.0, during.1, tau, release, connect);
    }

    /**
        A closing gesture placed so the tract is closed from `closure_begin` to `closure_end` (addClosingGesture) --
        no wider than `within` has it at the tier's articulator --: its
        start moved back 2.5 ms at a time until it closes by the closure's start (or joined to the same gesture before
        it), its end moved back while it stays closed through, or on until it closes at the closure's end; its release
        quickened 0.5 ms at a time (to 5 ms) until it opens by the closure's end. Or, let go as its articulator is
        measured to go, begun where `begins` finds it, held from the closure's start on where it is stopped (`held`: where it
        is as narrow as `reached`) and its end where `let_go` finds it, no sooner than it is stopped. Out of a silence (`from`)
        it is made by the slowest movement that begins no sooner than the sounds before are done, and into one
        (`Release::Unhurried`) let go as slowly.
        (Its walls on their way together are looked for as they leave open what lies between them, and once met as flesh that
        has: `Look`, `Narrow::left`.) */
    #[allow(clippy::too_many_arguments)]
    fn add_closing_gesture(&mut self, vt: &mut VocalTract, tier: usize, name: &str, (within, reached): (Narrow, Narrow), closure_begin: f64, mut closure_end: f64, mut onset_tau: f64, (from, release): (Option<Rest>, Release), connect: bool) {
        const TIME_STEP_S: f64 = 1.0 / CURVE_SAMPLING_RATE as f64;
        let c = &rules24().closing;
        let max_d = c.longest_gesture_s;
        if closure_end < closure_begin + c.min_closure_s {
            closure_end = closure_begin + c.min_closure_s;
        }
        let mut gb = closure_begin - c.start_before_closure_s;
        let mut ge = closure_begin;
        if connect {
            let seq = &self.seq[tier];
            let mut prev: i64 = -1;
            let mut pos = 0.0;
            for (i, g) in seq.gestures.iter().enumerate() {
                pos += g.duration_s;
                if !g.neutral && pos < closure_begin {
                    prev = i as i64;
                }
            }
            if prev != -1 {
                let mut end = 0.0;
                for g in &seq.gestures[..=prev as usize] {
                    end += g.duration_s;
                }
                gb = end;
            }
        }
        if let Some(rest) = from.filter(|_| !connect) {
            let slowest = unhurried_tau_s(UNHURRIED_S).max(onset_tau);
            onset_tau = furthest((onset_tau, slowest), UNHURRIED_WITHIN_S, |tau| self.begins(vt, tier, name, within, (closure_begin, closure_end), tau) >= rest.free_s);
        }
        let mut offset_tau = match release {
            Release::Within(tau) => tau,
            Release::Unhurried(tau, by) => {
                if !connect {
                    gb = self.begins(vt, tier, name, within, (closure_begin, closure_end), onset_tau);
                }
                let held = by.map_or(Vec::new(), |by| self.held_at(vt, tier, name, reached, (closure_begin, closure_end), by.pressed_cm));
                let ge = closure_end.max(gb + c.shortest_gesture_s);
                let stands = self.shaped(vt, tier, name, (gb, ge), (onset_tau, onset_tau), &held, closure_begin);
                let tau = by.map_or(tau, |by| tau.max(by.tau_s(way_cm(tier, [&stands, &self.vowel_stood(vt, ge)]))));
                self.put_closing_gesture(tier, name, gb, ge, onset_tau, tau, &held);
                return;
            }
            Release::Measured(by) => {
                if !connect {
                    gb = self.begins(vt, tier, name, within, (closure_begin, closure_end), onset_tau);
                }
                let mut held = self.held_at(vt, tier, name, reached, (closure_begin, closure_end), by.pressed_cm);
                let mut there = closure_begin.max(gb + c.shortest_gesture_s);
                if let Some(first) = held.first_mut().filter(|first| (TWO * PLACE..1.0).contains(&first.share) && !connect) {
                    first.from_s = self.met(vt, tier, name, (within, reached), (gb, closure_begin, closure_end), onset_tau, (first.share, by.pressed_cm));
                    there = there.max(first.from_s + TWO * MIN_GESTURE_DURATION_S);
                }
                let (ge, tau) = self.let_go(vt, tier, name, within, gb, (there, closure_end), onset_tau, by, &held);
                self.put_closing_gesture(tier, name, gb, ge, onset_tau, tau, &held);
                return;
            }
        };
        let mut closed = false;
        let mut error = false;
        if gb <= 0.0 {
            gb = 0.0;
            closed = true;
        }
        while !connect && !closed && !error {
            gb -= TIME_STEP_S;
            closed = self.held(vt, tier, name, gb, ge, onset_tau, offset_tau, closure_begin, (within.cm2, within.at));
            if gb < c.earliest_start_s || ge - gb > max_d {
                if ge - gb > max_d {
                    gb = closure_begin - c.start_before_closure_s;
                }
                error = true;
            }
        }
        closed = self.held(vt, tier, name, gb, ge, onset_tau, offset_tau, closure_end, (within.cm2, within.left()));
        if closed {
            let (mut onset, mut offset, mut too_short) = (true, true, false);
            while onset && offset && !too_short {
                ge -= TIME_STEP_S;
                onset = self.held(vt, tier, name, gb, ge, onset_tau, offset_tau, closure_begin, (within.cm2, within.at));
                offset = self.held(vt, tier, name, gb, ge, onset_tau, offset_tau, closure_end, (within.cm2, within.left()));
                if ge - gb < c.shortest_gesture_s {
                    too_short = true;
                }
            }
            if !onset || too_short {
                ge += TIME_STEP_S;
            }
            while offset && offset_tau >= c.release_tau_least_s + c.release_tau_step_s {
                offset_tau -= c.release_tau_step_s;
                offset = self.held(vt, tier, name, gb, ge, onset_tau, offset_tau, closure_end, (within.cm2, within.left()));
            }
        } else {
            error = false;
            while !closed && !error {
                ge += TIME_STEP_S;
                closed = self.held(vt, tier, name, gb, ge, onset_tau, offset_tau, closure_end, (within.cm2, within.left()));
                if ge - gb > max_d {
                    ge = gb + c.shortest_gesture_s;
                    error = true;
                }
            }
        }
        self.put_closing_gesture(tier, name, gb, ge, onset_tau, offset_tau, &[]);
    }

    /**
        Where a constriction stands over `during`, vowel by vowel as they pass under it: just so far past the place on its
        way at which it is `reached` as it is `pressed_cm`, which it comes back, let go, before it leaves that place; and, where
        it shuts, no nearer than its walls meet. Hardly on its way at all where the vowels' own line goes there, as the whole
        tongue does for an English [l]. A hiss
        stands at the whole of its shape: its passage is reached on the way there, but its jet sounds by the jaw, the
        teeth and the lips before it, and those it reaches only with the rest. */
    fn held_at(&mut self, vt: &mut VocalTract, tier: usize, name: &str, reached: Narrow, during: (f64, f64), pressed_cm: f64) -> Vec<Held> {
        if crate::hisses::passage(upright(name)).is_some() {
            return vec![Held { from_s: during.0, share: 1.0 }];
        }
        let mut begun = 0.0;
        let vowels: Vec<(f64, f64, String)> = self.seq[VOWEL]
            .gestures
            .iter()
            .map(|g| {
                begun += g.duration_s;
                (begun - g.duration_s, begun, g.s_val.clone())
            })
            .collect();
        let under = vowels.into_iter().filter(|(from, until, _)| *until > during.0 && *from < during.1);
        under
            .map(|(from, _, vowel)| {
                let mut still = GesturalScore::new();
                still.seq[VOWEL].gestures.push(gesture(1.0, 0.0, &vowel, DEFAULT_TIME_CONSTANT_S, false));
                let own = still.tract_params_at(vt, 0.0);
                let mut stood = |share: f64| -> GesturalScore {
                    still.seq[tier].gestures = vec![gesture(1.0, share, name, DEFAULT_TIME_CONSTANT_S, false)];
                    still.clone()
                };
                let whole = stood(1.0).tract_params_at(vt, 0.0);
                let mut stands = |share: f64, look: Look| stood(share).bounded(vt, tier, 0.0, look).0 <= reached.cm2;
                let parts = furthest((1.0, 0.0), PLACE, |share| stands(share, reached.left()));
                let pressed = if parts > PLACE { parts + pressed_cm / way_cm(tier, [&own, &whole]) } else { parts };
                let met = if reached.shuts { furthest((1.0, 0.0), PLACE, |share| stands(share, reached.at)) } else { 0.0 };
                Held { from_s: from.max(during.0), share: pressed.max(met).min(1.0) }
            })
            .collect()
    }

    /**
        When the articulator of a closing gesture begun at `gb` is stopped by what it closes on, before a closure's end (s): as
        soon as it is so far past where it is `reached` that, let go to the vowel that follows, it goes `pressed_cm` before it
        leaves that place; and no sooner than that its walls, which follow it (flesh.rs `follows_s`), are `within` at the closure's
        beginning all the same, and still at its end: the rest of a tongue goes on, and a tip stopped at its first touch in an
        [ɳ] beside an [i] was drawn .3 cm2 off the palate as the body behind it went on down. Walls that have met stay shut
        some way back from where they do: stopped as far back before they had, a [p]'s lips between two [u]s stood .008 cm2 open. */
    #[allow(clippy::too_many_arguments)]
    fn met(&mut self, vt: &mut VocalTract, tier: usize, name: &str, (within, reached): (Narrow, Narrow), (gb, begin, end): (f64, f64, f64), tau: f64, (share, pressed_cm): (f64, f64)) -> f64 {
        let stored = self.seq[tier].gestures.clone();
        self.put_closing_gesture(tier, name, gb, end, tau, tau, &[]);
        let vowel = self.vowel_stood(vt, end);
        let walls = Look { walls: true, ..within.at };
        let met_s = furthest((end, (begin - follows_s(muscled_per_s())).max(gb)), INSTANT_S, |at_s| {
            let unstopped = std::mem::replace(&mut self.seq[tier].gestures, stored.clone());
            let there = [(begin.max(gb), walls), (end, within.left())].into_iter().all(|(at, look)| self.narrowest(vt, tier, name, gb, end, tau, tau, at, look, &[Held { from_s: at_s, share }]).0 <= within.cm2);
            self.seq[tier].gestures = unstopped;
            if !there {
                return false;
            }
            let mut params = self.tract_params_at(vt, at_s);
            let back = (pressed_cm / way_cm(tier, [&params, &vowel])).min(1.0);
            moved(tier).iter().for_each(|&m| params[m] += back * (vowel[m] - params[m]));
            bounded_by(vt, tier, &[(1.0, params)], reached.left()).0 <= reached.cm2
        });
        self.seq[tier].gestures = stored;
        met_s
    }

    /// The shape of the vowel at `at` (s), stood in.
    fn vowel_stood(&self, vt: &VocalTract, at: f64) -> [f64; NUM_PARAMS] {
        let mut open = GesturalScore::new();
        open.seq[VOWEL].gestures = self.vowels_at(at).map(|(_, now, _)| self.seq[VOWEL].gestures[now].clone()).into_iter().collect();
        open.tract_params_at(vt, 0.0)
    }

    /// The tract's shape at `at` (s), the closing gesture put as asked.
    #[allow(clippy::too_many_arguments)]
    fn shaped(&mut self, vt: &VocalTract, tier: usize, name: &str, (gb, ge): (f64, f64), (onset_tau, offset_tau): (f64, f64), held: &[Held], at: f64) -> [f64; NUM_PARAMS] {
        let stored = self.seq[tier].gestures.clone();
        self.put_closing_gesture(tier, name, gb, ge, onset_tau, offset_tau, held);
        let shape = self.tract_params_at(vt, at);
        self.seq[tier].gestures = stored;
        shape
    }

    /**
        When the closing gesture begun at `gb` ends, between when it is stopped and its closure's end, and the time constant (s)
        its articulator then goes in: its own (`Movement::tau_s`), or, where the closure let go at once does not open so by its
        end -- it is shorter than that takes --, let go at once in the longest in which it does. A sound the breath has passed is
        heard to end there, its articulator so far on its way by then (`Movement::passed`). */
    #[allow(clippy::too_many_arguments)]
    fn let_go(&mut self, vt: &mut VocalTract, tier: usize, name: &str, within: Narrow, gb: f64, during: (f64, f64), onset_tau: f64, by: Movement, held: &[Held]) -> (f64, f64) {
        let stands = self.shaped(vt, tier, name, (gb, during.1), (onset_tau, onset_tau), held, during.0);
        let whole_cm = way_cm(tier, [&stands, &self.vowel_stood(vt, during.1)]);
        let own_tau = by.tau_s(whole_cm).max(rules24().closing.release_tau_least_s);
        let mut opens = |ge: f64, tau: f64| {
            by.passed.is_none_or(|share| way_cm(tier, [&stands, &self.shaped(vt, tier, name, (gb, ge), (onset_tau, tau), held, during.1)]) >= share * whole_cm)
                && self.narrowest(vt, tier, name, gb, ge, onset_tau, tau, during.1, within.left(), held).0 >= within.cm2
        };
        let ge = furthest(during, INSTANT_S, |ge| opens(ge, own_tau));
        if ge > during.0 || opens(during.0, own_tau) {
            return (ge, own_tau);
        }
        (during.0, furthest((rules24().closing.release_tau_least_s, own_tau), PACE_S, |tau| opens(during.0, tau)))
    }

    /**
        The latest start that closes the walls by the beginning of the interval.
        The two samples in `stands_by` straddle contact. Hold the target through
        both as in `met`, or a following fricative can close the trial before
        the stop does. Look twice as far back each time, then between the last
        two. Where none holds, start as in the rules (languages/rules-2.4.json). */
    fn begins(&mut self, vt: &mut VocalTract, tier: usize, name: &str, within: Narrow, (closure_begin, closure_end): (f64, f64), onset_tau: f64) -> f64 {
        let c = &rules24().closing;
        let latest = closure_begin - c.start_before_closure_s;
        if latest <= 0.0 {
            return 0.0;
        }
        let look = Look { walls: true, ..within.at };
        let mut held = |gb: f64| self.held(vt, tier, name, gb, closure_end, onset_tau, c.release_tau_least_s, closure_begin, (within.cm2, look));
        let (mut back, mut late) = (c.start_before_closure_s, latest);
        loop {
            let gb = latest - back;
            if closure_begin - gb > c.longest_gesture_s {
                return latest;
            }
            if gb < c.earliest_start_s {
                return if held(c.earliest_start_s) { furthest((c.earliest_start_s, late), INSTANT_S, held) } else { c.earliest_start_s };
            }
            if held(gb) {
                return furthest((gb, late), INSTANT_S, held);
            }
            (back, late) = (TWO * back, gb);
        }
    }

    /// Whether the closing gesture put as asked holds its constriction at `at`, by its narrowest section there.
    #[allow(clippy::too_many_arguments)]
    fn held(&mut self, vt: &mut VocalTract, tier: usize, name: &str, gb: f64, ge: f64, onset_tau: f64, offset_tau: f64, at: f64, (within_cm2, look): (f64, Look)) -> bool {
        self.narrowest(vt, tier, name, gb, ge, onset_tau, offset_tau, at, look, &[]).0 < within_cm2
    }

    /**
        The narrowest section at `at` (cm2; how far behind the teeth, cm) at the articulator of `tier`, the closing gesture
        put as asked (hasVocalTactClosure, which has the tract closed where it is narrower than twice the tube's least
        area): at the lower lip, the tongue's last 2.2 cm or the tongue behind them; of these near where it is looked for,
        languages/phones.json `hisses`' `stands_within_cm`, where a place is given, or the nearest to it. */
    #[allow(clippy::too_many_arguments)]
    fn narrowest(&mut self, vt: &mut VocalTract, tier: usize, name: &str, gb: f64, ge: f64, onset_tau: f64, offset_tau: f64, at: f64, look: Look, held: &[Held]) -> (f64, f64) {
        let stored = self.seq[tier].gestures.clone();
        self.put_closing_gesture(tier, name, gb, ge, onset_tau, offset_tau, held);
        let least = self.bounded(vt, tier, at, look);
        self.seq[tier].gestures = stored;
        least
    }

    /// The narrowest section at `at` at the articulator of `tier` (`narrowest`), the score as it is.
    fn bounded(&self, vt: &mut VocalTract, tier: usize, at: f64, look: Look) -> (f64, f64) {
        let instants = stands_by(if look.walls { muscled_per_s() } else { 0.0 });
        let asked: Vec<(f64, [f64; NUM_PARAMS])> = instants.iter().filter(|(_, weight)| *weight > 0.0).map(|(after, weight)| (*weight, self.tract_params_at(vt, (at + after).max(0.0)))).collect();
        bounded_by(vt, tier, &asked, look)
    }

    /**
        A closing gesture, standing from each of `held` on where that says, and its return to neutral, the return ten of its time constants long or as long as the
        neutral gestures after it allow (putClosingGesture). */
    #[allow(clippy::too_many_arguments)]
    fn put_closing_gesture(&mut self, tier: usize, name: &str, gb: f64, ge: f64, onset_tau: f64, offset_tau: f64, held: &[Held]) {
        let mut ends_s = 0.0;
        let goes_on = self.seq[tier].gestures.iter().any(|g| {
            ends_s += g.duration_s;
            !g.neutral && upright(&g.s_val) == upright(name) && (ends_s - gb).abs() < MIN_GESTURE_DURATION_S
        });
        let mut index = put(&mut self.seq[tier], gesture(ge - gb, 0.0, name, onset_tau, false), gb) + 1;
        let count = self.seq[tier].gestures.len();
        let mut neutral = 0.0;
        while index < count {
            let g = &self.seq[tier].gestures[index];
            if g.neutral {
                neutral += g.duration_s;
            } else {
                break;
            }
            index += 1;
        }
        let mut ret = rules24().closing.return_taus * offset_tau;
        if ret > neutral {
            ret = neutral;
        }
        put(&mut self.seq[tier], gesture(ret, 0.0, "", offset_tau, true), ge);
        for (k, at) in held.iter().enumerate() {
            let until = held.get(k + 1).map_or(ge, |next| next.from_s.min(ge));
            let least_s = if k == 0 && at.share < 1.0 && !goes_on { until - TWO * MIN_GESTURE_DURATION_S } else { f64::INFINITY };
            let from = at.from_s.min(least_s).max(gb);
            if until - from > MIN_GESTURE_DURATION_S {
                put(&mut self.seq[tier], gesture(until - from, at.share, name, onset_tau, false), from);
            }
        }
    }

    /**
        A velic gesture placed so the port is open (by 0.01 cm2) from `open_begin` to `open_end`
        (addVelicOpeningGesture): its start moved back 2.5 ms at a time until it is open by the opening's start, its end
        on from 10 ms after that until it is open at the opening's end; its return to closed after it, in `closes_tau` (s).
        `first`: until when it goes no further than to a lesser opening, and which. */
    fn add_velic_opening_gesture(&mut self, vt: &VocalTract, open_begin: f64, mut open_end: f64, (target, closes_tau): (f64, f64), first: &[(f64, f64)]) {
        const TIME_STEP_S: f64 = 1.0 / CURVE_SAMPLING_RATE as f64;
        let v = &rules24().velic;
        let max_d = v.longest_gesture_s;
        if open_end < open_begin + v.min_opening_s {
            open_end = open_begin + v.min_opening_s;
        }
        let mut gb = open_begin;
        let mut ge = open_end + v.end_after_opening_s;
        if gb <= 0.0 {
            gb = 0.0;
        }
        if ge < gb + v.min_gesture_s {
            ge = gb + v.min_gesture_s;
        }
        let mut open = self.has_velic_opening(vt, gb, ge, target, open_begin);
        let mut error = false;
        while !open && !error {
            gb -= TIME_STEP_S;
            open = self.has_velic_opening(vt, gb, ge, target, open_begin);
            if gb < v.earliest_start_s || ge - gb > max_d {
                if ge - gb > max_d {
                    gb = open_begin - v.fallback_lead_s;
                }
                error = true;
            }
        }
        ge = gb + v.first_end_after_start_s;
        open = self.has_velic_opening(vt, gb, ge, target, open_end);
        error = false;
        while !open && !error {
            ge += TIME_STEP_S;
            open = self.has_velic_opening(vt, gb, ge, target, open_end);
            if ge - gb > max_d {
                ge = gb + v.first_end_after_start_s;
                error = true;
            }
        }
        put(&mut self.seq[VELIC], gesture(ge - gb, target, "", VELIC_OPENING_TIME_CONSTANT_S, false), gb);
        put(&mut self.seq[VELIC], gesture(rules24().velic.return_taus * closes_tau, 0.0, "", closes_tau, true), ge);
        for &(until, lesser) in first.iter().filter(|(until, _)| until - gb > MIN_GESTURE_DURATION_S) {
            put(&mut self.seq[VELIC], gesture(until.min(ge) - gb, lesser, "", VELIC_OPENING_TIME_CONSTANT_S, false), gb);
        }
    }

    /// Whether the velic port is open by 0.01 cm2 at `at`, the opening gesture put as asked (hasVelicOpening).
    fn has_velic_opening(&mut self, vt: &VocalTract, gb: f64, ge: f64, target: f64, at: f64) -> bool {
        let stored = self.seq[VELIC].gestures.clone();
        put(&mut self.seq[VELIC], gesture(ge - gb, target, "", VELIC_OPENING_TIME_CONSTANT_S, false), gb);
        put(&mut self.seq[VELIC], gesture(rules24().velic.return_taus * VELIC_CLOSING_TIME_CONSTANT_S, 0.0, "", VELIC_CLOSING_TIME_CONSTANT_S, true), ge);
        let open = self.tract_params_at(vt, at)[VO] >= rules24().velic.open_cm2;
        self.seq[VELIC].gestures = stored;
        open
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::v24::glottis::PRESSURE;
    use crate::v24::tract::{HY, LD, LP, NUM_PARAMS, TCX, TCY, TTX, TTY};

    /** A moving vowel under a stop that opens into a hiss. The
        contact found at the first instant has to hold after the
        actual length of the closure has been laid. */
    #[test]
    fn contact_in_a_stop_leading_to_a_hiss() {
        let Some(mut speaker) = crate::parting::tests::speaker("W02") else { return };
        let vt = &mut speaker.tract;
        vt.mended = true;
        crate::hisses::own_anatomy(vt);
        let stop = phone("t").unwrap();
        let name = stop.closure.as_deref().unwrap();
        let tau = stop.rules.v24.as_ref().unwrap().onset_tau_s.unwrap_or(DEFAULT_TIME_CONSTANT_S);
        let (begin, end) = (0.6, 0.65);
        for (from, into) in [("o", "i"), ("u", "a"), ("a", "o")] {
            let mut score = GesturalScore::new();
            score.seq[VOWEL].gestures.push(gesture(0.58, 0., from, DEFAULT_TIME_CONSTANT_S, false));
            score.seq[VOWEL].gestures.push(gesture(0.4, 0., into, DEFAULT_TIME_CONSTANT_S, false));
            let hiss = phone("s").unwrap().oral.as_deref().unwrap();
            put(&mut score.seq[TONGUE_TIP], gesture(0.085, 0., hiss, DEFAULT_TIME_CONSTANT_S, false), 0.59);
            let gb = score.begins(vt, TONGUE_TIP, name, closed(), (begin, end), tau);
            score.put_closing_gesture(TONGUE_TIP, name, gb, end, tau, tau, &[]);
            let open = score.bounded(vt, TONGUE_TIP, begin, Look { walls: true, ..Look::default() }).0;
            assert!(open <= closed().cm2, "{from} to {into} leaves {open} cm2 at contact");
        }
    }

    /// A voiced fricative keeps as much more of its voice as a manner asks, and all of it where what its speakers let go of it is over sooner than folds can stop and swing again.
    #[test]
    fn a_voice_goes_on_where_it_cannot_stop_so_briefly() {
        let voiced = |share: f64, voicing: f64, gone_s: f64| Breaks { voiced: Some(share), ..Breaks::default() }.voiced_for(voicing, 0.1, gone_s).voiced.unwrap();
        for (share, voicing, gone_s, kept) in [(0.9, 0.0, 0.04, 1.0), (0.7, 0.0, 0.04, 0.7), (0.9, 0.0, 0.0, 0.9), (0.2, 0.5, 0.04, 0.6), (0.2, 1.0, 0.0, 1.0)] {
            assert!((voiced(share, voicing, gone_s) - kept).abs() < 1e-12, "{share} with {voicing} of the rest: {}", voiced(share, voicing, gone_s));
        }
        assert!(Breaks::default().voiced_for(1.0, 0.1, 0.04).voiced.is_none());
    }

    /** A run's last vowel stands until its last sound is let go, and the mouth goes to rest from there; by 2.4's rules it goes as the vowel ends. */
    #[test]
    fn a_last_vowel_stands_until_the_last_sound_is_let_go() {
        let Some(speaker) = crate::parting::tests::jd2() else { return };
        let segments: Vec<Segment> = [("", 0.4), ("a", 0.2), ("g", 0.1), ("s", 0.1), ("", 0.4)].map(|(name, duration_s)| Segment { name: name.into(), duration_s, labels: Vec::new() }).into();
        let shape_at = |standing: bool, at_s: f64| {
            let (mut score, mut tract) = (GesturalScore::new(), speaker.tract.clone());
            score.from_segments_with(&segments, &mut tract, &mut |_, _| {}, &Laying { standing, ..Laying::default() });
            let mut end_s = 0.0;
            score.seq[VOWEL].gestures.iter().find(|g| { end_s += g.duration_s; end_s > at_s }).map(|g| g.s_val.clone())
        };
        let rest = Some(rules24().neutral_vowel.clone());
        assert_eq!([0.5, 0.65, 0.79, 0.81].map(|s| shape_at(true, s) == rest), [false, false, false, true]);
        assert_eq!([0.5, 0.65].map(|s| shape_at(false, s) == rest), [false, true]);
    }

    /// A run that begins however soon after another has its breath: at rests the breath's quickest rise fits by rounding alone, too.
    #[test]
    fn a_run_right_after_another_has_its_breath() {
        const FULL: std::ops::RangeInclusive<f64> = 0.9..=1.1;
        let Some(speaker) = crate::parting::tests::jd2() else { return };
        let full = rules24().lungs.pressure_dpa;
        for k in 0..200 {
            let rest_s = 1e-5 * 1.05f64.powi(k);
            let segments: Vec<Segment> = [("", 0.4), ("a", 0.36), ("", rest_s), ("a", 0.36), ("", 0.4)].map(|(name, duration_s)| Segment { name: name.into(), duration_s, labels: Vec::new() }).into();
            let (mut score, mut tract) = (GesturalScore::new(), speaker.tract.clone());
            score.from_segments_with(&segments, &mut tract, &mut |_, _| {}, &Laying { standing: true, parted: true, rising: true, ..Laying::default() });
            let curves = score.curves(&tract, &speaker.glottis);
            let held = curves.glottis[PRESSURE][((0.4 + 0.36 + rest_s + 0.2) * CURVE_SAMPLING_RATE as f64) as usize] / full;
            assert!(FULL.contains(&held), "after a rest of {rest_s} s the breath is {held} of the whole");
        }
    }

    /**
        The nose stands open as the tongue lets an [n] go into an [h], which needs it shut no more than a vowel does, and no
        less than into a vowel; into an [s] it is nearer shut by then. Shut before an [h], it held the breath behind the tongue, and that went as a [d]. */
    #[test]
    fn a_nasal_leaves_the_nose_open_into_an_aitch() {
        const BEGINS_S: f64 = 0.6;
        const LONG_S: f64 = 0.07;
        let Some(speaker) = crate::parting::tests::jd2() else { return };
        let [vowel, aitch, hiss] = ["I", "h", "s"].map(|after| {
            let segments: Vec<Segment> = [("", 0.4), ("a", BEGINS_S - 0.4), ("n", LONG_S), (after, LONG_S), ("a", 0.25), ("", 0.4)].map(|(name, duration_s)| Segment { name: name.into(), duration_s, labels: Vec::new() }).into();
            let (mut score, mut tract) = (GesturalScore::new(), speaker.tract.clone());
            score.from_segments_with(&segments, &mut tract, &mut |_, _| {}, &Laying { standing: true, parted: true, ..Laying::default() });
            score.curves(&tract, &speaker.glottis).tract[VO][((BEGINS_S + LONG_S) * CURVE_SAMPLING_RATE as f64) as usize]
        });
        assert!(aitch >= vowel && vowel > rules24().velic.open_cm2 && hiss < vowel, "the nose into an [h] {aitch:.3} cm2, a vowel {vowel:.3}, an [s] {hiss:.3}");
    }

    /**
        A closure of a twentieth of a second shuts as its sound begins and is let go from rest, its articulator stopped by what
        it met: the body of JD2's tongue goes down from [k] to [a] as fast as three men's in "kot", "skot" and "got", and
        is fastest as long after it opens, between frames as a parabola through three has it: what was measured of them is how fast a coil went down, whatever it went back. An [n] and an [m] are heard to end once theirs has gone some of its way, and so are
        the tongue's tip and the lips fastest as soon after that as those men's in "not", "snot", "mot" and "smot"
        (languages/phones.json poort-1995, its Tables 3.1 to 3.3), and sooner than after [t] and [p]. */
    #[test]
    fn a_short_closure_shuts_in_time_and_is_let_go_from_rest() {
        const LEAVES_CM_S: std::ops::RangeInclusive<f64> = 12.6..=17.4;
        const FASTEST_S: std::ops::RangeInclusive<f64> = 0.0235..=0.062;
        const NASALS_FASTEST_S: std::ops::RangeInclusive<f64> = 0.0086..=0.0194;
        const OFF_S: f64 = 1.0 / CURVE_SAMPLING_RATE as f64;
        const BEFORE_S: f64 = 0.52;
        const SHUT_S: f64 = 0.05;
        let Some(speaker) = crate::parting::tests::jd2() else { return };
        let mut tract = speaker.tract.clone();
        tract.mended = true;
        crate::hisses::own_anatomy(&mut tract);
        let rate = CURVE_SAMPLING_RATE as f64;
        let mut leaves = |name: &str, tier: usize, down: usize| {
            let labels = [vec![("stress".to_string(), "1".to_string())], Breaks { closed_s: Some(SHUT_S), ..Breaks::default() }.labels()].concat();
            let segments: Vec<Segment> = [("", 0.4), ("e", BEFORE_S - 0.4), (name, SHUT_S), ("a", 0.25), ("", 0.4)].map(|(name, duration_s)| Segment { name: name.into(), duration_s, labels: labels.clone() }).into();
            let mut score = GesturalScore::new();
            score.from_segments_with(&segments, &mut tract, &mut |_, _| {}, &Laying { standing: true, parted: true, ..Laying::default() });
            let curves = score.curves(&tract, &speaker.glottis);
            let shape = |k: usize| -> [f64; NUM_PARAMS] { std::array::from_fn(|m| curves.tract[m][k]) };
            let closed = rules24().closing.closed_area_factor * tube::MIN_AREA_CM2;
            let mut shut = |met: bool| -> Vec<usize> { ((0.4 * rate) as usize..(0.7 * rate) as usize).filter(|&k| score.bounded(&mut tract, tier, k as f64 / rate, Look { met, walls: !met, ..Look::default() }).0 < closed).collect() };
            let [Some(shuts), Some(last)] = [shut(false).first().copied(), shut(true).last().copied()] else { panic!("[{name}] does not shut") };
            let [shuts_s, opens_s] = [shuts, last + 1].map(|k| k as f64 / rate - BEFORE_S);
            let speed = |k: usize| (shape(k + 1)[down] - shape(k - 1)[down]).abs() * rate / 2.0;
            let fastest = (last + 1..last + 1 + (0.1 * rate) as usize).max_by(|&a, &b| speed(a).total_cmp(&speed(b))).unwrap();
            let [before, at, after] = [fastest - 1, fastest, fastest + 1].map(speed);
            let after_s = (fastest as f64 + (before - after) / (2.0 * (before - 2.0 * at + after))) / rate - BEFORE_S - SHUT_S;
            println!("[{name}] shuts {:.1} ms after it begins and opens {:.1} after it ends, left at {:.1} cm/s, fastest {:.1} after", 1000.0 * shuts_s, 1000.0 * (opens_s - SHUT_S), speed(fastest), 1000.0 * after_s);
            let nasal = manner(name) == Some(Manner::Nasal);
            assert!(shuts_s.abs() < 1.01 * OFF_S && (nasal || opens_s > SHUT_S - 1.01 * OFF_S) && opens_s < SHUT_S + 1.01 * OFF_S, "[{name}]: shut from {shuts_s:.4} s to {opens_s:.4}");
            (speed(fastest), after_s)
        };
        let (speed, after_s) = leaves("k", TONGUE_BODY, TCY);
        assert!(LEAVES_CM_S.contains(&speed) && FASTEST_S.contains(&after_s), "{speed:.1} cm/s, {after_s:.4} s after it opens");
        for (nasal, stop, tier, down) in [("n", "t", TONGUE_TIP, TTY), ("m", "p", LIP, LD)] {
            let [nasal_s, stop_s] = [nasal, stop].map(|name| leaves(name, tier, down).1);
            assert!(nasal_s < stop_s && NASALS_FASTEST_S.contains(&nasal_s), "[{nasal}] beside [{stop}]: {nasal_s:.4} s after its end, {stop_s:.4}");
        }
    }

    /**
        A click's front lets go when its phone says, on three bodies: thrown wide open, or, where the tongue's sides alone let it go,
        leaking by no more than they open for as long as people's do; the tongue's back shut meanwhile, and by the click's end
        both are open. */
    #[test]
    fn a_clicks_front_is_thrown_off_or_leaks() {
        const BEGINS_S: f64 = 0.6;
        const BESIDE_S: f64 = 0.004;
        let clicks = ["|\\", "|\\|\\", "!\\"];
        for who in ["JD2", "M01", "W02"] {
            let Some(mut speaker) = crate::parting::tests::speaker(who) else { continue };
            speaker.tract.mended = true;
            crate::hisses::own_anatomy(&mut speaker.tract);
            assert_eq!(crate::made::lay_for(&mut speaker.tract, clicks), Vec::<String>::new());
            for name in clicks {
                let ph = phone(name).unwrap();
                let (second, shut_s) = (ph.second.as_ref().unwrap(), ph.shut_s.unwrap());
                let labels = Breaks { closed_s: Some(shut_s), ..Breaks::default() }.labels();
                let segments: Vec<Segment> = [("", 0.4), ("a", BEGINS_S - 0.4), (name, shut_s), ("a", 0.25), ("", 0.4)].map(|(name, duration_s)| Segment { name: name.into(), duration_s, labels: labels.clone() }).into();
                let mut score = GesturalScore::new();
                score.from_segments_with(&segments, &mut speaker.tract, &mut |_, _| {}, &Laying { standing: true, parted: true, ..Laying::default() });
                let mut wide = |tier: usize, at_s: f64| score.bounded(&mut speaker.tract, tier, at_s, closed().left()).0;
                let (lets_go_s, ends_s) = (BEGINS_S + second.until * shut_s, BEGINS_S + shut_s);
                let before = wide(TONGUE_TIP, lets_go_s - BESIDE_S);
                let [soon, after] = [TWO * BESIDE_S, second.hisses_s.unwrap_or(TWO * BESIDE_S)].map(|after_s| wide(TONGUE_TIP, lets_go_s + after_s - BESIDE_S));
                let backs = [lets_go_s, ends_s + BESIDE_S].map(|at_s| wide(TONGUE_BODY, at_s));
                let ends = wide(TONGUE_TIP, ends_s + BESIDE_S);
                println!("{who}'s [{name}]: its front {before:.4} cm2 before it lets go, {soon:.3} and {after:.3} after, {ends:.2} by its end; its back {backs:.4?}");
                assert!(before < closed().cm2 && backs[0] < closed().cm2 && backs[1] > closed().cm2 && ends > HALF * HALF * inventory().made.open_cm2, "{who}'s [{name}]");
                let half_cm2 = HALF * inventory().made.open_cm2;
                assert!(if second.hisses_s.is_some() { soon < half_cm2 && (closed().cm2..TWO * half_cm2).contains(&after) } else { soon > half_cm2 }, "{who}'s [{name}] {soon}, {after} cm2 after it lets go");
            }
        }
    }

    /**
        A silence is gone through in one movement, from the last sound's posture to the next one's: after [m] and before [n] the
        lips have parted before the tongue shuts, so that no air is caught between them; the nose, open for both, stays open;
        and every part goes slower than it does among the sounds. */
    #[test]
    fn a_silence_is_gone_through_in_one_slow_movement() {
        const SILENCE_S: (f64, f64) = (0.7, 1.0);
        const PARTS: [(&str, &[usize]); 4] = [("lips", &[LP, LD]), ("tongue's tip", &[TTX, TTY]), ("tongue's body", &[TCX, TCY]), ("larynx", &[HY])];
        let Some(speaker) = crate::parting::tests::jd2() else { return };
        let mut tract = speaker.tract.clone();
        tract.mended = true;
        crate::hisses::own_anatomy(&mut tract);
        let segments: Vec<Segment> = [("", 0.4), ("a", 0.2), ("m", 0.1), ("", 0.3), ("n", 0.1), ("i", 0.2), ("", 0.4)].map(|(name, duration_s)| Segment { name: name.into(), duration_s, labels: Vec::new() }).into();
        let mut score = GesturalScore::new();
        score.from_segments_with(&segments, &mut tract, &mut |_, _| {}, &Laying { standing: true, parted: true, rising: true, ..Laying::default() });
        let curves = score.curves(&tract, &speaker.glottis);
        let rate = CURVE_SAMPLING_RATE as f64;
        let shut_cm2 = rules24().closing.closed_area_factor * tube::MIN_AREA_CM2;
        for k in (SILENCE_S.0 * rate) as usize..(SILENCE_S.1 * rate) as usize {
            let shape: [f64; NUM_PARAMS] = std::array::from_fn(|m| curves.tract[m][k]);
            let lips = bounded_by(&mut tract, LIP, &[(1.0, shape)], Look { met: true, ..Look::default() }).0;
            let tongue = bounded_by(&mut tract, TONGUE_TIP, &[(1.0, shape)], Look::default()).0;
            assert!(lips > shut_cm2 || tongue > shut_cm2, "{:.4} s: lips and tongue both shut", k as f64 / rate);
            assert!(shape[VO] > rules24().velic.open_cm2, "{:.4} s: the nose open by {}", k as f64 / rate, shape[VO]);
        }
        for (part, of) in PARTS {
            let fastest = |from: f64, to: f64| ((from * rate) as usize..(to * rate) as usize).map(|k| of.iter().map(|&m| curves.tract[m][k + 1] - curves.tract[m][k]).fold(0.0, f64::hypot) * rate).fold(0.0, f64::max);
            let (silent, said) = (fastest(SILENCE_S.0, SILENCE_S.1), fastest(0.4, SILENCE_S.0).max(fastest(SILENCE_S.1, 1.3)));
            println!("{part}: {silent:.1} cm/s at most in the silence, {said:.1} among the sounds");
            assert!(silent < said, "{part}: {silent} cm/s in the silence, {said} among the sounds");
        }
    }

    /** What recorded speakers go by is the same read from a segment's labels as it was given, a diphthong's second part and its pace with it; a segment given none has none. */
    #[test]
    fn a_segment_goes_as_its_labels_say() {
        for second in [None, Some((0.07, 0.014))] {
            let goes = Goes { tau_s: 0.012, half_s: -0.02, second };
            let segment = Segment { name: "aI".into(), duration_s: 0.12, labels: goes.labels() };
            assert_eq!(Goes::of(&segment), Some(goes));
        }
        assert_eq!(Goes::of(&Segment { name: "aI".into(), duration_s: 0.12, labels: Vec::new() }), None);
    }
}
