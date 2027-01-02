//! Respiratory, laryngeal and supralaryngeal movements in one laugh bout.
use crate::v24::constants::{
    EMG_MOVEMENT_S, LAUGH_BOUT_S, LAUGH_BREATH_SHARE, LAUGH_CALL_S, LAUGH_CREST_APART_S, LAUGH_CREST_DB, LAUGH_CREST_WITHIN_DB, LAUGH_DRIVE,
    LAUGH_NOTE_S, LAUGH_PUSH_DPA, LAUGH_RUN_GAP_S, LAUGH_SMILE_LEAD_S,
};
use crate::laws::{median, nearest_sums, Terms};
use musebots_registry::{arithmetic::{HALF, PAIR, TRIPLE}, units::SEMITONES_PER_OCTAVE};
#[cfg(feature = "espeak")]
use crate::{parting::aired, postures::Unspoken};
#[cfg(feature = "espeak")]
use musebots_registry::pitch::semitone_ratio;
use serde::{Deserialize, Serialize};
use std::{collections::BTreeMap, sync::OnceLock};

#[cfg(feature = "espeak")]
use crate::{
    inventory::phone,
    measures::{Part, Segment},
    parting::HALF_WAY_TAUS,
    rules::rules24,
    v24::{
        gestural::{Curves, CURVE_SAMPLING_RATE, DEFAULT_TIME_CONSTANT_S},
        glottis::{Glottis2025, CHINK_AREA, FREQUENCY, LOWER_END_X, UPPER_END_X, PRESSURE, NUM_CONTROL_PARAMS},
        masses::LAW_TWITCH_S,
        tract::{VocalTract, HY, JA, JX, LD, LP, VO, VS, TCX, TCY, TS3},
    },
};

/** A pair [at_s, effort] retains the ordinary coordination. Named
fields also let a call change its duration and motor pattern. The
adduction fraction scales both the closing pulse and the inhibition
of its antagonist. Seal and port act on separate air passages. `st` moves its pitch as its voice begins, at its middle and as it ends
(semitones), and `front` its tongue, toward [i] at one and [u] at minus one; what a call says nothing of is a recorded
laugh's at the same place in its phrase (`Laugh::phrased`). */
#[derive(Clone, Copy, Debug, Default, Deserialize, Serialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct LaughCall {
    pub at_s: f64,
    pub effort: f64,
    #[serde(default)]
    pub call_s: Option<f64>,
    #[serde(default)]
    pub voiced_s: Option<f64>,
    #[serde(default)]
    pub adduction: Option<f64>,
    #[serde(default)]
    pub jaw: Option<f64>,
    #[serde(default)]
    pub lips: Option<f64>,
    #[serde(default)]
    pub seal: Option<f64>,
    #[serde(default)]
    pub port: Option<f64>,
    #[serde(default)]
    pub ribs: Option<f64>,
    #[serde(default)]
    pub brake: Option<f64>,
    #[serde(default)]
    pub ta: Option<f64>,
    #[serde(default)]
    pub lca: Option<f64>,
    #[serde(default)]
    pub pca_off: Option<f64>,
    #[serde(default)]
    pub hyoid: Option<f64>,
    #[serde(default)]
    pub tongue: Option<f64>,
    #[serde(default)]
    pub effort_s: Option<f64>,
    #[serde(default)]
    pub rib_s: Option<f64>,
    #[serde(default)]
    pub brake_s: Option<f64>,
    #[serde(default)]
    pub st: Option<[f64; TRIPLE]>,
    #[serde(default)]
    pub front: Option<f64>,
}

impl LaughCall {
    fn valid(&self) -> bool {
        let controls = [Some(self.effort), self.adduction, self.jaw, self.lips, self.seal, self.port,
            self.ribs, self.brake, self.ta, self.lca, self.pca_off, self.hyoid, self.tongue];
        self.at_s >= 0. && self.call_s.is_none_or(|s| s > 0.) && self.voiced_s.is_none_or(|s| s >= 0.)
            && [self.effort_s, self.rib_s, self.brake_s].into_iter().flatten().all(|s| s >= 0.)
            && self.st.is_none_or(|st| st.iter().all(|x| x.is_finite())) && self.front.is_none_or(|x| (-1.0..=1.0).contains(&x))
            && controls.into_iter().flatten().all(|a| (0.0..=1.0).contains(&a))
    }
}

/** One call of a recorded laugh, its loudness (dB) and pitch (semitones) against the median of its whole laugh's calls: how long
after the call before it came (s; none before the first), how long its voice lasted (s), and its pitch as the voice begins, at its middle
and as it ends. A call with no voice has no pitch, nor one whose pitch nobody could read. */
#[derive(Clone, Copy, Debug, Default, Deserialize, Serialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct RecordedCall {
    pub wait_s: f64,
    pub db: f64,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub st: Option<[f64; TRIPLE]>,
    pub voiced_s: f64,
}

/// A person's laugh from its first breath to its last: the pitch of its median voiced call (Hz; none where no call has one), and its runs of calls, each of one breath.
#[derive(Clone, Debug, Default, Deserialize, Serialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct RecordedLaugh {
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub hz: Option<f64>,
    pub runs: Vec<Vec<RecordedCall>>,
}

/// People's laughs (acoustics/laughs.json), each named for its recording, `f`, `m` or `o` for who laughed; and the speaking pitch their laughing pitch is read against (Hz).
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Recorded {
    #[allow(dead_code)]
    about: String,
    #[allow(dead_code)]
    source: String,
    #[allow(dead_code)]
    terms: String,
    spoken_hz: BTreeMap<String, f64>,
    laughs: BTreeMap<String, RecordedLaugh>,
}

/// What a quality of a breath's calls is at its first, at its turn and at its last.
type Arc = [f64; TRIPLE];

/// The least difference told apart in what is read of a recorded call: its rounding.
const READ_TO: f64 = 0.01;

/// How much of each value of an arc a call has, `u` of the way from a breath's first to its last, the turn at `turn`.
fn shares(u: f64, turn: f64) -> Arc {
    if u < turn { [1. - u / turn, u / turn, 0.] } else { [0., (1. - u) / (1. - turn), (u - turn) / (1. - turn)] }
}

fn on(arc: &Arc, u: f64, turn: f64) -> f64 {
    arc.iter().zip(shares(u, turn)).map(|(x, share)| x * share).sum()
}

/** The arc nearest what was told of some calls (each `u`, and the value), and how far they lie from it, as a share of how far they lie
from their median. It goes nowhere the laugher was not heard to go. With `swells` it is no dip, which would be a second impulse: then it
goes straight from the first to the last. None where nothing was told. */
fn arc(told: &[(f64, f64)], turn: f64, swells: bool) -> Option<(Arc, f64)> {
    let said: Vec<f64> = told.iter().map(|t| t.1).collect();
    let middle = median(said.clone());
    let [least, most] = [said.iter().copied().reduce(f64::min)?, said.iter().copied().reduce(f64::max)?];
    let level = ([middle; TRIPLE], 1.);
    let about = said.iter().map(|x| (x - middle).abs()).sum::<f64>() / said.len() as f64;
    if about < READ_TO { return Some(level) }
    let nearest = |unknowns: usize, terms: &dyn Fn(f64) -> Vec<f64>| {
        let terms: Vec<Terms> = told.iter().map(|t| terms(t.0).into_iter().enumerate().collect()).collect();
        nearest_sums(&terms, &said, &vec![0.; unknowns], READ_TO).map(|(x, far)| (x, far / about))
    };
    let turned = nearest(TRIPLE, &|u| shares(u, turn).to_vec()).map(|(x, far)| ([x[0], x[1], x[2]], far)).filter(|([first, at, last], _)| !swells || *at >= first.min(*last));
    let straight = || nearest(PAIR, &|u| vec![1. - u, u]).map(|(x, far)| ([x[0], x[0] + turn * (x[1] - x[0]), x[1]], far));
    let (found, far) = turned.or_else(straight).unwrap_or(level);
    Some((found.map(|x| x.clamp(least, most)), far))
}

/** One breath of a laugher's as the one impulse it is: its pace, force, pitch and voice each go from its first call to a turn they
all share, and from there to its last (`arc`). So a call is never like the one before it, and nothing goes back and forth, as it
would if the laugh were begun again on purpose. What the recording has beside that is its reader's: a wait of twice the rule is a soft
call nobody heard, two crests nearer than half of it are one call's. `strays`: how far its calls lay from it, as a share of how far they lay
from their medians. */
#[derive(Clone, Debug)]
struct Breath {
    after_s: f64,
    calls: usize,
    turn: f64,
    wait_s: Arc,
    db: Arc,
    st: Option<[Arc; TRIPLE]>,
    voiced_s: Arc,
    voice: Arc,
    strays: f64,
}

impl Breath {
    fn read(run: &[RecordedCall]) -> Self {
        let usual_s = median(run[1..].iter().map(|call| call.wait_s).collect());
        let mut calls: Vec<(usize, f64, &RecordedCall)> = vec![(0, 0., &run[0])];
        let mut at_s = 0.;
        for call in &run[1..] {
            at_s += call.wait_s;
            let (number, before_s, before) = *calls.last().expect("a first call");
            match ((at_s - before_s) / usual_s).round() as usize {
                0 if call.db > before.db => *calls.last_mut().expect("a first call") = (number, at_s, call),
                0 => {}
                further => calls.push((number + further, at_s, call)),
            }
        }
        let last = calls.last().map_or(1, |call| call.0).max(PAIR);
        let along = |number: f64| number / last as f64;
        let told = |of: &dyn Fn(&RecordedCall) -> Option<f64>| -> Vec<(f64, f64)> { calls.iter().filter_map(|(n, _, call)| Some((along(*n as f64), of(call)?))).collect() };
        let waits: Vec<(f64, f64)> = calls.windows(PAIR).map(|w| (along(HALF * (w[0].0 + w[1].0) as f64), (w[1].1 - w[0].1) / (w[1].0 - w[0].0) as f64)).collect();
        let (db, voice) = (told(&|call| Some(call.db)), told(&|call| Some(f64::from(call.voiced_s > 0.))));
        let voiced_s = told(&|call| Some(call.voiced_s).filter(|s| *s > 0.));
        let st: [Vec<(f64, f64)>; TRIPLE] = std::array::from_fn(|i| told(&|call| call.st.map(|st| st[i])));
        let all = |turn: f64| [arc(&waits, turn, false), arc(&db, turn, true), arc(&st[1], turn, false), arc(&voiced_s, turn, true)];
        let far = |turn: f64| {
            let far: Vec<f64> = all(turn).iter().flatten().map(|(_, far)| *far).collect();
            far.iter().sum::<f64>() / far.len() as f64
        };
        let turn = (1..last).map(|n| along(n as f64)).min_by(|a, b| far(*a).total_cmp(&far(*b))).unwrap_or(HALF);
        let [wait_s, db, _, voiced_s] = all(turn).map(|found| found.map(|(arc, _)| arc));
        let st = st.each_ref().map(|third| arc(third, turn, false).map(|(arc, _)| arc));
        Self {
            after_s: run[0].wait_s, calls: last + 1, turn, wait_s: wait_s.unwrap_or([usual_s; TRIPLE]), db: db.unwrap_or_default(),
            st: st[0].zip(st[1]).zip(st[TRIPLE - 1]).map(|((a, b), c)| [a, b, c]),
            voiced_s: voiced_s.unwrap_or_default(), voice: arc(&voice, turn, true).map_or([0.; TRIPLE], |(arc, _)| arc), strays: far(turn),
        }
    }

    /// How long after the call before it each of `n` calls comes, at the laugher's own pace (s); the first after the breath before.
    fn waits(&self, n: usize) -> Vec<f64> {
        let between = (n - 1).max(1) as f64;
        (0..n).map(|i| if i == 0 { self.after_s } else { on(&self.wait_s, (i as f64 - HALF) / between, self.turn) }).collect()
    }

    /// What a call is, `u` of the way through.
    fn call(&self, u: f64) -> Told {
        let at = |arc: &Arc| on(arc, u, self.turn);
        Told { db: at(&self.db), st: self.st.as_ref().map(|st| st.each_ref().map(at)), voiced_s: at(&self.voiced_s), voice: at(&self.voice) }
    }

    fn hardest_db(&self) -> f64 {
        self.db.iter().copied().fold(f64::NEG_INFINITY, f64::max)
    }
}

/// What one call of a breath is: its loudness, its pitch as a recorded call's, how long its voice lasts and how far its folds come together for it.
struct Told {
    db: f64,
    st: Option<[f64; TRIPLE]>,
    voiced_s: f64,
    voice: f64,
}

/// Breaths one after another of one laugher's; `above_st` how far the laugh lies above its laugher's speaking voice (semitones), `voiced` whether its first call and most of all its calls were.
#[derive(Clone, Debug)]
struct Stretch {
    who: String,
    above_st: f64,
    voiced: bool,
    breaths: Vec<Breath>,
}

impl Stretch {
    /// How far its breaths' calls lay from one impulse each, the breath that lay furthest.
    fn strays(&self) -> f64 {
        self.breaths.iter().map(|breath| breath.strays).fold(0., f64::max)
    }

    /// How many calls each breath has where the laugh is so many times as long: its laugher's pace stands and its calls are more or fewer.
    fn numbers(&self, times: f64) -> Vec<usize> {
        self.breaths.iter().map(|breath| (1 + ((breath.calls - 1) as f64 * times).round() as usize).max(TRIPLE)).collect()
    }

    /// From its first call to its last (s).
    fn lasts_s(&self) -> f64 {
        self.breaths.iter().flat_map(|breath| breath.waits(breath.calls)).skip(1).sum()
    }
}

/// Every stretch of the recorded laughs, how many calls a second are the rule among them, and the level pressure doubled gives.
struct Paced {
    stretches: Vec<Stretch>,
    hz: f64,
    doubled_db: f64,
}

fn paced() -> &'static Paced {
    static READ: OnceLock<Paced> = OnceLock::new();
    READ.get_or_init(|| {
        let file: Recorded = serde_json::from_str(include_str!("../../acoustics/laughs.json")).unwrap_or_else(|e| panic!("acoustics/laughs.json: {e}"));
        let waits: Vec<f64> = file.laughs.values().flat_map(|laugh| &laugh.runs).flat_map(|run| &run[1..]).map(|call| call.wait_s).collect();
        let mut stretches = Vec::new();
        for (who, laugh) in &file.laughs {
            let spoken = who.get(..1).and_then(|sex| file.spoken_hz.get(sex));
            let above_st = laugh.hz.zip(spoken).map_or(0., |(laughed, spoken)| SEMITONES_PER_OCTAVE * (laughed / spoken).log2());
            let breaths: Vec<Breath> = laugh.runs.iter().map(|run| Breath::read(run)).collect();
            for first in 0..laugh.runs.len() {
                for last in first..laugh.runs.len() {
                    let calls = laugh.runs[first..=last].concat();
                    let voiced = calls[0].voiced_s > 0. && calls.iter().filter(|call| call.st.is_some()).count() * PAIR > calls.len();
                    stretches.push(Stretch { who: who.clone(), above_st, voiced, breaths: breaths[first..=last].to_vec() });
                }
            }
        }
        let doubled = |who| crate::fold_law::loudness(who).unwrap_or_else(|e| panic!("{e}")).doubled_db();
        Paced { hz: 1. / median(waits), stretches, doubled_db: HALF * (doubled("men") + doubled("women")) }
    })
}

/// How many calls a second people's laughs had, at the median.
pub fn recorded_hz() -> f64 {
    paced().hz
}

/** The runs of calls in a laugh, each call the frame of its crest, from its level every `step_s` (dB below its loudest). A
crest stands LAUGH_CREST_DB above the least on either side of it before anything higher; of two nearer than
LAUGH_CREST_APART_S the louder is a call. A wait over LAUGH_RUN_GAP_S begins another run, and a run has four calls or more. */
pub fn runs(levels: &[f64], step_s: f64) -> Vec<Vec<usize>> {
    let last = levels.len().saturating_sub(1);
    let smooth: Vec<f64> = (0..levels.len()).map(|i| (levels[i.saturating_sub(1)] + levels[i] + levels[(i + 1).min(last)]) / TRIPLE as f64).collect();
    let foot = |beside: &mut dyn Iterator<Item = &f64>, top: f64| beside.take_while(|&&x| x <= top).fold(top, |least, &x| least.min(x));
    let mut calls: Vec<usize> = Vec::new();
    for i in 1..last {
        let top = smooth[i];
        let crest = top >= smooth[i - 1] && top > smooth[i + 1] && top > -LAUGH_CREST_WITHIN_DB;
        if !crest || top - foot(&mut smooth[..i].iter().rev(), top) < LAUGH_CREST_DB || top - foot(&mut smooth[i + 1..].iter(), top) < LAUGH_CREST_DB {
            continue;
        }
        match calls.last_mut() {
            Some(before) if ((i - *before) as f64 * step_s) < LAUGH_CREST_APART_S => {
                if top > smooth[*before] {
                    *before = i;
                }
            }
            _ => calls.push(i),
        }
    }
    let mut out: Vec<Vec<usize>> = Vec::new();
    for i in calls {
        match out.last_mut() {
            Some(run) if run.last().is_some_and(|&before| (i - before) as f64 * step_s <= LAUGH_RUN_GAP_S) => run.push(i),
            _ => out.push(vec![i]),
        }
    }
    out.retain(|run| run.len() > TRIPLE);
    out
}

/** Shares specify how far to travel toward this particular gesture.
Each organ can be left to the underlying speech or singing. Times in seconds
are relative to a call. Absolute onsets are given from the first selected
vowel. Optional `nuclei` gives the first and last vowel of the bout,
inclusive and counted from zero in each performed phrase. With `recorded`
its calls are a person's (`performed`), `laugher` naming whose; `voice` is
how far its folds come together, none of the way in an unvoiced laugh. */
#[derive(Clone, Debug, Deserialize, Serialize, PartialEq)]
#[serde(default, deny_unknown_fields)]
pub struct Laugh {
    #[serde(skip_serializing_if = "Option::is_none")]
    pub nuclei: Option<[usize; PAIR]>,
    pub abdomen: f64,
    pub ribs: f64,
    pub rib_lag_s: f64,
    pub diaphragm: f64,
    pub ta: f64,
    pub lca: f64,
    pub pca: f64,
    pub ta_on_s: Option<f64>,
    pub lca_on_s: Option<f64>,
    pub pca_off_s: Option<f64>,
    pub effort_s: Option<f64>,
    pub rib_s: Option<f64>,
    pub brake_s: Option<f64>,
    pub effort_tau_s: Option<f64>,
    pub rib_tau_s: Option<f64>,
    pub brake_tau_s: Option<f64>,
    pub adduct: f64,
    pub abduct: f64,
    pub jaw: f64,
    pub lips: f64,
    pub spread: f64,
    pub widen: f64,
    pub raise: f64,
    pub smile_lag_s: f64,
    pub tongue: f64,
    pub hyoid: f64,
    pub velum: f64,
    pub nose: f64,
    pub call_s: f64,
    pub voiced_s: f64,
    pub adduct_lag_s: f64,
    pub abduct_lag_s: f64,
    pub effort_lag_s: f64,
    pub brake_lag_s: f64,
    pub decay_s: f64,
    pub reserve_s: f64,
    pub push_dpa: f64,
    pub recorded: bool,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub laugher: Option<String>,
    pub voice: f64,
    pub calls: Vec<LaughCall>,
}

impl Default for Laugh {
    fn default() -> Self {
        Self {
            nuclei: None,
            abdomen: 1., ribs: 1., rib_lag_s: 0., diaphragm: 1., adduct: 1., abduct: 1.,
            effort_s: None, rib_s: None, brake_s: None,
            ta: 0., lca: 0., pca: 0., ta_on_s: None, lca_on_s: None, pca_off_s: None,
            effort_tau_s: None, rib_tau_s: None, brake_tau_s: None,
            jaw: 1., lips: 1., spread: 1., widen: 0., raise: 0., smile_lag_s: 0., tongue: 1., hyoid: 1., velum: 1., nose: 0.,
            call_s: LAUGH_CALL_S, voiced_s: LAUGH_NOTE_S,
            adduct_lag_s: 0., abduct_lag_s: 0., effort_lag_s: 0., brake_lag_s: 0.,
            decay_s: LAUGH_BOUT_S, reserve_s: 0., push_dpa: 0., recorded: false, laugher: None, voice: 1., calls: Vec::new(),
        }
    }
}

impl Laugh {
    pub(crate) fn intrinsic(&self) -> bool { self.ta != 0. || self.lca != 0. || self.pca != 0. }

    /** A series of voiced expirations, a recorded laugh's (`performed`). The bellows press throughout, as hard as the laugh is
    loud there (`along`), and only a share of their effort follows each call: the folds part them. Electrical timing of the
    adductors and the inhibition of the opener give them a common
    mechanical onset. Keep room in the breath for a final full call. */
    pub fn voiced() -> Self {
        let [ta, lca, pca] = LAUGH_DRIVE;
        let [_, start, other, opener] = EMG_MOVEMENT_S;
        let half_call = HALF * LAUGH_CALL_S;
        let approach = HALF * (half_call - HALF * LAUGH_NOTE_S);
        Self {
            decay_s: 0., reserve_s: LAUGH_CALL_S + LAUGH_NOTE_S,
            abdomen: LAUGH_BREATH_SHARE, ribs: LAUGH_BREATH_SHARE, diaphragm: 0., push_dpa: LAUGH_PUSH_DPA, recorded: true,
            ta, lca, pca, adduct: 0., abduct: 0.,
            adduct_lag_s: approach, abduct_lag_s: approach,
            ta_on_s: Some(0.), lca_on_s: Some(start - other), pca_off_s: Some(start - opener),
            effort_lag_s: half_call - approach, rib_lag_s: half_call,
            effort_s: Some(LAUGH_NOTE_S), rib_s: Some(LAUGH_NOTE_S),
            widen: HALF, raise: HALF, smile_lag_s: -LAUGH_SMILE_LEAD_S,
            ..Self::default()
        }
    }

    pub(super) fn read(text: &str) -> Result<Self, String> {
        let error = |e| format!("laugh controls: {e}");
        let mut value: serde_json::Value = serde_json::from_str(text).map_err(error)?;
        let preset = value.as_object_mut().and_then(|fields| fields.remove("preset"));
        let gesture: Self = match preset {
            None => serde_json::from_str(text).map_err(error)?,
            Some(name) if name == "voiced" => {
                let mut defaults = serde_json::to_value(Self::voiced()).map_err(error)?;
                if let (Some(to), serde_json::Value::Object(fields)) = (defaults.as_object_mut(), value) {
                    to.extend(fields);
                }
                serde_json::from_value(defaults).map_err(error)?
            }
            Some(other) => return Err(format!("unknown laugh preset {other}")),
        };
        let Self { abdomen, ribs, diaphragm, adduct, abduct, jaw, lips, spread, widen, raise, tongue, hyoid, velum, nose, call_s, voiced_s, decay_s, ref calls, .. } = gesture;
        if [abdomen, ribs, diaphragm, gesture.ta, gesture.lca, gesture.pca, adduct, abduct, jaw, lips, spread, widen, raise, tongue, hyoid, velum, nose].iter().any(|x| !(0.0..=1.0).contains(x)) {
            return Err("laugh movements take shares from 0 to 1".into());
        }
        if [gesture.effort_s, gesture.rib_s, gesture.brake_s].into_iter().flatten().any(|x| x < 0.) {
            return Err("laugh effort durations must be nonnegative".into());
        }
        if [gesture.effort_tau_s, gesture.rib_tau_s, gesture.brake_tau_s].into_iter().flatten().any(|x| x <= 0.) {
            return Err("laugh effort time constants must be positive".into());
        }
        if call_s <= 0.0 || voiced_s < 0.0 || decay_s < 0.0 || gesture.reserve_s < 0. || gesture.push_dpa < 0. {
            return Err("give a positive call length, nonnegative voicing, reserve, decay and push".into());
        }
        if !(0.0..=1.0).contains(&gesture.voice) {
            return Err("a laugh's voice is a share from 0 to 1".into());
        }
        if let Some(who) = gesture.laugher.as_ref().filter(|who| !paced().stretches.iter().any(|s| s.who == **who)) {
            return Err(format!("no recorded laugher {who}"));
        }
        if gesture.nuclei.is_some_and(|[from, last]| from > last) {
            return Err("give the first and last nuclei of the laugh in order".into())
        }
        if calls.iter().any(|c| !c.valid()) || calls.windows(PAIR).any(|w| w[0].at_s >= w[1].at_s) {
            return Err("give laugh calls in increasing time from zero with positive lengths, nonnegative voicing and shares from 0 to 1".into());
        }
        Ok(gesture)
    }
}

/** A recorded call as a body makes it, all of it by one effort: a louder one is a harder one, by what doubling the breath's
pressure was measured to give, and as it is harder the jaw drops, the lips part and the tongue goes down with it. In 19
people's laughs these went together with each call's level, and over a laugh 58% of all six places' movement was one
movement (research/VOICE_ACCENTS_AND_LAUGH_PLAN.md). One with no voice leaves the folds apart. Its folds meet for as long as its
voice was read, and no shorter than a laugh's note (`voiced_s`): a reader of pitch hears less than all of a voice so short. */
#[cfg(feature = "espeak")]
fn shaped(call: &Told, above_st: f64, doubled_db: f64, hardest_db: f64, voiced_s: f64) -> LaughCall {
    let effort = ((call.db - hardest_db) / doubled_db).exp2();
    LaughCall {
        effort, jaw: Some(effort), lips: Some(effort), tongue: Some(effort),
        voiced_s: Some(call.voiced_s.max(voiced_s)), adduction: Some(call.voice),
        st: call.st.map(|st| st.map(|x| above_st + x)), ..LaughCall::default()
    }
}

#[cfg(feature = "espeak")]
#[derive(Clone, Copy, Debug, Default)]
struct Movement {
    expiration: f64,
    ribs: f64,
    brake: f64,
    check: f64,
    muscle: [f64; TRIPLE],
    closing: f64,
    opening: f64,
    hyoid: f64,
    tongue: f64,
    jaw: f64,
    lips: f64,
    seal: f64,
    port: f64,
    pressing: f64,
    front: f64,
    active: f64,
    st: f64,
}

#[cfg(feature = "espeak")]
impl Laugh {
    /** A gesture approaches both edges of a target at the same rate. Durations
    refer to the half-height crossings. Keep the wider motor gesture for the
    mouth and the shorter TA contraction for glottal adduction. */
    fn pulse(t: f64, duration: f64, tau: f64) -> f64 {
        super::pulse(HALF_WAY_TAUS + t / tau, HALF_WAY_TAUS + (t - duration) / tau)
    }

    fn calls(&self, hz: f64, duration: f64) -> Vec<LaughCall> {
        if !self.calls.is_empty() {
            let calls = if self.recorded { self.phrased() } else { self.calls.clone() };
            return calls.into_iter().take_while(|c| c.at_s < duration).collect();
        }
        if self.recorded {
            return self.performed(hz, duration);
        }
        (0..(duration * hz).ceil() as usize)
            .take_while(|&i| i == 0 || i as f64 / hz + self.reserve_s <= duration).map(|i| {
            let at = i as f64 / hz;
            let strength = if self.decay_s == 0.0 { 1.0 } else { (-at / self.decay_s).exp2() };
            LaughCall { at_s: at, effort: strength, ..LaughCall::default() }
        }).collect()
    }

    /** The recorded stretch `far` finds nearest: the laugher's where one is named, else of all on a single breath whose folds sounded in most
    of its calls, the more nearly one impulse the nearer. A second breath follows one drawn in, which no voice does yet
    (research/RESEARCH_BACKLOG.md): without it the wait is heard as a hesitation. */
    fn nearest(&self, far: impl Fn(&Stretch) -> f64) -> &'static Stretch {
        let mine = |stretch: &&Stretch| self.laugher.as_ref().map_or(stretch.voiced && stretch.breaths.len() == 1, |who| stretch.who == *who);
        let far = |stretch: &Stretch| far(stretch) + stretch.strays();
        paced().stretches.iter().filter(mine).min_by(|a, b| far(a).total_cmp(&far(b))).expect("a recorded laugh")
    }

    /** One person's laugh performed whole, breath after breath as they followed one another: the stretch of it that lasts
    nearest the bout, by its ratio, with as many calls as fill the bout at its laugher's own pace; at `hz` for the recorded median. Nothing is
    drawn: its pace, force, voice, pitch and mouth are one laugher's together, and another laugh is another laugher's. */
    fn performed(&self, hz: f64, duration: f64) -> Vec<LaughCall> {
        let Paced { hz: theirs, doubled_db, .. } = paced();
        let fills_s = (duration - self.reserve_s).max(self.call_s);
        let room_s = fills_s * hz / theirs;
        let stretch = self.nearest(|stretch| (stretch.lasts_s() / room_s).ln().abs());
        let numbers = stretch.numbers(room_s / stretch.lasts_s());
        let waits: Vec<Vec<f64>> = stretch.breaths.iter().zip(&numbers).map(|(breath, &n)| breath.waits(n)).collect();
        let scale = fills_s / waits.iter().flatten().skip(1).sum::<f64>();
        let mut at_s = -scale * waits[0][0];
        let mut told = Vec::new();
        for (breath, waits) in stretch.breaths.iter().zip(&waits) {
            for (i, wait_s) in waits.iter().enumerate() {
                at_s += scale * wait_s;
                told.push((at_s, breath.call(i as f64 / (waits.len() - 1) as f64)));
            }
        }
        let hardest_db = told.iter().map(|(_, call)| call.db).fold(f64::NEG_INFINITY, f64::max);
        told.iter().map(|(at_s, call)| LaughCall { at_s: *at_s, ..shaped(call, stretch.above_st, *doubled_db, hardest_db, self.voiced_s) }).collect()
    }

    /** Calls whose times were given, each run of them phrased as a recorded breath of about as many: what a call does not say
    of itself is that one's as far through its own. Their efforts stand as they were given. */
    fn phrased(&self) -> Vec<LaughCall> {
        let doubled_db = paced().doubled_db;
        let (mut out, mut first) = (self.calls.clone(), 0);
        while first < out.len() {
            let n = 1 + out[first..].windows(PAIR).take_while(|w| w[1].at_s - w[0].at_s <= LAUGH_RUN_GAP_S).count();
            let stretch = self.nearest(|stretch| if let [breath] = &stretch.breaths[..] { breath.calls.abs_diff(n) as f64 } else { f64::INFINITY });
            let breath = &stretch.breaths[0];
            for (i, call) in out[first..first + n].iter_mut().enumerate() {
                let told = breath.call(i as f64 / (n - 1).max(1) as f64);
                let LaughCall { voiced_s, adduction, st, .. } = shaped(&told, stretch.above_st, doubled_db, breath.hardest_db(), self.voiced_s);
                call.voiced_s = call.voiced_s.or(voiced_s);
                call.adduction = call.adduction.or(adduction);
                call.st = call.st.or(st);
                for part in [&mut call.jaw, &mut call.lips, &mut call.tongue] {
                    *part = part.or(Some(call.effort));
                }
            }
            first += n;
        }
        out
    }

    /** Electrical onsets from the call, with each channel optional.
    The opener is inhibited during the burst. A command at the muscle
    takes its EMG-to-motion time before the first mechanical response.
    Durations here specify excitation and do not set a sound gate. */
    fn intrinsic_pulse(&self, time: f64, duration: f64, share: [f64; TRIPLE], fallback: [f64; TRIPLE]) -> [f64; TRIPLE] {
        let tau = LAW_TWITCH_S / HALF_WAY_TAUS;
        let onset = [self.ta_on_s, self.lca_on_s, self.pca_off_s];
        std::array::from_fn(|j| match onset[j] {
            None => share[j] * fallback[j],
            Some(start) => {
                let age = time - (start + EMG_MOVEMENT_S[j + 1]);
                share[j] * super::pulse(age / tau, (age - duration) / tau)
            }
        })
    }

    /// How long before its voice a call's breath begins (s).
    fn lead_s(&self) -> f64 {
        HALF * (self.call_s - self.voiced_s).max(0.)
    }

    /// How far a laugh's pitch is from its note's (semitones): each call's as its voice begins, at its middle and as it ends, and on the way from one to the next.
    fn pitch(&self, calls: &[LaughCall], t: f64) -> f64 {
        let told = calls.iter().filter_map(|c| Some((c, c.st?))).flat_map(|(c, st)| {
            let (length, voicing) = (c.call_s.unwrap_or(self.call_s), c.voiced_s.unwrap_or(self.voiced_s));
            let begins = c.at_s + self.adduct_lag_s + HALF * (length - voicing).max(0.);
            st.into_iter().enumerate().map(move |(k, x)| (begins + voicing * k as f64 / PAIR as f64, x))
        });
        let mut before: Option<(f64, f64)> = None;
        for next in told {
            if t < next.0 {
                return before.map_or(next.1, |(s, x)| x + ((t - s) / (next.0 - s)).clamp(0., 1.) * (next.1 - x));
            }
            before = Some(next);
        }
        before.map_or(0., |(_, x)| x)
    }

    /// What `of` says of the calls at `t`: each one's at its middle, and on the way from one to the next.
    fn along(&self, calls: &[LaughCall], t: f64, of: impl Fn(&LaughCall) -> f64) -> f64 {
        let at = |c: &LaughCall| c.at_s + HALF * c.call_s.unwrap_or(self.call_s);
        let next = calls.partition_point(|c| at(c) <= t);
        match (next.checked_sub(1).map(|k| &calls[k]), calls.get(next)) {
            (Some(a), Some(b)) => of(a) + (t - at(a)) / (at(b) - at(a)) * (of(b) - of(a)),
            (one, other) => one.or(other).map_or(1., of),
        }
    }

    /** The breath effort starts before closure. A diaphragmatic check follows
    the voiced part of each expiration. The bellows, arytenoids and jaw are
    separately movable even when all three follow a single train of calls. The folds part and draw together in every laugh, voiced or not
    (Yanagisawa, Citardi & Estill 1996, doi:10.1177/000348949610500710): with voice they meet at each call and part between two; without it
    they part at each, for half as long as it lasts, and between two draw half together, and the breath comes and goes with them, as the
    pressure in the chest does with a laugh's bursts (Filippelli et al. 2001, doi:10.1152/jappl.2001.90.4.1441): a narrow gap under a
    pressure that stood would hiss as loud as a wide one, and the puffs would not be told apart. */
    fn movement(&self, calls: &[LaughCall], t: f64, duration: f64) -> Movement {
        let tau = DEFAULT_TIME_CONSTANT_S;
        let fast = LAW_TWITCH_S / HALF_WAY_TAUS;
        let lead = self.lead_s();
        let active = Self::pulse(t + lead, duration + lead, tau);
        let kept = self.along(calls, t, |c| c.effort);
        let voice = self.voice * self.along(calls, t, |c| c.adduction.unwrap_or(1.));
        let mut puff = 0.0_f64;
        let mut peak = Movement::default();
        let (mut linked_brake, mut linked_effort, mut faces) = (0.0_f64, 0.0_f64, 0.0_f64);
        for (i, call) in calls.iter().enumerate() {
            let (time, effort) = (t - call.at_s, call.effort);
            let length = call.call_s.unwrap_or(self.call_s);
            let voicing = call.voiced_s.unwrap_or(self.voiced_s);
            let lead = HALF * (length - voicing).max(0.);
            let adduction = self.voice * call.adduction.unwrap_or(1.);
            let face = Self::pulse(time, length, tau);
            let wait = calls.get(i + 1).map_or(length, |next| next.at_s - call.at_s);
            peak.pressing += Self::pulse(time, if wait <= LAUGH_RUN_GAP_S { wait } else { length }, tau);
            let blown = HALF * (1. + adduction) * length;
            let push = Self::pulse(time - self.effort_lag_s, call.effort_s.or(self.effort_s).unwrap_or(blown), self.effort_tau_s.unwrap_or(tau));
            let thoracic = Self::pulse(time - self.rib_lag_s, call.rib_s.or(self.rib_s).unwrap_or(blown), self.rib_tau_s.unwrap_or(tau));
            let braking = call.brake_s.or(self.brake_s);
            let check = Self::pulse(time - lead - voicing - self.brake_lag_s, braking.unwrap_or(lead), self.brake_tau_s.unwrap_or(fast));
            let close = Self::pulse(time - lead - self.adduct_lag_s, voicing, fast);
            let release = Self::pulse(time - lead - self.abduct_lag_s, voicing, fast);
            peak.expiration = peak.expiration.max(effort * push);
            peak.ribs = peak.ribs.max(call.ribs.unwrap_or(effort) * thoracic);
            peak.brake = peak.brake.max(call.brake.unwrap_or(1.) * check);
            if braking.is_some() || call.brake.is_some() {
                peak.check = peak.check.max(call.brake.unwrap_or(effort) * check);
            } else {
                linked_effort = linked_effort.max(effort * face);
                linked_brake = linked_brake.max(check);
            }
            peak.closing = peak.closing.max(adduction * close);
            peak.opening = peak.opening.max(adduction * release);
            puff = puff.max(Self::pulse(time, HALF * length, fast));
            let share = [call.ta, call.lca, call.pca_off].map(|x| x.unwrap_or(adduction));
            let pulse = self.intrinsic_pulse(time, voicing, share, [close, close, release]);
            for (value, next) in peak.muscle.iter_mut().zip(pulse) { *value = value.max(next); }
            peak.hyoid = peak.hyoid.max(face * call.hyoid.unwrap_or(1.));
            peak.tongue = peak.tongue.max(face * call.tongue.unwrap_or(1.));
            peak.jaw = peak.jaw.max(face * call.jaw.unwrap_or(1.));
            peak.lips = peak.lips.max(face * call.lips.unwrap_or(1.));
            peak.seal = peak.seal.max(face * call.seal.unwrap_or(0.));
            peak.port = peak.port.max(face * call.port.unwrap_or(0.));
            peak.front += face * call.front.unwrap_or(0.);
            faces += face;
        }
        let drawn = (1. - voice) * (1. - puff);
        let follows = |share: f64| 1. - voice * (1. - share);
        Movement {
            expiration: kept + follows(self.abdomen) * (peak.expiration - kept),
            ribs: kept + follows(self.ribs) * (peak.ribs - kept),
            brake: self.diaphragm * peak.brake,
            check: self.diaphragm * peak.check.max(linked_brake * linked_effort),
            muscle: [peak.muscle[0], peak.muscle[1], active * (1. - peak.muscle[2]) * (1. - HALF * drawn)],
            closing: self.adduct * peak.closing.max(HALF * drawn),
            opening: self.abduct * active * (1.0 - peak.opening) * (1. - drawn),
            hyoid: peak.hyoid,
            tongue: peak.tongue,
            jaw: peak.jaw,
            lips: peak.lips,
            seal: self.nose.max(peak.seal),
            port: self.nose.max(peak.port),
            pressing: kept * peak.pressing.min(1.) * (1. - drawn),
            front: peak.front / faces.max(1.),
            active,
            st: active * self.pitch(calls, t),
        }
    }

    /** Anchor an interruption to the spoken sounds after timing. Like
    other movements tied to a nucleus, leave a shorter phrase alone. */
    pub(crate) fn interval(&self, sounds: &[Segment]) -> Option<(f64, f64)> {
        let mut vowels = sounds.iter().filter(|s| s.part == Part::Nucleus);
        let (first, last) = match self.nuclei {
            Some([a, b]) => (vowels.clone().nth(a)?, vowels.nth(b)?),
            None => {
                let start = vowels.next()?;
                (start, vowels.next_back().unwrap_or(start))
            }
        };
        Some((first.begin_s, last.end_s - first.begin_s))
    }

    /** The laugh laid on an utterance's curves. Its melody takes the place of the words' and stands on `level_hz`, what
    its voice speaks or sings about at each frame. */
    pub(super) fn lay(&self, curves: &mut Curves, level_hz: &[f64], modal: &[f64], glottis: &Glottis2025, tract: &VocalTract, sounds: &[Segment], hz: f64, depth: f64) -> Result<(), String> {
        let Some((start, duration)) = self.interval(sounds) else { return Ok(()) };
        let events = self.calls(hz, duration);
        let unspoken = Unspoken::of(tract, None);
        for (last, next) in events.iter().zip(&events[1.min(events.len())..]).filter(|(a, b)| b.at_s - a.at_s > LAUGH_RUN_GAP_S) {
            let breath = [last.at_s + last.call_s.unwrap_or(self.call_s), next.at_s - self.lead_s()].map(|s| Some(start + s));
            aired(curves, glottis, unspoken.as_ref().map(|u| &u.pause), breath.into())?;
        }
        let open = glottis.shape("h").ok_or("missing abducted posture")?;
        let voiced = glottis.shape("modal").ok_or("missing adducted posture")?;
        let rest = glottis.shape("breathy");
        let neutral = tract.shape(&rules24().neutral_vowel).ok_or("missing neutral vowel")?;
        let low = tract.shape("a").ok_or("missing open vowel")?;
        let spread = tract.shape("i").ok_or("missing spread vowel")?;
        let back = tract.shape("u").ok_or("missing back vowel")?;
        let vowel_port = phone("a~").and_then(|p| p.rules.v24.as_ref()?.velic_target).unwrap_or(rules24().velic.open_cm2);
        let nasal = phone("m").ok_or("missing nasal consonant")?;
        let full_port = nasal.rules.v24.as_ref().and_then(|v| v.velic_target).ok_or("missing nasal port")?;
        let seal = nasal.closure.as_ref().and_then(|name| tract.shape(&format!("{name}(a)")))
            .map_or(tract.param[LD].min, |p| p[LD]);
        let lower = tract.shapes.iter().filter(|(name, _)| matches!(name.as_str(), "u" | "o" | "a" | "@")).map(|(_, p)| p[HY]).fold(neutral[HY], f64::min);
        let rate = CURVE_SAMPLING_RATE as f64;
        let tract_time = DEFAULT_TIME_CONSTANT_S;
        let smile = self.widen > 0. || self.raise > 0.;
        if smile { super::Motion::extend_frame(curves); }
        let thorax = curves.glottis.len() >= NUM_CONTROL_PARAMS + TRIPLE;
        let muscles = self.intrinsic().then(|| super::Motion::extend_intrinsic(curves));
        for (i, &m) in modal.iter().enumerate().take(curves.glottis[PRESSURE].len()) {
            let t = i as f64 / rate - start;
            let span = Self::pulse(t, duration, tract_time);
            let voiced_weight = depth * m.clamp(0., 1.);
            let w = voiced_weight * span;
            if smile {
                use crate::v24::{constants::SMILE_CM, tract::{CORNER_OUT, CORNER_UP}};
                let reaching = depth * Self::pulse(t - self.smile_lag_s, duration, tract_time);
                for (k, goal) in [(CORNER_OUT, self.widen * SMILE_CM[0]), (CORNER_UP, self.raise * SMILE_CM[1])] {
                    let corner = &mut curves.tract[k][i];
                    *corner += reaching * (goal - *corner);
                }
            }
            let v = self.movement(&events, t, duration);
            let breath = if self.nuclei.is_some() { depth * span } else { depth };
            if thorax {
                let pulsed = breath * curves.glottis[PRESSURE][i];
                curves.glottis[PRESSURE][i] -= pulsed;
                curves.glottis[NUM_CONTROL_PARAMS][i] += pulsed * v.ribs;
                curves.glottis[NUM_CONTROL_PARAMS + 1][i] += pulsed * v.expiration + w * self.push_dpa * v.pressing;
                curves.glottis[NUM_CONTROL_PARAMS + PAIR][i] += pulsed.max(0.) * v.check;
            } else {
                curves.glottis[PRESSURE][i] *= 1.0 - breath * (1.0 - v.expiration * (1.0 - v.brake));
            }
            let told_hz = &mut curves.glottis[FREQUENCY][i];
            *told_hz *= (level_hz[i] / *told_hz).powf(depth * v.active) * semitone_ratio(depth * v.st);
            if voiced_weight == 0.0 { continue }
            if let Some(first) = muscles {
                let [ta, lca, pca] = v.muscle;
                let changes = [self.ta * ta, self.lca * lca, self.pca * pca];
                for (j, change) in changes.into_iter().enumerate() {
                    curves.glottis[first + PAIR * (j + 1) + 1][i] += voiced_weight * change;
                }
            }
            for k in [LOWER_END_X, UPPER_END_X, CHINK_AREA] {
                let between = rest.map_or(HALF * (open[k] + voiced[k]), |r| r[k]);
                let from_adduction = (self.adduct.max(self.abduct) - v.closing) * (between - voiced[k]);
                let further = v.opening * (open[k] - between);
                curves.glottis[k][i] += w * from_adduction + voiced_weight * further;
            }

            let mut reach = |k: usize, share: f64, to: f64| {
                let x = &mut curves.tract[k][i];
                *x += w * share * (to - *x);
            };
            let move_to = |k: usize, target: f64, opening: f64| neutral[k] + opening * (target - neutral[k]);
            for k in [JA, JX] { reach(k, self.jaw, move_to(k, low[k], v.jaw)); }
            reach(LP, self.spread, spread[LP]);
            reach(LD, self.lips, move_to(LD, low[LD], v.lips));
            reach(LD, v.seal, seal);
            reach(HY, self.hyoid, move_to(HY, lower, v.hyoid));
            reach(VS, self.velum, neutral[VS]);
            reach(VO, self.velum, vowel_port);
            reach(VO, v.port, full_port);
            for k in TCX..=TS3 {
                let target = if k == TCY { move_to(k, low[k].min(neutral[k]), v.tongue) } else { neutral[k] };
                let toward = if v.front > 0. { spread[k] } else { back[k] };
                reach(k, self.tongue, target + v.front.abs() * (toward - neutral[k]));
            }
        }
        Ok(())
    }
}

#[cfg(all(test, feature = "espeak"))]
mod tests {
    use super::*;

    #[test]
    fn spoken_words_either_side_keep_their_breath() {
        use crate::v24::{glottis::FREQUENCY, speaker::Speaker, tract::NUM_PARAMS};
        let sounds = [
            Segment::of("a", 1, 0., 0.5), Segment::of("m", 0, 0.5, 1.),
            Segment::of("A", 1, 1., 2.), Segment::of("n", 0, 2., 2.5),
            Segment::of("i", 1, 2.5, 3.),
        ];
        let one = Laugh::read(r#"{"preset":"voiced","nuclei":[1,1]}"#).unwrap();
        assert_eq!(one.interval(&sounds), Some((1., 1.)));
        assert!(one.interval(&sounds[..2]).is_none());
        let two = Laugh::read(r#"{"nuclei":[0,1]}"#).unwrap();
        assert_eq!(two.interval(&sounds), Some((0., 2.)));
        assert!(two.interval(&sounds[..2]).is_none());
        assert!(Laugh::read(r#"{"nuclei":[1,0]}"#).is_err());
        assert_eq!(Laugh::voiced().interval(&sounds), Some((0., 3.)));
        let file = crate::blend::Voices::read(&crate::blend::voices_file()).unwrap().file(&crate::blend::synthesis_home(), "JD2").unwrap();
        if !std::path::Path::new(&file).exists() {
            eprintln!("Skipped. JD2 is unavailable");
            return;
        }
        let speaker = Speaker::read(&file).unwrap();
        let rate = CURVE_SAMPLING_RATE as usize;
        let n = 3 * rate;
        for extra in [0, TRIPLE] {
            let mut made = Curves { tract: vec![vec![0.; n]; NUM_PARAMS], glottis: vec![vec![0.; n]; NUM_CONTROL_PARAMS + extra] };
            made.glottis[PRESSURE].fill(8000.);
            made.glottis[FREQUENCY].fill(160.);
            let level_hz = 110.;
            one.lay(&mut made, &vec![level_hz; n], &vec![1.; n], &speaker.glottis, &speaker.tract, &sounds, recorded_hz(), 1.).unwrap();
            let p = &made.glottis[PRESSURE];
            for i in [rate / 4, 11 * rate / 4] {
                assert!((p[i] - 8000.).abs() < 1e-6);
                assert_eq!(made.tract[JA][i], 0.);
            }
            assert!(p[rate..2 * rate].iter().any(|&x| x < 7000.));
            let hz = &made.glottis[FREQUENCY];
            assert!(hz[..rate - rate / 4].iter().chain(&hz[2 * rate + rate / 4..]).all(|&x| (x - 160.).abs() < 0.01));
            let (calls, middle) = (one.calls(recorded_hz(), 1.), one.adduct_lag_s + HALF * LAUGH_CALL_S);
            for call in calls.iter().filter(|c| c.st.is_some()) {
                let at = hz[((1. + call.at_s + middle) * rate as f64).round() as usize];
                let asked = level_hz * semitone_ratio(call.st.unwrap()[1]);
                assert!((at / asked).log2().abs() * SEMITONES_PER_OCTAVE < HALF, "{at} Hz for {asked} in {call:?}");
            }
            if extra != 0 {
                assert!(made.glottis[NUM_CONTROL_PARAMS][rate..2 * rate].iter().any(|&x| x > 0.));
            }
        }
    }

    #[test]
    fn voiced_train_keeps_the_release_and_individual_channels() {
        let linked = Laugh::read(r#"{"preset":"voiced"}"#).unwrap();
        assert_eq!(linked, Laugh::voiced());
        let (even, hz) = (Laugh { recorded: false, ..linked.clone() }, 5.);
        let events = even.calls(hz, 1.18);
        assert_eq!(events.len(), 5);
        assert_eq!(even.calls(hz, 1.035).len(), 4);
        assert!(events.iter().all(|c| c.effort == 1.));
        let independent = Laugh::read(r#"{"preset":"voiced","widen":0,"calls":[
          {"at_s":0,"effort":1,"ribs":0,"brake":0,"ta":0,"hyoid":0},
          {"at_s":0.1,"effort":0,"adduction":0,"lca":1,"pca_off":1}
        ]}"#).unwrap();
        assert_eq!(independent.widen, 0.);
        assert_eq!(independent.raise, linked.raise);
        let at = HALF * LAUGH_CALL_S;
        let a = linked.movement(&events[..1], at, LAUGH_BOUT_S);
        let b = independent.movement(&independent.calls[..1], at, LAUGH_BOUT_S);
        assert!(a.muscle[0] > 0. && a.ribs > 0. && a.hyoid > 0.);
        let kept_up = 1. - LAUGH_BREATH_SHARE;
        assert_eq!([b.muscle[0], b.ribs, b.hyoid, b.check], [0., kept_up, 0., 0.]);
        assert_eq!(a.muscle[1..], b.muscle[1..]);
        assert_eq!([a.expiration, a.tongue, a.jaw], [b.expiration, b.tongue, b.jaw]);
        let second = independent.movement(&independent.calls[1..], 0.1 + at, LAUGH_BOUT_S);
        assert_eq!([second.muscle[0], second.expiration, second.ribs], [0.; TRIPLE]);
        assert!(second.muscle[1] > 0.);
        assert!(Laugh::read(r#"{"preset":"voiced","calls":[{"at_s":0,"effort":1,"rib_s":-0.1}]}"#).is_err());
        assert!(Laugh::read(r#"{"preset":"voiced","calls":[{"at_s":0,"effort":1,"lca":2}]}"#).is_err());
        assert!(Laugh::read(r#"{"preset":"unknown"}"#).is_err());
    }

    /** The bellows are held to as hard as the laugh is loud there: all the way at a call of full effort, half as hard at one of
    half, and on the way between them between the two; a call swells from there by its share alone. */
    #[test]
    fn the_breath_swells_and_fades_with_the_laugh() {
        let laugh = Laugh::read(r#"{"preset":"voiced","calls":[{"at_s":0,"effort":1},{"at_s":0.4,"effort":0.5},{"at_s":0.8,"effort":1}]}"#).unwrap();
        let at = |t: f64| laugh.along(&laugh.calls, t + HALF * LAUGH_CALL_S, |c| c.effort);
        assert_eq!([-0.4, 0., 0.4, 0.8, 1.2].map(at), [1., 1., 0.5, 1., 1.]);
        assert!((at(0.2) - 0.75).abs() < 1e-12);
        let quiet = laugh.movement(&laugh.calls, 0.4 + HALF * LAUGH_CALL_S, LAUGH_BOUT_S);
        assert!((quiet.expiration - 0.5).abs() < 0.05 && quiet.pressing <= 0.5, "{quiet:?}");
    }

    /** A laugh is one laugher's from its first call to its last, filling its bout, the same each time; and no call repeats the one before it. */
    #[test]
    fn a_laugh_is_one_persons_whole() {
        let laugh = Laugh::voiced();
        for bout_s in [0.9, 1.6, 2.4, 5., 12.] {
            let calls = laugh.calls(recorded_hz(), bout_s);
            assert_eq!(calls, laugh.calls(recorded_hz(), bout_s));
            assert!(calls.len() > TRIPLE && calls.iter().all(LaughCall::valid) && calls.windows(PAIR).all(|w| w[0].at_s < w[1].at_s));
            assert!((calls.last().unwrap().at_s - (bout_s - laugh.reserve_s)).abs() < 1e-9, "{bout_s} s");
            assert!(calls.windows(PAIR).all(|w| (w[0].effort, w[0].st) != (w[1].effort, w[1].st)));
            assert!(calls.iter().any(|c| c.effort == 1.) && calls.iter().all(|c| [c.jaw, c.lips, c.tongue] == [Some(c.effort); TRIPLE]));
        }
        let of = |who: &str| Laugh { laugher: Some(who.into()), ..laugh.clone() }.calls(recorded_hz(), 2.4);
        let who: Vec<&str> = paced().stretches.iter().map(|s| s.who.as_str()).collect();
        let own = laugh.nearest(|stretch| (stretch.lasts_s() / 2.2).ln().abs());
        println!("a laugh of 2.4 s by {}, {} calls, strays {:.2}", own.who, own.breaths.iter().map(|b| b.calls).sum::<usize>(), own.strays());
        for call in laugh.calls(recorded_hz(), 2.36) {
            println!("  {:.2} s effort {:.2} voice {:.2} for {:.3} s, {:.1?} st", call.at_s, call.effort, call.adduction.unwrap_or(1.), call.voiced_s.unwrap_or(0.), call.st.unwrap_or_default());
        }
        assert!(own.voiced && own.strays() <= median(paced().stretches.iter().map(Stretch::strays).collect()));
        assert_ne!(of(who[0]), of(who[who.len() - 1]));
        assert!(Laugh::read(r#"{"preset":"voiced","laugher":"nobody"}"#).is_err());
    }

    /** Calls given by hand keep what they say and take the rest from a recorded phrase, run by run; their mouth goes with their effort. */
    #[test]
    fn a_given_call_is_phrased_only_where_it_says_nothing() {
        let given = Laugh::read(r#"{"preset":"voiced","calls":[{"at_s":0,"effort":0.9,"jaw":0.2},{"at_s":0.2,"effort":1,"st":[1,1.5,0]},[0.4,0.8],[0.6,0.7],[1.4,1],[1.6,0.8]]}"#).unwrap();
        let calls = given.calls(recorded_hz(), 2.);
        assert_eq!(calls.iter().map(|c| (c.at_s, c.effort)).collect::<Vec<_>>(), given.calls.iter().map(|c| (c.at_s, c.effort)).collect::<Vec<_>>());
        assert_eq!((calls[0].jaw, calls[1].st, calls[2].jaw), (Some(0.2), Some([1., 1.5, 0.]), Some(0.8)));
        assert!(calls.iter().all(|c| c.voiced_s.is_some() && c.tongue == Some(c.effort)));
        assert_eq!(Laugh { recorded: false, ..given.clone() }.calls(recorded_hz(), 2.), given.calls);
    }

    /// A call's pitch goes from where its voice begins through its middle to its end, and from there to the next one's.
    #[test]
    fn a_call_keeps_its_own_melody() {
        let laugh = Laugh::default();
        let call = |at_s, st| LaughCall { at_s, effort: 1., st: Some(st), ..LaughCall::default() };
        let calls = [call(0., [0., 4., 2.]), call(0.5, [6., 8., 6.])];
        let begins = HALF * (laugh.call_s - laugh.voiced_s);
        let at = |share: f64| laugh.pitch(&calls, begins + share * laugh.voiced_s);
        for (share, st) in [(-1., 0.), (0., 0.), (0.25, 2.), (HALF, 4.), (1., 2.)] {
            assert!((at(share) - st).abs() < 1e-9, "{share}: {}", at(share));
        }
        let between = begins + HALF * (laugh.voiced_s + 0.5);
        assert!((laugh.pitch(&calls, between) - 4.).abs() < 1e-9);
        assert_eq!((laugh.pitch(&calls, 5.), laugh.pitch(&[], 0.)), (6., 0.));
    }

    #[test]
    fn a_louder_call_is_a_harder_one_and_a_voiceless_one_leaves_the_folds_apart() {
        let made = |db: f64, voice: f64| shaped(&Told { db, voiced_s: 0.08, voice, st: Some([1., 2., 0.]) }, 5., 10., 0., LAUGH_NOTE_S);
        let loud = made(0., 1.);
        assert_eq!((loud.effort, loud.jaw, loud.adduction, loud.st), (1., Some(1.), Some(1.), Some([6., 7., 5.])));
        let soft = made(-10., 1.);
        assert_eq!((soft.effort, soft.jaw, soft.lips, soft.tongue), (HALF, Some(HALF), Some(HALF), Some(HALF)));
        assert_eq!(made(0., 0.).adduction, Some(0.));
    }

    /** Within a breath nothing goes back and forth: each quality of a laugh turns once at the most, all of them at one call, and its
    force never dips and swells again. Its pace is its laugher's however long it is made. */
    #[test]
    fn a_breath_of_laughter_is_one_impulse() {
        let turns = |x: &[f64]| x.windows(TRIPLE).filter(|w| (w[1] - w[0]) * (w[2] - w[1]) < -READ_TO * READ_TO).count();
        for breath in paced().stretches.iter().flat_map(|stretch| &stretch.breaths) {
            let calls: Vec<Told> = (0..breath.calls).map(|i| breath.call(i as f64 / (breath.calls - 1) as f64)).collect();
            let force: Vec<f64> = calls.iter().map(|call| call.db).collect();
            assert!(turns(&breath.waits(breath.calls)[1..]) <= 1 && turns(&force) <= 1, "{breath:?}");
            assert!(breath.db[1] >= breath.db[0].min(breath.db[TRIPLE - 1]) - READ_TO, "{breath:?}");
            for i in 0..TRIPLE {
                assert!(turns(&calls.iter().filter_map(|call| Some(call.st?[i])).collect::<Vec<_>>()) <= 1, "{breath:?}");
            }
        }
        for stretch in &paced().stretches {
            let who = Laugh { laugher: Some(stretch.who.clone()), ..Laugh::voiced() };
            let rule = |bout_s: f64| median(who.calls(recorded_hz(), bout_s).windows(PAIR).map(|w| w[1].at_s - w[0].at_s).collect());
            assert!((rule(3.) / rule(6.) - 1.).abs() < HALF, "{}: {} and {} s", stretch.who, rule(3.), rule(6.));
        }
    }

    /// A call nobody heard is counted by the time it took, and one counted twice is one call.
    #[test]
    fn a_wait_of_two_calls_has_a_soft_one_in_it() {
        let run: Vec<RecordedCall> = [0., 0.2, 0.2, 0.4, 0.2, 0.06, 0.2].map(|wait_s| RecordedCall { wait_s, db: 0., st: None, voiced_s: 0.05 }).to_vec();
        let breath = Breath::read(&run);
        assert_eq!(breath.calls, 7);
        assert!(breath.waits(7)[1..].iter().all(|wait| (0.19..0.27).contains(wait)), "{breath:?}");
    }

    /// An unvoiced laugh keeps its mouth, and its folds stay apart: they part further at each puff, and its breath comes and goes with them.
    #[test]
    fn an_unvoiced_laugh_is_the_same_laugh_with_its_folds_apart() {
        let voiced = Laugh::voiced();
        let breath = Laugh { voice: 0., ..voiced.clone() };
        let calls = voiced.calls(recorded_hz(), 2.);
        for t in (0..200).map(|k| k as f64 / 100.) {
            let [a, b] = [&voiced, &breath].map(|laugh| laugh.movement(&calls, t, 2.));
            assert_eq!([a.jaw, a.lips, a.tongue, a.front], [b.jaw, b.lips, b.tongue, b.front]);
            assert_eq!(b.muscle[..PAIR], [0.; PAIR]);
        }
        let at = |t: f64| breath.movement(&calls, t, 2.);
        for w in calls.windows(PAIR).filter(|w| w[1].at_s - w[0].at_s > LAUGH_CALL_S) {
            let puff = at(w[0].at_s + HALF * HALF * LAUGH_CALL_S);
            let after = at(HALF * (w[0].at_s + w[1].at_s + HALF * LAUGH_CALL_S));
            assert!(puff.muscle[PAIR] > 0.9 && (after.muscle[PAIR] - HALF).abs() < 0.1 && [after.expiration / puff.expiration, after.pressing / puff.pressing].iter().all(|share| *share < HALF), "{puff:?} {after:?}");
        }
        assert!(Laugh::read(r#"{"preset":"voiced","voice":1.5}"#).is_err());
    }

    /** Two crests nearer than a call are one, and a breath parts two runs. */
    #[test]
    fn calls_are_the_crests_of_a_laugh() {
        let dt = 0.01;
        let at = [0.2, 0.4, 0.6, 0.8, 0.85, 1.6, 1.8, 2., 2.2];
        let levels: Vec<f64> = (0..250).map(|i| at.iter().map(|c| -((i as f64 * dt - c) / 0.02).powi(2)).fold(-40., f64::max)).collect();
        let read = runs(&levels, dt);
        assert_eq!(read.iter().map(Vec::len).collect::<Vec<_>>(), [4, 4]);
        assert!(runs(&[], dt).is_empty());
    }

    #[test]
    fn intrinsic_emg_shifts_only_the_named_muscle() {
        let l = Laugh::read(r#"{"ta":0.08,"lca":0.006,"pca":0.1,"calls":[[0,1]]}"#).unwrap();
        let early = Laugh { ta_on_s: Some(0.), lca_on_s: Some(0.), pca_off_s: Some(0.), ..l.clone() };
        let [_, ta, lca, pca] = EMG_MOVEMENT_S;
        let at = HALF * (ta.max(lca) + pca);
        let first = |gesture: &Laugh| gesture.movement(&l.calls, at, LAUGH_BOUT_S);
        let before = first(&early);
        assert!(before.muscle[0] > 0. && before.muscle[1] > 0.);
        let other = Laugh { ta_on_s: None, pca_off_s: Some(-pca), ..early.clone() };
        let next = first(&other);
        assert_eq!(next.muscle[0], first(&l).muscle[0]);
        assert_eq!(before.muscle[1], next.muscle[1]);
        assert!(before.muscle[2] > next.muscle[2]);
        assert_eq!([before.ribs, before.jaw, before.opening], [next.ribs, next.jaw, next.opening]);
        let onset = early.intrinsic_pulse(ta.min(lca), LAUGH_NOTE_S, [1.; TRIPLE], [1.; TRIPLE]);
        assert_eq!(onset, [0.; TRIPLE]);
    }

    #[test]
    fn each_laugh_call_can_change_route_and_voicing() {
        let plain = Laugh::read(r#"{"calls":[[0,1],[0.3,0.7]]}"#).unwrap();
        let mixed = Laugh::read(r#"{"calls":[{"at_s":0,"effort":1,"adduction":0,"seal":1,"port":0.6,"jaw":0},[0.3,0.7]]}"#).unwrap();
        let at = HALF * LAUGH_CALL_S;
        let first = |l: &Laugh| l.movement(&l.calls, at, LAUGH_BOUT_S);
        let (a, b) = (first(&plain), first(&mixed));
        assert_eq!([a.check, a.lips], [b.check, b.lips]);
        let puffs = |l: &Laugh| l.movement(&l.calls, HALF * at, LAUGH_BOUT_S).expiration;
        assert!(b.expiration < a.expiration && puffs(&mixed) > HALF * puffs(&plain));
        assert!(a.jaw > 0. && a.muscle[0] > 0. && a.muscle[1] > 0. && a.seal == 0. && a.port == 0.);
        assert!(b.jaw == 0. && b.muscle[..PAIR] == [0.; PAIR] && b.muscle[PAIR] > a.muscle[PAIR]);
        assert_eq!([b.seal, b.port], [a.tongue, 0.6 * a.tongue]);
        assert_eq!(mixed.calls[1], plain.calls[1]);
        let short = Laugh::read(r#"{"calls":[{"at_s":0,"effort":1,"call_s":0.04,"voiced_s":0}]}"#).unwrap();
        assert!(first(&short).expiration < a.expiration);
        assert_eq!(first(&short).muscle[..PAIR], [0.; PAIR]);
        assert!(Laugh::read(r#"{"calls":[{"at_s":0,"effort":1,"port":1.1}]}"#).is_err());
        assert!(Laugh::read(r#"{"calls":[{"at_s":0,"effort":1,"call_s":0}]}"#).is_err());
    }

    #[test]
    fn independent_effort_and_adduction_follow_the_calls() {
        let mut l = Laugh::default();
        let hz = 5.;
        let times = l.calls(hz, LAUGH_BOUT_S);
        let at = HALF * l.call_s;
        let first = l.movement(&times, at, LAUGH_BOUT_S);
        let next = l.movement(&times, at + 1. / hz, LAUGH_BOUT_S);
        let between = l.movement(&times, at + HALF / hz, LAUGH_BOUT_S);
        assert!(first.closing > first.opening && between.closing < between.opening);
        assert!(first.expiration > next.expiration && next.expiration > between.expiration);
        let early = Laugh { effort_lag_s: -at, ..l.clone() }.movement(&times, at, LAUGH_BOUT_S);
        assert!(early.expiration < first.expiration);
        assert_eq!([early.ribs, early.check], [first.ribs, first.check]);
        let late = Laugh { rib_lag_s: at, ..l.clone() }.movement(&times, at, LAUGH_BOUT_S);
        assert!(late.ribs < first.ribs);
        assert_eq!([late.expiration, late.check], [first.expiration, first.check]);
        let breath = Laugh { effort_s: Some(0.), rib_s: Some(0.), brake_s: Some(0.), ..l.clone() };
        let quiet = breath.movement(&times, at, LAUGH_BOUT_S);
        assert_eq!([quiet.expiration, quiet.ribs, quiet.check], [0.; 3]);
        assert_eq!([quiet.closing, quiet.tongue], [first.closing, first.tongue]);
        assert!(Laugh::read(r#"{"effort_s":-0.01}"#).is_err());
        l.adduct = 0.;
        assert_eq!(l.movement(&times, at, LAUGH_BOUT_S).expiration, first.expiration);
        assert_eq!(l.movement(&times, at, LAUGH_BOUT_S).closing, 0.);
        l.abdomen = 0.;
        assert_eq!(l.movement(&times, at, LAUGH_BOUT_S).expiration, 1.);
        assert!(Laugh::read(r#"{"calls":[[0,1],[0,1]]}"#).is_err());
        assert!(Laugh::read(r#"{"jaw":1.1}"#).is_err());
        assert!(Laugh::read(r#"{"abduct":0,"velum":0.1,"calls":[[0,1],[0.15,0.3]]}"#).is_ok());
    }
}
