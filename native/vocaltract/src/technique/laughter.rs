//! Respiratory, laryngeal and supralaryngeal movements in one laugh bout.
use crate::v24::constants::{EMG_MOVEMENT_S, LAUGH_BOUT_S, LAUGH_CALL_S, LAUGH_DRIVE, LAUGH_NOTE_S, LAUGH_SMILE_LEAD_S};
use serde::{Deserialize, Serialize};
use musebots_registry::arithmetic::{HALF, PAIR};
#[cfg(feature = "espeak")]
use musebots_registry::arithmetic::TRIPLE;

#[cfg(feature = "espeak")]
use crate::{
    inventory::phone,
    measures::{Part, Segment},
    parting::HALF_WAY_TAUS,
    rules::rules24,
    v24::{
        gestural::{Curves, CURVE_SAMPLING_RATE, DEFAULT_TIME_CONSTANT_S},
        glottis::{Glottis2025, CHINK_AREA, LOWER_END_X, UPPER_END_X, PRESSURE, NUM_CONTROL_PARAMS},
        masses::LAW_TWITCH_S,
        tract::{VocalTract, HY, JA, JX, LD, LP, VO, VS, TCX, TCY, TS3},
    },
};

/** A pair [at_s, effort] retains the ordinary coordination. Named
fields also let a call change its duration and motor pattern. The
adduction fraction scales both the closing pulse and the inhibition
of its antagonist. Seal and port act on separate air passages. */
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
}

impl LaughCall {
    fn valid(&self) -> bool {
        let controls = [Some(self.effort), self.adduction, self.jaw, self.lips, self.seal, self.port,
            self.ribs, self.brake, self.ta, self.lca, self.pca_off, self.hyoid, self.tongue];
        self.at_s >= 0. && self.call_s.is_none_or(|s| s > 0.) && self.voiced_s.is_none_or(|s| s >= 0.)
            && [self.effort_s, self.rib_s, self.brake_s].into_iter().flatten().all(|s| s >= 0.)
            && controls.into_iter().flatten().all(|a| (0.0..=1.0).contains(&a))
    }
}

/** Shares specify how far to travel toward this particular gesture.
Each organ can be left to the underlying speech or singing. Times in seconds
are relative to a call. Absolute onsets are given from the first selected
vowel. Optional `nuclei` gives the first and last vowel of the bout,
inclusive and counted from zero in each performed phrase. */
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
            decay_s: LAUGH_BOUT_S, reserve_s: 0., calls: Vec::new(),
        }
    }
}

impl Laugh {
    pub(crate) fn intrinsic(&self) -> bool { self.ta != 0. || self.lca != 0. || self.pca != 0. }

    /** A series of voiced expirations. Electrical timing of the
    adductors and the inhibition of the opener give them a common
    mechanical onset. Keep room in the breath for a final full call. */
    pub fn voiced() -> Self {
        let [ta, lca, pca] = LAUGH_DRIVE;
        let [_, start, other, opener] = EMG_MOVEMENT_S;
        let half_call = HALF * LAUGH_CALL_S;
        let approach = HALF * (half_call - HALF * LAUGH_NOTE_S);
        Self {
            decay_s: 0., reserve_s: LAUGH_CALL_S + LAUGH_NOTE_S,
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
        if call_s <= 0.0 || voiced_s < 0.0 || decay_s < 0.0 || gesture.reserve_s < 0. {
            return Err("give a positive call length, nonnegative voicing, reserve and decay times".into());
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
            return self.calls.iter().copied().take_while(|c| c.at_s < duration).collect();
        }
        (0..(duration * hz).ceil() as usize)
            .take_while(|&i| i == 0 || i as f64 / hz + self.reserve_s <= duration).map(|i| {
            let at = i as f64 / hz;
            let strength = if self.decay_s == 0.0 { 1.0 } else { (-at / self.decay_s).exp2() };
            LaughCall { at_s: at, effort: strength, ..LaughCall::default() }
        }).collect()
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

    /** The breath effort starts before closure. A diaphragmatic check follows
    the voiced part of each expiration. The bellows, arytenoids and jaw are
    separately movable even when all three follow a single train of calls. */
    fn movement(&self, calls: &[LaughCall], t: f64, duration: f64) -> Movement {
        let tau = DEFAULT_TIME_CONSTANT_S;
        let fast = LAW_TWITCH_S / HALF_WAY_TAUS;
        let lead = HALF * (self.call_s - self.voiced_s).max(0.);
        let active = Self::pulse(t + lead, duration + lead, tau);
        let mut peak = Movement::default();
        let (mut linked_brake, mut linked_effort) = (0.0_f64, 0.0_f64);
        for call in calls {
            let (time, effort) = (t - call.at_s, call.effort);
            let length = call.call_s.unwrap_or(self.call_s);
            let voicing = call.voiced_s.unwrap_or(self.voiced_s);
            let lead = HALF * (length - voicing).max(0.);
            let adduction = call.adduction.unwrap_or(1.);
            let face = Self::pulse(time, length, tau);
            let push = Self::pulse(time - self.effort_lag_s, call.effort_s.or(self.effort_s).unwrap_or(length), self.effort_tau_s.unwrap_or(tau));
            let thoracic = Self::pulse(time - self.rib_lag_s, call.rib_s.or(self.rib_s).unwrap_or(length), self.rib_tau_s.unwrap_or(tau));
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
            let share = [call.ta, call.lca, call.pca_off].map(|x| x.unwrap_or(adduction));
            let pulse = self.intrinsic_pulse(time, voicing, share, [close, close, release]);
            for (value, next) in peak.muscle.iter_mut().zip(pulse) { *value = value.max(next); }
            peak.hyoid = peak.hyoid.max(face * call.hyoid.unwrap_or(1.));
            peak.tongue = peak.tongue.max(face * call.tongue.unwrap_or(1.));
            peak.jaw = peak.jaw.max(face * call.jaw.unwrap_or(1.));
            peak.lips = peak.lips.max(face * call.lips.unwrap_or(1.));
            peak.seal = peak.seal.max(face * call.seal.unwrap_or(0.));
            peak.port = peak.port.max(face * call.port.unwrap_or(0.));
        }
        Movement {
            expiration: 1.0 - self.abdomen * (1.0 - peak.expiration),
            ribs: 1.0 - self.ribs * (1.0 - peak.ribs),
            brake: self.diaphragm * peak.brake,
            check: self.diaphragm * peak.check.max(linked_brake * linked_effort),
            muscle: [peak.muscle[0], peak.muscle[1], active * (1. - peak.muscle[2])],
            closing: self.adduct * peak.closing,
            opening: self.abduct * active * (1.0 - peak.opening),
            hyoid: peak.hyoid,
            tongue: peak.tongue,
            jaw: peak.jaw,
            lips: peak.lips,
            seal: self.nose.max(peak.seal),
            port: self.nose.max(peak.port),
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

    pub(super) fn lay(&self, curves: &mut Curves, modal: &[f64], glottis: &Glottis2025, tract: &VocalTract, sounds: &[Segment], hz: f64, depth: f64) -> Result<(), String> {
        let Some((start, duration)) = self.interval(sounds) else { return Ok(()) };
        let events = self.calls(hz, duration);
        let open = glottis.shape("h").ok_or("missing abducted posture")?;
        let voiced = glottis.shape("modal").ok_or("missing adducted posture")?;
        let rest = glottis.shape("breathy");
        let neutral = tract.shape(&rules24().neutral_vowel).ok_or("missing neutral vowel")?;
        let low = tract.shape("a").ok_or("missing open vowel")?;
        let spread = tract.shape("i").ok_or("missing spread vowel")?;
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
                curves.glottis[NUM_CONTROL_PARAMS + 1][i] += pulsed * v.expiration;
                curves.glottis[NUM_CONTROL_PARAMS + PAIR][i] += pulsed.max(0.) * v.check;
            } else {
                curves.glottis[PRESSURE][i] *= 1.0 - breath * (1.0 - v.expiration * (1.0 - v.brake));
            }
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
                reach(k, self.tongue, target);
            }
        }
        Ok(())
    }
}

#[cfg(all(test, feature = "espeak"))]
mod tests {
    use super::*;
    use crate::v24::constants::LAUGH_EFFORT_HZ;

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
            one.lay(&mut made, &vec![1.; n], &speaker.glottis, &speaker.tract, &sounds, LAUGH_EFFORT_HZ, 1.).unwrap();
            let p = &made.glottis[PRESSURE];
            for i in [rate / 4, 11 * rate / 4] {
                assert!((p[i] - 8000.).abs() < 1e-6);
                assert_eq!(made.tract[JA][i], 0.);
            }
            assert!(p[rate..2 * rate].iter().any(|&x| x < 4000.));
            assert!(made.glottis[FREQUENCY].iter().all(|&x| x == 160.));
            if extra != 0 {
                assert!(made.glottis[NUM_CONTROL_PARAMS][rate..2 * rate].iter().any(|&x| x > 0.));
            }
        }
    }

    #[test]
    fn voiced_train_keeps_the_release_and_individual_channels() {
        let linked = Laugh::read(r#"{"preset":"voiced"}"#).unwrap();
        assert_eq!(linked, Laugh::voiced());
        let events = linked.calls(LAUGH_EFFORT_HZ, 1.18);
        assert_eq!(events.len(), 5);
        assert_eq!(linked.calls(LAUGH_EFFORT_HZ, 1.035).len(), 4);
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
        assert_eq!([b.muscle[0], b.ribs, b.hyoid, b.check], [0.; 4]);
        assert_eq!(a.muscle[1..], b.muscle[1..]);
        assert_eq!([a.expiration, a.tongue, a.jaw], [b.expiration, b.tongue, b.jaw]);
        let second = independent.movement(&independent.calls[1..], 0.1 + at, LAUGH_BOUT_S);
        assert_eq!([second.muscle[0], second.expiration, second.ribs], [0.; 3]);
        assert!(second.muscle[1] > 0.);
        assert!(Laugh::read(r#"{"preset":"voiced","calls":[{"at_s":0,"effort":1,"rib_s":-0.1}]}"#).is_err());
        assert!(Laugh::read(r#"{"preset":"voiced","calls":[{"at_s":0,"effort":1,"lca":2}]}"#).is_err());
        assert!(Laugh::read(r#"{"preset":"unknown"}"#).is_err());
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
        assert_eq!([a.expiration, a.ribs, a.check, a.lips], [b.expiration, b.ribs, b.check, b.lips]);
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
        let hz = LAUGH_EFFORT_HZ;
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
