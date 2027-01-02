//! Independent gestures on the reader's existing muscle and posture controls.
use crate::v24::{
    constants::EMG_MOVEMENT_S,
    gestural::{GesturalScore, DEFAULT_TIME_CONSTANT_S, F0, GLOTTAL_SHAPE, LIP, LUNG_PRESSURE, TONGUE_BODY, TONGUE_TIP, VELIC, VOWEL},
    glottis::{CHINK_AREA, FLUTTER, FREQUENCY, LOWER_END_X, PRESSURE, REGISTER, UPPER_END_X},
    tract::{VocalTract, LD, LP, PARAM_NAMES, TBX, TBY, TCX, TCY, TRX, TRY, TS1, TS2, TS3, TTX, TTY, VO, VS},
};
#[cfg(feature = "espeak")]
use crate::v24::{gestural::{Curves, CURVE_SAMPLING_RATE}, glottis::Glottis2025, tract::NUM_PARAMS};
use serde::Deserialize;
use super::FoldSite;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Control {
    Tract(usize),
    Larynx(usize),
    Corner(usize),
    Lip(usize),
    Inlet(FoldSite, usize),
    InletPressure(FoldSite, usize),
    InletSpring(FoldSite, usize),
    Nose(usize),
    Aditus(usize),
    OneSided(usize),
    Cheek,
    Tongue,
    Wall(usize),
    Chest(usize),
    Inspiration,
    Intrinsic(usize),
}

#[derive(Clone, Debug, Deserialize)]
#[serde(deny_unknown_fields)]
struct Move {
    control: String,
    nucleus: Option<usize>,
    from_s: f64,
    until_s: f64,
    #[serde(default = "usual")]
    tau_s: f64,
    #[serde(default)]
    emg: bool,
    to: Option<f64>,
    by: Option<f64>,
}

fn usual() -> f64 { DEFAULT_TIME_CONSTANT_S }

#[cfg(feature = "espeak")]
impl Move {
    fn weight(&self, t: f64) -> f64 {
        if t <= self.from_s { return 0. }
        super::pulse((t - self.from_s) / self.tau_s, (t - self.until_s) / self.tau_s)
    }
}

#[derive(Clone, Debug, Default)]
pub struct Motion(Vec<(Control, Vec<Move>)>);

impl Control {
    /** A control by its name: alone, or by its place in a row of its kind. */
    fn named(name: &str) -> Result<Control, String> {
        use FoldSite::{Aryepiglottic, Ventricular};
        let rows: &[(&[&str], fn(usize) -> Control)] = &[
            (&PARAM_NAMES, Control::Tract),
            (&["throat_cm_h2o", "mouth_cm_h2o", "pocket_cm_h2o"], Control::Wall),
            (&["corner_out_cm", "corner_up_cm"], Control::Corner),
            (&["upper_lip_forward_cm", "upper_lip_up_cm", "lower_lip_forward_cm", "lower_lip_up_cm"], Control::Lip),
            (&["nasal_valve_cm2", "nares_cm2"], Control::Nose),
            (&["epiglottis_tilt_deg", "arytenoid_forward_cm"], Control::Aditus),
            (&["tongue_aside_cm", "back_sides_apart", "middle_sides_apart", "front_sides_apart"], Control::OneSided),
            (&["ventricular_lower_cm", "ventricular_upper_cm", "ventricular_adduction"], |j| Control::Inlet(Ventricular, j)),
            (&["aryepiglottic_lower_cm", "aryepiglottic_upper_cm", "aryepiglottic_adduction"], |j| Control::Inlet(Aryepiglottic, j)),
            (&["ventricular_lower_cm_h2o", "ventricular_upper_cm_h2o"], |j| Control::InletPressure(Ventricular, j)),
            (&["aryepiglottic_lower_cm_h2o", "aryepiglottic_upper_cm_h2o"], |j| Control::InletPressure(Aryepiglottic, j)),
            (&["ventricular_lower_stiffness_ratio", "ventricular_upper_stiffness_ratio"], |j| Control::InletSpring(Ventricular, j)),
            (&["aryepiglottic_lower_stiffness_ratio", "aryepiglottic_upper_stiffness_ratio"], |j| Control::InletSpring(Aryepiglottic, j)),
            (&["ct", "ta", "lca", "pca", "edge_fraction"], Control::Intrinsic),
            (&["rib_dpa", "abdomen_dpa", "diaphragm_dpa"], Control::Chest),
        ];
        Ok(match name {
            "cheek_tension" => Control::Cheek,
            "tongue_tension" => Control::Tongue,
            "inspiration_dpa" => Control::Inspiration,
            "pitch_hz" => Control::Larynx(FREQUENCY),
            "pressure_dpa" => Control::Larynx(PRESSURE),
            "lower_cm" => Control::Larynx(LOWER_END_X),
            "upper_cm" => Control::Larynx(UPPER_END_X),
            "chink_cm2" => Control::Larynx(CHINK_AREA),
            "flutter_pct" => Control::Larynx(FLUTTER),
            "register" => Control::Larynx(REGISTER),
            _ => {
                let placed = |(names, made): &(&[&str], fn(usize) -> Control)| names.iter().position(|&n| n == name).map(*made);
                return rows.iter().find_map(placed).ok_or_else(|| format!("unknown motion control {name}"))
            }
        })
    }

    fn tier(self) -> usize {
        match self {
            Self::Larynx(FREQUENCY) => F0,
            Self::Larynx(PRESSURE) | Self::Chest(_) | Self::Inspiration => LUNG_PRESSURE,
            Self::Larynx(_) | Self::Intrinsic(_) | Self::Inlet(..) | Self::InletPressure(..) | Self::InletSpring(..) | Self::Aditus(_) => GLOTTAL_SHAPE,
            Self::Tract(LD | LP) | Self::Corner(_) | Self::Lip(_) | Self::Cheek => LIP,
            Self::Tongue | Self::Wall(_) | Self::OneSided(_) => TONGUE_BODY,
            Self::Tract(VO | VS) | Self::Nose(_) => VELIC,
            Self::Tract(TTX | TTY | TBX | TBY) => TONGUE_TIP,
            Self::Tract(TCX | TCY | TRX | TRY | TS1 | TS2 | TS3) => TONGUE_BODY,
            Self::Tract(_) => VOWEL,
        }
    }

    fn root(self) -> bool { matches!(self, Self::Tract(TRX | TRY)) }
}

impl Motion {
    /** With emg, the given edges are electrical. Advance the movement
    clock by the muscle's latency before checking physical overlap.
    Apply the usual finite gesture response from that instant. */
    pub(super) fn add(&mut self, input: &str) -> Result<(), String> {
        let score = GesturalScore::new();
        let moves: Vec<Move> = serde_json::from_str(input).map_err(|e| format!("motion: {e}"))?;
        for mut m in moves {
            let c = Control::named(&m.control)?;
            let seq = &score.seq[c.tier()];
            if !(m.from_s.is_finite() && m.until_s.is_finite() && m.until_s > m.from_s && (m.nucleus.is_some() || m.from_s >= 0.)) {
                return Err(format!("{} needs from_s < until_s and a nonnegative start unless relative to a nucleus", m.control))
            }
            if m.emg {
                let latency = match c {
                    Control::Intrinsic(k) => EMG_MOVEMENT_S.get(k),
                    _ => None,
                }.ok_or_else(|| format!("{}: emg timing requires ct, ta, lca or pca", m.control))?;
                m.from_s += latency;
                m.until_s += latency;
            }
            if !(seq.min_tau_s..=seq.max_tau_s).contains(&m.tau_s) {
                return Err(format!("{} tau_s must be within {}..={}", m.control, seq.min_tau_s, seq.max_tau_s))
            }
            if m.to.is_some() == m.by.is_some() || !m.to.or(m.by).is_some_and(f64::is_finite) {
                return Err(format!("{} requires exactly one finite to or by", m.control))
            }
            if c == Control::Inspiration && m.to.is_some_and(|x| x < 0.) {
                return Err("inspiration_dpa requires a nonnegative target".into())
            }
            if matches!(c, Control::InletSpring(..)) && (m.to.is_some_and(|v| v < f64::EPSILON) || m.by.is_some_and(|v| 1. + v < f64::EPSILON)) {
                return Err(format!("{} requires a positive spring ratio", m.control));
            }
            if m.control == "edge_fraction" && m.to.is_some_and(|x| x < crate::v24::section::SECTION_LEAST_THINNED) {
                return Err("edge_fraction target is below the thinnest measured section".into())
            }
            if matches!(c, Control::Intrinsic(_)) && (m.to.is_some_and(|x| !(0.0..=1.0).contains(&x)) || m.by.is_some_and(|x| x.abs() > 1.)) {
                return Err(format!("{} requires to in 0..=1 or by in -1..=1", m.control))
            }
            self.insert(c, m)?;
        }
        Ok(())
    }

    fn insert(&mut self, c: Control, m: Move) -> Result<(), String> {
        if let Some((_, lane)) = self.0.iter_mut().find(|(k, _)| *k == c) {
            if lane.iter().any(|other| other.nucleus == m.nucleus && other.from_s < m.until_s && m.from_s < other.until_s) {
                return Err(format!("overlapping motion on {}", m.control))
            }
            lane.push(m);
        } else {
            self.0.push((c, vec![m]));
        }
        Ok(())
    }

    /** Place a gesture relative to the selected vowel onset of each
    performed phrase. A phrase without that nucleus gets no such gesture.
    Resolve overlap on the final mechanical clock, including EMG latency. */
    #[cfg(feature = "espeak")]
    pub(crate) fn timed(&self, start: f64, sounds: &[crate::measures::Segment]) -> Result<std::borrow::Cow<'_, Self>, String> {
        if !self.0.iter().any(|(_, lane)| lane.iter().any(|m| m.nucleus.is_some())) {
            return Ok(std::borrow::Cow::Borrowed(self));
        }
        let vowels: Vec<_> = sounds.iter().filter(|p| p.part == crate::measures::Part::Nucleus).map(|p| start + p.begin_s).collect();
        let mut timed = Self::default();
        for (c, lane) in &self.0 {
            for mut m in lane.iter().cloned() {
                if let Some(i) = m.nucleus.take() {
                    let Some(t) = vowels.get(i) else { continue };
                    m.from_s += t;
                    m.until_s += t;
                }
                timed.insert(*c, m)?;
            }
        }
        Ok(std::borrow::Cow::Owned(timed))
    }

    /** A rounded vowel may leave a tighter obstacle at the lips than
    the tongue is asking for. Probe the midpoint of the vowel or the
    hiss in the actual coarticulated posture. Request a change in LD
    through the phone and retain the trajectory of protrusion. Plan for the
    smaller passage after contact. The muscles and the next
    closure can still prevent full opening. */
    #[cfg(feature = "espeak")]
    pub(crate) fn clear_lips(curves: &mut Curves, tract: &VocalTract, sounds: &[crate::measures::Segment], m: &crate::manner::Manner) -> Result<(), String> {
        use crate::inventory::{inventory, phone, Articulator, Kind, Manner};
        use musebots_registry::arithmetic::HALF;
        if m.hiss_clearance == 0. && m.vowel_clearance == 0. { return Ok(()) }
        let mut probe = tract.clone();
        let p = &tract.param[LD];
        let lead = crate::parting::HALF_WAY_TAUS * DEFAULT_TIME_CONSTANT_S;
        let moves: Vec<_> = sounds.iter().filter_map(|s| {
            let ph = phone(&s.phone)?;
            let tongue = matches!(ph.articulator, Some(Articulator::TongueTip | Articulator::TongueBody));
            let lip = ph.second.as_ref().is_some_and(|a| a.articulator == Articulator::Lips);
            let share = match (ph.kind, ph.manner) {
                (Kind::Vowel | Kind::Diphthong, _) => m.vowel_clearance,
                (_, Some(Manner::Fricative | Manner::Affricate)) if tongue && !lip => m.hiss_clearance,
                _ => return None,
            };
            if share == 0. || s.end_s <= s.begin_s { return None }
            let middle = s.begin_s + HALF * (1. + ph.plosive_share.unwrap_or(0.)) * (s.end_s - s.begin_s);
            let (values, _) = crate::v24::gestural::params_at(curves, middle);
            let mut shape = std::array::from_fn(|k| values[k]);
            shape[LD] = shape[LD].clamp(p.min, p.max);
            let opened = crate::made::lips_let_off(&mut probe, shape, inventory().made.open_cm2, true);
            let by = share * (opened[LD] - shape[LD]);
            (by > 0.).then(|| Move { control: "LD".into(), nucleus: None, emg: false, from_s: s.begin_s - lead, until_s: s.end_s - lead, tau_s: usual(), by: Some(by), to: None })
        }).collect();
        if moves.is_empty() { return Ok(()) }
        apply(&mut curves.tract[LD], 0., &moves, p.min, p.max, None)
    }

    /** Preserve the calibrated muscle profile until synthesis. A
    replacement command crossfades that changing profile into a
    target. A relative one adds its excursion to the profile. */
    #[cfg(feature = "espeak")]
    fn muscle(curves: &mut Curves, start: f64, j: usize, lane: &[Move]) {
        let n = curves.glottis[PRESSURE].len();
        let k = Self::extend_intrinsic(curves) + musebots_registry::arithmetic::PAIR * j;
        for i in 0..n {
            let t = start + i as f64 / CURVE_SAMPLING_RATE as f64;
            let (mut total, mut replace, mut offset) = (0.0_f64, 0., 0.);
            for m in lane {
                let w = m.weight(t);
                if m.to.is_some() { replace += w; }
                offset += w * m.to.or(m.by).unwrap();
                total += w;
            }
            let share = replace / total.max(1.);
            curves.glottis[k][i] += share * (1. - curves.glottis[k][i]);
            curves.glottis[k + 1][i] = curves.glottis[k + 1][i] * (1. - share) + offset / total.max(1.);
        }
    }

    pub(super) fn inlet(&self, site: FoldSite) -> bool {
        self.0.iter().any(|(control, _)| matches!(control, Control::Inlet(at, _) | Control::InletSpring(at, _) if site == *at))
    }

    pub(crate) fn intrinsic(&self) -> bool {
        self.0.iter().any(|(control, _)| matches!(control, Control::Intrinsic(_)))
    }

    /** Lay the coordinated intake first so any individual effort can
    take over. For an absolute target crossfade the common pressure
    and abdomen to zero. A relative target retains both. */
    #[cfg(feature = "espeak")]
    fn inspiration(&self, curves: &mut Curves, start: f64, (lo, hi): (f64, f64)) -> Result<(), String> {
        use crate::v24::{glottis::NUM_CONTROL_PARAMS, passive::Respiration};
        let Some((_, moves)) = self.0.iter().find(|(c, _)| *c == Control::Inspiration) else { return Ok(()) };
        let [rib, abdomen, diaphragm] = Respiration::INSPIRATION;
        for (j, scale, min) in [(PRESSURE, 0., lo), (NUM_CONTROL_PARAMS, rib, lo),
            (NUM_CONTROL_PARAMS + 1, abdomen, lo), (NUM_CONTROL_PARAMS + musebots_registry::arithmetic::PAIR, diaphragm, 0.)] {
            let row = curves.glottis.get_mut(j).ok_or("inspiration_dpa requires respiration=thorax")?;
            let scaled: Vec<_> = moves.iter().map(|m| Move {
                by: m.by.map(|x| scale * x), to: m.to.map(|x| scale * x), ..m.clone()
            }).collect();
            apply(row, start, &scaled, min, hi, None)?;
        }
        Ok(())
    }

    pub(crate) fn chest(&self) -> bool {
        self.0.iter().any(|(control, _)| matches!(control, Control::Chest(_) | Control::Inspiration))
    }

    #[cfg(feature = "espeak")]
    pub(super) fn extend_intrinsic(curves: &mut Curves) -> usize {
        use crate::v24::{glottis::NUM_CONTROL_PARAMS, synth::EFFORTS};
        let n = curves.glottis[PRESSURE].len();
        if curves.glottis.len() < NUM_CONTROL_PARAMS + EFFORTS {
            curves.glottis.resize_with(NUM_CONTROL_PARAMS + EFFORTS, || vec![0.; n]);
        }
        NUM_CONTROL_PARAMS + musebots_registry::arithmetic::TRIPLE
    }

    /** Extend a frame without changing an unrequested wall law. A
    negative tension in this extended layout preserves the old uniform
    wall. Tensions in a measured wall always run from zero to one. */
    #[cfg(feature = "espeak")]
    pub(super) fn extend_frame(curves: &mut Curves) {
        use crate::v24::tract::CHEEK_TENSION;
        let n = curves.tract[LD].len();
        if curves.tract.len() == NUM_PARAMS { curves.tract.push(vec![-1.; n]); }
        if curves.tract.len() <= CHEEK_TENSION {
            curves.tract.resize_with(CHEEK_TENSION, || vec![0.; n]);
            curves.tract.push(curves.tract[NUM_PARAMS].clone());
        }
    }

    /** Preserve the positive reference areas of both nostrils
    when a later control needs its place in the extended frame. */
    #[cfg(feature = "espeak")]
    fn extend_surface(curves: &mut Curves) {
        use crate::v24::{tract::NASAL_AREAS, tube::RESTING_NOSE_CM2};
        Self::extend_frame(curves);
        let n = curves.tract[LD].len();
        if curves.tract.len() <= NASAL_AREAS {
            curves.tract.resize_with(NASAL_AREAS, || vec![0.; n]);
            curves.tract.extend(RESTING_NOSE_CM2.map(|x| vec![x; n]));
        }
    }

    /** Local inlet loads start at the regional pharyngeal pressure.
    Apply these after the regional command regardless of input order.
    Store the difference, so unaddressed sections follow the throat. */
    #[cfg(feature = "espeak")]
    fn inlet_pressures(&self, curves: &mut Curves, start: f64, walls: Option<crate::v24::passive::Strength>) -> Result<(), String> {
        use crate::v24::tract::{FRAME_PARAMS, INLET_LOADS, PRESSES};
        use musebots_registry::units::DPA_PER_CM_H2O;
        for (control, lane) in &self.0 {
            let Control::InletPressure(site, side) = *control else { continue };
            let s = walls.ok_or("inlet pressure requires the air-driven reader")?;
            let limit = s.other.min(s.tongue_back) / DPA_PER_CM_H2O;
            Self::extend_surface(curves);
            let n = curves.tract[LD].len();
            curves.tract.resize_with(FRAME_PARAMS.max(curves.tract.len()), || vec![0.; n]);
            let mut local = curves.tract[PRESSES].clone();
            apply(&mut local, start, lane, -limit, limit, None)?;
            for (by, throat) in local.iter_mut().zip(&curves.tract[PRESSES]) { *by -= *throat; }
            curves.tract[INLET_LOADS + site as usize * musebots_registry::arithmetic::PAIR + side] = local;
        }
        Ok(())
    }

    /** Frequency limits refer to the tissue being moved. A free
    kargyraa gesture derives its reference from the phrase after
    the other controls have acted. Its pitch ceiling can be infinite.
    Interpolate log stiffness so the spring stays positive. */
    #[cfg(feature = "espeak")]
    fn springs(&self, curves: &mut Curves, start: f64, inlets: &[Option<super::Inlet>]) -> Result<(), String> {
        use crate::v24::{constants::AUDIO_SAMPLING_RATE_HZ, synth::STIFFNESS_AT};
        use musebots_registry::arithmetic::{HALF, PAIR};
        for (control, lane) in &self.0 {
            let Control::InletSpring(site, j) = *control else { continue };
            let slit = inlets[site as usize].ok_or_else(|| format!("{} stiffness requires tissue", site.name()))?;
            let samples = curves.glottis[FREQUENCY].iter().enumerate().map(|(i, hz)| (curves.pressure_dpa(i), *hz));
            let reference = slit.by_pressure(samples);
            let limit = (HALF * AUDIO_SAMPLING_RATE_HZ as f64 / reference).powi(2);
            Self::extend_intrinsic(curves);
            let ratios = &mut curves.glottis[STIFFNESS_AT + site as usize * PAIR + j];
            ratios.fill(1.);
            apply(ratios, start, lane, f64::EPSILON, limit, None)?;
            for v in ratios { *v = v.max(f64::EPSILON).ln(); }
        }
        Ok(())
    }

    fn directs_root(&self) -> bool { self.0.iter().any(|(c, _)| c.root()) }

    /** Where a movement explicitly directs the root, its curves already
    include the ordinary hyoid and tongue body coupling. */
    pub fn sounding<'a>(&self, tract: &'a VocalTract) -> std::borrow::Cow<'a, VocalTract> {
        if self.directs_root() && tract.anatomy.tongue_root_rule > 0. {
            let mut resolved = tract.clone();
            resolved.anatomy.tongue_root_rule = 0.;
            resolved.trial_geometry = None;
            std::borrow::Cow::Owned(resolved)
        } else {
            std::borrow::Cow::Borrowed(tract)
        }
    }

    /** Read time from the start of the mixed performance, including its
    lead. Move other controls before resolving the automatic root.
    Each earlier slit slot starts at its own resting command even
    where the first request is for the upper slit. */
    #[cfg(feature = "espeak")]
    pub(crate) fn lay(&self, curves: &mut Curves, start: f64, tract: &VocalTract, g: &Glottis2025, [pitch, pressure]: [(f64, f64); musebots_registry::arithmetic::PAIR], (walls, inlets): (Option<crate::v24::passive::Strength>, [Option<super::Inlet>; musebots_registry::arithmetic::PAIR])) -> Result<(), String> {
        use crate::v24::glottis::NUM_CONTROL_PARAMS;
        self.inspiration(curves, start, pressure)?;
        for (c, lane) in self.0.iter().filter(|(c, _)| !c.root()) {
            match *c {
                Control::Tract(k) => {
                    let p = &tract.param[k];
                    apply(&mut curves.tract[k], start, lane, p.min, p.max, None)?;
                }
                Control::Cheek | Control::Tongue => {
                    use crate::v24::tract::CHEEK_TENSION;
                    Self::extend_frame(curves);
                    for k in [NUM_PARAMS, CHEEK_TENSION] {
                        if curves.tract[k].first().is_some_and(|&x| x < 0.) { curves.tract[k].fill(0.); }
                    }
                    let k = if *c == Control::Cheek { CHEEK_TENSION } else { NUM_PARAMS };
                    apply(&mut curves.tract[k], start, lane, 0., 1., None)?;
                }
                Control::Wall(j) => {
                    use crate::v24::tract::PRESSES;
                    use musebots_registry::units::DPA_PER_CM_H2O;
                    let s = walls.ok_or("active wall pressure requires the air-driven reader")?;
                    let back = s.tongue_back.min(s.other);
                    let front = back.min(s.tongue_front).min(s.lower_lip).min(s.lower_incisors);
                    let limit = (if j == 0 { back } else { front }) / DPA_PER_CM_H2O;
                    Self::extend_frame(curves);
                    apply(&mut curves.tract[PRESSES + j], start, lane, -limit, limit, None)?;
                }
                Control::Lip(_) | Control::Nose(_) | Control::Aditus(_) => {
                    use crate::v24::{tract::{ADITUS, INLET_LOADS, LIP_SHIFT, NASAL_AREAS}, tube::NASAL_APERTURE_MAX_CM2};
                    Self::extend_surface(curves);
                    let n = curves.tract[LD].len();
                    let (k, low, high) = match *c {
                        Control::Lip(j) => {
                            let limit = tract.lip_travel()[j];
                            (LIP_SHIFT + j, -limit, limit)
                        }
                        Control::Nose(j) => (NASAL_AREAS + j, 0., NASAL_APERTURE_MAX_CM2),
                        Control::Aditus(j) => {
                            curves.tract.resize_with(INLET_LOADS.max(curves.tract.len()), || vec![0.; n]);
                            let (lo, hi) = tract.aditus_ranges()[j];
                            (ADITUS + j, lo, hi)
                        }
                        _ => unreachable!(),
                    };
                    apply(&mut curves.tract[k], start, lane, low, high, None)?;
                }
                Control::OneSided(j) => {
                    use crate::v24::tract::{FRAME_PARAMS, TONGUE_ONE_SIDED};
                    Self::extend_surface(curves);
                    let n = curves.tract[LD].len();
                    curves.tract.resize_with(FRAME_PARAMS.max(curves.tract.len()), || vec![0.; n]);
                    let sides = |k: usize| musebots_registry::arithmetic::HALF * (tract.param[k].max - tract.param[k].min);
                    let limit = if j == 0 { tract.aside_travel_cm() } else { sides(TS1 + j - 1) };
                    apply(&mut curves.tract[TONGUE_ONE_SIDED + j], start, lane, -limit, limit, None)?;
                }
                Control::Corner(j) => {
                    let limit = crate::v24::constants::SMILE_CM[j];
                    Self::extend_frame(curves);
                    let k = crate::v24::tract::CORNER_OUT + j;
                    apply(&mut curves.tract[k], start, lane, -limit, limit, None)?;
                }
                Control::InletPressure(..) | Control::InletSpring(..) => {}
                Control::Inlet(site, j) => {
                    let slit = inlets[site as usize].ok_or_else(|| format!("{0} motion requires {0} tissue", site.name()))?;
                    let n = curves.glottis[PRESSURE].len();
                    Self::extend_intrinsic(curves);
                    for level in FoldSite::BOTH.into_iter().take(site as usize + 1) {
                        if curves.glottis.len() == level.at() {
                            let rest = inlets[level as usize].map_or([0.; musebots_registry::arithmetic::TRIPLE],
                                |s| [s.gap_cm[0], s.gap_cm[1], s.adduction]);
                            curves.glottis.extend(rest.map(|x| vec![x; n]));
                        }
                    }
                    let limit = if j == slit.gap_cm.len() { 1. } else { slit.model.length_cm() };
                    apply(&mut curves.glottis[site.at() + j], start, lane, 0., limit, None)?;
                }
                Control::Intrinsic(j) => Self::muscle(curves, start, j, lane),
                Control::Inspiration => {}
                Control::Chest(j) => {
                    let row = curves.glottis.get_mut(NUM_CONTROL_PARAMS + j)
                        .ok_or("individual respiratory effort requires respiration=thorax")?;
                    let first = if j == musebots_registry::arithmetic::PAIR { 0. } else { pressure.0 };
                    apply(row, start, lane, first, pressure.1, None)?;
                }
                Control::Larynx(k) => {
                    let p = &g.control[k];
                    let (lo, hi) = match k { FREQUENCY => pitch, PRESSURE => pressure, _ => (p.min, p.max) };
                    apply(&mut curves.glottis[k], start, lane, lo, hi, None)?;
                }
            }
        }
        self.inlet_pressures(curves, start, walls)?;
        self.springs(curves, start, &inlets)?;
        if self.directs_root() {
            let mut scratch = tract.clone();
            let n = curves.tract[TRX].len();
            let mut placed = [Vec::with_capacity(n), Vec::with_capacity(n)];
            for i in 0..n {
                let shape: [f64; NUM_PARAMS] = std::array::from_fn(|k| curves.tract[k][i]);
                let (asked, (x, y)) = scratch.root_for(&shape);
                (curves.tract[TRX][i], curves.tract[TRY][i]) = asked;
                placed[0].push(x);
                placed[1].push(y);
            }
            for (k, base) in [TRX, TRY].into_iter().zip(placed) {
                if let Some((_, lane)) = self.0.iter().find(|(c, _)| *c == Control::Tract(k)) {
                    let p = &tract.param[k];
                    apply(&mut curves.tract[k], start, lane, p.min, p.max, Some(&base))?;
                }
            }
        }
        Ok(())
    }
}

/** A pulse of muscle command is the difference between two critically
damped step responses. Tails may overlap as the next target approaches.
When their total weight exceeds one, share the available excursion. */
#[cfg(feature = "espeak")]
fn apply(row: &mut [f64], start: f64, lane: &[Move], lo: f64, hi: f64, reached: Option<&[f64]>) -> Result<(), String> {
    for m in lane {
        if m.to.is_some_and(|x| x < lo || x > hi) || m.by.is_some_and(|x| x.abs() > hi - lo) {
            return Err(format!("motion on {} exceeds its range {lo}..={hi}", m.control))
        }
    }
    for (i, v) in row.iter_mut().enumerate() {
        let t = start + i as f64 / CURVE_SAMPLING_RATE as f64;
        let (mut weight, mut shift) = (0.0_f64, 0.);
        for m in lane.iter().filter(|m| t > m.from_s) {
            let w = m.weight(t);
            let goal = m.to.unwrap_or_else(|| {
                let by = m.by.unwrap();
                if by == 0. { return *v }
                let base = reached.map_or(*v, |b| b[i]);
                (base + by).clamp(lo.min(base), hi.max(base))
            });
            shift += w * (goal - *v);
            weight += w;
        }
        if weight > 0. { *v += shift / weight.max(1.); }
    }
    Ok(())
}

#[cfg(all(test, feature = "espeak"))]
mod tests {
    use super::*;

    #[test]
    fn breath_and_muscle_can_follow_a_vowel_at_different_lead_times() {
        use crate::measures::Segment;
        let mut m = Motion::default();
        m.add(r#"[{"control":"inspiration_dpa","nucleus":0,"from_s":0.6,"until_s":1.0,"to":6000},
            {"control":"pca","nucleus":1,"from_s":-0.1,"until_s":0.1,"to":0.2,"emg":true}]"#).unwrap();
        let phones = [Segment::of("m", 0, 0., 0.2), Segment::of("a", 1, 0.2, 0.4), Segment::of("i", 0, 0.4, 0.8)];
        for start in [0., 0.3] {
            let on = m.timed(start, &phones).unwrap();
            assert_eq!(on.0[0].1[0].from_s, 0.6 + (start + 0.2));
            assert_eq!(on.0[1].1[0].from_s, (-0.1 + EMG_MOVEMENT_S[3]) + (start + 0.4));
        }
        assert!(m.timed(0., &phones[..1]).unwrap().0.is_empty());
        assert_eq!(m.timed(0., &phones[..2]).unwrap().0.len(), 1);
        m.add(r#"[{"control":"pca","from_s":0.4,"until_s":0.5,"to":0.1}]"#).unwrap();
        assert!(m.timed(0., &phones).is_err());
        assert!(m.timed(0.3, &phones).is_ok());
    }

    #[test]
    fn intrinsic_emg_precedes_motion_in_each_lane() {
        let mut timing = Motion::default();
        for (k, name) in ["ct", "ta", "lca", "pca"].into_iter().enumerate() {
            timing.add(&format!(r#"[{{"control":"{name}","from_s":0.1,"until_s":0.2,"by":0.1,"emg":true}}]"#)).unwrap();
            let (control, movement) = &timing.0[k];
            assert_eq!(*control, Control::Intrinsic(k));
            let start = 0.1 + EMG_MOVEMENT_S[k];
            assert_eq!(movement[0].weight(start), 0.);
            assert!(movement[0].weight(start + usual()) > 0.);
            assert_eq!(movement[0].until_s, 0.2 + EMG_MOVEMENT_S[k]);
        }
        let mut clash = timing.clone();
        assert!(clash.add(r#"[{"control":"pca","from_s":0.22,"until_s":0.32,"by":0.1}]"#).is_err());
        for name in ["edge_fraction", "pressure_dpa", "LD"] {
            assert!(timing.add(&format!(r#"[{{"control":"{name}","from_s":0.1,"until_s":0.2,"by":0.1,"emg":true}}]"#)).is_err());
        }
    }

    #[test]
    fn coordinated_inspiration_can_be_overridden_one_muscle_at_a_time() {
        use crate::{blend, v24::{glottis::NUM_CONTROL_PARAMS, speaker::Speaker}};
        let voices = blend::Voices::read(&blend::voices_file()).unwrap();
        let mut motion = Motion::default();
        motion.add(r#"[
            {"control":"rib_dpa","from_s":0.5,"until_s":0.9,"to":-3000},
            {"control":"inspiration_dpa","from_s":0.1,"until_s":1.2,"to":10000},
            {"control":"inspiration_dpa","from_s":1.6,"until_s":2.1,"by":1000}
        ]"#).unwrap();
        let mut bad = Motion::default();
        assert!(bad.add(r#"[{"control":"inspiration_dpa","from_s":0.1,"until_s":1.2,"to":-1}]"#).is_err());
        assert!(motion.chest());
        let j = NUM_CONTROL_PARAMS;
        for body in ["W02", "M01"] {
            let file = voices.file(&blend::synthesis_home(), body).unwrap();
            if !std::path::Path::new(&file).exists() { continue }
            let speaker = Speaker::read(&file).unwrap();
            let mut pose = Curves { glottis: vec![vec![0.; 1150]; j + 3], tract: vec![] };
            pose.glottis[PRESSURE].fill(6000.);
            pose.glottis[j + 1].fill(800.);
            pose.glottis[j + 2].fill(500.);
            motion.lay(&mut pose, 0., &speaker.tract, &speaker.glottis, [(0., 1.), (-20000., 20000.)], (None, Default::default())).unwrap();
            let snapshot = |i: usize| [PRESSURE, j, j + 1, j + 2].map(|k| pose.glottis[k][i]);
            for (i, expected) in [
                (0, [6000., 0., 800., 500.]),
                (180, [0., -8500., 0., 10000.]),
                (350, [0., -3000., 0., 10000.]),
                (625, [6000., 0., 800., 500.]),
                (820, [6000., -850., 800., 1500.])
            ] {
                println!("{body} frame {i} effort {:.4?} net {:.4}", snapshot(i), pose.pressure_dpa(i));
                for (x, y) in snapshot(i).iter().zip(expected) { assert!((x - y).abs() < 1e-3); }
            }
            assert!((pose.pressure_dpa(180) + 10000.).abs() < 1e-3);
            assert!((pose.pressure_dpa(820) - pose.pressure_dpa(0) + 1000.).abs() < 1e-3);
        }
    }

    #[test]
    fn stiffness_uses_the_actual_phrase_for_an_untuned_ventricular_pair() {
        use crate::v24::{glottis::NUM_CONTROL_PARAMS, synth::STIFFNESS_AT};
        let mut motion = Motion::default();
        motion.add(r#"[
            {"control":"aryepiglottic_upper_stiffness_ratio","from_s":0.1,"until_s":0.5,"by":1},
            {"control":"ventricular_lower_stiffness_ratio","from_s":0.1,"until_s":0.5,"to":0.5}
        ]"#).unwrap();
        let args = super::super::Gestures::read(&["technique=kargyraa:1,aryepiglottic:80:1".into()]).unwrap();
        let mut pose = Curves { glottis: vec![vec![0.; 420]; NUM_CONTROL_PARAMS], tract: Vec::new() };
        pose.glottis[FREQUENCY].fill(220.);
        pose.glottis[PRESSURE][100] = 7000.;
        pose.glottis[FREQUENCY][100] = 180.;
        motion.springs(&mut pose, 0., &args.inlets()).unwrap();
        let gains = |i: usize| pose.glottis[STIFFNESS_AT..].iter().map(|r| r[i].exp()).collect::<Vec<_>>();
        assert_eq!(gains(0), vec![1.; 4]);
        for (i, expected) in [(150, [0.5, 1., 1., 2.]), (380, [1.; 4])] {
            let actual = gains(i);
            println!("site stiffness at {i} {actual:.6?}");
            for (a, b) in actual.iter().zip(expected) { assert!((a - b).abs() < 1e-6); }
        }
        let mut invalid = Motion::default();
        assert!(invalid.add(r#"[{"control":"ventricular_lower_stiffness_ratio","from_s":0.1,"until_s":0.5,"by":-1}]"#).is_err());
        let mut fast = Motion::default();
        fast.add(r#"[{"control":"ventricular_lower_stiffness_ratio","from_s":0.1,"until_s":0.5,"to":90000}]"#).unwrap();
        assert!(fast.springs(&mut pose, 0., &args.inlets()).is_err());
    }

    #[test]
    fn inlet_loads_can_oppose_the_throat_and_leave_the_rest_unchanged() {
        use crate::{blend, v24::{passive::wall_strength, speaker::Speaker, tract::NUM_ASKED}};
        use musebots_registry::units::DPA_PER_CM_H2O;
        let voices = blend::Voices::read(&blend::voices_file()).unwrap();
        let mut motion = Motion::default();
        motion.add(r#"[
            {"control":"aryepiglottic_upper_cm_h2o","from_s":0.1,"until_s":0.5,"to":-1},
            {"control":"ventricular_lower_cm_h2o","from_s":0.1,"until_s":0.5,"by":1},
            {"control":"throat_cm_h2o","from_s":0,"until_s":0.9,"to":2},
            {"control":"aryepiglottic_lower_cm_h2o","from_s":0.1,"until_s":0.5,"to":0}
        ]"#).unwrap();
        for (body, group) in [("W02", "women"), ("M01", "men")] {
            let file = voices.file(&blend::synthesis_home(), body).unwrap();
            if !std::path::Path::new(&file).exists() { continue }
            let speaker = Speaker::read(&file).unwrap();
            let mut tract = speaker.tract;
            let shape = tract.shape("i").unwrap();
            let mut pose = Curves { tract: shape.map(|x| vec![x; 520]).into(), glottis: Vec::new() };
            pose.tract.resize_with(NUM_ASKED, || vec![0.; 520]);
            let strength = Some(wall_strength(group));
            motion.lay(&mut pose, 0., &tract, &speaker.glottis, [(0., 1.); 2], (strength, Default::default())).unwrap();
            let [rest, active, released] = [0, 180, 330].map(|i: usize| {
                tract.calculate(&pose.tract.iter().map(|lane| lane[i]).collect::<Vec<_>>());
                tract.tube()
            });
            assert_eq!(rest.area_cm2, active.area_cm2);
            assert_eq!(active.area_cm2, released.area_cm2);
            let loads = |s: &crate::v24::tract::TractTube| s.pressed_in_dpa[..6].iter().map(|x| x / DPA_PER_CM_H2O).collect::<Vec<_>>();
            println!("{body} active {:.6?} released {:.6?} cm H₂O", loads(&active), loads(&released));
            for (p, want) in loads(&active).iter().zip([2., 3., 2., 0., -1., 2.]) {
                assert!((p - want).abs() < 1e-4);
            }
            assert!(loads(&released).iter().all(|p| (p - 2.).abs() < 1e-4));
        }
    }

    #[test]
    fn independent_tissue_commands_preserve_the_surface() {
        use crate::{blend, v24::{passive::wall_strength, speaker::Speaker, tract::{NUM_ASKED, PRESSES}}};
        let voices = blend::Voices::read(&blend::voices_file()).unwrap();
        let mut timing = Motion::default();
        timing.add(r#"[{"control":"tongue_tension","from_s":0.1,"until_s":0.4,"to":1},{"control":"cheek_tension","from_s":0.7,"until_s":1,"to":1},{"control":"mouth_cm_h2o","from_s":1.3,"until_s":1.6,"to":0.5}]"#).unwrap();
        for (body, group) in [("W02", "women"), ("M01", "men")] {
            let file = voices.file(&blend::synthesis_home(), body).unwrap();
            if !std::path::Path::new(&file).exists() { continue }
            let speaker = Speaker::read(&file).unwrap();
            let mut tract = speaker.tract;
            let shape = tract.shape("a").unwrap();
            let mut pose = Curves { tract: shape.map(|x| vec![x; 720]).into(), glottis: Vec::new() };
            pose.tract.resize_with(NUM_ASKED, || vec![0.; 720]);
            let strength = Some(wall_strength(group));
            timing.lay(&mut pose, 0., &tract, &speaker.glottis, [(0., 1.); 2], (strength, Default::default())).unwrap();
            let frame = |i: usize| pose.tract.iter().map(|lane| lane[i]).collect::<Vec<_>>();
            let [rest, tongue, cheek, pushed] = [0, 120, 360, 600].map(|i| {
                tract.calculate(&frame(i));
                tract.tube()
            });
            let changed = |after: &crate::v24::tract::TractTube| {
                assert_eq!(rest.area_cm2, after.area_cm2);
                after.gives_more.iter().zip(rest.gives_more).filter(|(x, y)| (**x - *y).abs() > 1e-6).count()
            };
            let (t, c) = (changed(&tongue), changed(&cheek));
            println!("{body} stiffness changed in {t} tongue and {c} cheek sections");
            assert!(t > 0 && c > 0 && tongue.gives_more != cheek.gives_more);
            assert_eq!(changed(&pushed), 0);
            assert_eq!(rest.pressed_in_dpa, cheek.pressed_in_dpa);
            assert_ne!(pushed.pressed_in_dpa, rest.pressed_in_dpa);
            assert!(frame(600)[PRESSES + 1] > 0.49);
            let mut out = Motion::default();
            out.add(r#"[{"control":"mouth_cm_h2o","from_s":0,"until_s":0.3,"to":10000}]"#).unwrap();
            assert!(out.lay(&mut pose, 0., &tract, &speaker.glottis, [(0., 1.); 2], (strength, Default::default())).is_err());
        }
    }

    /** The prior cutting planes depend on lip-corner position even
    when all nineteen original parameters stayed still. */
    #[test]
    fn lip_clearance_is_local_to_the_asked_articulation() {
        use crate::{manner::Manner, measures::Segment, v24::tube::Articulator};
        let at = |t: f64| (t * CURVE_SAMPLING_RATE as f64).round() as usize;
        let s = |name, start| Segment::of(name, 0, start, start + 0.25);
        let sounds = [s("f", 0.10), s("tS", 0.35), s("u:", 0.60), s("m", 0.85)];
        let how = |args: &str| Manner::asked(&[format!("manner={args}")]).unwrap().unwrap();
        let mut tested = 0;
        let mut adhering = false;
        for body in ["W02", "M01"] {
            let Some(speaker) = crate::parting::tests::speaker(body) else { continue };
            let mut tract = speaker.tract;
            tract.mended = true;
            crate::hisses::own_anatomy(&mut tract);
            let mut shape = tract.shape("u").unwrap();
            shape[LD] = 0.;
            tested += 1;
            let base = Curves { tract: shape.map(|v| vec![v; at(1.3)]).into(), glottis: vec![] };
            let change = |m| {
                let mut posed = base.clone();
                Motion::clear_lips(&mut posed, &tract, &sounds, &m).unwrap();
                assert_eq!(posed.tract[LP], base.tract[LP]);
                [0.22, 0.47, 0.72, 0.97].map(|t| posed.tract[LD][at(t)])
            };
            assert_eq!(change(Manner::default()), [0.; 4]);
            let [f, sh, u, nasal] = change(how("hiss_clearance:1"));
            let vowel = change(how("vowel_clearance:1"));
            let half = change(how("hiss_clearance:0.5,vowel_clearance:0.5"));
            assert!(f == 0. && sh > 0. && u < 0.001 && nasal < 0.001, "{body} {f} {sh} {u} {nasal}");
            assert!(vowel[0] == 0. && vowel[1] == 0. && vowel[2] > 0. && vowel[3] < 0.001);
            assert!((half[1] * 2. - sh).abs() < 1e-8 && (half[2] * 2. - vowel[2] - u).abs() < 1e-8);
            let free = crate::made::lips_let_off(&mut tract, shape, crate::inventory::inventory().made.open_cm2, false);
            adhering |= sh > free[LD] + 0.001;
            shape[LD] = sh;
            tract.calculate(&shape);
            let tube = tract.tube();
            let lips = tube.area_cm2.iter().zip(tube.articulator).zip(tube.clings_cm2)
                .filter_map(|((&a, part), clings)| (part == Articulator::LowerLip).then_some(a - clings))
                .fold(f64::INFINITY, f64::min);
            eprintln!("{body} requested {sh:.5} cm at the lips against {:.5} cm free, aperture after contact {lips:.5} cm²", free[LD]);
            assert!(lips.is_finite() && lips >= crate::inventory::inventory().made.open_cm2 - 0.001);
        }
        if tested == 2 { assert!(adhering); }
    }

    #[test]
    fn epiglottis_and_posterior_rim_move_independently() {
        use crate::{blend, v24::{speaker::Speaker, tract::{LOWER_COVER, NUM_LOWER_COVER_POINTS, UPPER_COVER}}};
        let voices = blend::Voices::read(&blend::voices_file()).unwrap();
        let mut motion = Motion::default();
        motion.add(r#"[
            {"control":"epiglottis_tilt_deg","from_s":0.1,"until_s":0.4,"by":90},
            {"control":"arytenoid_forward_cm","from_s":0.7,"until_s":1.0,"to":0.1}
        ]"#).unwrap();
        for body in ["W02", "M01"] {
            let file = voices.file(&blend::synthesis_home(), body).unwrap();
            if !std::path::Path::new(&file).exists() { continue }
            let speaker = Speaker::read(&file).unwrap();
            let mut tract = speaker.tract;
            let mut tilted = false;
            for vowel in ["a", "i"] {
                let shape = tract.shape(vowel).unwrap();
                let mut pose = Curves { tract: shape.map(|x| vec![x; 480]).into(), glottis: Vec::new() };
                motion.lay(&mut pose, 0., &tract, &speaker.glottis, [(0., 1.); 2], (None, Default::default())).unwrap();
                let [rest, tilt, forward] = [0, 120, 360].map(|i: usize| pose.tract.iter().map(|lane| lane[i]).collect::<Vec<_>>());
                let front = |t: &VocalTract| t.surface[LOWER_COVER].get(1, NUM_LOWER_COVER_POINTS - 1).x;
                tract.calculate(&shape);
                let before = tract.tube();
                let initial = tract.inlet_landmarks();
                let anchor = front(&tract);
                tract.calculate(&rest);
                assert!(before == tract.tube());
                let mut cold = tract.clone();
                for (j, frame) in [&tilt, &forward].into_iter().enumerate() {
                    tract.calculate(frame);
                    let [angle, depth, span] = tract.inlet_landmarks();
                    let changed = tract.tube();
                    let area = before.area_cm2.iter().zip(changed.area_cm2).map(|(a, b)| (a - b).abs()).fold(0., f64::max);
                    println!("{body} inlet {j} [{vowel}] {initial:.6?} to {angle:.5} deg {depth:.7} cm {span:.6} cm, largest area change {area:.7} cm²");
                    if j == 0 {
                        if initial[0] < 135. - 1e-6 {
                            assert!(angle > initial[0] && depth >= 0. && depth < initial[1] && area > 0.);
                            tilted = true;
                        } else {
                            assert_eq!(tract.inlet_landmarks(), initial);
                            assert_eq!(area, 0.);
                        }
                        assert!((span - initial[2]).abs() < 1e-9);
                    } else {
                        assert!(area > 0.);
                        let commanded = frame[crate::v24::tract::ADITUS + 1];
                        assert!(commanded > 0.09 && (initial[2] - span - commanded).abs() < 1e-12);
                        assert!((angle - initial[0]).abs() < 1e-6);
                    }
                    assert_eq!(anchor, front(&tract));
                    let delta = tract.surface[UPPER_COVER].get(1, 0) - tract.surface[LOWER_COVER].get(1, 0);
                    assert!(delta.x.abs() < 1e-8 && delta.y.abs() < 1e-8 && delta.z.abs() < 1e-8);
                    assert!(changed.area_cm2.iter().all(|v| v.is_finite()));
                }
                tract.calculate(&tilt);
                tract.calculate_after(&tract.surface_pose(), &forward);
                cold.calculate_after(&tilt, &forward);
                assert!(tract.tube() == cold.tube(), "{body} cold geometry");
            }
            assert!(tilted, "{body} no room for epiglottis motion");
        }
    }

    #[test]
    fn upper_and_lower_lip_fronts_move_independently() {
        use crate::{blend, v24::{speaker::Speaker, tract::{NUM_INNER_LIP_POINTS, NUM_LIP_RIBS, UPPER_LIP, LOWER_LIP}}};
        let voices = blend::Voices::read(&blend::voices_file()).unwrap();
        let mut timing = Motion::default();
        timing.add(r#"[
            {"control":"upper_lip_up_cm","from_s":0.1,"until_s":0.4,"to":0.15},
            {"control":"upper_lip_forward_cm","from_s":0.1,"until_s":0.4,"to":0.1},
            {"control":"lower_lip_up_cm","from_s":0.7,"until_s":1.0,"to":0.1},
            {"control":"lower_lip_forward_cm","from_s":0.7,"until_s":1.0,"to":0.2}
        ]"#).unwrap();
        let lips = |t: &VocalTract| [UPPER_LIP, LOWER_LIP].map(|lip| {
            let p = t.surface[lip].get(NUM_LIP_RIBS - 1, NUM_INNER_LIP_POINTS - 1);
            [p.x, p.y]
        });
        for body in ["W02", "M01"] {
            let file = voices.file(&blend::synthesis_home(), body).unwrap();
            if !std::path::Path::new(&file).exists() { continue }
            let speaker = Speaker::read(&file).unwrap();
            let mut tract = speaker.tract;
            let shape = tract.shape("a").unwrap();
            let mut pose = Curves { tract: shape.map(|x| vec![x; 480]).into(), glottis: Vec::new() };
            timing.lay(&mut pose, 0., &tract, &speaker.glottis, [(0., 1.); 2], (None, Default::default())).unwrap();
            let [rest, upper, lower] = [0, 120, 360].map(|i: usize| pose.tract.iter().map(|lane| lane[i]).collect::<Vec<_>>());
            tract.calculate(&shape);
            let before = tract.tube();
            let neutral = lips(&tract);
            tract.calculate(&rest);
            assert!(before == tract.tube());
            let mut cold = tract.clone();
            for (j, frame) in [&upper, &lower].into_iter().enumerate() {
                tract.calculate(frame);
                let moved = lips(&tract);
                println!("{body} lip {j} front x,y cm {neutral:.4?} to {moved:.4?}");
                assert!((0..2).all(|k| (neutral[1 - j][k] - moved[1 - j][k]).abs() < 1e-7 && moved[j][k] - neutral[j][k] > 0.09));
                let after = tract.tube();
                assert!(before.area_cm2 != after.area_cm2 && after.area_cm2.iter().all(|x| x.is_finite()));
            }
            tract.calculate(&upper);
            tract.calculate_after(&tract.surface_pose(), &lower);
            cold.calculate_after(&upper, &lower);
            assert!(tract.tube() == cold.tube(), "{body} cold geometry");
        }
    }

    #[test]
    fn corner_excursions_are_separate_from_aperture() {
        use crate::{blend, v24::{speaker::Speaker, tract::{CORNER_OUT, CORNER_UP, NUM_INNER_LIP_POINTS, NUM_LIP_RIBS, UPPER_LIP, LOWER_LIP}}};
        let voices = blend::Voices::read(&blend::voices_file()).unwrap();
        for body in ["W02", "M01"] {
            let file = voices.file(&blend::synthesis_home(), body).unwrap();
            if !std::path::Path::new(&file).exists() { continue }
            let speaker = Speaker::read(&file).unwrap();
            let mut tract = speaker.tract;
            let mut timing = Motion::default();
            timing.add(r#"[{"control":"corner_out_cm","from_s":0.1,"until_s":0.4,"to":0.38},{"control":"corner_up_cm","from_s":0.7,"until_s":1.0,"to":0.43}]"#).unwrap();
            for vowel in ["a", "u"] {
                let shape = tract.shape(vowel).unwrap();
                let mut pose = Curves { tract: shape.map(|x| vec![x; 480]).into(), glottis: Vec::new() };
                timing.lay(&mut pose, 0., &tract, &speaker.glottis, [(0., 1.); 2], (None, Default::default())).unwrap();
                let frame = |i: usize| pose.tract.iter().map(|lane| lane[i]).collect::<Vec<_>>();
                let [rest, lateral, raised] = [0, 120, 360].map(frame);
                let lips = |tract: &VocalTract| [UPPER_LIP, LOWER_LIP].map(|lip| tract.surface[lip].get(NUM_LIP_RIBS - 1, NUM_INNER_LIP_POINTS).y);
                tract.calculate(&shape);
                let before = tract.tube();
                let gap = lips(&tract);
                tract.calculate(&rest);
                assert!(before == tract.tube());
                assert_eq!(lateral[CORNER_UP], 0.);
                assert!(lateral[CORNER_OUT] > 0.37 && raised[CORNER_UP] > 0.42);
                let mut cold = tract.clone();
                let mut differences = Vec::new();
                for asked in [&lateral, &raised] {
                    tract.calculate(asked);
                    assert_eq!(gap, lips(&tract));
                    let after = tract.tube();
                    let change = after.area_cm2.iter().zip(before.area_cm2).map(|(x, y)| (x - y).abs()).fold(0., f64::max);
                    assert!(change > 0. && after.area_cm2.iter().all(|x| x.is_finite()));
                    differences.push(change);
                }
                tract.calculate(&lateral);
                tract.calculate_after(&tract.surface_pose(), &raised);
                cold.calculate_after(&lateral, &raised);
                assert!(tract.tube() == cold.tube(), "{body} {vowel} cold geometry");
                println!("{body} {vowel} lip heights {gap:.4?} cm, max section change outward and up {differences:.5?} cm²");
            }
        }
    }

    /** A tongue is alike on its two sides until it is asked otherwise. With one side let down and the other up, the passage beside it
    is on the one; the same asked of the other side, or of a tongue bent to the other side, is the same mouth in a mirror, as nearly as
    the samples across the mouth tell: a wall's sample is read a whole one nearer the middle on
    the right than on the left, which may take the tongue's edge to the next, so that each of its two edges may be two off. */
    #[test]
    fn a_tongue_goes_to_either_side() {
        use crate::{blend, v24::{speaker::Speaker, tract::{NUM_TONGUE_POINTS, NUM_TONGUE_RIBS, PROFILE_SAMPLE_LENGTH, TONGUE}}};
        let voices = blend::Voices::read(&blend::voices_file()).unwrap();
        for body in ["W02", "M01", "JD2"] {
            let file = voices.file(&blend::synthesis_home(), body).unwrap();
            if !std::path::Path::new(&file).exists() { continue }
            let speaker = Speaker::read(&file).unwrap();
            let mut tract = speaker.tract;
            for (name, share) in [("a", 0.3), ("tt-alveolar-lateral(a)", 1.0)] {
                let shape = tract.shape(name).unwrap();
                tract.calculate(&shape);
                let (before, reach) = (tract.tube(), tract.aside_travel_cm());
                assert!(reach > 0., "{body}: no room to a side");
                let sides = |k: usize| 0.5 * share * (tract.param[k].max - tract.param[k].min);
                for (control, by) in [("front_sides_apart", sides(TS3)), ("middle_sides_apart", sides(TS2)), ("tongue_aside_cm", 0.6 * reach)] {
                    let mut timing = Motion::default();
                    let ask = |from: f64, by: f64| format!(r#"{{"control":"{control}","from_s":{from},"until_s":{},"to":{by}}}"#, from + 0.3);
                    timing.add(&format!("[{},{}]", ask(0.1, by), ask(0.7, -by))).unwrap();
                    let mut pose = Curves { tract: shape.map(|x| vec![x; 480]).into(), glottis: Vec::new() };
                    timing.lay(&mut pose, 0., &tract, &speaker.glottis, [(0., 1.); 2], (None, Default::default())).unwrap();
                    let [rest, one, other] = [0, 120, 360].map(|i: usize| pose.tract.iter().map(|lane| lane[i]).collect::<Vec<_>>());
                    tract.calculate(&rest);
                    assert!(before == tract.tube(), "{body} {name}: unasked, {control} moves it");
                    let mut cold = tract.clone();
                    let mut laid = |asked: &[f64]| {
                        tract.calculate(asked);
                        let edges = |k: usize| (0..NUM_TONGUE_RIBS).map(|rib| tract.surface[TONGUE].get(rib, k).z).collect::<Vec<_>>();
                        (tract.tube(), [edges(0), edges(NUM_TONGUE_POINTS - 1)])
                    };
                    let ((left, [a, b]), (right, [c, d])) = (laid(&one), laid(&other));
                    let apart = |x: &[f64], y: &[f64]| x.iter().zip(y).map(|(x, y)| (x - y).abs()).fold(0., f64::max);
                    let (moved, mirror) = (apart(&left.area_cm2, &before.area_cm2), apart(&left.area_cm2, &right.area_cm2));
                    let mirrored = |x: &[f64]| x.iter().map(|z| -z).collect::<Vec<_>>();
                    let edges = apart(&a, &mirrored(&d)).max(apart(&b, &mirrored(&c)));
                    let two_samples = 2. * PROFILE_SAMPLE_LENGTH;
                    let off_at_most = 2. * two_samples * before.area_cm2.iter().copied().fold(0., f64::max).sqrt();
                    let least = |t: &crate::v24::tract::TractTube| t.area_cm2[crate::v24::tract::NUM_PHARYNX_SECTIONS..].iter().copied().fold(f64::MAX, f64::min);
                    println!("{body} {name} {control} {by:.2}: narrowest {:.3} to {:.3} cm2, areas moved by {moved:.3} cm2, its mirror's off by {mirror:.4} of {off_at_most:.4}, its edges by {edges:.4} cm", least(&before), least(&left));
                    assert!(left.area_cm2.iter().all(|x| x.is_finite()) && moved > 0., "{body} {name} {control} moves nothing");
                    assert!(edges <= two_samples && mirror <= off_at_most, "{body} {name} {control}: no mirror");
                    tract.calculate(&one);
                    tract.calculate_after(&tract.surface_pose(), &other);
                    cold.calculate_after(&one, &other);
                    assert!(tract.tube() == cold.tube(), "{body} {name} {control}: cold geometry");
                }
            }
        }
    }

    /** The hyoid still carries the root under explicit control. At rest
    the air column must be identical, even with a blended rule. */
    #[test]
    fn independent_root_gestures_preserve_coupling_and_contact() {
        use crate::{blend, v24::speaker::Speaker};
        let voices = blend::Voices::read(&blend::voices_file()).unwrap();
        for body in ["W02", "M01"] {
            let file = voices.file(&blend::synthesis_home(), body).unwrap();
            if !std::path::Path::new(&file).exists() { continue }
            let speaker = Speaker::read(&file).unwrap();
            let mut tract = speaker.tract;
            let shape = tract.shape("a").unwrap();
            for rule in [0., 0.5, 1.] {
                tract.anatomy.tongue_root_rule = rule;
                let mut timing = Motion::default();
                timing.add(r#"[{"control":"TRX","from_s":0.1,"until_s":0.4,"by":0.15}]"#).unwrap();
                let mut pose = Curves { tract: shape.map(|x| vec![x; 200]).into(), glottis: Vec::new() };
                timing.lay(&mut pose, 0., &tract, &speaker.glottis, [(0., 1.); 2], (None, Default::default())).unwrap();
                let mut manual = timing.sounding(&tract).into_owned();
                tract.calculate(&shape);
                let frame = |i: usize| -> [f64; NUM_PARAMS] { std::array::from_fn(|k| pose.tract[k][i]) };
                manual.calculate(&frame(0));
                assert_eq!(manual.tube().area_cm2, tract.tube().area_cm2, "{body} at {rule}");
                assert_eq!(frame(0)[TRY], frame(120)[TRY]);
                assert!(frame(120)[TRX] > frame(0)[TRX]);
                manual.calculate_after(&frame(0), &frame(120));
                let moved = manual.tube().area_cm2;
                assert_ne!(moved, tract.tube().area_cm2, "{body} at {rule}");
                let (initial, after) = (frame(0)[TRX], manual.param[TRX].x);
                let mut opposite = frame(0);
                opposite[TRX] -= 0.15;
                manual.calculate(&opposite);
                let other = manual.tube().area_cm2;
                println!("{body} auto {rule}, requested {initial:.4}, other and forward reached {:.4} and {after:.4}", manual.param[TRX].x);
                assert_ne!(moved, other, "{body} at {rule}");
            }
        }
    }

    #[test]
    fn motion_keeps_the_underlying_movement_and_joins_adjacent_holds() {
        let mut timing = Motion::default();
        let a = r#"[{"control":"LD","from_s":1.2,"until_s":1.5,"by":0.1},
            {"control":"LD","from_s":1.5,"until_s":1.7,"by":0.1}]"#;
        timing.add(a).unwrap();
        let mut curved: Vec<_> = (0..400).map(|i| (i as f64 / 400.).powi(2)).collect();
        let base = curved.clone();
        apply(&mut curved, 1., &timing.0[0].1, 0., 1., None).unwrap();
        assert_eq!(base[..81], curved[..81]);
        assert!(curved[81] > base[81] && curved[81] < base[81] + 0.0001);
        for i in 180..280 { assert!((curved[i] - base[i] - 0.1).abs() < 1e-6); }
        assert!((curved[399] - base[399]).abs() < 1e-6);
        assert!(timing.add(a).is_err());
        for wrong in [
            r#"{"control":"LD","from_s":0,"until_s":1,"by":1,"to":0}"#,
            r#"{"control":"unknown","from_s":0,"until_s":1,"to":0}"#,
            r#"{"control":"upper_cm","from_s":0,"until_s":1,"by":0.02,"tau_s":0.001}"#,
            r#"{"control":"LD","from_s":1,"until_s":1,"by":1}"#,
        ] {
            assert!(Motion::default().add(&format!("[{wrong}]")).is_err());
        }
    }
}
