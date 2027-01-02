//! Opt-in experiments for VocalWind's offline reader. See research/VOICE_TECHNIQUES_HANDOFF.md.
#[cfg_attr(not(feature = "espeak"), allow(dead_code))]
mod laughter;
mod motion;
pub use motion::Motion;
pub use laughter::{runs as laugh_runs, Laugh, LaughCall, RecordedCall, RecordedLaugh};
use crate::v24::{
    gestural::CURVE_SAMPLING_RATE,
    tract::{VocalTract, NUM_PARAMS, VO, VS},
    constants::{ARYEPIGLOTTIC_DAMPING_RATIO, ARYEPIGLOTTIC_LENGTH_CM, ARYEPIGLOTTIC_THICKNESS_CM, ICMC_VENTRICULAR_AREA_CM2, ICMC_VENTRICULAR_LENGTH_CM, VENTRICULAR_LENGTH_CM, VENTRICULAR_NARROW_CM, VENTRICULAR_REFERENCE_HZ},
    tube::MIN_AREA_CM2,
};
use crate::{carry, vowel_space};
#[cfg(feature = "espeak")]
use crate::{
    measures::Segment,
    segments::is_nucleus,
    ssml::Settings,
    v24::{
        gestural::Curves,
        glottis::{Glottis2025, FREQUENCY},
    },
};
use musebots_registry::arithmetic::{HALF, PAIR, QUARTER, TRIPLE};

/// The response to a finite command, in time constants since each edge.
#[cfg(feature = "espeak")]
fn pulse(since_start: f64, since_end: f64) -> f64 {
    let reach = |x: f64| crate::parting::approached(x.min(f64::MAX.ln()));
    (reach(since_start) - reach(since_end)).clamp(0., 1.)
}

#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub enum Technique {
    #[default]
    Ordinary,
    Inhale,
    Laugh {
        hz: f64,
        depth: f64,
    },
    Creak {
        hz: f64,
    },
    Metal {
        hz: f64,
        depth: f64,
    },
    Aryepiglottic {
        hz: f64,
        depth: f64,
    },
    PressedScream {
        effort: f64,
    },
    Kargyraa {
        depth: f64,
    },
    Overtone {
        harmonic: usize,
    },
}

/** Two published mechanical assumptions for the ventricular slit.
The reported material constants are hypotheses for comparison. */
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub enum VentricularModel {
    #[default]
    TitzeMaxfield,
    Icmc2002,
}

impl VentricularModel {
    pub(crate) fn length_cm(self) -> f64 {
        match self {
            Self::TitzeMaxfield => VENTRICULAR_LENGTH_CM,
            Self::Icmc2002 => ICMC_VENTRICULAR_LENGTH_CM,
        }
    }

    fn area(self, width: f64) -> f64 {
        match self {
            Self::TitzeMaxfield => QUARTER * crate::v24::constants::PI * VENTRICULAR_LENGTH_CM * width,
            Self::Icmc2002 => ICMC_VENTRICULAR_LENGTH_CM * width,
        }
    }

    fn width(self) -> f64 {
        match self {
            Self::TitzeMaxfield => VENTRICULAR_NARROW_CM,
            Self::Icmc2002 => ICMC_VENTRICULAR_AREA_CM2 / ICMC_VENTRICULAR_LENGTH_CM,
        }
    }
}

/** The two margins of a slit occupy adjacent sections below the
fossa. A level is a physical location, irrespective of the order in
which the user supplied the gestures. */
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum FoldSite {
    Ventricular,
    Aryepiglottic,
}

impl FoldSite {
    pub const BOTH: [Self; PAIR] = [Self::Ventricular, Self::Aryepiglottic];

    pub fn name(self) -> &'static str {
        match self {
            Self::Ventricular => "ventricular",
            Self::Aryepiglottic => "aryepiglottic",
        }
    }

    pub(crate) const fn first(self) -> usize {
        crate::v24::tube::FIRST_PHARYNX_SECTION + 1 + self as usize * PAIR
    }

    pub fn at(self) -> usize {
        crate::v24::synth::INLET_AT + self as usize * TRIPLE
    }
}

#[derive(Clone, Copy, Debug)]
pub(crate) enum FoldModel {
    Ventricular(VentricularModel),
    Aryepiglottic { thickness: f64, damping: f64 },
}

impl FoldModel {
    pub(crate) fn site(self) -> FoldSite {
        match self {
            Self::Ventricular(_) => FoldSite::Ventricular,
            Self::Aryepiglottic { .. } => FoldSite::Aryepiglottic,
        }
    }

    pub(crate) fn length_cm(self) -> f64 {
        match self {
            Self::Ventricular(m) => m.length_cm(),
            Self::Aryepiglottic { .. } => ARYEPIGLOTTIC_LENGTH_CM,
        }
    }

    fn area(self, width: f64) -> f64 {
        match self {
            Self::Ventricular(m) => m.area(width),
            Self::Aryepiglottic { .. } => ARYEPIGLOTTIC_LENGTH_CM * width,
        }
    }
}

/** Small-strain mucosa at one fixed measurement
frequency. The optional strain limit tests a diminishing elastic
response after large excursions. It is not an injury threshold. */
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct VentricularLayer {
    pub hz: f64,
    pub fraction: f64,
    pub limit: Option<f64>,
}

/** A layer with negligible inertia between air and the moving
bulk. Set the normal modulus and viscosity independently, or use
the free-sided incompressible estimate from the local shear law. */
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct InletCover {
    pub thickness_cm: f64,
    pub normal_cgs: Option<[f64; PAIR]>,
}

impl InletCover {
    fn read(spec: &str, key: &str, shear: Option<VentricularLayer>) -> Result<Self, String> {
        use musebots_registry::units::{DPA_PER_KPA, PA_PER_KPA};
        let mut fields = spec.split(':');
        let thickness_cm = length(fields.next().unwrap_or_default(), key)?;
        let normal_cgs = match (fields.next(), fields.next(), fields.next()) {
            (None, None, None) if shear.is_some_and(|s| s.fraction > 0.) => None,
            (Some(k), Some(d), None) => {
                let cgs = |s: &str, scale| s.parse::<f64>().ok().map(|v| v * scale)
                    .filter(|x: &f64| x.is_finite() && *x > f64::EPSILON)
                    .ok_or_else(|| format!("{key} expects positive thickness (cm), modulus (kPa) and viscosity (Pa s)"));
                Some([cgs(k, DPA_PER_KPA)?, cgs(d, DPA_PER_KPA / PA_PER_KPA)?])
            }
            _ => return Err(format!("{key} needs cm:kPa:Pa·s, or cm alone with a shear law")),
        };
        Ok(Self { thickness_cm, normal_cgs })
    }
}

/** The requested movements of one body, in the order supplied. */
#[derive(Clone, Debug, Default)]
pub struct Gestures {
    pub techniques: Vec<Technique>,
    pub laugh: Laugh,
    pub motion: Motion,
    pub ventricular_gap_cm: Option<f64>,
    pub ventricular_upper_gap_cm: Option<f64>,
    pub ventricular_adduction: Option<f64>,
    pub ventricular_span_cm: Option<f64>,
    pub ventricle_fraction: Option<f64>,
    pub ventricular_model: VentricularModel,
    pub ventricular_shear: Option<VentricularLayer>,
    pub covers: [Option<InletCover>; PAIR],
    pub aryepiglottic_gap_cm: Option<[f64; PAIR]>,
    pub aryepiglottic_adduction: Option<f64>,
    pub aryepiglottic_thickness_cm: Option<f64>,
    pub aryepiglottic_damping: Option<f64>,
    pub aryepiglottic_shear_limit: Option<f64>,
}

impl Gestures {
    pub fn read(args: &[String]) -> Result<Self, String> {
        let mut set = Self::default();
        let mut settings = None;
        for arg in args {
            if let Some(text) = arg.strip_prefix("motion=") {
                set.motion.add(text)?;
            }
            if let Some(text) = arg.strip_prefix("laugh=") {
                settings = Some(Laugh::read(text)?);
            }
            if let Some(text) = arg.strip_prefix("technique=") {
                for part in text.split(',') {
                    let t = Technique::read(Some(part))?;
                    if t == Technique::Ordinary { continue }
                    if set.techniques.iter().any(|other| std::mem::discriminant(other) == std::mem::discriminant(&t)
                            || other.inlet().is_some() && t.inlet().is_some()) {
                        return Err(format!("two gestures for the same control at {part}"));
                    }
                    set.techniques.push(t);
                }
            }
        }
        if let Some(control) = settings {
            if !set.techniques.iter().any(|t| matches!(t, Technique::Laugh { .. })) {
                return Err("laugh controls need a laugh technique".into());
            }
            set.laugh = control;
        }
        if let Some(text) = crate::v24::voice::asked(args, "ventricular-model") {
            if set.inlet().is_none() { return Err("ventricular-model needs ventricular tissue".into()) }
            set.ventricular_model = match text {
                "titze" => VentricularModel::TitzeMaxfield,
                "icmc2002" => VentricularModel::Icmc2002,
                _ => return Err("ventricular-model needs titze or icmc2002".into()),
            };
        }
        if let Some(text) = crate::v24::voice::asked(args, "ventricular-shear") {
            use crate::v24::constants::{VENTRICULAR_SHEAR_LOW_HZ, VENTRICULAR_SHEAR_HIGH_HZ};
            if set.inlet().is_none() { return Err("ventricular-shear needs ventricular tissue".into()) }
            let (frequency, fraction) = text.split_once(':').ok_or("ventricular-shear needs Hz:fraction")?;
            let hz = frequency.parse::<f64>().ok().filter(|x| (VENTRICULAR_SHEAR_LOW_HZ..=VENTRICULAR_SHEAR_HIGH_HZ).contains(x))
                .ok_or_else(|| format!("ventricular-shear frequency outside {VENTRICULAR_SHEAR_LOW_HZ} to {VENTRICULAR_SHEAR_HIGH_HZ} Hz"))?;
            set.ventricular_shear = Some(VentricularLayer { hz, fraction: share(fraction)?, limit: None });
        }
        if let Some(text) = crate::v24::voice::asked(args, "ventricular-shear-limit") {
            let layer = set.ventricular_shear.as_mut().filter(|x| x.fraction > 0.)
                .ok_or("ventricular-shear-limit needs a nonzero ventricular-shear fraction")?;
            layer.limit = Some(shear_limit(text, FoldSite::Ventricular)?);
        }
        if let Some(text) = crate::v24::voice::asked(args, "ventricular-gap") {
            if set.inlet().is_none() {
                return Err("ventricular-gap requires ventricular adduction".into());
            }
            let [lower, upper] = widths(text, set.ventricular_model.length_cm(), FoldSite::Ventricular)?;
            set.ventricular_gap_cm = Some(lower);
            set.ventricular_upper_gap_cm = text.contains(':').then_some(upper);
        }
        if let Some(text) = crate::v24::voice::asked(args, "ventricular-adduction") {
            if set.inlet().is_none() { return Err("ventricular-adduction needs ventricular tissue".into()) }
            set.ventricular_adduction = Some(share(text)?);
        }
        if let Some(text) = crate::v24::voice::asked(args, "ventricle-fraction") {
            if set.inlet().is_none() { return Err("ventricle-fraction needs ventricular tissue".into()) }
            let fraction = share(text)?;
            if fraction <= f64::EPSILON || 1. - fraction <= f64::EPSILON {
                return Err("ventricle-fraction must leave length on both sides".into());
            }
            set.ventricle_fraction = Some(fraction);
        }
        if let Some(text) = crate::v24::voice::asked(args, "ventricular-span") {
            if set.inlet().is_none() { return Err("ventricular-span needs ventricular tissue".into()) }
            set.ventricular_span_cm = Some(length(text, "ventricular-span")?);
        }
        let upper = FoldSite::Aryepiglottic;
        let needed = |key: &str| -> Result<Option<&str>, String> {
            let value = crate::v24::voice::asked(args, key);
            if value.is_some() && set.aryepiglottic().is_none() {
                return Err(format!("{key} needs aryepiglottic tissue"));
            }
            Ok(value)
        };
        let gap = needed("aryepiglottic-gap")?.map(|s| widths(s, ARYEPIGLOTTIC_LENGTH_CM, upper)).transpose()?;
        let amount = needed("aryepiglottic-adduction")?.map(share).transpose()?;
        let thickness = needed("aryepiglottic-thickness")?.map(|s| length(s, "aryepiglottic-thickness")).transpose()?;
        let damping = needed("aryepiglottic-damping")?.map(|s| {
            s.parse::<f64>().ok().filter(|v| v.is_finite() && *v >= 0.).ok_or("aryepiglottic-damping needs a nonnegative ratio")
        }).transpose()?;
        let limit = needed("aryepiglottic-shear-limit")?.map(|s| shear_limit(s, upper)).transpose()?;
        set.aryepiglottic_gap_cm = gap;
        set.aryepiglottic_adduction = amount;
        set.aryepiglottic_thickness_cm = thickness;
        set.aryepiglottic_damping = damping;
        set.aryepiglottic_shear_limit = limit;
        for site in FoldSite::BOTH {
            let key = format!("{}-cover", site.name());
            if let Some(spec) = crate::v24::voice::asked(args, &key) {
                let inlet = set.at(site).ok_or_else(|| format!("{key} requires {} tissue", site.name()))?;
                set.covers[site as usize] = Some(InletCover::read(spec, &key, set.layer(inlet))?);
            }
            if set.motion.inlet(site) && set.at(site).is_none() {
                return Err(format!("{0} motion requires {0} tissue", site.name()));
            }
        }
        Ok(set)
    }

    /** Axial lengths before, within and after the ventricular folds in
    the first part of the pharynx, as used by the stationary network. */
    pub fn ventricular_lengths(&self, tract: &crate::v24::tract::TractTube) -> Option<[f64; TRIPLE]> {
        let inlet = self.inlet()?;
        let mut tube = crate::v24::tube::Tube::new();
        tube.set_from_tract(tract);
        inlet.lay(&mut tube);
        let s = &tube.section[Inlet::FIRST - 1..=Inlet::FIRST + PAIR];
        Some([s[0].length_cm, s[1].length_cm + s[PAIR].length_cm, s[TRIPLE].length_cm])
    }

    pub(crate) fn inhales(&self) -> bool {
        self.techniques.contains(&Technique::Inhale)
    }

    pub fn laughing(&self) -> bool {
        self.techniques.iter().any(|t| matches!(t, Technique::Laugh { depth, .. } if *depth > 0.))
    }

    /** Coordinate the thorax for active laughs and individual
    respiratory movements. Preserve a requested boundary model. */
    pub(crate) fn breathing<'a>(&self, requested: Option<&'a str>, coupled: bool) -> Option<&'a str> {
        match requested {
            Some("pressure") => None,
            None if coupled && (self.laughing() || self.motion.chest()) => Some("thorax"),
            other => other,
        }
    }

    pub(crate) fn focuses(&self) -> bool {
        self.techniques.iter().any(|t| matches!(t, Technique::Overtone { .. }))
    }

    pub(crate) fn inlet(&self) -> Option<Inlet> {
        let mut inlet = self.techniques.iter().find_map(|t| t.inlet())?;
        inlet.model = FoldModel::Ventricular(self.ventricular_model);
        inlet.span_cm = self.ventricular_span_cm;
        inlet.ventricle_fraction = self.ventricle_fraction;
        inlet.gap_cm = [self.ventricular_gap_cm.unwrap_or_else(|| self.ventricular_model.width()); PAIR];
        if let Some(cm) = self.ventricular_upper_gap_cm { inlet.gap_cm[1] = cm; }
        if let Some(a) = self.ventricular_adduction { inlet.adduction = a; }
        Some(inlet)
    }

    pub(crate) fn aryepiglottic(&self) -> Option<Inlet> {
        let (hz, depth) = self.techniques.iter().find_map(|t| match *t {
            Technique::Aryepiglottic { hz, depth } if depth > 0. => Some((hz, depth)),
            _ => None,
        })?;
        Some(Inlet {
            hz: Some(hz), depth,
            adduction: self.aryepiglottic_adduction.unwrap_or(depth),
            gap_cm: self.aryepiglottic_gap_cm.unwrap_or([0.; PAIR]),
            model: FoldModel::Aryepiglottic {
                thickness: self.aryepiglottic_thickness_cm.unwrap_or(ARYEPIGLOTTIC_THICKNESS_CM),
                damping: self.aryepiglottic_damping.unwrap_or(ARYEPIGLOTTIC_DAMPING_RATIO),
            },
            span_cm: None, ventricle_fraction: None,
        })
    }

    pub(crate) fn at(&self, site: FoldSite) -> Option<Inlet> {
        match site {
            FoldSite::Ventricular => self.inlet(),
            FoldSite::Aryepiglottic => self.aryepiglottic(),
        }
    }

    pub(crate) fn inlets(&self) -> [Option<Inlet>; PAIR] {
        FoldSite::BOTH.map(|site| self.at(site))
    }

    pub(crate) fn layer(&self, inlet: Inlet) -> Option<VentricularLayer> {
        match inlet.model.site() {
            FoldSite::Ventricular => self.ventricular_shear,
            FoldSite::Aryepiglottic => Some(VentricularLayer {
                hz: inlet.hz.expect("aryepiglottic reference"), fraction: 1., limit: self.aryepiglottic_shear_limit,
            }),
        }
    }

    #[cfg(feature = "espeak")]
    pub(crate) fn prepare(&self, settings: &mut Settings, masses: bool) -> Result<(), String> {
        for t in &self.techniques {
            t.prepare(settings, masses)?;
        }
        Ok(())
    }

    #[cfg(feature = "espeak")]
    pub(crate) fn lay(&self, curves: &mut Curves, level_hz: &[f64], modal: &[f64], glottis: &Glottis2025, tract: &mut VocalTract, sounds: &[Segment], switches: Option<&[String]>) -> Result<Vec<String>, String> {
        let mut warnings = Vec::new();
        for &t in &self.techniques {
            match t {
                Technique::Laugh { hz, depth } if depth > 0. => self.laugh.lay(curves, level_hz, modal, glottis, tract, sounds, hz, depth)?,
                Technique::Inhale => {
                    for p in &mut curves.glottis[crate::v24::glottis::PRESSURE] {
                        *p = -p.abs();
                    }
                }
                _ => warnings.extend(t.lay(curves, modal, tract, sounds, switches, self)?),
            }
        }
        Ok(warnings)
    }
}

fn length(text: &str, key: &str) -> Result<f64, String> {
    text.parse::<f64>().ok().filter(|&v| v.is_finite() && v > f64::EPSILON)
        .ok_or_else(|| format!("{key} needs a positive length in cm"))
}

fn widths(text: &str, length: f64, site: FoldSite) -> Result<[f64; PAIR], String> {
    let width = |s: &str| s.parse::<f64>().ok().filter(|v| (0.0..=length).contains(v))
        .ok_or_else(|| format!("{}-gap needs one or two full widths in cm between zero and the slit length", site.name()));
    let (a, b) = text.split_once(':').unwrap_or((text, text));
    Ok([width(a)?, width(b)?])
}

fn shear_limit(text: &str, site: FoldSite) -> Result<f64, String> {
    text.parse::<f64>().ok().filter(|&v| v.is_finite() && v > 0.)
        .ok_or_else(|| format!("{}-shear-limit needs a positive shear strain", site.name()))
}

fn share(s: &str) -> Result<f64, String> {
    s.parse::<f64>().ok().filter(|x| (0.0..=1.0).contains(x)).ok_or_else(|| format!("expected a share from zero to one, got {s}"))
}

impl Technique {
    pub fn read(value: Option<&str>) -> Result<Self, String> {
        let Some(value) = value else { return Ok(Self::Ordinary) };
        let positive =
            |s: &str| s.parse::<f64>().ok().filter(|x| x.is_finite() && *x > 0.).ok_or_else(|| format!("expected a positive frequency, got {s}"));
        Ok(match value.split(':').collect::<Vec<_>>().as_slice() {
            ["ordinary"] => Self::Ordinary,
            ["inhale"] => Self::Inhale,
            ["laugh"] => Self::Laugh { hz: laughter::recorded_hz(), depth: 1.0 },
            ["laugh", hz, depth] => {
                let hz = positive(hz)?;
                if hz >= HALF * CURVE_SAMPLING_RATE as f64 {
                    return Err("laughter exceeds the curve bandwidth".into());
                }
                Self::Laugh { hz, depth: share(depth)? }
            }
            ["creak", hz] => Self::Creak { hz: positive(hz)? },
            ["metal" | "ventricular", hz, depth] => {
                let hz = positive(hz)?;
                if !(VENTRICULAR_REFERENCE_HZ / hz).is_finite() || hz >= HALF * crate::v24::constants::AUDIO_SAMPLING_RATE_HZ as f64 {
                    return Err("ventricular motion exceeds the audio bandwidth".into());
                }
                Self::Metal { hz, depth: share(depth)? }
            }
            ["aryepiglottic", hz, depth] => {
                use crate::v24::constants::{VENTRICULAR_SHEAR_LOW_HZ, VENTRICULAR_SHEAR_HIGH_HZ};
                let hz = positive(hz)?;
                if !(VENTRICULAR_SHEAR_LOW_HZ..=VENTRICULAR_SHEAR_HIGH_HZ).contains(&hz) {
                    return Err(format!("aryepiglottic reference outside {VENTRICULAR_SHEAR_LOW_HZ} to {VENTRICULAR_SHEAR_HIGH_HZ} Hz"));
                }
                Self::Aryepiglottic { hz, depth: share(depth)? }
            }
            ["scream", effort] => Self::PressedScream { effort: share(effort)? },
            ["kargyraa", depth] => Self::Kargyraa { depth: share(depth)? },
            ["overtone", n] => Self::Overtone { harmonic: n.parse::<usize>().ok().filter(|&n| n >= PAIR).ok_or("give a harmonic above the fundamental")? },
            _ => {
                return Err(format!(
                    "technique={value} needs ordinary, inhale, laugh:Hz:depth, creak:Hz, ventricular:Hz:depth, metal:Hz:depth, aryepiglottic:Hz:depth, scream:effort, kargyraa:depth or overtone:partial"
                ))
            }
        })
    }

    /** Keep the project's existing fry, shout and pressed settings. The user controls
    the excursion between the ordinary and pressed scream endpoints. */
    #[cfg(feature = "espeak")]
    pub(crate) fn prepare(self, settings: &mut Settings, masses: bool) -> Result<(), String> {
        if matches!(self, Self::PressedScream { effort } if effort > 0.) && !masses {
            return Err("pressed screaming requires an air-driven fold model".into());
        }
        if !matches!(self, Self::Creak { .. } | Self::PressedScream { .. }) {
            return Ok(());
        }
        let data: serde_json::Value = serde_json::from_str(include_str!("../voices/speaking.json")).map_err(|e| e.to_string())?;
        let ways = &data["model"]["ways"];
        let get = |v: &serde_json::Value| v.as_f64().ok_or_else(|| "missing phonation setting in speaking.json".to_owned());
        match self {
            Self::Creak { hz } => {
                let m = settings.manner.get_or_insert_with(Default::default);
                m.fry = 1.;
                m.fry_hz = hz;
                m.fry_pressure = get(&data["ways"]["fry"]["pressure"])?;
            }
            Self::PressedScream { effort } if effort > 0. => {
                let m = settings.manner.get_or_insert_with(Default::default);
                m.pressure *= 1. + effort * (get(&ways["shout"]["pressure"])? - 1.);
                m.gap_cm += effort * get(&ways["pressed"]["gap"])?;
            }
            _ => {}
        }
        Ok(())
    }

    pub(crate) fn inlet(self) -> Option<Inlet> {
        let (hz, depth) = match self {
            Self::Metal { hz, depth } => (Some(hz), depth),
            Self::Kargyraa { depth } => (None, depth),
            _ => return None,
        };
        (depth > 0.).then_some(Inlet { hz, depth, adduction: depth, span_cm: None, ventricle_fraction: None, gap_cm: [VENTRICULAR_NARROW_CM; PAIR], model: FoldModel::Ventricular(VentricularModel::default()) })
    }

    #[cfg(feature = "espeak")]
    pub(crate) fn lay(
        self,
        curves: &mut Curves,
        modal: &[f64],
        tract: &mut VocalTract,
        sounds: &[Segment],
        switches: Option<&[String]>,
        controls: &Gestures,
    ) -> Result<Vec<String>, String> {
        let mut warnings = Vec::new();
        let rate = CURVE_SAMPLING_RATE as f64;
        match self {
            Self::Overtone { harmonic } => {
                let mut still = crate::still::Still::new(tract, switches.ok_or("missing focus acoustics")?);
                let natural = controls.inlet().map(|inlet| {
                    inlet.by_pressure(curves.glottis[FREQUENCY].iter().enumerate().map(|(i, &hz)| (curves.pressure_dpa(i), hz)))
                });
                if natural.is_some() || controls.aryepiglottic().is_some() {
                    still = still.supraglottal(controls, natural)?;
                }
                for sound in sounds.iter().filter(|s| is_nucleus(&s.phone)) {
                    let at = |s: f64| ((s * rate).round() as usize).min(curves.glottis[FREQUENCY].len());
                    let (from, to) = (at(sound.begin_s), at(sound.end_s));
                    if to <= from {
                        continue;
                    }
                    let i = from + (to - from) / PAIR;
                    let start = std::array::from_fn(|k| curves.tract[k][i]);
                    let goal = harmonic as f64 * curves.glottis[FREQUENCY][i];
                    let tuned = focus(tract, &mut still, &start, goal)?;
                    let limit = carry::settings().tune.kept_within_cents;
                    if tuned.cents[1..].iter().any(|x| x.abs() > limit) {
                        warnings.push(format!(
                            "{} harmonic {harmonic} target {goal:.1} Hz, F2 {:.1}, F3 {:.1} Hz within this body's reach",
                            sound.phone, tuned.resonances_hz[1], tuned.resonances_hz[PAIR]
                        ));
                    }
                    for j in from..to {
                        let weight = modal.get(j).copied().unwrap_or(0.).clamp(0., 1.) * cycle((j - from) as f64 / (to - from) as f64);
                        for (curve, &target) in curves.tract.iter_mut().zip(&tuned.params) {
                            curve[j] += weight * (target - curve[j]);
                        }
                    }
                }
            }
            _ => {}
        }
        Ok(warnings)
    }
}

/// Unit excursion with zero velocity at each end.
#[cfg(feature = "espeak")]
fn cycle(turns: f64) -> f64 {
    HALF * (1. - (turns * std::f64::consts::TAU).cos())
}

/** Supraglottal adduction reduces the resting gap. The two airway walls
then vibrate by their own dynamics. A natural frequency may be supplied
directly, or taken once from the principal pressure maximum in a phrase. */
#[derive(Clone, Copy, Debug)]
pub(crate) struct Inlet {
    pub hz: Option<f64>,
    pub depth: f64,
    pub adduction: f64,
    pub span_cm: Option<f64>,
    pub ventricle_fraction: Option<f64>,
    pub gap_cm: [f64; PAIR],
    pub model: FoldModel,
}

impl Inlet {
    pub(crate) const FIRST: usize = FoldSite::Ventricular.first();

    /** The measured axial extent may be shorter than this grid's
    two sections. Return the unused length to the vestibule above.
    Keep the ventricle below and the fossa junction in place. */
    fn limit_span(&self, tube: &mut crate::v24::tube::Tube, span: f64) {
        let middle = &mut tube.section[Self::FIRST..Self::FIRST + PAIR];
        let length = middle.iter().map(|s| s.length_cm).sum::<f64>();
        if span >= length { return }
        for s in middle {
            s.length_cm = HALF * span;
            s.volume_cm3 = s.area_cm2 * s.length_cm;
        }
        let above = &mut tube.section[Self::FIRST + PAIR];
        above.length_cm += length - span;
        above.volume_cm3 = above.area_cm2 * above.length_cm;
    }

    /** Translate the pair along the airway without moving the fossa
    or altering the thickness or gap of either vibrating edge. The
    fraction is relative to the free length on both sides together. */
    fn position(&self, tube: &mut crate::v24::tube::Tube, fraction: f64) {
        let (below, above) = (Self::FIRST - 1, Self::FIRST + PAIR);
        let free = tube.section[below].length_cm + tube.section[above].length_cm;
        let first = fraction * free;
        for (i, length) in [(below, first), (above, free - first)] {
            let s = &mut tube.section[i];
            s.length_cm = length;
            s.volume_cm3 = length * s.area_cm2;
        }
    }

    /** Resting slit commands are carried beside the glottal controls.
    The elasticity and the frequency of the tissue stay independent of
    the surfaces' positions. */
    pub(crate) fn at(mut self, frame: &[f64]) -> Self {
        let at = self.model.site().at();
        if let Some(&[lower, upper, amount]) = frame.get(at..at + TRIPLE) {
            self.gap_cm = [lower, upper];
            self.adduction = amount;
        }
        self
    }

    /** Change the current and previous cuts of the same anatomy with
    the same command. Only their difference belongs to the motion of
    the cutting planes. The rest of the change displaces air. */
    pub(crate) fn lay(&self, tube: &mut crate::v24::tube::Tube) {
        if let Some(span) = self.span_cm { self.limit_span(tube, span); }
        if let Some(f) = self.ventricle_fraction { self.position(tube, f); }
        let first = self.model.site().first();
        for (section, width) in tube.section[first..first + PAIR].iter_mut().zip(self.gap_cm) {
            let target = self.model.area(width).max(MIN_AREA_CM2);
            let narrow = |area: f64| {
                if area <= target { area }
                else if self.adduction == 1. { target }
                else { area + self.adduction * (target - area) }
            };
            let area = section.area_cm2;
            let now = narrow(area);
            if section.anew_cm2 != 0. {
                section.anew_cm2 = now - narrow(area - section.anew_cm2);
            }
            section.area_cm2 = now;
            section.volume_cm3 = now * section.length_cm;
        }
    }

    fn by_pressure(&self, samples: impl Iterator<Item = (f64, f64)>) -> f64 {
        self.hz.unwrap_or_else(|| samples.filter(|(_, hz)| *hz > 0. && (VENTRICULAR_REFERENCE_HZ / *hz).is_finite()).max_by(|a, b| a.0.abs().total_cmp(&b.0.abs())).map_or(VENTRICULAR_REFERENCE_HZ, |(_, hz)| HALF * hz))
    }

    pub(crate) fn frequency(&self, frames: &[(Vec<f64>, Vec<f64>)]) -> f64 {
        use crate::v24::{glottis::FREQUENCY, passive::Respiration};
        self.by_pressure(frames.iter().map(|(_, g)| (Respiration::command(|k| g.get(k).copied()), g[FREQUENCY])))
    }
}

/** Bring F2 and F3 together while preserving F1. Limit all moves to the
body's vowel anchors, hold the velum and retain the normal area constraint.
A returned tuning includes the residual even where a merge was impossible. */
pub fn focus(tract: &mut VocalTract, still: &mut crate::still::Still, start: &[f64; NUM_PARAMS], hz: f64) -> Result<carry::Tuned, String> {
    let config = carry::settings();
    let anchors: Vec<_> = vowel_space::space().anchors(|name| tract.shape(name)).into_iter().map(|a| (a.params, Some(a.place.rounding))).collect();
    if anchors.is_empty() {
        return Err("no vowel anchors".into());
    }
    let bounds = carry::reasonable_bounds(&carry::whole_ranges(tract), &anchors, None, start);
    tract.calculate(start);
    let tube = tract.tube();
    let floors = carry::least_closable_areas(&tube).map(|x| x * config.tune.least_area_share);
    still.forget();
    let f = still.resonances(&tube, TRIPLE);
    if f.len() < TRIPLE || !(f[0] < hz && hz < config.top_hz) {
        return Err(format!("choose an overtone above F1 and below the measured band edge, got {hz} Hz"));
    }
    let tuning = carry::Tuning { formants: TRIPLE, ..config.tune.clone() };
    carry::tune_read(tract, start, start, &Default::default(), &[f[0], hz, hz], floors, &tuning, &mut |t| still.resonances(t, TRIPLE), &[VS, VO], None, &bounds)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn technique_controls_are_bounded_and_optional() {
        assert_eq!(Technique::read(None).unwrap(), Technique::Ordinary);
        for name in ["scream:NaN", "laugh:inf:1", "kargyraa:-1", "overtone:1", "metal:0:1", "laugh:5:2"] {
            assert!(Technique::read(Some(name)).is_err(), "{name}");
        }
        assert!(Technique::read(Some("metal:80:0")).unwrap().inlet().is_none());
    }

    #[test]
    fn breathing_follows_the_gesture_unless_directed() {
        let read = |opt: &str| Gestures::read(&[opt.to_string()]).unwrap();
        let calls = read("technique=laugh");
        assert_eq!(calls.breathing(None, true), Some("thorax"));
        assert_eq!(calls.breathing(None, false), None);
        assert_eq!(calls.breathing(Some("pressure"), true), None);
        assert_eq!(calls.breathing(Some("reference"), true), Some("reference"));
        assert_eq!(read("technique=laugh:5:0").breathing(None, true), None);
        assert_eq!(read("technique=ordinary").breathing(None, true), None);
        let breath = read(r#"motion=[{"control":"diaphragm_dpa","from_s":0,"until_s":0.4,"to":100}]"#);
        assert_eq!(breath.breathing(None, true), Some("thorax"));
    }

    #[test]
    fn ventricular_span_changes_only_the_slices_before_the_fossa() {
        use crate::v24::tube::{Tube, FIRST_PHARYNX_SECTION, FOSSA_COUPLING_SECTION};
        let mut tube = Tube::new();
        let after = FIRST_PHARYNX_SECTION + FOSSA_COUPLING_SECTION;
        for s in &mut tube.section[FIRST_PHARYNX_SECTION..after] {
            s.area_cm2 = 1.2;
            s.length_cm = 0.44;
            s.volume_cm3 = s.area_cm2 * s.length_cm;
        }
        tube.calc_positions();
        let junction = tube.section[after].pos_cm;
        let setting = |s: &str| Gestures::read(&["technique=kargyraa:1".into(), format!("ventricular-span={s}")]);
        for span in ["", "0", "-1", "inf", "NaN"] { assert!(setting(span).is_err()); }
        let source = setting("0.44").unwrap().inlet().unwrap();
        source.lay(&mut tube);
        tube.calc_positions();
        let section = &tube.section[FIRST_PHARYNX_SECTION..after];
        assert_eq!(section[0].length_cm, 0.44);
        assert_eq!(section[1].length_cm, 0.22);
        assert_eq!(section[2].length_cm, 0.22);
        assert_eq!(section[3].length_cm, 0.88);
        for s in section { assert_eq!(s.volume_cm3, s.area_cm2 * s.length_cm); }
        assert!((junction - tube.section[after].pos_cm).abs() < 1e-12);
        let at = |s: &str| Gestures::read(&["technique=kargyraa:1".into(), format!("ventricle-fraction={s}")]);
        for f in ["0", "-0.1", "1", "inf", "NaN"] { assert!(at(f).is_err()); }
        let source = at("0.25").unwrap().inlet().unwrap();
        source.lay(&mut tube);
        tube.calc_positions();
        for (s, length) in tube.section[FIRST_PHARYNX_SECTION..after].iter().zip([0.33, 0.22, 0.22, 0.99]) {
            assert!((s.length_cm - length).abs() < 1e-12);
            assert_eq!(s.volume_cm3, s.length_cm * s.area_cm2);
        }
        assert!((junction - tube.section[after].pos_cm).abs() < 1e-12);
    }

    #[cfg(feature = "espeak")]
    #[test]
    fn ventricular_targets_move_tissue_and_leave_cuts_free_of_work() {
        use crate::{blend, v24::{glottis::NUM_CONTROL_PARAMS, speaker::Speaker, tube::{planes_part, Tube}}};
        let motions = r#"motion=[
            {"control":"ventricular_lower_cm","from_s":0.1,"until_s":0.5,"to":0.06},
            {"control":"ct","from_s":0.7,"until_s":1.1,"by":0.01},
            {"control":"ventricular_upper_cm","from_s":0.7,"until_s":1.1,"to":0.12},
            {"control":"ventricular_adduction","from_s":0.7,"until_s":1.1,"to":0.5}
        ]"#;
        assert!(Gestures::read(&[motions.into()]).is_err());
        let read = Gestures::read(&["technique=ventricular:90:1".into(), "ventricular-gap=0.1".into(), motions.into()]).unwrap();
        let base = read.inlet().unwrap();
        let voices = blend::Voices::read(&blend::voices_file()).unwrap();
        for id in ["W02", "M01"] {
            let path = voices.file(&blend::synthesis_home(), id).unwrap();
            if !std::path::Path::new(&path).exists() { continue }
            let speaker = Speaker::read(&path).unwrap();
            let mut curves = Curves { glottis: vec![vec![0.; 480]; NUM_CONTROL_PARAMS], tract: Vec::new() };
            read.motion.lay(&mut curves, 0., &speaker.tract, &speaker.glottis, [(0., 1.); 2], (None, read.inlets())).unwrap();
            let [start, lower, upper] = [0, 160, 400].map(|i: usize| base.at(&curves.glottis.iter().map(|r| r[i]).collect::<Vec<_>>()));
            assert_eq!(start.gap_cm, base.gap_cm);
            assert!((lower.gap_cm[0] - 0.06).abs() < 1e-8 && lower.gap_cm[1] == 0.1);
            assert!((upper.gap_cm[0] - 0.1).abs() < 1e-8 && (upper.gap_cm[1] - 0.12).abs() < 1e-8 && (upper.adduction - HALF).abs() < 1e-8);
            let section = |asked: Inlet, area: f64| {
                let mut tube = Tube::new();
                let s = &mut tube.section[Inlet::FIRST];
                s.area_cm2 = area;
                s.anew_cm2 = area - 0.8;
                asked.lay(&mut tube);
                tube.section[Inlet::FIRST]
            };
            for asked in [start, lower, upper] {
                let old = section(asked, 0.8);
                let now = section(asked, 1.);
                let planes = planes_part(&old, &now);
                assert!((now.area_cm2 - old.area_cm2 - planes).abs() < 1e-12);
                println!("{id} target {:?} amount {:.5}, passage {:.6}, planes {:.6} cm²", asked.gap_cm, asked.adduction, now.area_cm2, planes);
            }
            let (before, after) = (section(start, 0.8), section(lower, 1.));
            assert_eq!(planes_part(&before, &after), 0.);
            assert!(after.area_cm2 < before.area_cm2);
        }
    }

    #[test]
    fn adduction_is_static_and_resonance_is_set_once_per_phrase() {
        use crate::v24::glottis::{FREQUENCY, PRESSURE, NUM_CONTROL_PARAMS};
        let request = |gap: &str| Gestures::read(&["technique=kargyraa:1".into(), format!("ventricular-gap={gap}")]);
        let inlet = request("0.16").unwrap().inlet().unwrap();
        let mut tube = crate::v24::tube::Tube::new();
        let mut controls = vec![0.; NUM_CONTROL_PARAMS];
        controls[FREQUENCY] = 180.;
        controls[PRESSURE] = 9000.;
        assert_eq!(inlet.frequency(&[(Vec::new(), controls)]), 90.);
        for s in &mut tube.section[Inlet::FIRST..Inlet::FIRST + PAIR] {
            s.area_cm2 = 1.;
            s.length_cm = HALF;
        }
        inlet.lay(&mut tube);
        let s = &tube.section[Inlet::FIRST];
        assert!((s.area_cm2 - QUARTER * crate::v24::constants::PI * 0.8 * 0.16).abs() < 1e-12);
        assert_eq!(s.volume_cm3, HALF * s.area_cm2);
        assert_eq!(s.area_cm2, tube.section[Inlet::FIRST + 1].area_cm2);
        assert_eq!(Technique::read(Some("ventricular:200:1")), Technique::read(Some("metal:200:1")));
        assert!(request("-0.01").is_err());
        assert!(request("NaN").is_err());
        for bad in ["0.1:", "0.1:0.12:0.13", "0.06:inf", ":0.2", "0.16:-0.06"] {
            assert!(request(bad).is_err());
        }
        let mut args = vec!["technique=metal:120:1".into(), "ventricular-gap=0.10:0.06".into(), "ventricular-adduction=0.5".into()];
        let split = Gestures::read(&args).unwrap().inlet().unwrap();
        assert_eq!(split.depth, 1.);
        assert_eq!(split.adduction, HALF);
        for s in &mut tube.section[Inlet::FIRST..Inlet::FIRST + PAIR] { s.area_cm2 = 1.; }
        split.lay(&mut tube);
        for (i, cm) in [0.10, 0.06].into_iter().enumerate() {
            let s = &tube.section[Inlet::FIRST + i];
            let wanted = HALF * (1. + QUARTER * crate::v24::constants::PI * VENTRICULAR_LENGTH_CM * cm);
            assert!((s.area_cm2 - wanted).abs() < 1e-12);
            assert_eq!(s.volume_cm3, s.length_cm * s.area_cm2);
        }
        args[2] = "ventricular-adduction=1.01".into();
        assert!(Gestures::read(&args).is_err());
        assert!(Gestures::read(&["ventricular-gap=0.1".into()]).is_err());
    }
}
