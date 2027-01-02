/*
    A chorister's body: its voice type's measured anatomy, and its own within the measured spread (16 November
    2026, use published measurements of women and men to introduce even small anatomical differences between
    singers; the choir's design 2, approved 15 November 2026: each voice
    type a registry entry of measured ranges, "a chorister a seeded draw laid on a speaker by 2.4's setFor";
    research/VOCALWIND_CHOIR.md, "Singers drawn by voice type"). voices/voice-types.json `bodies`: each voice type's
    measured tract and folds (Roers, Mürbe & Sundberg 2009), its group's -- the singers of its sex there -- and how much one
    adult's tract differs from another's (Fitch & Giedd 1999). A chorister's body (the speakers its type is weighed from,
    src/blend.rs) is taken to stand for its group's mean, and given its type's pharynx -- the type's tract's difference
    from its group's, all in the pharynx and larynx (atlas to glottis), where Roers et al. found the types to differ most
    --, its own tract's lengths within the measured spread (the pharynx's, the larynx's and the hard palate's: the soft
    palate's, which sets where the velum closes, left the body's), and its folds, its type's mean length and its own
    within its type's measured spread: its glottis's rest length, its rest F0 inversely (a string's frequency at one
    stress). The tract's own vocal fold length (2.4's W3, the larynx's shape there) is left the body's: the speakers'
    differ by more than the singers measured (JD2's 1.2 cm, M01's 2.1), so that it is no length of theirs. Each draw a
    quantile, given (the performer's, from its seed), taken within `within` of the standard normal: feasible by
    construction. The measures are laid on the body by 2.4's setFor, held in no range of 2.4's but the pharynx's rule, as
    the measured speakers lie outside them (vtl-stream anatomy=singer,..., src/v24/anatomy.rs set_for_unheld). Its folds
    moved by the air (the masses: research/VOCALWIND_DEEPER_MODELS.md, 1.9) are its speaker file's -- VocalTractLab
    2.4's, a man's in all three of its speakers, taken to stand for the male singers' mean folds -- given its size, its
    folds' length over that mean, as J. C. Lucero & L. L. Koenig scale a two-mass model by the larynx's
    (`masses_statics`, voices/voice-types.json `bodies.masses`): vtl-blend writes them into its file, and its folds'
    length and F0 at rest with them, from which the engine takes the size.

    A singer of its own body (23 November 2026, identify which physiological features co-vary so singers can be
    drawn or customized realistically; research/VOCALWIND_CHOIR.md, "A singer of its own body"): its height drawn with its
    tract, as a person's go together within a sex (`Group::height_tract_r`), about its type's measured height; and any of
    its height, its tract's length and its folds' given in its unit instead (`Given`), what is not given drawn given
    what is -- each given held within its type's measured span (`within`) and, its tract, its body's reach, and said. */
use crate::v24::anatomy::{self, HARD_PALATE_LENGTH, LARYNX_LENGTH, NUM_ANATOMY_PARAMS, PHARYNX_LENGTH};
use crate::v24::glottis::REST_F0;
use crate::v24::masses::{MeasuredLaw, NAMES, NUM_STATIC_PARAMS};
use crate::v24::speaker::{set_folds_at_rest, set_triangular_statics, Speaker};
use crate::xml::Node;
use musebots_registry::arithmetic::{PAIR, TRIPLE};
use serde_json::Value;
use std::collections::BTreeMap;
use std::sync::OnceLock;

/**
    A measured group of singers: its mean tract, pharynx (atlas to glottis) and folds (mm), how far one adult's tract's
    length lies from another's (its standard deviation over its mean), and how its people's heights and tracts' lengths
    go together (Pearson's r). */
#[derive(Clone, Debug)]
pub struct Group {
    pub tract_mm: f64,
    pub pharynx_mm: f64,
    pub fold_mm: f64,
    pub tract_spread: f64,
    pub height_tract_r: f64,
}

/**
    A voice type: its group, its median tract, its mean folds and their standard deviation (mm), and its median height
    and its height's standard deviation (cm: its quartiles' distance over the standard normal's). */
#[derive(Clone, Debug)]
pub struct VoiceType {
    pub group: String,
    pub tract_mm: f64,
    pub fold_mm: f64,
    pub fold_sd_mm: f64,
    pub height_cm: f64,
    pub height_sd_cm: f64,
}

/**
    What is asked of a chorister's body in place of a draw: its height (cm), its tract's length (mm: the whole tract's,
    as its type's median is measured) and its folds' (mm). Each left `None` is drawn given what is asked. */
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Given {
    pub height_cm: Option<f64>,
    pub tract_mm: Option<f64>,
    pub folds_mm: Option<f64>,
}

impl Given {
    /// `height=CM,tract=MM,folds=MM`, any of them in any order (vtl-blend's `singer=TYPE:Q1,Q2,Q3:...`).
    pub fn parse(text: &str) -> Result<Given, String> {
        let mut given = Given::default();
        for pair in text.split(',').map(str::trim).filter(|p| !p.is_empty()) {
            let (key, value) = pair.split_once('=').ok_or_else(|| format!("{pair}: not height=, tract= or folds="))?;
            let v = value.trim().parse::<f64>().ok().filter(|v| v.is_finite() && *v > 0.0).ok_or_else(|| format!("{pair}: a length above zero"))?;
            match key.trim() {
                "height" => given.height_cm = Some(v),
                "tract" => given.tract_mm = Some(v),
                "folds" => given.folds_mm = Some(v),
                other => return Err(format!("{other}: not height, tract or folds")),
            }
        }
        Ok(given)
    }
}

/// A voice type named with its article, as a sentence says one: "an alto", "a bass".
fn one(voice_type: &str) -> String {
    let article = if voice_type.starts_with(['a', 'e', 'i', 'o', 'u']) { "an" } else { "a" };
    format!("{article} {voice_type}")
}

/**
    A draw's middle quantile: a chorister's height's where its draw is not asked (`Bodies::chorister`), the height
    its tract's draw makes likeliest. */
pub const MIDDLE: f64 = 0.5;

/// The quartiles' quantiles: a spread measured by its quartiles is their distance over the standard normal's.
const QUARTILES: (f64, f64) = (0.25, 0.75);

/**
    The folds moved by the air given a chorister's size (voices/voice-types.json `bodies.masses`): the group whose mean
    folds the masses' static parameters stand for (a speaker file's "Triangular glottis", VocalTractLab 2.4's, a man's
    in all three of its speakers), and the power of the chorister's size -- its folds' length over that mean -- each of
    them goes as, by index (masses::NAMES): J. C. Lucero & L. L. Koenig's scaling of a two-mass model by the larynx's
    size, its dimensions in proportion, its tissue's elasticity and damping ratio the same. */
#[derive(Clone, Debug)]
pub struct MassesBySize {
    pub group: String,
    pub powers: [f64; NUM_STATIC_PARAMS],
}

/**
    The measured bodies (voices/voice-types.json `bodies`).

    `within`: The quantiles of the standard normal a draw is taken within.

    `reach`: Each speaker's reach in each language: the ratios of its pharynx and larynx to its own (2.4's H0 and H1) within
    which it keeps every vowel the language is measured to sing on the engine (examples/singer_reach.rs reach), by
    language and speaker. */
pub struct Bodies {
    pub within: (f64, f64),
    pub groups: BTreeMap<String, Group>,
    pub types: BTreeMap<String, VoiceType>,
    pub masses: MassesBySize,
    pub reach: BTreeMap<String, BTreeMap<String, (f64, f64)>>,
}

/**
    A chorister as drawn on its body.

    `pharynx_measured`: Its type's pharynx and larynx as measured, over its group's.

    `pharynx`: Its pharynx and larynx as its type's (held within its body's reach), its tract's lengths as its own, its folds'
    length: each over its body's.

    `masses`: Its folds' length over the mean of the group its masses' static parameters stand for (`MassesBySize`): the
    size its folds moved by the air are given (`Bodies::masses_statics`).

    `measures`: The thirteen measures (anatomy::ANATOMY_PARAMS) to lay on its body.

    `rest_length`: Its folds' length at rest (cm), the rules' man's times `masses`, by which the engine sizes the folds it
    moves by the air; and their rest F0 (Hz).

    `height_cm`: Its height (cm), its tract's length and its folds' (mm), as drawn or given: its tract's, its group's mean less
    its pharynx's difference as laid, times its own draw.

    `held`: What was asked beyond its type's measured span or its body's reach, and where it was held: each said. */
#[derive(Clone, Debug)]
pub struct Chorister {
    pub pharynx_measured: f64,
    pub pharynx: f64,
    pub tract: f64,
    pub folds: f64,
    pub masses: f64,
    pub measures: [f64; NUM_ANATOMY_PARAMS],
    pub rest_length: f64,
    pub rest_f0: f64,
    pub height_cm: f64,
    pub tract_mm: f64,
    pub folds_mm: f64,
    pub held: Vec<String>,
}

/// voices/voice-types.json, beside this crate.
pub fn types_file() -> String {
    format!("{}/voices/voice-types.json", crate::home())
}

/// The measured bodies, read once.
pub fn bodies() -> &'static Bodies {
    static BODIES: OnceLock<Bodies> = OnceLock::new();
    BODIES.get_or_init(|| Bodies::read(&types_file()).unwrap_or_else(|e| panic!("{e}")))
}

impl Chorister {
    /// Its thirteen measures as a voice is asked to lay them on its tract (`anatomy=singer,...`).
    pub fn measured(&self) -> String {
        self.measures.map(|x| x.to_string()).join(",")
    }
}

impl Bodies {
    /** A singer drawn on a body (`cast`): the body's file with the singer's folds written in it, the singer, and the size of its folds
    moved by the air (by masses::NAMES), where the file has them. Its tract is asked for beside the file (`Chorister::measured`). */
    pub fn laid_on(&self, body: &Speaker, voice_type: &str, quantiles: [f64; TRIPLE], given: &Given, reach: (f64, f64)) -> Result<(Node, Chorister, Option<[f64; NUM_STATIC_PARAMS]>), String> {
        let singer = self.cast(voice_type, quantiles, given, &anatomy::of(&body.tract), body.glottis.statics[REST_F0].x, reach)?;
        let mut root = body.root.clone();
        set_folds_at_rest(&mut root, [singer.rest_length, singer.rest_f0]).map_err(|e| format!("its folds: {e}"))?;
        let statics = body.triangular.as_ref().map(|t| self.masses_statics(&t.masses.statics, singer.masses));
        if let Some(statics) = &statics {
            set_triangular_statics(&mut root, statics).map_err(|e| format!("its masses: {e}"))?;
        }
        Ok((root, singer, statics))
    }

    pub fn read(path: &str) -> Result<Bodies, String> {
        Bodies::parse(&std::fs::read_to_string(path).map_err(|e| format!("{path}: {e}"))?)
    }

    // (A type's height's standard deviation: its quartiles' distance over the standard normal's.)
    pub fn parse(text: &str) -> Result<Bodies, String> {
        let root: Value = serde_json::from_str(text).map_err(|e| format!("voice types: {e}"))?;
        let b = root.get("bodies").ok_or("voice types: no `bodies`")?;
        let num = |v: &Value, key: &str, of: &str| v.get(key).and_then(Value::as_f64).filter(|x| x.is_finite()).ok_or_else(|| format!("voice types: {of}'s `{key}` is a number"));
        let within = match b.get("within").and_then(Value::as_array).map(|a| a.iter().map(Value::as_f64).collect::<Vec<_>>()).as_deref() {
            Some([Some(lo), Some(hi)]) if 0.0 < *lo && lo < hi && *hi < 1.0 => (*lo, *hi),
            _ => return Err("voice types: `bodies.within` is two quantiles, 0 < low < high < 1".into()),
        };
        let mut groups = BTreeMap::new();
        for (name, g) in b.get("groups").and_then(Value::as_object).ok_or("voice types: no `bodies.groups`")? {
            let group = Group { tract_mm: num(g, "tract_mm", name)?, pharynx_mm: num(g, "pharynx_mm", name)?, fold_mm: num(g, "fold_mm", name)?, tract_spread: num(g, "tract_spread", name)?, height_tract_r: num(g, "height_tract_r", name)? };
            if !(group.tract_mm > 0.0 && group.pharynx_mm > 0.0 && group.fold_mm > 0.0 && group.tract_spread >= 0.0) {
                return Err(format!("voice types: {name}'s lengths are above zero, its spread not below"));
            }
            if !(group.height_tract_r.abs() < 1.0) {
                return Err(format!("voice types: {name}'s `height_tract_r` lies between -1 and 1"));
            }
            groups.insert(name.clone(), group);
        }
        let quartiles_apart = normal_quantile(QUARTILES.1) - normal_quantile(QUARTILES.0);
        let mut types = BTreeMap::new();
        for (name, t) in b.get("types").and_then(Value::as_object).ok_or("voice types: no `bodies.types`")? {
            let group = t.get("group").and_then(Value::as_str).ok_or_else(|| format!("voice types: {name} has no `group`"))?;
            if !groups.contains_key(group) {
                return Err(format!("voice types: {name}'s group {group} is not among `bodies.groups`"));
            }
            let height_cm = num(t, "height_cm", name)?;
            let (q1, q3) = match t.get("height_quartiles_cm").and_then(Value::as_array).map(|a| a.iter().map(Value::as_f64).collect::<Vec<_>>()).as_deref() {
                Some([Some(q1), Some(q3)]) if *q1 <= height_cm && height_cm <= *q3 && q1 < q3 => (*q1, *q3),
                _ => return Err(format!("voice types: {name}'s `height_quartiles_cm` are two heights about its median")),
            };
            let v = VoiceType { group: group.to_string(), tract_mm: num(t, "tract_mm", name)?, fold_mm: num(t, "fold_mm", name)?, fold_sd_mm: num(t, "fold_sd_mm", name)?, height_cm, height_sd_cm: (q3 - q1) / quartiles_apart };
            if !(v.tract_mm > 0.0 && v.fold_mm > 0.0 && v.fold_sd_mm >= 0.0 && v.height_cm > 0.0) {
                return Err(format!("voice types: {name}'s lengths are above zero, its spread not below"));
            }
            types.insert(name.clone(), v);
        }
        let mut reach = BTreeMap::new();
        for (language, by) in b.get("reach").and_then(|r| r.get("pharynx")).and_then(Value::as_object).ok_or("voice types: no `bodies.reach.pharynx`")? {
            let mut speakers = BTreeMap::new();
            for (id, r) in by.as_object().ok_or_else(|| format!("voice types: the reach in {language} is by speaker"))? {
                match r.as_array().map(|a| a.iter().map(Value::as_f64).collect::<Vec<_>>()).as_deref() {
                    Some([Some(lo), Some(hi)]) if 0.0 < *lo && *lo <= 1.0 && 1.0 <= *hi => speakers.insert(id.clone(), (*lo, *hi)),
                    _ => return Err(format!("voice types: {id}'s reach in {language} is two ratios, 0 < low <= 1 <= high")),
                };
            }
            reach.insert(language.clone(), speakers);
        }
        let m = b.get("masses").ok_or("voice types: no `bodies.masses`")?;
        let group = m.get("group").and_then(Value::as_str).filter(|g| groups.contains_key(*g)).ok_or("voice types: `bodies.masses.group` is among `bodies.groups`")?;
        let by = m.get("powers").and_then(Value::as_object).filter(|p| p.len() == NUM_STATIC_PARAMS).ok_or("voice types: `bodies.masses.powers` gives the masses' static parameters, each by its name, and none else")?;
        let mut powers = [0.0; NUM_STATIC_PARAMS];
        for (power, name) in powers.iter_mut().zip(NAMES) {
            *power = by.get(name).and_then(Value::as_f64).filter(|x| x.is_finite()).ok_or_else(|| format!("voice types: `bodies.masses.powers` gives {name}'s as a number"))?;
        }
        Ok(Bodies { within, groups, types, reach, masses: MassesBySize { group: group.to_string(), powers } })
    }

    /**
        A chorister's folds moved by the air: the static parameters `statics` (a speaker file's, its masses' group's
        mean folds) given its size `size` (`Chorister::masses`), each times the size to its power. */
    pub fn masses_statics(&self, statics: &[f64; NUM_STATIC_PARAMS], size: f64) -> [f64; NUM_STATIC_PARAMS] {
        std::array::from_fn(|i| statics[i] * size.powf(self.masses.powers[i]))
    }

    /**
        The reach of a body weighed from `speakers` singing `language`: the narrowest of theirs (one not measured, its own
        pharynx alone). */
    pub fn reach_of<'a>(&self, language: &str, speakers: impl IntoIterator<Item = &'a str>) -> (f64, f64) {
        speakers.into_iter().fold((0.0f64, f64::INFINITY), |(lo, hi), id| {
            let (l, h) = self.reach.get(language).and_then(|r| r.get(id)).copied().unwrap_or((1.0, 1.0));
            (lo.max(l), hi.min(h))
        })
    }

    /// The standard normal's value at a draw's quantile `u` (0 to 1), taken within `within`.
    pub fn drawn(&self, u: f64) -> f64 {
        let (lo, hi) = self.within;
        normal_quantile(lo + u.clamp(0.0, 1.0) * (hi - lo))
    }

    /**
        A chorister of `voice_type` on a body whose measures are `own` (anatomy::of), whose glottis rests at `rest_f0`
        (Hz) and whose reach is `reach` (`reach_of`), its draws' quantiles `quantiles` (its tract's, its folds'; each 0
        to 1), its height the likeliest given its tract (`cast`, nothing given). */
    pub fn chorister(&self, voice_type: &str, quantiles: [f64; PAIR], own: &[f64; NUM_ANATOMY_PARAMS], rest_f0: f64, reach: (f64, f64)) -> Result<Chorister, String> {
        self.cast(voice_type, [quantiles[0], quantiles[1], MIDDLE], &Given::default(), own, rest_f0, reach)
    }

    /**
        A chorister of `voice_type` as `chorister` makes it, its draws' quantiles `quantiles` (its tract's, its folds',
        its height's; each 0 to 1) and `given` asked in place of any of them. Its type's pharynx is held within the
        reach, and its tract's draw within what then keeps its pharynx and larynx there: the normal truncated to both
        `within` and that -- given its height where its height is given (the two a bivariate normal, its group's
        `height_tract_r` apart), else as drawn alone; its height then given its tract. A tract given is held within the
        same, folds given within their type's span at `within`; each held said. */
    /*
        (Its tract's length as its type's is measured, its pharynx as laid: what its draw's ratio multiplies.)

        (As asked, within its type's span at `within` and what keeps its pharynx and larynx in the reach.)

        (Its tract's draw in standard units, within `within` and the reach, given the height: the normal
        about r times the height's, its spread what the height leaves, truncated there.)

        (Where the height leaves no measurable share within them, the end nearer it.)

        (The quantiles its tract is drawn within: `within`'s, and those of the tract that keeps it in the reach.)

        (Its ends within the reach: the distribution's rounding, some 1e-9, not past them.)

        (Its height as given, else drawn given its tract: the normal about r times its tract's, in standard units.) */
    #[allow(clippy::too_many_arguments)]
    pub fn cast(&self, voice_type: &str, quantiles: [f64; TRIPLE], given: &Given, own: &[f64; NUM_ANATOMY_PARAMS], rest_f0: f64, reach: (f64, f64)) -> Result<Chorister, String> {
        let t = self.types.get(voice_type).ok_or_else(|| format!("no measured body for {} (voices/voice-types.json `bodies.types`)", one(voice_type)))?;
        let g = &self.groups[&t.group];
        if !(reach.0 <= 1.0 && 1.0 <= reach.1) {
            return Err(format!("a reach of {reach:?} leaves out the body's own pharynx"));
        }
        let pharynx_measured = 1.0 + (t.tract_mm - g.tract_mm) / g.pharynx_mm;
        let pharynx = pharynx_measured.clamp(reach.0, reach.1);
        let edges = (normal_quantile(self.within.0), normal_quantile(self.within.1));
        let (r, apart) = (g.height_tract_r, (1.0 - g.height_tract_r * g.height_tract_r).sqrt());
        let mut held = Vec::new();
        let typed_mm = g.tract_mm + (pharynx - 1.0) * g.pharynx_mm;
        let tract = match (given.tract_mm, given.height_cm) {
            (Some(mm), _) => {
                let span = (1.0 + edges.0 * g.tract_spread, 1.0 + edges.1 * g.tract_spread);
                let ratio = (mm / typed_mm).clamp(span.0.max(reach.0 / pharynx), span.1.min(reach.1 / pharynx));
                if ratio != mm / typed_mm {
                    let why = if ratio == span.0 || ratio == span.1 { format!("{}'s measured span", one(voice_type)) } else { "its body's reach".to_string() };
                    held.push(format!("its tract asked {mm} mm, held at {:.1} mm: {why}", ratio * typed_mm));
                }
                ratio
            }
            _ if g.tract_spread <= 0.0 => 1.0,
            (None, Some(height)) => {
                let lo = edges.0.max((reach.0 / pharynx - 1.0) / g.tract_spread);
                let hi = edges.1.min((reach.1 / pharynx - 1.0) / g.tract_spread);
                let mean = r * (height - t.height_cm) / t.height_sd_cm;
                let (p_lo, p_hi) = (normal_cdf((lo - mean) / apart), normal_cdf((hi - mean) / apart));
                let p = p_lo + quantiles[0].clamp(0.0, 1.0) * (p_hi - p_lo);
                let z = if 0.0 < p && p < 1.0 { mean + apart * normal_quantile(p) } else if mean < lo { lo } else { hi };
                1.0 + z.clamp(lo, hi) * g.tract_spread
            }
            (None, None) => {
                let lo = self.within.0.max(normal_cdf((reach.0 / pharynx - 1.0) / g.tract_spread));
                let hi = self.within.1.min(normal_cdf((reach.1 / pharynx - 1.0) / g.tract_spread));
                (1.0 + normal_quantile(lo + quantiles[0].clamp(0.0, 1.0) * (hi - lo)) * g.tract_spread).clamp(reach.0 / pharynx, reach.1 / pharynx)
            }
        };
        let tract_z = if g.tract_spread > 0.0 { (tract - 1.0) / g.tract_spread } else { 0.0 };
        let height_cm = given.height_cm.unwrap_or_else(|| t.height_cm + t.height_sd_cm * (r * tract_z + apart * self.drawn(quantiles[2])));
        let length = match given.folds_mm {
            Some(mm) => {
                let span = (t.fold_mm + edges.0 * t.fold_sd_mm, t.fold_mm + edges.1 * t.fold_sd_mm);
                let length = mm.clamp(span.0, span.1);
                if length != mm {
                    held.push(format!("its folds asked {mm} mm, held at {length:.1} mm: {}'s measured span", one(voice_type)));
                }
                length
            }
            None => t.fold_mm + self.drawn(quantiles[1]) * t.fold_sd_mm,
        };
        let (folds, masses) = (length / g.fold_mm, length / self.groups[&self.masses.group].fold_mm);
        let mut measures = *own;
        for k in [PHARYNX_LENGTH, LARYNX_LENGTH] {
            measures[k] *= pharynx * tract;
        }
        measures[HARD_PALATE_LENGTH] *= tract;
        Ok(Chorister { pharynx_measured, pharynx, tract, folds, masses, measures, rest_length: MeasuredLaw::rest_length_of(masses), rest_f0: rest_f0 / folds, height_cm, tract_mm: typed_mm * tract, folds_mm: length, held })
    }
}

/**
    The standard normal's distribution at `z`: erfc by its Chebyshev fit (Press et al., Numerical Recipes, `erfcc`),
    its relative error under 1.2e-7. */
// (Press et al.'s coefficients, in its order: a definition, written once here.)
pub fn normal_cdf(z: f64) -> f64 {
    let x = -z / std::f64::consts::SQRT_2;
    let a = x.abs();
    let t = 1.0 / (1.0 + 0.5 * a);
    const ERFCC: [f64; 10] = [-1.26551223, 1.00002368, 0.37409196, 0.09678418, -0.18628806, 0.27886807, -1.13520398, 1.48851587, -0.82215223, 0.17087277];
    let c = ERFCC;
    let erfc = t * (-a * a + c[0] + t * (c[1] + t * (c[2] + t * (c[3] + t * (c[4] + t * (c[5] + t * (c[6] + t * (c[7] + t * (c[8] + t * c[9]))))))))).exp();
    0.5 * if x >= 0.0 { erfc } else { 2.0 - erfc }
}

/**
    The standard normal's quantile at `p` (0 < p < 1): Acklam's rational approximation, its relative error under
    1.15e-9. */
pub fn normal_quantile(p: f64) -> f64 {
    const A: [f64; 6] = [-3.969683028665376e1, 2.209460984245205e2, -2.759285104469687e2, 1.383577518672690e2, -3.066479806614716e1, 2.506628277459239];
    const B: [f64; 5] = [-5.447609879822406e1, 1.615858368580409e2, -1.556989798598866e2, 6.680131188771972e1, -1.328068155288572e1];
    const C: [f64; 6] = [-7.784894002430293e-3, -3.223964580411365e-1, -2.400758277161838, -2.549732539343734, 4.374664141464968, 2.938163982698783];
    const D: [f64; 4] = [7.784695709041462e-3, 3.224671290700398e-1, 2.445134137142996, 3.754408661907416];
    const LOW: f64 = 0.02425;
    let tail = |q: f64| (((((C[0] * q + C[1]) * q + C[2]) * q + C[3]) * q + C[4]) * q + C[5]) / ((((D[0] * q + D[1]) * q + D[2]) * q + D[3]) * q + 1.0);
    if p < LOW {
        tail((-2.0 * p.ln()).sqrt())
    } else if p > 1.0 - LOW {
        -tail((-2.0 * (1.0 - p).ln()).sqrt())
    } else {
        let q = p - 0.5;
        let r = q * q;
        (((((A[0] * r + A[1]) * r + A[2]) * r + A[3]) * r + A[4]) * r + A[5]) * q / (((((B[0] * r + B[1]) * r + B[2]) * r + B[3]) * r + B[4]) * r + 1.0)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The normal's quantile at known points (z of 0.5, 0.975, 0.025, 0.001: 0, 1.959964, -1.959964, -3.090232).
    #[test]
    fn the_normal_quantile() {
        for (p, z) in [(0.5, 0.0), (0.975, 1.959_963_985), (0.025, -1.959_963_985), (0.001, -3.090_232_306), (0.999, 3.090_232_306)] {
            assert!((normal_quantile(p) - z).abs() < 1e-8, "{p}: {} for {z}", normal_quantile(p));
        }
    }

    /**
        Every voice type's chorister, at its draws' middles and ends: at the middle its tract its group's, its folds its
        type's mean, and no measure but its pharynx's, larynx's and hard palate's changed; at the ends within `within`, the
        tract longer and the folds longer as the draws rise; a soprano's pharynx shorter than her group's mean, a bass's
        longer. */
    #[test]
    fn choristers_by_voice_type() {
        let b = bodies();
        const WIDE: (f64, f64) = (0.5, 2.0);
        let own: [f64; NUM_ANATOMY_PARAMS] = std::array::from_fn(|k| 1.0 + k as f64 / 10.0);
        let edge = normal_quantile(b.within.1);
        for (name, t) in &b.types {
            let g = &b.groups[&t.group];
            let mid = b.chorister(name, [0.5, 0.5], &own, 220.0, WIDE).unwrap();
            assert!((mid.tract - 1.0).abs() < 1e-12 && (mid.folds - t.fold_mm / g.fold_mm).abs() < 1e-12, "{name}: {mid:?}");
            for k in 0..NUM_ANATOMY_PARAMS {
                if ![PHARYNX_LENGTH, LARYNX_LENGTH, HARD_PALATE_LENGTH].contains(&k) {
                    assert_eq!(mid.measures[k], own[k], "{name}: measure {k}");
                }
            }
            let (low, high) = (b.chorister(name, [0.0, 0.0], &own, 220.0, WIDE).unwrap(), b.chorister(name, [1.0, 1.0], &own, 220.0, WIDE).unwrap());
            assert!((high.tract - 1.0 - edge * g.tract_spread).abs() < 1e-9 && (low.tract - 1.0 + edge * g.tract_spread).abs() < 1e-9, "{name}: {low:?} {high:?}");
            assert!(low.measures[PHARYNX_LENGTH] < mid.measures[PHARYNX_LENGTH] && mid.measures[PHARYNX_LENGTH] < high.measures[PHARYNX_LENGTH], "{name}");
            assert!(low.rest_length < mid.rest_length && mid.rest_length < high.rest_length && low.rest_f0 > high.rest_f0, "{name}");
            let string = |c: &Chorister| c.rest_length * c.rest_f0;
            assert!((string(&high) / string(&low) - 1.0).abs() < 1e-12, "{name}: a string's frequency at one stress");
        }
        assert!(b.chorister("soprano", [0.5, 0.5], &own, 220.0, WIDE).unwrap().pharynx < 1.0);
        assert!(b.chorister("bass", [0.5, 0.5], &own, 120.0, WIDE).unwrap().pharynx > 1.0);
        assert!(b.chorister("countertenor", [0.5, 0.5], &own, 120.0, WIDE).is_err());
    }

    /**
        A chorister's folds moved by the air: its size its folds' length over the masses' group's mean -- a soprano's
        under one, a bass's over, the size growing with the draw -- and its masses as J. C. Lucero & L. L. Koenig scale
        a two-mass model by the larynx's size: its lengths in proportion, its masses as their volume, its springs as
        their tissue's section over its length (the elasticity the same), its damping ratios the same, and so each
        mass's own frequency and the tension law's two pitches inversely as the size; at the group's mean, the file's. */
    #[test]
    fn choristers_masses_by_size() {
        use crate::v24::masses::*;
        let b = bodies();
        let own: [f64; NUM_ANATOMY_PARAMS] = std::array::from_fn(|k| 1.0 + k as f64 / 10.0);
        let men = &b.groups[&b.masses.group];
        for (name, t) in &b.types {
            let c = b.chorister(name, [0.5, 0.5], &own, 220.0, (0.5, 2.0)).unwrap();
            let size = c.masses;
            assert!((size - t.fold_mm / men.fold_mm).abs() < 1e-12, "{name}: {c:?}");
            let (low, high) = (b.chorister(name, [0.0, 0.0], &own, 220.0, (0.5, 2.0)).unwrap(), b.chorister(name, [1.0, 1.0], &own, 220.0, (0.5, 2.0)).unwrap());
            assert!(low.masses < size && size < high.masses && (high.masses / high.folds - size / c.folds).abs() < 1e-12, "{name}");
            let s = b.masses_statics(&OWN_STATICS, size);
            let by = |k: usize| s[k] / OWN_STATICS[k];
            for k in [REST_LENGTH, REST_THICKNESS_1, REST_THICKNESS_2, INLET_LENGTH, OUTLET_LENGTH, SPRING_K_1, SPRING_K_2, CONTACT_SPRING_K_1, CONTACT_SPRING_K_2, COUPLING_SPRING_K] {
                assert!((by(k) - size).abs() < 1e-12, "{name}: static {k} by {}", by(k));
            }
            for k in [MASS_1, MASS_2] {
                assert!((by(k) - size.powi(3)).abs() < 1e-12, "{name}: mass {k} by {}", by(k));
            }
            for (m, k) in [(MASS_1, SPRING_K_1), (MASS_2, SPRING_K_2)] {
                assert!(((by(k) / by(m)).sqrt() * size - 1.0).abs() < 1e-12, "{name}: mass {m}'s own frequency");
            }
            for k in [NATURAL_F0, F0_DIV_Q] {
                assert!((by(k) * size - 1.0).abs() < 1e-12, "{name}: static {k} by {}", by(k));
            }
            assert!(s[DAMPING_RATIO_1] == OWN_STATICS[DAMPING_RATIO_1] && s[DAMPING_RATIO_2] == OWN_STATICS[DAMPING_RATIO_2], "{name}");
        }
        let size = |name: &str| b.chorister(name, [0.5, 0.5], &own, 220.0, (0.5, 2.0)).unwrap().masses;
        assert!(size("soprano") < size("alto") && size("alto") < 1.0 && 1.0 < size("bass"));
        assert_eq!(b.masses_statics(&OWN_STATICS, 1.0), OWN_STATICS);
    }

    /**
        Held within a reach: a bass's measured pharynx, beyond it, at its end, and every draw of its tract keeping its
        pharynx there, the shorter as the draw is lower; a soprano within it drawn as without; a reach without the body's
        own refused; a blend's the narrowest of its speakers'. */
    #[test]
    fn choristers_within_their_reach() {
        let b = bodies();
        let own: [f64; NUM_ANATOMY_PARAMS] = std::array::from_fn(|k| 1.0 + k as f64 / 10.0);
        let reach = (0.95, 1.05);
        let mut last = 0.0;
        for i in 0..=10 {
            let c = b.chorister("bass", [i as f64 / 10.0, 0.5], &own, 120.0, reach).unwrap();
            assert!(c.pharynx_measured > reach.1 && c.pharynx == reach.1, "{c:?}");
            let length = c.pharynx * c.tract;
            assert!(reach.0 - 1e-12 <= length && length <= reach.1 + 1e-12 && length > last, "{i}: {length}");
            last = length;
        }
        let (held, free) = (b.chorister("soprano", [0.2, 0.5], &own, 220.0, (0.85, 1.2)).unwrap(), b.chorister("soprano", [0.2, 0.5], &own, 220.0, (0.5, 2.0)).unwrap());
        assert!((held.tract - free.tract).abs() < 1e-12 && held.pharynx == free.pharynx);
        assert!(b.chorister("bass", [0.5, 0.5], &own, 120.0, (1.01, 1.2)).is_err());
        for (language, by) in &b.reach {
            let narrowest = b.reach_of(language, by.keys().map(String::as_str));
            assert!(by.values().all(|r| r.0 <= narrowest.0 && narrowest.1 <= r.1), "{language}");
        }
        assert_eq!(b.reach_of("la", ["nobody"]), (1.0, 1.0));
        assert_eq!(b.reach_of("tlh", ["JD2"]), (1.0, 1.0));
    }

    /**
        A chorister's height drawn with its tract: its tract, folds and measures as `chorister` draws them whatever its
        height's draw; its height its type's median where its tract's is; over a grid of draws, its height going with
        its tract by its group's r; and a height given drawing its tract about r times it -- a taller singer's tract the
        longer, a median one's its type's. */
    #[test]
    fn a_choristers_height_goes_with_its_tract() {
        let b = bodies();
        const WIDE: (f64, f64) = (0.5, 2.0);
        const GRID: usize = 41;
        let own: [f64; NUM_ANATOMY_PARAMS] = std::array::from_fn(|k| 1.0 + k as f64 / 10.0);
        for (name, t) in &b.types {
            let g = &b.groups[&t.group];
            for (a, f) in [(0.1, 0.7), (0.5, 0.5), (0.93, 0.2)] {
                let drawn = b.chorister(name, [a, f], &own, 220.0, WIDE).unwrap();
                for h in [0.0, 0.3, 1.0] {
                    let c = b.cast(name, [a, f, h], &Given::default(), &own, 220.0, WIDE).unwrap();
                    assert!(c.tract == drawn.tract && c.folds == drawn.folds && c.measures == drawn.measures && c.held.is_empty(), "{name}");
                }
            }
            assert!((b.chorister(name, [0.5, 0.5], &own, 220.0, WIDE).unwrap().height_cm - t.height_cm).abs() < 1e-9, "{name}");
            let mut pairs = Vec::new();
            for i in 0..GRID {
                for j in 0..GRID {
                    let q = |k: usize| (k as f64 + 0.5) / GRID as f64;
                    let c = b.cast(name, [q(i), 0.5, q(j)], &Given::default(), &own, 220.0, WIDE).unwrap();
                    pairs.push((c.tract, c.height_cm));
                }
            }
            let n = pairs.len() as f64;
            let (mx, my) = (pairs.iter().map(|p| p.0).sum::<f64>() / n, pairs.iter().map(|p| p.1).sum::<f64>() / n);
            let cov = pairs.iter().map(|p| (p.0 - mx) * (p.1 - my)).sum::<f64>();
            let r = cov / (pairs.iter().map(|p| (p.0 - mx).powi(2)).sum::<f64>() * pairs.iter().map(|p| (p.1 - my).powi(2)).sum::<f64>()).sqrt();
            assert!((r - g.height_tract_r).abs() < 1e-6, "{name}: r {r} for {}", g.height_tract_r);
            let at = |height: f64| b.cast(name, [0.5, 0.5, 0.5], &Given { height_cm: Some(height), ..Given::default() }, &own, 220.0, WIDE).unwrap();
            assert!((at(t.height_cm).tract - 1.0).abs() < 1e-9, "{name}");
            let (short, tall) = (at(t.height_cm - 2.0 * t.height_sd_cm), at(t.height_cm + 2.0 * t.height_sd_cm));
            assert!(short.tract < 1.0 && 1.0 < tall.tract && tall.height_cm == t.height_cm + 2.0 * t.height_sd_cm, "{name}: {short:?} {tall:?}");
            let edge = normal_quantile(b.within.1);
            assert!(at(t.height_cm + 50.0 * t.height_sd_cm).tract <= 1.0 + edge * g.tract_spread + 1e-12, "{name}: within its type's span");
        }
    }

    /**
        Features given in their units: a tract and folds as asked within their type's span, their lengths said; asked
        beyond it, held at its end and said; a tract asked beyond the body's reach held there; a height given and the
        tract given, both as asked; the asking read and refused as it should be. */
    #[test]
    fn a_choristers_features_given() {
        let b = bodies();
        const WIDE: (f64, f64) = (0.5, 2.0);
        let own: [f64; NUM_ANATOMY_PARAMS] = std::array::from_fn(|k| 1.0 + k as f64 / 10.0);
        let t = &b.types["tenor"];
        let given = |text: &str| Given::parse(text).unwrap();
        let c = b.cast("tenor", [0.5, 0.5, 0.5], &given(&format!("tract={},folds=19", t.tract_mm + 2.0)), &own, 220.0, WIDE).unwrap();
        assert!((c.tract_mm - t.tract_mm - 2.0).abs() < 1e-9 && c.folds_mm == 19.0 && c.held.is_empty(), "{c:?}");
        let c = b.cast("tenor", [0.5, 0.5, 0.5], &given("height=190,tract=150,folds=30"), &own, 220.0, WIDE).unwrap();
        let edges = (normal_quantile(b.within.0), normal_quantile(b.within.1));
        assert!(c.height_cm == 190.0 && (c.folds_mm - (t.fold_mm + edges.1 * t.fold_sd_mm)).abs() < 1e-12, "{c:?}");
        assert!((c.tract - (1.0 + edges.0 * b.groups[&t.group].tract_spread)).abs() < 1e-12 && c.held.len() == 2 && c.held.iter().all(|h| h.contains("a tenor's measured span")), "{c:?}");
        let alto = b.cast("alto", [0.5, 0.5, 0.5], &given("folds=1"), &own, 220.0, WIDE).unwrap();
        assert!(alto.held.len() == 1 && alto.held[0].ends_with("an alto's measured span"), "{alto:?}");
        let held = b.cast("bass", [0.5, 0.5, 0.5], &given("tract=180"), &own, 120.0, (0.95, 1.05)).unwrap();
        assert!(held.pharynx == 1.05 && held.tract == 1.0 && held.held.len() == 1 && held.held[0].contains("reach"), "{held:?}");
        assert_eq!(given(" height = 170 "), Given { height_cm: Some(170.0), ..Given::default() });
        for wrong in ["weight=80", "height=-3", "height", "tract=nothing"] {
            assert!(Given::parse(wrong).is_err(), "{wrong}");
        }
    }

    /**
        A chorister asked for as a singer's (`anatomy=singer,...`) is laid with every measure as drawn, M01's larynx 4.6
        cm wide where 2.4 allows 3.5 among them; the same measures asked for plainly are held in 2.4's ranges. */
    #[test]
    fn a_chorister_is_laid_as_drawn() {
        use crate::blend::{synthesis_home, voices_file, Voices};
        use crate::v24::anatomy::{asked, of, ANATOMY_PARAMS, LARYNX_WIDTH};
        use crate::v24::speaker::Speaker;
        let voices = Voices::read(&voices_file()).unwrap();
        let file = voices.file(&synthesis_home(), "M01").unwrap();
        if !std::path::Path::new(&file).exists() {
            eprintln!("skipped: M01's file is not on this machine ({file})");
            return;
        }
        let body = Speaker::read(&file).unwrap();
        let c = bodies().chorister("bass", [0.3, 0.7], &of(&body.tract), 120.0, (0.5, 2.0)).unwrap();
        let measures = c.measures.iter().map(|x| x.to_string()).collect::<Vec<_>>().join(",");
        let laid = |text: &str| {
            let a = asked(text).unwrap().unwrap();
            let mut tract = body.tract.clone();
            let x = a.lay(&mut tract, &body.tract);
            (x, of(&tract))
        };
        let (x, read) = laid(&format!("singer,{measures}"));
        for k in 0..NUM_ANATOMY_PARAMS {
            assert!(x[k] == c.measures[k] && (read[k] - c.measures[k]).abs() < 1e-9, "{}: {} laid, {} read, {} drawn", ANATOMY_PARAMS[k].key, x[k], read[k], c.measures[k]);
        }
        assert!(c.measures[LARYNX_WIDTH] > ANATOMY_PARAMS[LARYNX_WIDTH].max, "M01's larynx is no longer wider than 2.4 allows");
        let (x, read) = laid(&measures);
        assert!(x[LARYNX_WIDTH] == ANATOMY_PARAMS[LARYNX_WIDTH].max && (read[LARYNX_WIDTH] - x[LARYNX_WIDTH]).abs() < 1e-9);
    }

    /**
        A chorister's folds written into its file (as vtl-blend writes them) are read back from it to the last bit,
        W02's man's masses given a soprano's size; the rest of the file as it was. And the engine moves by the air the
        folds the chorister was cast with, whatever its speaker's: until 30 December 2026 it took their size from the
        speaker's own length, so that a drawn tenor sang on folds a sixteenth too long, an alto an eighth too short.
        (The tension law's two pitches are left out: the law from measured larynges lays its own.) */
    #[test]
    fn a_choristers_folds_travel_in_its_file() {
        use crate::blend::{synthesis_home, voices_file, write, Voices};
        use crate::v24::anatomy::of;
        use crate::v24::masses::{F0_DIV_Q, NATURAL_F0};
        use crate::v24::setup::{lay_body, masses_asked};
        use crate::v24::speaker::{set_folds_at_rest, set_triangular_statics, Speaker};
        let voices = Voices::read(&voices_file()).unwrap();
        let file = voices.file(&synthesis_home(), "W02").unwrap();
        if !std::path::Path::new(&file).exists() {
            eprintln!("skipped: W02's file is not on this machine ({file})");
            return;
        }
        let body = Speaker::read(&file).unwrap();
        let own = body.triangular.as_ref().unwrap().masses.statics;
        let c = bodies().chorister("soprano", [0.5, 0.3], &of(&body.tract), 220.0, (0.5, 2.0)).unwrap();
        let statics = bodies().masses_statics(&own, c.masses);
        let mut root = body.root.clone();
        set_triangular_statics(&mut root, &statics).unwrap();
        let read = Speaker::parse(&write(&root)).unwrap();
        assert_eq!(read.triangular.as_ref().unwrap().masses.statics, statics);
        assert!(statics[NATURAL_F0] > own[NATURAL_F0]);
        let (mut other, mut again) = (body.root.clone(), root.clone());
        set_triangular_statics(&mut other, &own).unwrap();
        set_triangular_statics(&mut again, &own).unwrap();
        assert_eq!(write(&other), write(&again), "only the masses' statics differ");
        let asked = ["acoustics=vocalwind", "masses=exact", "tension=measured"].map(str::to_string);
        for name in bodies().types.keys() {
            let c = bodies().chorister(name, [0.5, 0.3], &of(&body.tract), 220.0, (0.5, 2.0)).unwrap();
            let mut root = body.root.clone();
            set_folds_at_rest(&mut root, [c.rest_length, c.rest_f0]).unwrap();
            let mut read = Speaker::parse(&write(&root)).unwrap();
            lay_body(&mut read, &asked, &masses_asked(&asked).unwrap(), &file).unwrap();
            let (moved, cast) = (read.glottis.masses.unwrap().statics, bodies().masses_statics(&own, c.masses));
            let folds = (0..NUM_STATIC_PARAMS).filter(|k| ![NATURAL_F0, F0_DIV_Q].contains(k));
            folds.for_each(|k| assert!((moved[k] / cast[k] - 1.0).abs() < 1e-12, "{name}'s {}: {}, cast with {}", NAMES[k], moved[k], cast[k]));
        }
    }

    /// A singer asked by a body's name has that body's muscles and told tension so far over its own rest pitch as they were found over that body's, its pitch held only where that is asked too; no body's name is refused.
    #[test]
    fn a_singer_named_a_bodys_table_reads_it_from_its_own_rest_pitch() {
        use crate::blend::{synthesis_home, voices_file, write, Voices};
        use crate::v24::glottis::REST_F0;
        use crate::v24::setup::{lay_body, masses_asked};
        use crate::v24::speaker::{set_folds_at_rest, Speaker};
        let voices = Voices::read(&voices_file()).unwrap();
        let file = voices.file(&synthesis_home(), "W02").unwrap();
        if !std::path::Path::new(&file).exists() {
            eprintln!("skipped: W02's file is not on this machine ({file})");
            return;
        }
        let body = Speaker::read(&file).unwrap();
        let found = crate::muscles::File::open().unwrap();
        let laid = |rest: f64, asked: &[&str]| {
            let asked: Vec<String> = ["acoustics=vocalwind", "masses=exact", "tension=measured", "section=measured"].iter().chain(asked).map(|s| s.to_string()).collect();
            let mut root = body.root.clone();
            set_folds_at_rest(&mut root, [1.0, rest]).unwrap();
            let mut read = Speaker::parse(&write(&root)).unwrap();
            lay_body(&mut read, &asked, &masses_asked(&asked)?, &file).map(|_| (read.glottis.statics[REST_F0].x, read.glottis.masses.unwrap()))
        };
        for rest in [180.0, 240.0] {
            let (rest_hz, folds) = laid(rest, &["muscles=W02"]).unwrap();
            assert!(folds.hold.is_none() && folds.map.is_some());
            let law = folds.measured.unwrap();
            for note in &found.speakers["W02"].notes {
                let [ta, lc] = law.muscles.as_ref().unwrap().at(rest_hz * musebots_registry::pitch::semitone_ratio(note.st), note.register);
                assert!((ta - note.ta).abs() < 1e-9 && (lc - note.lc).abs() < 1e-9, "{rest} Hz, {note:?}: {ta}, {lc}");
            }
            assert!(laid(rest, &["muscles=W02", "pitchhold=1"]).unwrap().1.hold.is_some());
        }
        assert!(laid(240.0, &["muscles=nobody"]).err().unwrap().contains("no body's"));
    }
}
