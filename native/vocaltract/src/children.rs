/*
    Children as speakers, and a body's folds at an age (the owner, 17 November 2026, of the live voice set to 8.5 years:
    "credible as normal only in the most remote, pubescent sense"; 18 November, of setting children's pitch from measured
    children: "yes proceed, but add children (composite or specific individuals) as speakers within the space, according
    to the system we've been using"). A child is a speaker file like any other, weighed with the others by a blend
    (src/blend.rs): a composite of the children of one age and sex that one study measured, made from the adult speakers
    of its sex (voices/speakers.json: an entry with a `child`). Its tract is VocalTractLab 2.4's growth curves at its age
    and sex, laid as 2.4 lays them, every shape carried (src/v24/anatomy.rs). Its vowels are then tuned on the engine
    itself (src/carry.rs tune): each one's first three resonances brought to the adult's own times what children of that
    age and sex were measured to have over the same study's adults, by the measured vowels nearest it. Its folds are laid
    as a body's are at an age: their length as measured in living children, their rest pitch children's measured speaking
    pitch, the rest scaled from the adult's own. The measurements are voices/measured-children.json, the rules
    voices/children.json; the tuned shapes are kept under voices/children/ with what each reached (`fit`), and a child's
    file is made from them in seconds wherever it is asked for (`write`, `ensure`). vtl-child runs it. */
use crate::blend::{self, Voices};
use crate::carry;
use crate::v24::anatomy::{self, NUM_ANATOMY_PARAMS};
use crate::v24::glottis::{Glottis2025, CHINK_AREA, CHINK_LENGTH, FREQUENCY, LOWER_END_X, REST_F0, REST_LENGTH, REST_THICKNESS, UPPER_END_X};
use crate::v24::speaker::Speaker;
use crate::v24::tract::{VocalTract, NUM_PARAMS};
use crate::xml::Node;
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;
use std::sync::OnceLock;

/// The first resonances a vowel is tuned by.
const FORMANTS: usize = 3;
/// Cents in an octave.
const OCTAVE_CENTS: f64 = 1200.0;

/// voices/measured-children.json: what was measured of children's voices.
#[derive(Debug, Deserialize)]
pub struct Measured {
    pub formants: Formants,
    pub folds: MeasuredFolds,
}

/**
    Speaking pitch and the first three formants of ten vowels, by sex and age (Lee, Potamianos & Narayanan 1999).

    `adult_years`: The age its adults stand for (years): a measure by age is theirs from there. */
#[derive(Debug, Deserialize)]
pub struct Formants {
    pub adult_years: f64,
    pub male: BTreeMap<String, BTreeMap<String, Cell>>,
    pub female: BTreeMap<String, BTreeMap<String, Cell>>,
}

/// A vowel at an age: each measure's [mean, standard deviation] across its tokens (Hz).
#[derive(Debug, Deserialize)]
pub struct Cell {
    #[serde(rename = "F0")]
    pub f0: [f64; 2],
    #[serde(rename = "F1")]
    pub f1: [f64; 2],
    #[serde(rename = "F2")]
    pub f2: [f64; 2],
    #[serde(rename = "F3")]
    pub f3: [f64; 2],
}

impl Cell {
    fn formants(&self) -> [f64; FORMANTS] {
        [self.f1[0], self.f2[0], self.f3[0]]
    }
}

/// The folds' membranous length by sex: each group measured, its years and its mean (mm; Rogers et al. 2014).
#[derive(Debug, Deserialize)]
pub struct MeasuredFolds {
    pub membranous_mm: BTreeMap<String, Vec<Group>>,
}

#[derive(Debug, Deserialize)]
pub struct Group {
    pub years: [f64; 2],
    pub mean: f64,
}

/// voices/children.json: how a child is made a speaker, and a body's folds laid at an age.
#[derive(Debug, Deserialize)]
pub struct Rules {
    pub folds: FoldRules,
    pub vowels: VowelRules,
}

/// `thickness_cm_a_cm`: The folds' thickness against their length (cm a cm), where no child's was measured.
#[derive(Debug, Deserialize)]
pub struct FoldRules {
    pub thickness_cm_a_cm: f64,
}

/**
    `nearest`: How many of the measured vowels nearest a speaker's own give its ratios.

    `same_cents`: A vowel this near a measured one (cents, over its first two resonances) takes that one's.

    `rhotic`: The measured vowels that are r-coloured.

    `held`: The tract's parameters a vowel keeps as carried, by name.

    `open_step`: The share of the way toward the neutral tract a shape carried too narrow is opened by at a time.

    `top_hz`: The resonances sought below it (Hz). */
#[derive(Debug, Deserialize)]
pub struct VowelRules {
    pub nearest: usize,
    pub same_cents: f64,
    pub rhotic: Vec<String>,
    pub held: Vec<String>,
    pub open_step: f64,
    pub top_hz: f64,
}

/**
    A child among the speakers (voices/speakers.json `child`): its sex ("male" or "female"), its years, the adult
    speakers it is made from and their weights, and the file of its tuned vowels under this crate. */
#[derive(Clone, Debug, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct Child {
    pub sex: String,
    pub years: f64,
    pub from: BTreeMap<String, f64>,
    pub shapes: String,
}

impl Child {
    fn male(&self) -> bool {
        self.sex == "male"
    }
    fn asked(&self) -> String {
        self.from.iter().map(|(id, w)| format!("{id}={w}")).collect::<Vec<_>>().join(",")
    }
}

fn read<T: for<'a> Deserialize<'a>>(file: &str) -> T {
    let path = format!("{}/voices/{file}", crate::home());
    let text = std::fs::read_to_string(&path).unwrap_or_else(|e| panic!("{path}: {e}"));
    serde_json::from_str(&text).unwrap_or_else(|e| panic!("{path}: {e}"))
}

/// The measurements, read once.
pub fn measured() -> &'static Measured {
    static MEASURED: OnceLock<Measured> = OnceLock::new();
    MEASURED.get_or_init(|| read("measured-children.json"))
}

/// The rules, read once.
pub fn rules() -> &'static Rules {
    static RULES: OnceLock<Rules> = OnceLock::new();
    RULES.get_or_init(|| read("children.json"))
}

impl Formants {
    /// Its groups by age, the adults' at `adult_years`.
    fn ages(&self, male: bool) -> Vec<(f64, &BTreeMap<String, Cell>)> {
        let table = if male { &self.male } else { &self.female };
        let mut ages: Vec<_> = table.iter().map(|(age, group)| (age.parse::<f64>().unwrap_or(self.adult_years), group)).collect();
        ages.sort_by(|a, b| a.0.total_cmp(&b.0));
        ages
    }

    /**
        A measure at an age: its groups' joined straight, the youngest's under them and the adults' from their age --
        or `adults`, where another value stands for theirs. */
    fn at(&self, male: bool, years: f64, adults: Option<f64>, of: impl Fn(&BTreeMap<String, Cell>) -> f64) -> f64 {
        let ages = self.ages(male);
        let value = |k: usize| if k + 1 == ages.len() { adults.unwrap_or_else(|| of(ages[k].1)) } else { of(ages[k].1) };
        if years <= ages[0].0 {
            return value(0);
        }
        for k in 1..ages.len() {
            if years <= ages[k].0 {
                let share = (years - ages[k - 1].0) / (ages[k].0 - ages[k - 1].0);
                return value(k - 1) + share * (value(k) - value(k - 1));
            }
        }
        value(ages.len() - 1)
    }

    /**
        The speaking pitch at an age (Hz): the mean over the vowels of each one's mean F0; from the oldest children
        toward `own`, a speaker's own, at the adults' age. */
    pub fn speaking_hz(&self, male: bool, years: f64, own: f64) -> f64 {
        self.at(male, years, Some(own), |group| group.values().map(|c| c.f0[0]).sum::<f64>() / group.len() as f64)
    }

    /**
        What children of an age have over the study's adults of their sex, vowel by vowel: each measured vowel's name,
        the adults' first three formants (Hz), and the children's over them. */
    pub fn ratios(&self, male: bool, years: f64) -> Vec<(String, [f64; FORMANTS], [f64; FORMANTS])> {
        let ages = self.ages(male);
        let adults = ages.last().expect("its adults").1;
        adults
            .iter()
            .map(|(vowel, cell)| {
                let adult = cell.formants();
                let child: [f64; FORMANTS] = std::array::from_fn(|k| self.at(male, years, None, |group| group[vowel].formants()[k]));
                (vowel.clone(), adult, std::array::from_fn(|k| child[k] / adult[k]))
            })
            .collect()
    }
}

impl MeasuredFolds {
    /**
        The folds' membranous length at an age (cm): the straight line through the groups measured of that sex, each at
        the middle of its years. */
    // (mm made cm.)
    pub fn membranous_cm(&self, male: bool, years: f64) -> f64 {
        let groups = &self.membranous_mm[if male { "male" } else { "female" }];
        let (first, last) = (&groups[0], &groups[groups.len() - 1]);
        let middle = |g: &Group| (g.years[0] + g.years[1]) / 2.0;
        (first.mean + (last.mean - first.mean) * (years - middle(first)) / (middle(last) - middle(first))) / 10.0
    }
}

/// A body's folds at an age: the geometric glottis's four static parameters.
#[derive(Clone, Copy, Debug, Deserialize, Serialize, PartialEq)]
pub struct FoldsAt {
    pub rest_length_cm: f64,
    pub rest_f0_hz: f64,
    pub rest_thickness_cm: f64,
    pub chink_length_cm: f64,
}

/**
    The folds of a body of `years` and a sex, made from a speaker whose own are `own`: their length the measured line's,
    no longer than its own; their rest pitch the measured speaking pitch, toward its own at the adults' age; their
    thickness from its own by the rule's slope against their length; their chink's length with theirs. An adult's are
    its own. */
pub fn folds_at(years: f64, male: bool, own: &FoldsAt) -> FoldsAt {
    let (measured, rules) = (measured(), rules());
    let rest_length_cm = measured.folds.membranous_cm(male, years).min(own.rest_length_cm);
    FoldsAt {
        rest_length_cm,
        rest_f0_hz: measured.formants.speaking_hz(male, years, own.rest_f0_hz),
        rest_thickness_cm: own.rest_thickness_cm + rules.folds.thickness_cm_a_cm * (rest_length_cm - own.rest_length_cm),
        chink_length_cm: own.chink_length_cm * (rest_length_cm / own.rest_length_cm),
    }
}

/// A glottis's own folds.
pub fn folds_of(glottis: &Glottis2025) -> FoldsAt {
    let s = |k: usize| glottis.statics[k].x;
    FoldsAt { rest_length_cm: s(REST_LENGTH), rest_f0_hz: s(REST_F0), rest_thickness_cm: s(REST_THICKNESS), chink_length_cm: s(CHINK_LENGTH) }
}

/**
    Folds laid on a glottis: its four static parameters, and each of its shapes and its neutral values brought with
    them -- its pitch by the rest pitches' ratio, its rest gaps at the vocal processes by the lengths', its chink's area by their square, so that
    the folds' angle is kept and they meet over the same share of their length at the same pressure (the glottis's swing
    goes with its rest length: src/v24/glottis.rs calc_geometry). */
/*
    (Its neutral values with them: its neutral pitch its folds' rest pitch, its neutral gaps and chink gone with
    their size. Left the model's -- a man's -- a boy of eight's glottis at its neutral values stood twice as far
    open for its folds as a man's: on the engine his /a/ had its first harmonic 7 dB over its second, where
    recorded boys' stands 6 under and his own modal shape's level with it.) */
pub fn lay_folds(glottis: &mut Glottis2025, to: &FoldsAt) {
    let own = folds_of(glottis);
    if own == *to {
        return;
    }
    let (length, pitch) = (to.rest_length_cm / own.rest_length_cm, to.rest_f0_hz / own.rest_f0_hz);
    for (k, v) in [(REST_LENGTH, to.rest_length_cm), (REST_F0, to.rest_f0_hz), (REST_THICKNESS, to.rest_thickness_cm), (CHINK_LENGTH, to.chink_length_cm)] {
        glottis.statics[k].x = v;
    }
    for (_, shape) in glottis.shapes.iter_mut() {
        shape[FREQUENCY] *= pitch;
        shape[LOWER_END_X] *= length;
        shape[UPPER_END_X] *= length;
        shape[CHINK_AREA] *= length * length;
    }
    glottis.control[FREQUENCY].neutral = to.rest_f0_hz;
    for k in [LOWER_END_X, UPPER_END_X] {
        glottis.control[k].neutral *= length;
    }
    glottis.control[CHINK_AREA].neutral *= length * length;
    glottis.calc_geometry();
}

/// A body's folds laid at an age and sex (vtl-stream anatomy=age,...; the growth curves lay its tract: anatomy.rs).
pub fn lay_folds_at(glottis: &mut Glottis2025, years: f64, male: bool) -> FoldsAt {
    let to = folds_at(years, male, &folds_of(glottis));
    lay_folds(glottis, &to);
    to
}

/**
    The airways the growth curves leave the adult's, brought with the tract an age is laid on (`reference`: the speaker
    as it was), each by what the curves give that age and sex of an adult of the sex (anatomy::from_age at the adults'
    age, voices/measured-children.json `adult_years`): the piriform fossa with the larynx -- its length by the larynx's
    length's ratio, its volume by that and the square of the larynx's width's --, the nasal cavity by the palate's
    length's (hard and soft together), the subglottal cavity by the whole tract's (the palate's, the pharynx's and the
    larynx's lengths together). None of a child's was measured to hand; an adult's fossa on a child's larynx is a
    third of its pharynx (voices/children.json `airways`). An adult's are its own. */
pub fn lay_airways(tract: &mut VocalTract, reference: &VocalTract, years: f64, male: bool) {
    use anatomy::{HARD_PALATE_LENGTH, LARYNX_LENGTH, LARYNX_WIDTH, MONTHS_A_YEAR, PHARYNX_LENGTH, SOFT_PALATE_LENGTH};
    let adult_years = measured().formants.adult_years;
    if years >= adult_years {
        return;
    }
    let months = |years: f64| (years * MONTHS_A_YEAR as f64).round() as i32;
    let (now, grown) = (anatomy::from_age(months(years), male), anatomy::from_age(months(adult_years), male));
    let ratio = |measures: &[usize]| measures.iter().map(|&k| now[k]).sum::<f64>() / measures.iter().map(|&k| grown[k]).sum::<f64>();
    let (larynx, width) = (ratio(&[LARYNX_LENGTH]), ratio(&[LARYNX_WIDTH]));
    let (a, o) = (&mut tract.anatomy, &reference.anatomy);
    a.piriform_fossa_length_cm = o.piriform_fossa_length_cm * larynx;
    a.piriform_fossa_volume_cm3 = o.piriform_fossa_volume_cm3 * larynx * width * width;
    a.nasal_cavity_length_cm = o.nasal_cavity_length_cm * ratio(&[HARD_PALATE_LENGTH, SOFT_PALATE_LENGTH]);
    a.subglottal_cavity_length_cm = o.subglottal_cavity_length_cm * ratio(&[HARD_PALATE_LENGTH, SOFT_PALATE_LENGTH, PHARYNX_LENGTH, LARYNX_LENGTH]);
}

/**
    A vowel tuned for a child: the adult's resonances, the measured ratios it took, its goal, what its carried shape
    had (Hz; cents against the goal), how far that shape was opened toward the neutral tract before it was tuned (a
    share: 0, as carried), what its tuned shape reached, how far its parameters moved from where it was tuned from (the
    root mean square of their shares of their ranges), its least closable area (cm2), the tuner's steps, whether each
    resonance came within languages/carry.json's `kept_within_cents` of its goal, and its parameters -- the tuned
    shape's, or, where the tuner could not start, the shape it was to start from. */
#[derive(Clone, Debug, Deserialize, Serialize)]
pub struct Vowel {
    pub name: String,
    pub adult_hz: Vec<f64>,
    pub ratio: Vec<f64>,
    pub goal_hz: Vec<f64>,
    pub carried_hz: Vec<f64>,
    pub carried_cents: Vec<f64>,
    pub opened: f64,
    pub tuned_hz: Vec<f64>,
    pub cents: Vec<f64>,
    pub moved: f64,
    pub least_cm2: f64,
    pub steps: usize,
    pub within: bool,
    pub params: BTreeMap<String, f64>,
}

/**
    A child as fitted (voices/children/<id>.json): what it is, its anatomy as asked of the growth curves and as laid,
    its neutral tract's length and the adult's it is made from (cm), the narrowest a vowel of its may be (cm2: the
    tuner's share of the adult's narrowest vowel's least closable area at the child's size), its folds, and its vowels. */
#[derive(Clone, Debug, Deserialize, Serialize)]
pub struct Fitted {
    pub about: String,
    pub id: String,
    pub child: Child,
    pub anatomy_asked: Vec<f64>,
    pub anatomy_laid: Vec<f64>,
    pub tract_cm: f64,
    pub adult_tract_cm: f64,
    pub narrowest_cm2: f64,
    pub folds: FoldsAt,
    pub vowels: Vec<Vowel>,
}

/**
    A child's start: the adult it is made from (its speakers weighed), and that adult with the child's anatomy laid
    and its folds. */
struct Start {
    child: Child,
    adult: Speaker,
    tract: VocalTract,
    glottis: Glottis2025,
    asked: [f64; NUM_ANATOMY_PARAMS],
}

/*
    (Each carried shape held in its parameters' new ranges: 2.4 carries a shape and its ranges apart, and leaves
    some shapes' hyoid a little under its lowest -- which its tract then draws at the asked height the first time
    and at the lowest the next (calc_surfaces: its limited values taken before it restricts them). A speaker's own
    shapes lie in their ranges, and a child's are written so.) */
fn start(voices: &Voices, synthesis: &str, id: &str) -> Result<Start, String> {
    let entry = voices.speakers.get(id).ok_or_else(|| format!("no speaker {id}"))?;
    let child = entry.child.clone().ok_or_else(|| format!("{id} is no child: voices/speakers.json gives it no `child`"))?;
    if child.sex != "male" && child.sex != "female" {
        return Err(format!("{id}: its sex is {}: male or female", child.sex));
    }
    if let Some(from) = child.from.keys().find(|from| voices.speakers.get(*from).map_or(true, |s| s.child.is_some())) {
        return Err(format!("{id}: it is made from {from}, which is no measured speaker"));
    }
    let adult = Speaker::parse(&voices.blend_text(synthesis, &child.asked())?)?;
    let asked = anatomy::from_age((child.years * 12.0).round() as i32, child.male());
    let mut tract = adult.tract.clone();
    anatomy::set_for(&asked, &mut tract, &adult.tract);
    lay_airways(&mut tract, &adult.tract, child.years, child.male());
    let VocalTract { shapes, param, .. } = &mut tract;
    for (_, shape) in shapes.iter_mut() {
        for (v, p) in shape.iter_mut().zip(param.iter()) {
            *v = v.clamp(p.min, p.max);
        }
    }
    let mut glottis = adult.glottis.clone();
    lay_folds_at(&mut glottis, child.years, child.male());
    Ok(Start { child, adult, tract, glottis, asked })
}

/// A tract's length along its tube for a shape (cm).
fn length_cm(tract: &mut VocalTract, shape: &[f64; NUM_PARAMS]) -> f64 {
    tract.calculate(shape);
    tract.tube().length_cm.iter().sum()
}

/**
    A child's vowels tuned on the engine (above) -> what is kept of it; `only`, where any are named, those vowels alone
    (a trial: a child's file is made from all of them). */
/*
    (An area goes with the square of a length: what an adult's constriction is on a tract this much shorter.)

    (The adult's vowels as it has them: each one's first resonances, and its narrowest place.)

    (No vowel of the child's narrower than the tuner's share of what the adult's narrowest vowel is at the child's
    size: the tuner's own bound on a carried shape, languages/carry.json `least_area_share`, taken once for the
    child from the adult's narrowest vowel. A child's close rounded vowels reach their goals a little narrower
    than the adult's own at its size -- a boy of 8's /u/ at 0.11 cm2 where the men's narrowest vowel, so brought,
    has 0.14 -- and a child's breath, through folds a third the area, stirs less noise in as narrow a place. 2.4
    carries a shape's parameters, not its areas, and a close vowel's tongue can meet a child's palate: a shape
    carried narrower than the bound, or with fewer resonances than its goal, is opened toward the neutral tract by
    the least share that frees it, and tuned from there.)

    (The adult's vowels as this tract carries them, each with its rounding: what a tuned vowel's parameters stay
    within.)

    (Each parameter within what the adult's own vowels span on this tract, the lips within its own rounding's:
    carry::reasonable_bounds. A goal out of their reach is missed, and said.)

    (Said as it goes, for whoever watches a run: its answer is the whole of it, at its end.)

    (The tuner could not start: the shape it was to start from stands, said.) */
pub fn fit(voices: &Voices, synthesis: &str, id: &str, only: &[String]) -> Result<Fitted, String> {
    let Start { child, mut adult, mut tract, glottis, asked } = start(voices, synthesis, id)?;
    let (rules, tuning) = (rules(), &carry::settings().tune);
    let ratios = measured().formants.ratios(child.male(), child.years);
    let held: Vec<usize> = rules.vowels.held.iter().map(|name| tract.param.iter().position(|p| &p.name == name).ok_or_else(|| format!("voices/children.json holds {name}, which is no parameter of the tract"))).collect::<Result<_, _>>()?;
    let names: Vec<String> = adult.tract.param.iter().map(|p| p.name.clone()).collect();
    let neutral: [f64; NUM_PARAMS] = std::array::from_fn(|k| tract.param[k].neutral);
    let adult_neutral: [f64; NUM_PARAMS] = std::array::from_fn(|k| adult.tract.param[k].neutral);
    let (tract_cm, adult_tract_cm) = (length_cm(&mut tract, &neutral), length_cm(&mut adult.tract, &adult_neutral));
    let areas = (tract_cm / adult_tract_cm).powi(2);
    let resonances = |tract: &mut VocalTract, shape: &[f64; NUM_PARAMS]| -> (Vec<f64>, f64) {
        tract.calculate(shape);
        let tube = tract.tube();
        (carry::resonances_fine(&tube, rules.vowels.top_hz), carry::least_closable_area(&tube))
    };
    let cents = |hz: &[f64], goal: &[f64]| -> Vec<f64> { hz.iter().zip(goal).map(|(f, g)| OCTAVE_CENTS * (f / g).log2()).collect() };
    let whole = |cents: &[f64]| cents.iter().map(|c| format!("{c:.0}")).collect::<Vec<_>>().join(" ");
    let mut vowels = Vec::new();
    let mut adults = Vec::new();
    for (name, shape) in adult.tract.shapes.clone().iter().filter(|(name, _)| blend::is_vowel_shape(name)) {
        let (hz, narrowest) = resonances(&mut adult.tract, shape);
        if hz.len() < FORMANTS {
            return Err(format!("{id}: the adult's /{name}/ has {} resonances under {} Hz", hz.len(), rules.vowels.top_hz));
        }
        adults.push((name.clone(), hz[..FORMANTS].to_vec(), narrowest));
    }
    let least = tuning.least_area_share * areas * adults.iter().map(|(_, _, narrowest)| *narrowest).fold(f64::INFINITY, f64::min);
    let ranges = carry::whole_ranges(&tract);
    let carried_vowels: Vec<([f64; NUM_PARAMS], Option<f64>)> = tract.shapes.iter().filter(|(name, _)| blend::is_vowel_shape(name)).map(|(name, shape)| (*shape, blend::vowel_rounding(name))).collect();
    for (name, adult_hz, _) in adults.iter().filter(|(name, _, _)| only.is_empty() || only.contains(name)) {
        let ratio = ratio_for(&ratios, adult_hz, blend::is_rhotic_shape(name), &rules.vowels);
        let goal_hz: Vec<f64> = adult_hz.iter().zip(&ratio).map(|(f, r)| f * r).collect();
        let carried = tract.shape(name).ok_or_else(|| format!("{id}: its tract has no /{name}/"))?;
        let (carried_hz, _) = resonances(&mut tract, &carried);
        let carried_hz: Vec<f64> = carried_hz.into_iter().take(FORMANTS).collect();
        let carried_cents = cents(&carried_hz, &goal_hz);
        let (mut from, mut opened) = (carried, 0.0);
        loop {
            let (hz, narrowest) = resonances(&mut tract, &from);
            if (hz.len() >= FORMANTS && narrowest >= least) || opened >= 1.0 {
                break;
            }
            opened = (opened + rules.vowels.open_step).min(1.0);
            from = std::array::from_fn(|k| carried[k] + opened * (neutral[k] - carried[k]));
        }
        let bounds = carry::reasonable_bounds(&ranges, &carried_vowels, blend::vowel_rounding(name), &from);
        let tuned = carry::tune(&mut tract, &from, &goal_hz, least, tuning, rules.vowels.top_hz, &held, None, &bounds);
        let params = |p: &[f64; NUM_PARAMS]| names.iter().cloned().zip(p.iter().copied()).collect::<BTreeMap<_, _>>();
        vowels.push(match tuned {
            Ok(t) => {
                let at: Vec<String> = (0..NUM_PARAMS).filter(|k| !held.contains(k) && (t.params[*k] <= bounds[*k].0 || t.params[*k] >= bounds[*k].1)).map(|k| format!("{} {}", names[k], if t.params[k] <= bounds[k].0 { "low" } else { "high" })).collect();
                eprintln!("{id} /{name}/: {} cents from its goal (as carried {}{}), {} steps; at its bounds: {}", whole(&t.cents), whole(&carried_cents), if opened > 0.0 { format!("; opened by {opened:.2}") } else { String::new() }, t.steps, if at.is_empty() { "none".to_string() } else { at.join(", ") });
                let within = t.cents.iter().all(|c| c.abs() <= tuning.kept_within_cents);
                Vowel { name: name.clone(), adult_hz: adult_hz.clone(), ratio, goal_hz, carried_hz, carried_cents, opened, tuned_hz: t.resonances_hz, cents: t.cents, moved: t.moved, least_cm2: t.least_area_cm2, steps: t.steps, within, params: params(&t.params) }
            }
            Err(e) => {
                let (hz, narrowest) = resonances(&mut tract, &from);
                let hz: Vec<f64> = hz.into_iter().take(FORMANTS).collect();
                let off = cents(&hz, &goal_hz);
                eprintln!("{id} /{name}/: not tuned, {} cents from its goal as it stands (as carried {}; opened by {opened:.2}): {e}", whole(&off), whole(&carried_cents));
                Vowel { name: name.clone(), adult_hz: adult_hz.clone(), ratio, goal_hz, carried_hz, carried_cents, opened, tuned_hz: hz, cents: off, moved: 0.0, least_cm2: narrowest, steps: 0, within: false, params: params(&from) }
            }
        });
    }
    Ok(Fitted {
        about: format!("{id}'s vowels as vtl-child fit tuned them (src/children.rs; voices/children.json has the rules, voices/measured-children.json the measurements): each vowel's first three resonances on the engine -- the adult's own, the measured ratios it took, its goal, what its carried shape had, how far that was opened before it was tuned, what its tuned shape reached (cents against the goal) -- and its parameters, which its speaker file is made with."),
        id: id.to_string(),
        child,
        anatomy_asked: asked.to_vec(),
        anatomy_laid: anatomy::of(&tract).to_vec(),
        tract_cm,
        adult_tract_cm,
        narrowest_cm2: least,
        folds: folds_of(&glottis),
        vowels,
    })
}

/**
    The ratios a vowel takes: those of the measured vowels nearest the adult's own in the logarithms of its first two
    resonances, each weighed by the inverse of its distance's square -- a rhotic shape among the rhotic ones alone, any
    other among the rest. */
fn ratio_for(ratios: &[(String, [f64; FORMANTS], [f64; FORMANTS])], adult_hz: &[f64], rhotic: bool, rules: &VowelRules) -> Vec<f64> {
    let mut near: Vec<(f64, &[f64; FORMANTS])> = ratios
        .iter()
        .filter(|(vowel, _, _)| rules.rhotic.contains(vowel) == rhotic)
        .map(|(_, adult, ratio)| (OCTAVE_CENTS * ((adult_hz[0] / adult[0]).log2().powi(2) + (adult_hz[1] / adult[1]).log2().powi(2)).sqrt(), ratio))
        .collect();
    near.sort_by(|a, b| a.0.total_cmp(&b.0));
    near.truncate(rules.nearest.max(1));
    if near[0].0 <= rules.same_cents {
        return near[0].1.to_vec();
    }
    let total: f64 = near.iter().map(|(d, _)| 1.0 / (d * d)).sum();
    (0..FORMANTS).map(|k| near.iter().map(|(d, r)| r[k] / (d * d)).sum::<f64>() / total).collect()
}

/**
    A child's speaker file's text, from what was fitted of it: the adult it is made from with its anatomy laid, each
    vowel's fitted shape in place of the carried one, and its folds; its root says what made it (`stamp`). */
pub fn write(voices: &Voices, synthesis: &str, id: &str, fitted: &Fitted, stamp: &str) -> Result<String, String> {
    let Start { child, adult, mut tract, glottis, .. } = start(voices, synthesis, id)?;
    if fitted.child.years != child.years || fitted.child.sex != child.sex || fitted.child.from != child.from {
        return Err(format!("{id}: its fitted vowels are another child's ({} of {} years from {:?}): vtl-child fit {id}", fitted.child.sex, fitted.child.years, fitted.child.from));
    }
    for vowel in &fitted.vowels {
        let at = tract.shapes.iter().position(|(name, _)| *name == vowel.name).ok_or_else(|| format!("{id}: its tract has no /{}/", vowel.name))?;
        for (k, p) in tract.param.iter().enumerate() {
            let v = *vowel.params.get(&p.name).ok_or_else(|| format!("{id}: its fitted /{}/ has no {}", vowel.name, p.name))?;
            if v < p.min - 1e-9 || v > p.max + 1e-9 {
                return Err(format!("{id}: its fitted /{}/ has {} at {v}, outside its tract's {} to {}: vtl-child fit {id}", vowel.name, p.name, p.min, p.max));
            }
            tract.shapes[at].1[k] = v;
        }
    }
    tract.anatomy.default_f0_hz = folds_of(&glottis).rest_f0_hz;
    let mut root = adult.root;
    root.set("made", stamp);
    tract.write_xml(root.child_mut("vocal_tract_model").ok_or("no vocal tract")?)?;
    let models = root.child_mut("glottis_models").ok_or("no glottis models")?;
    let selected = models.children.iter_mut().find(|m| m.attr("type") == Some("Geometric glottis 2025")).ok_or("no Geometric glottis 2025")?;
    glottis.write_xml(selected)?;
    Ok(blend::write(&root))
}

/**
    What a child's file is made from, in one word: its speakers' weighed file, the measurements, the rules and its
    fitted vowels. A file whose root carries it needs no making again. */
pub fn stamp(voices: &Voices, synthesis: &str, id: &str, fitted_text: &str) -> Result<String, String> {
    use std::hash::{Hash, Hasher};
    let child = voices.speakers.get(id).and_then(|s| s.child.as_ref()).ok_or_else(|| format!("{id} is no child"))?;
    let mut hasher = std::collections::hash_map::DefaultHasher::new();
    voices.blend_text(synthesis, &child.asked())?.hash(&mut hasher);
    for file in ["measured-children.json", "children.json"] {
        let path = format!("{}/voices/{file}", crate::home());
        std::fs::read_to_string(&path).map_err(|e| format!("{path}: {e}"))?.hash(&mut hasher);
    }
    fitted_text.hash(&mut hasher);
    Ok(format!("vtl-child {id} {:016x}", hasher.finish()))
}

/// A child's fitted vowels, as kept (voices/children/<id>.json) -> its text and what it says.
pub fn fitted(voices: &Voices, id: &str) -> Result<(String, Fitted), String> {
    let child = voices.speakers.get(id).and_then(|s| s.child.as_ref()).ok_or_else(|| format!("{id} is no child"))?;
    let path = format!("{}/{}", crate::home(), child.shapes);
    let text = std::fs::read_to_string(&path).map_err(|e| format!("{path}: {e} (vtl-child fit {id})"))?;
    let fitted = serde_json::from_str(&text).map_err(|e| format!("{path}: {e}"))?;
    Ok((text, fitted))
}

/**
    Every child's file in the synthesis folder, made where it is missing or was made from other than what stands now
    -> each child's id and what became of it: "made", "stands", or why it was not made (a child not yet fitted is left
    out, the others made). */
pub fn ensure(voices: &Voices, synthesis: &str) -> Vec<(String, String)> {
    let one = |id: &str| -> Result<&'static str, String> {
        let (text, kept) = fitted(voices, id)?;
        let (path, stamp) = (voices.file(synthesis, id)?, stamp(voices, synthesis, id, &text)?);
        if std::fs::read_to_string(&path).ok().and_then(|t| crate::xml::parse(&t).ok()).is_some_and(|root: Node| root.attr("made") == Some(stamp.as_str())) {
            return Ok("stands");
        }
        std::fs::write(&path, write(voices, synthesis, id, &kept, &stamp)?).map_err(|e| format!("{path}: {e}"))?;
        Ok("made")
    };
    voices.speakers.iter().filter(|(_, s)| s.child.is_some()).map(|(id, _)| (id.clone(), one(id).map_or_else(|e| format!("not made: {e}"), str::to_string))).collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    /**
        What was measured, read as its papers print it: Lee, Potamianos & Narayanan 1999's boys of 8 and its adults;
        Rogers et al. 2014's two ages. */
    // (Under one year, taken at the middle of its months; and at 17.)
    #[test]
    fn the_measurements_as_printed() {
        let m = measured();
        let boy = &m.formants.male["8"]["iy"];
        assert_eq!((boy.f0[0], boy.f1[0], boy.f2[0], boy.f3[0]), (257.0, 414.0, 3031.0, 3626.0));
        let man = &m.formants.male["adult"]["iy"];
        assert_eq!((man.f1[0], man.f2[0], man.f3[0]), (292.0, 2266.0, 2930.0));
        assert_eq!(m.formants.male.len(), 15);
        assert_eq!(m.formants.female.len(), 15);
        assert!(m.formants.male.values().chain(m.formants.female.values()).all(|group| group.len() == 10));
        assert!((m.folds.membranous_cm(true, 17.0) - 1.40).abs() < 1e-9 && (m.folds.membranous_cm(false, 17.0) - 1.23).abs() < 1e-9);
        assert!((m.folds.membranous_cm(true, (0.083 + 1.0) / 2.0) - 0.49).abs() < 1e-9);
    }

    /**
        A body's folds at an age: a child's shorter and higher than the adult's it is made from, by what was measured;
        an adult's its own; and the ages between joined without a step. */
    /*
        (Rogers et al.'s line at 8 years: 4.9 mm at 0.54 years, 14.0 at 17. Lee et al.'s boys of 8: 252 Hz.)

        (A hundredth of a year before the adults' age: a hundredth of the hertz a year it comes down by.)

        (A woman's line passes her speaker's own length before 17.) */
    #[test]
    fn folds_by_age() {
        let man = FoldsAt { rest_length_cm: 1.6, rest_f0_hz: 120.0, rest_thickness_cm: 0.45, chink_length_cm: 0.4 };
        let boy = folds_at(8.0, true, &man);
        assert!((boy.rest_length_cm - (0.49 + (1.40 - 0.49) * (8.0 - 0.5415) / (17.0 - 0.5415))).abs() < 1e-9, "{boy:?}");
        assert!((boy.rest_f0_hz - 251.5).abs() < 1e-9, "{boy:?}");
        assert!(boy.rest_thickness_cm < man.rest_thickness_cm && boy.rest_thickness_cm > 0.3 && (boy.chink_length_cm / boy.rest_length_cm - 0.25).abs() < 1e-12);
        assert_eq!(folds_at(40.0, true, &man), man);
        let (a, b) = (folds_at(24.99, true, &man), folds_at(25.0, true, &man));
        assert!((a.rest_f0_hz - b.rest_f0_hz).abs() < 0.05 && (a.rest_length_cm - b.rest_length_cm).abs() < 1e-9);
        let woman = FoldsAt { rest_length_cm: 1.2, rest_f0_hz: 220.0, rest_thickness_cm: 0.4, chink_length_cm: 0.3 };
        assert_eq!(folds_at(17.0, false, &woman).rest_length_cm, 1.2);
        assert!((folds_at(8.0, false, &woman).rest_f0_hz - 274.5).abs() < 1e-9);
    }

    /**
        Folds laid on a glottis: its statics those asked, each shape's gap gone with the length and its pitch with the
        rest pitch; laid at its own, nothing moves. */
    // (Its neutral values too: the model's 0.02 cm gaps and 0.03 cm2 chink for folds half as long.)
    #[test]
    fn folds_laid_keep_their_angle() {
        let mut glottis = Glottis2025::new();
        glottis.shapes.push(("modal".into(), vec![120.0, 8000.0, 0.04, 0.04, 0.02, 1.22, 1.0, 0.5, 25.0]));
        let own = folds_of(&glottis);
        let mut same = glottis.clone();
        lay_folds(&mut same, &own);
        assert_eq!(same.shapes, glottis.shapes);
        let to = FoldsAt { rest_length_cm: own.rest_length_cm / 2.0, rest_f0_hz: own.rest_f0_hz * 2.0, rest_thickness_cm: 0.4, chink_length_cm: own.chink_length_cm / 2.0 };
        lay_folds(&mut glottis, &to);
        assert_eq!(folds_of(&glottis), to);
        let modal = glottis.shape("modal").unwrap();
        assert!((modal[FREQUENCY] - 240.0).abs() < 1e-9 && (modal[LOWER_END_X] - 0.02).abs() < 1e-12 && (modal[CHINK_AREA] - 0.005).abs() < 1e-12, "{modal:?}");
        let neutral: Vec<f64> = glottis.control.iter().map(|p| p.neutral).collect();
        assert!((neutral[FREQUENCY] - 240.0).abs() < 1e-9 && (neutral[LOWER_END_X] - 0.01).abs() < 1e-12 && (neutral[UPPER_END_X] - 0.01).abs() < 1e-12 && (neutral[CHINK_AREA] - 0.0075).abs() < 1e-12, "{neutral:?}");
    }

    /// The measured speakers' files, where this machine has them.
    fn on_this_machine() -> Option<(Voices, String)> {
        let (voices, home) = (Voices::read(&blend::voices_file()).unwrap(), blend::synthesis_home());
        if voices.speakers.iter().filter(|(_, s)| s.child.is_none()).any(|(id, _)| !std::path::Path::new(&voices.file(&home, id).unwrap()).exists()) {
            eprintln!("skipped: the speakers' files are not on this machine ({home})");
            return None;
        }
        Some((voices, home))
    }

    /**
        A speaker with an age laid on its tract and its folds, written into its file's tree and read again, is that
        speaker: its anatomy's measures, each parameter's range and neutral value, every shape and its tube, its
        folds and its glottal shapes. */
    // (And the speaker's own file gives the model's own neutral values.)
    #[test]
    fn a_speaker_written_and_read_again_is_itself() {
        let Some((voices, home)) = on_this_machine() else { return };
        for (id, months, male) in [("JD2", 96, true), ("W02", 132, false)] {
            let own = Speaker::read(&voices.file(&home, id).unwrap()).unwrap();
            let (mut tract, mut glottis) = (own.tract.clone(), own.glottis.clone());
            anatomy::set_for(&anatomy::from_age(months, male), &mut tract, &own.tract);
            lay_folds_at(&mut glottis, months as f64 / anatomy::MONTHS_A_YEAR as f64, male);
            let mut root = own.root.clone();
            tract.write_xml(root.child_mut("vocal_tract_model").unwrap()).unwrap();
            glottis.write_xml(root.child_mut("glottis_models").unwrap().children.iter_mut().find(|m| m.attr("type") == Some("Geometric glottis 2025")).unwrap()).unwrap();
            let back = Speaker::parse(&blend::write(&root)).unwrap();
            assert_eq!(anatomy::of(&back.tract), anatomy::of(&tract), "{id}'s measures");
            for (a, b) in back.tract.param.iter().zip(&tract.param) {
                assert_eq!((a.min, a.max, a.neutral), (b.min, b.max, b.neutral), "{id}'s {}", b.name);
            }
            assert_eq!(back.tract.shapes.len(), tract.shapes.len());
            let (mut a, mut b) = (back.tract.clone(), tract.clone());
            for (name, shape) in &tract.shapes {
                assert_eq!(back.tract.shape(name), Some(*shape), "{id} /{name}/");
                a.calculate(shape);
                b.calculate(shape);
                assert_eq!(a.tube().area_cm2, b.tube().area_cm2, "{id} /{name}/'s tube");
                assert_eq!(a.tube().length_cm, b.tube().length_cm, "{id} /{name}/'s tube");
            }
            assert_eq!(folds_of(&back.glottis), folds_of(&glottis));
            assert_eq!(back.glottis.shapes, glottis.shapes);
            let neutral = |g: &Glottis2025| g.control.iter().map(|p| p.neutral).collect::<Vec<_>>();
            assert_eq!(neutral(&back.glottis), neutral(&glottis));
            assert_ne!(neutral(&glottis), neutral(&own.glottis), "{id}'s neutral glottis goes with its folds");
            assert_eq!(neutral(&own.glottis), neutral(&Glottis2025::new()));
        }
    }

    /**
        An age asked of a speaker (vtl-stream anatomy=age,...) lays its folds and its airways with its tract: a boy of
        eight and a half's on a man -- his folds as long as the measured line has them and resting at the measured
        boys' speaking pitch, his fossa, nose and trachea shorter than the man's; an adult's age leaves them the
        speaker's own; and measures asked by themselves leave the folds alone. */
    // (Between the boys of 8 and of 9: 251.5 and 259.1 Hz.)
    #[test]
    fn an_age_lays_folds_and_airways_with_the_tract() {
        let Some((voices, home)) = on_this_machine() else { return };
        let own = Speaker::read(&voices.file(&home, "JD2").unwrap()).unwrap();
        let mut boy = Speaker::read(&voices.file(&home, "JD2").unwrap()).unwrap();
        anatomy::asked("age,102,male").unwrap().unwrap().lay_on(&mut boy);
        let (folds, m) = (folds_of(&boy.glottis), measured());
        assert_eq!(folds.rest_length_cm, m.folds.membranous_cm(true, 8.5));
        assert!((folds.rest_f0_hz - (251.5 + 259.1) / 2.0).abs() < 1e-9, "{folds:?}");
        let (a, o) = (&boy.tract.anatomy, &own.tract.anatomy);
        for (now, was, what) in [(a.piriform_fossa_length_cm, o.piriform_fossa_length_cm, "fossa"), (a.piriform_fossa_volume_cm3, o.piriform_fossa_volume_cm3, "fossa's volume"), (a.nasal_cavity_length_cm, o.nasal_cavity_length_cm, "nose"), (a.subglottal_cavity_length_cm, o.subglottal_cavity_length_cm, "trachea")] {
            assert!(now < 0.95 * was && now > 0.2 * was, "his {what}: {now} of the man's {was}");
        }
        let modal = |s: &Speaker| s.glottis.shape("modal").unwrap().to_vec();
        assert!((modal(&boy)[LOWER_END_X] / modal(&own)[LOWER_END_X] - folds.rest_length_cm / folds_of(&own.glottis).rest_length_cm).abs() < 1e-12);
        let mut man = Speaker::read(&voices.file(&home, "JD2").unwrap()).unwrap();
        anatomy::asked("age,480,male").unwrap().unwrap().lay_on(&mut man);
        assert_eq!(folds_of(&man.glottis), folds_of(&own.glottis));
        assert_eq!(man.tract.anatomy.piriform_fossa_length_cm, o.piriform_fossa_length_cm);
        let mut same = Speaker::read(&voices.file(&home, "JD2").unwrap()).unwrap();
        let measures: Vec<String> = anatomy::of(&boy.tract).iter().map(|x| x.to_string()).collect();
        anatomy::asked(&measures.join(",")).unwrap().unwrap().lay_on(&mut same);
        assert_eq!(folds_of(&same.glottis), folds_of(&own.glottis));
        assert_eq!(same.glottis.shapes, own.glottis.shapes);
    }

    /**
        A child as made from its kept fit: read again it has its age's tract and folds -- shorter than the adults it is
        made from, its rest pitch the measured children's -- and its vowels' first resonances stand where the fit says
        it tuned them, by the measured ratios over the adult's own, nine in ten of them within reach of their goals. Where its file is in the
        synthesis folder, it weighs with a measured speaker into a body between them. */
    // (As kept, to the last digit a number keeps through its file.)
    #[test]
    fn a_child_made_is_its_ages_and_weighs_with_the_others() {
        let Some((voices, home)) = on_this_machine() else { return };
        let Some(id) = voices.speakers.iter().filter(|(_, s)| s.child.is_some()).map(|(id, _)| id.clone()).find(|id| fitted(&voices, id).is_ok()) else {
            eprintln!("skipped: no child is fitted yet (vtl-child fit)");
            return;
        };
        let (_, kept) = fitted(&voices, &id).unwrap();
        let child = Speaker::parse(&write(&voices, &home, &id, &kept, "a test").unwrap()).unwrap();
        assert_eq!(child.root.attr("made"), Some("a test"));
        let folds = folds_of(&child.glottis);
        for (a, b) in [(folds.rest_length_cm, kept.folds.rest_length_cm), (folds.rest_f0_hz, kept.folds.rest_f0_hz), (folds.rest_thickness_cm, kept.folds.rest_thickness_cm), (folds.chink_length_cm, kept.folds.chink_length_cm)] {
            assert!((a - b).abs() < 1e-12, "its folds {folds:?}, kept as {:?}", kept.folds);
        }
        let m = measured();
        assert_eq!(folds.rest_length_cm, m.folds.membranous_cm(kept.child.male(), kept.child.years));
        assert!((folds.rest_f0_hz - m.formants.speaking_hz(kept.child.male(), kept.child.years, 0.0)).abs() < 1e-9 || kept.child.years > 18.0);
        assert!(kept.tract_cm < 0.9 * kept.adult_tract_cm && kept.tract_cm > 0.5 * kept.adult_tract_cm, "its tract {} cm, the adult's {}", kept.tract_cm, kept.adult_tract_cm);
        for (a, b) in anatomy::of(&child.tract).iter().zip(&kept.anatomy_laid) {
            assert!((a - b).abs() < 1e-9);
        }
        let mut tract = child.tract.clone();
        let kept_vowels: Vec<&Vowel> = kept.vowels.iter().filter(|v| v.within).collect();
        assert!(kept_vowels.len() * 10 >= kept.vowels.len() * 9, "{} of {} vowels within reach of their goals", kept_vowels.len(), kept.vowels.len());
        for v in kept_vowels.iter().take(3) {
            tract.calculate(&child.tract.shape(&v.name).unwrap());
            let hz = carry::resonances_fine(&tract.tube(), rules().vowels.top_hz);
            for k in 0..FORMANTS {
                assert!((OCTAVE_CENTS * (hz[k] / v.tuned_hz[k]).log2()).abs() < 1.0, "/{}/'s resonance {k}: {} Hz, tuned to {}", v.name, hz[k], v.tuned_hz[k]);
                assert!((v.goal_hz[k] / (v.adult_hz[k] * v.ratio[k]) - 1.0).abs() < 1e-9 && v.ratio[k] > 1.0);
                assert!(v.cents[k].abs() <= carry::settings().tune.kept_within_cents);
            }
        }
        if !std::path::Path::new(&voices.file(&home, &id).unwrap()).exists() {
            eprintln!("its blend skipped: {id}'s file is not in the synthesis folder (vtl-child ensure)");
            return;
        }
        let adult = Speaker::read(&voices.file(&home, "W02").unwrap()).unwrap();
        let between = Speaker::parse(&voices.blend_text(&home, &format!("{id}=1,W02=1")).unwrap()).unwrap();
        let (a, b, c) = (folds_of(&child.glottis), folds_of(&adult.glottis), folds_of(&between.glottis));
        assert!((c.rest_length_cm - (a.rest_length_cm + b.rest_length_cm) / 2.0).abs() < 1e-9 && (c.rest_f0_hz - (a.rest_f0_hz + b.rest_f0_hz) / 2.0).abs() < 1e-9, "{c:?} between {a:?} and {b:?}");
        let (child_cm, adult_cm, between_cm) = (length_cm(&mut tract, &child.tract.shape("a").unwrap()), length_cm(&mut adult.tract.clone(), &adult.tract.shape("a").unwrap()), length_cm(&mut between.tract.clone(), &between.tract.shape("a").unwrap()));
        assert!(between_cm > child_cm && between_cm < adult_cm, "/a/ on a body between: {between_cm} cm, the child's {child_cm}, the woman's {adult_cm}");
    }

    /**
        Every child's kept vowels stand within reasonable bounds (the owner, 24 November 2026: "We shouldn't be allowing
        tunings to take parameters out of reasonable bounds"): each one's lips and velum as its adult's vowel carries
        them on the child's tract -- opened toward the neutral tract where the tuning began so -- and each other
        parameter within what the adult's vowels span there (carry::reasonable_bounds), as the tuning held them. Kept
        before, a girl of 8's [i] had its lips 0.08 cm apart where her adult's carried 0.54. */
    #[test]
    fn a_childs_kept_vowels_stand_within_reasonable_bounds() {
        const NEAR: f64 = 1e-9;
        let Some((voices, home)) = on_this_machine() else { return };
        let held: Vec<&str> = rules().vowels.held.iter().map(String::as_str).collect();
        assert!(["LP", "LD", "VO"].iter().all(|name| held.contains(name)), "a vowel's tuning holds its lips and its velum: {held:?}");
        let mut read = 0;
        for id in voices.speakers.iter().filter(|(_, s)| s.child.is_some()).map(|(id, _)| id.clone()) {
            let Ok((_, kept)) = fitted(&voices, &id) else { continue };
            let Start { tract, .. } = start(&voices, &home, &id).unwrap();
            let ranges = carry::whole_ranges(&tract);
            let neutral: [f64; NUM_PARAMS] = std::array::from_fn(|k| tract.param[k].neutral);
            let carried: Vec<([f64; NUM_PARAMS], Option<f64>)> = tract.shapes.iter().filter(|(name, _)| blend::is_vowel_shape(name)).map(|(name, shape)| (*shape, blend::vowel_rounding(name))).collect();
            for vowel in &kept.vowels {
                let own = tract.shape(&vowel.name).unwrap();
                let from: [f64; NUM_PARAMS] = std::array::from_fn(|k| own[k] + vowel.opened * (neutral[k] - own[k]));
                let bounds = carry::reasonable_bounds(&ranges, &carried, blend::vowel_rounding(&vowel.name), &from);
                for (k, p) in tract.param.iter().enumerate() {
                    let v = vowel.params[&p.name];
                    if held.contains(&p.name.as_str()) {
                        assert!((v - from[k].clamp(p.min, p.max)).abs() < NEAR, "{id}'s /{}/: its {} at {v}, carried at {}", vowel.name, p.name, from[k]);
                    } else {
                        assert!(v >= bounds[k].0 - NEAR && v <= bounds[k].1 + NEAR, "{id}'s /{}/: its {} at {v}, outside its adult's vowels' {} to {}", vowel.name, p.name, bounds[k].0, bounds[k].1);
                    }
                }
                read += 1;
            }
        }
        if read == 0 {
            eprintln!("skipped: no child is fitted yet (vtl-child fit)");
        }
    }

    /// The ratios a vowel takes: a measured vowel's own where it stands on one, and between its neighbours' elsewhere.
    /*
        (A vowel between /iy/ and /ih/: each of its ratios between theirs.)

        (Its two nearest weigh alike and far more than its third: near the middle of theirs, within all three's.)

        (A rhotic shape takes the rhotic vowel's.) */
    #[test]
    fn a_vowels_ratios_from_its_nearest() {
        let rules = &rules().vowels;
        let ratios = measured().formants.ratios(true, 8.0);
        let (_, adult, ratio) = ratios.iter().find(|(v, _, _)| v == "iy").unwrap();
        assert!((ratio[1] - 3031.0 / 2266.0).abs() < 1e-12);
        assert_eq!(ratio_for(&ratios, adult, false, rules), ratio.to_vec());
        let (_, ih, ih_ratio) = ratios.iter().find(|(v, _, _)| v == "ih").unwrap();
        let between: Vec<f64> = (0..FORMANTS).map(|k| (adult[k] * ih[k]).sqrt()).collect();
        let r = ratio_for(&ratios, &between, false, rules);
        for k in 0..FORMANTS {
            let middle = (ratio[k] + ih_ratio[k]) / 2.0;
            let all: Vec<f64> = ratios.iter().filter(|(v, _, _)| !rules.rhotic.contains(v)).map(|(_, _, r)| r[k]).collect();
            let (least, most) = (all.iter().cloned().fold(f64::INFINITY, f64::min), all.iter().cloned().fold(0.0, f64::max));
            assert!(r[k] >= least && r[k] <= most && (r[k] - middle).abs() < (most - least) / 2.0, "formant {k}: {} for a middle of {middle}", r[k]);
        }
        let (_, er, er_ratio) = ratios.iter().find(|(v, _, _)| v == "er").unwrap();
        assert_eq!(ratio_for(&ratios, er, true, rules), er_ratio.to_vec());
    }
}
