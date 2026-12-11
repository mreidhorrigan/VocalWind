/*
    The larynx tube's flare and each sung vowel's lower tract (research/VOCALWIND_DEEPER_MODELS.md, 6, "The larynx tube's
    flare"; docs/VOCAL_TRACT.md, "The larynx tube's flare"). 2.4's larynx narrows from its folds to its exit, to 0.27 and
    0.44 of the folds' length front to back in its narrow and its wide outline, where every measured singer's widens to
    it: their exit's area some 0.29 of the hypopharynx's a centimetre above it in a sung [a], 2.4's 0.09 (A. Mainka et
    al. 2015, PLoS ONE 10(7), e0132241, doi:10.1371/journal.pone.0132241, their S1 Table: thirteen men singing, by MRI).
    Fitted on the engine's own geometry and its own network: the exit's width as a share of the folds' length in each
    outline, and each sung vowel's larynx height, tongue root and tongue body moved from its spoken shape, by least squares
    (Levenberg-Marquardt) on the singers' measures by their logarithms over their spread, each vowel's first resonances
    held where its spoken shape has them (`carry::resonances_fine`), the larynx's lowering from speech to song and the
    moves weighed lightly, each move held within reasonable bounds: the tongue's root and body within what the body's own
    vowels span (`carry::reasonable_bounds`), the larynx's lowering within the singers' own. The fit's measures, its
    settings and each voice type's result are voices/lower-tract.json's; a body's lower tract is laid as its type's was
    fitted by `lay` (vtl-stream lower-tract=TYPE). */
use crate::blend::{is_vowel_shape, vowel_rounding};
use crate::carry::{reasonable_bounds, resonances_fine};
use crate::geometry::{p2, P2};
use crate::speaker_fit::cholesky_solve;
use crate::v24::tract::{VocalTract, HY, LOWER_COVER, NUM_LOWER_COVER_POINTS, NUM_PARAMS, NUM_UPPER_COVER_POINTS, TCX, TCY, TRX, TRY, UPPER_COVER};
use serde::Deserialize;
use std::collections::BTreeMap;

/// The larynx's rib at its exit, the epilarynx's top: its outlines' points 2 (front) and 5 (back) (tract.rs init_larynx).
const EXIT_RIB: usize = 1;
/// What a sung vowel's lower tract is moved by: the larynx's height, the tongue root's place and the tongue body's.
pub const MOVED: [usize; 5] = [HY, TRX, TRY, TCX, TCY];
/// What another shape's is moved by: its lower tract's alone, its tongue body being its place's.
const LOWER_TRACT: [usize; 3] = [HY, TRX, TRY];
const MM_PER_CM: f64 = 10.0;
const MM2_PER_CM2: f64 = 100.0;
const CENTS_PER_OCTAVE: f64 = 1200.0;
/// Under this squared distance (cm^2) from a fitted vowel's tongue body, a shape is moved as that vowel was.
const AT_AN_ANCHOR_CM2: f64 = 1e-12;
/// The damping of the least-squares steps: where it begins, its bounds, and the factor it is moved by (carry.rs `tune`'s).
const DAMPING_FIRST: f64 = 1e-3;
const DAMPING_LEAST: f64 = 1e-9;
const DAMPING_MOST: f64 = 1e8;
const DAMPING_FACTOR: f64 = 10.0;
/// A step taken only where it lowers the cost by more than this share of it.
const LEAST_GAIN: f64 = 1e-9;
/// The normal equations' diagonal raised by this share of its largest, to stay definite.
const RIDGE: f64 = 1e-12;

/**
    A shape's lower tract as Mainka et al. measured singers': where its larynx's exit lies along the centre line from the
    glottis, the area under it (their ELA) and the area over it (their HPA). */
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Measures {
    pub exit_cm: f64,
    pub ela_cm2: f64,
    pub hpa_cm2: f64,
}

impl Measures {
    pub fn ratio(&self) -> f64 {
        self.ela_cm2 / self.hpa_cm2
    }
}

/// The place along the centre line (its length from the glottis) nearest a point of the midsagittal plane.
fn along(t: &VocalTract, p: P2) -> f64 {
    let mut nearest = (f64::INFINITY, 0.0);
    for w in t.center_line.windows(2) {
        let (a, d) = (w[0].point, w[1].point - w[0].point);
        let l2 = d.square_magnitude();
        let s = if l2 > 0.0 { (((p.x - a.x) * d.x + (p.y - a.y) * d.y) / l2).clamp(0.0, 1.0) } else { 0.0 };
        let e = (p - (a + d * s)).square_magnitude();
        if e < nearest.0 {
            nearest = (e, w[0].pos + s * (w[1].pos - w[0].pos));
        }
    }
    nearest.1
}

/// The cross-sections' area at a place along the centre line, joined straight between them and held at its ends.
fn area_at(t: &VocalTract, pos: f64) -> f64 {
    let c = &t.cross_section;
    if pos <= c[0].pos {
        return c[0].area;
    }
    for w in c.windows(2) {
        if pos <= w[1].pos {
            let span = w[1].pos - w[0].pos;
            return if span > 0.0 { w[0].area + (w[1].area - w[0].area) * (pos - w[0].pos) / span } else { w[1].area };
        }
    }
    c[c.len() - 1].area
}

/**
    The lower tract's measures as the geometry stands (after `calculate`): the exit the midpoint of its rib's front and
    back walls in the midsagittal plane, the areas `below_cm` under it and `above_cm` over it along the centre line. */
pub fn measures(t: &VocalTract, below_cm: f64, above_cm: f64) -> Measures {
    let front = t.surface[LOWER_COVER].get(EXIT_RIB, NUM_LOWER_COVER_POINTS - 1);
    let back = t.surface[UPPER_COVER].get(EXIT_RIB, NUM_UPPER_COVER_POINTS - 1);
    let exit_cm = along(t, p2(0.5 * (front.x + back.x), 0.5 * (front.y + back.y)));
    Measures { exit_cm, ela_cm2: area_at(t, exit_cm - below_cm), hpa_cm2: area_at(t, exit_cm + above_cm) }
}

/// The larynx's exit's width front to back as a share of its folds' length, in its narrow and its wide outline.
pub fn exit_shares(t: &VocalTract) -> [f64; 2] {
    let share = |l: &[P2; 8]| (l[2].x - l[5].x) / (l[3].x - l[4].x);
    [share(&t.anatomy.larynx_narrow_points), share(&t.anatomy.larynx_wide_points)]
}

/// The widest each outline's exit may be laid: its front no further forward than its folds' front.
pub fn widest_shares(t: &VocalTract) -> [f64; 2] {
    let widest = |l: &[P2; 8]| (l[3].x - l[5].x) / (l[3].x - l[4].x);
    [widest(&t.anatomy.larynx_narrow_points), widest(&t.anatomy.larynx_wide_points)]
}

/**
    The exit laid at these shares of the folds' length (its back where it was, its front moved), and the larynx's
    surfaces made again from the outlines. */
pub fn set_exit_shares(t: &mut VocalTract, shares: [f64; 2]) {
    for (l, s) in [(&mut t.anatomy.larynx_narrow_points, shares[0]), (&mut t.anatomy.larynx_wide_points, shares[1])] {
        l[2].x = l[5].x + s * (l[3].x - l[4].x);
    }
    t.init_reference_surfaces();
}

/**
    What singers' lower tract measures (voices/lower-tract.json `measured`): where ELA and HPA are taken from the exit,
    and for each vowel sung, the mean and standard deviation of the log of ELA over HPA and of HPA (mm^2), each singer's
    own, and of the larynx's lowering from speech to song (mm), with that lowering's least and most among the singers. */
#[derive(Clone, Debug, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct Measured {
    pub ela_below_mm: f64,
    pub hpa_above_mm: f64,
    pub vowels: BTreeMap<String, Sung>,
}

#[derive(Clone, Debug, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct Sung {
    pub log_ratio: [f64; 2],
    pub log_hpa_mm2: [f64; 2],
    pub lowering_mm: [f64; 2],
    pub lowering_span_mm: [f64; 2],
}

/**
    How the fit is made (voices/lower-tract.json `fit`): how many first resonances are held, and how many cents of one
    weigh as much as a standard deviation of the singers'; the lowering's weight and the moves' (a parameter's whole range
    weighing that many deviations); the least share the exit is laid at; the steps; each derivative's difference, a share
    of its unknown's range; and the top of the band the resonances are found in. */
#[derive(Clone, Debug, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct Settings {
    pub formants: usize,
    pub cents_per_deviation: f64,
    pub lowering_weight: f64,
    pub move_weight: f64,
    pub share_least: f64,
    pub steps: usize,
    pub difference_share: f64,
    pub top_hz: f64,
}

/// A shape's lower tract and first resonances as the engine has it.
#[derive(Clone, Debug)]
pub struct Heard {
    pub measures: Measures,
    pub resonances_hz: Vec<f64>,
}

/**
    A vowel fitted: its spoken shape's tongue body (TCX, TCY, where it is anchored when laid), its moves (MOVED's), the
    bounds they were held within, and what it was spoken and is sung. */
#[derive(Clone, Debug)]
pub struct FittedVowel {
    pub vowel: String,
    pub tongue_body: [f64; 2],
    pub moves: [f64; MOVED.len()],
    pub bounds: [(f64, f64); MOVED.len()],
    pub spoken: Heard,
    pub sung: Heard,
}

/**
    The bounds a vowel's moves (MOVED's) are held within, from its spoken shape `spoken` (the owner, 24 November 2026:
    "We shouldn't be allowing tunings to take parameters out of reasonable bounds"): its tongue's root and body within
    what the body's own vowels span (`carry::reasonable_bounds` over `vowels`, its own spoken shape among them), its
    larynx's lowering from speech to song within the least and the most the measured singers' was for it (`sung`); each
    within its parameter's range. */
// (A lowering is the larynx's height spoken less its height sung.)
pub fn move_bounds(range: &[(f64, f64)], vowels: &[([f64; NUM_PARAMS], Option<f64>)], rounding: Option<f64>, spoken: &[f64; NUM_PARAMS], sung: &Sung) -> [(f64, f64); MOVED.len()] {
    let within = reasonable_bounds(range, vowels, rounding, spoken);
    std::array::from_fn(|k| {
        let i = MOVED[k];
        let (lo, hi) = if i == HY {
            let [least, most] = sung.lowering_span_mm;
            ((spoken[HY] - most / MM_PER_CM).clamp(range[HY].0, range[HY].1), (spoken[HY] - least / MM_PER_CM).clamp(range[HY].0, range[HY].1))
        } else {
            within[i]
        };
        (lo - spoken[i], hi - spoken[i])
    })
}

/**
    The fit: the exit's shares, each vowel's, its cost (the sum of its squared residuals) where it began and ended, and
    the steps it took. */
#[derive(Clone, Debug)]
pub struct Fitted {
    pub shares: [f64; 2],
    pub spoken_shares: [f64; 2],
    pub vowels: Vec<FittedVowel>,
    pub cost: [f64; 2],
    pub steps: usize,
}

/// The problem the fit solves: each vowel's spoken shape and what singers measure of it.
struct Problem<'a> {
    shapes: Vec<[f64; NUM_PARAMS]>,
    sung: Vec<&'a Sung>,
    spoken_hz: Vec<Vec<f64>>,
    range: Vec<(f64, f64)>,
    settings: &'a Settings,
    below_cm: f64,
    above_cm: f64,
    ratio_only: bool,
}

impl Problem<'_> {
    /// Vowel `v`'s shape moved by `moves` (MOVED's), within its parameters' ranges.
    fn shape(&self, v: usize, moves: &[f64]) -> [f64; NUM_PARAMS] {
        let mut p = self.shapes[v];
        for (k, &i) in MOVED.iter().enumerate() {
            p[i] = (p[i] + moves[k]).clamp(self.range[i].0, self.range[i].1);
        }
        p
    }

    /// Vowel `v` heard with these moves, the exit as the tract has it: None where it has fewer resonances than are held.
    fn heard(&self, t: &mut VocalTract, v: usize, moves: &[f64]) -> Option<Heard> {
        t.calculate(&self.shape(v, moves));
        let measures = measures(t, self.below_cm, self.above_cm);
        let resonances_hz = resonances_fine(&t.tube(), self.settings.top_hz);
        (resonances_hz.len() >= self.settings.formants && measures.ela_cm2 > 0.0 && measures.hpa_cm2 > 0.0).then_some(Heard { measures, resonances_hz })
    }

    /**
        Vowel `v`'s residuals with these moves: its log ratio and (but for `ratio_only`) its log HPA from the singers'
        means over their deviations, its lowering likewise and weighed, its held resonances' cents, and its moves. */
    fn residuals(&self, t: &mut VocalTract, v: usize, moves: &[f64]) -> Option<Vec<f64>> {
        let h = self.heard(t, v, moves)?;
        let (s, w) = (self.sung[v], self.settings);
        let mut r = vec![(h.measures.ratio().ln() - s.log_ratio[0]) / s.log_ratio[1]];
        if !self.ratio_only {
            r.push(((h.measures.hpa_cm2 * MM2_PER_CM2).ln() - s.log_hpa_mm2[0]) / s.log_hpa_mm2[1]);
        }
        let lowered = self.shapes[v][HY] - self.shape(v, moves)[HY];
        r.push(w.lowering_weight * (lowered * MM_PER_CM - s.lowering_mm[0]) / s.lowering_mm[1]);
        r.extend((0..w.formants).map(|k| CENTS_PER_OCTAVE * (h.resonances_hz[k] / self.spoken_hz[v][k]).log2() / w.cents_per_deviation));
        r.extend(MOVED.iter().enumerate().map(|(k, &i)| w.move_weight * moves[k] / (self.range[i].1 - self.range[i].0)));
        Some(r)
    }

    /// Every vowel's residuals at `x` (the shares, then each vowel's moves), the exit laid at its shares.
    fn all(&self, t: &mut VocalTract, x: &[f64]) -> Option<Vec<Vec<f64>>> {
        set_exit_shares(t, [x[0], x[1]]);
        (0..self.shapes.len()).map(|v| self.residuals(t, v, &x[2 + v * MOVED.len()..2 + (v + 1) * MOVED.len()])).collect()
    }
}

fn cost(r: &[Vec<f64>]) -> f64 {
    r.iter().flatten().map(|x| x * x).sum()
}

/**
    The lower tract fitted to what singers measure (`measured`), on a body's own tract: its exit's shares and each of
    `vowels`' moves, from its spoken shapes and its exit as they are; `ratio_only` fits ELA over HPA alone (a body whose
    HPA nobody measured). The tract is left with its exit at the fitted shares. */
/*
    (The unknowns, their bounds and their ranges: the shares between the least and the widest; each move within its
    reasonable bounds from its vowel's spoken shape, `move_bounds`, over the body's own vowels as it has them.)

    (Each move begins at none, or at its bounds' nearer edge where its spoken shape stands outside them: a larynx
    every singer lowered.)

    (The Jacobian by columns, each a forward difference of its unknown's range's share, backward where the forward
    is out of bounds or refused; a share's column moves every vowel, a move's its own vowel's rows alone.)

    (The shares' columns done, the exit laid back where it stands for the moves'.)

    (The normal equations, a column left empty -- neither way allowed -- holding its unknown this step.) */
pub fn fit(t: &mut VocalTract, vowels: &[&str], measured: &Measured, settings: &Settings, ratio_only: bool) -> Result<Fitted, String> {
    let shapes = vowels.iter().map(|v| t.shape(v).ok_or_else(|| format!("no shape {v} in the body"))).collect::<Result<Vec<_>, _>>()?;
    let sung = vowels.iter().map(|v| measured.vowels.get(*v).ok_or_else(|| format!("no measures for a sung {v} (voices/lower-tract.json measured)"))).collect::<Result<Vec<_>, _>>()?;
    let spoken_shares = exit_shares(t);
    let (below_cm, above_cm) = (measured.ela_below_mm / MM_PER_CM, measured.hpa_above_mm / MM_PER_CM);
    let range: Vec<(f64, f64)> = t.param.iter().map(|p| (p.min, p.max)).collect();
    let mut problem = Problem { shapes, sung, spoken_hz: Vec::new(), range, settings, below_cm, above_cm, ratio_only };
    let spoken = (0..vowels.len())
        .map(|v| problem.heard(t, v, &[0.0; MOVED.len()]).ok_or_else(|| format!("{}: fewer than {} resonances spoken", vowels[v], settings.formants)))
        .collect::<Result<Vec<_>, _>>()?;
    problem.spoken_hz = spoken.iter().map(|h| h.resonances_hz[..settings.formants].to_vec()).collect();
    let (nv, nm) = (vowels.len(), MOVED.len());
    let m = 2 + nm * nv;
    let widest = widest_shares(t);
    let body: Vec<([f64; NUM_PARAMS], Option<f64>)> = t.shapes.iter().filter(|(n, _)| is_vowel_shape(n)).map(|(n, p)| (*p, vowel_rounding(n))).collect();
    let bounds: Vec<[(f64, f64); MOVED.len()]> = (0..nv).map(|v| move_bounds(&problem.range, &body, vowel_rounding(vowels[v]), &problem.shapes[v], problem.sung[v])).collect();
    let mut lo = vec![settings.share_least; 2];
    let mut hi = widest.to_vec();
    for b in &bounds {
        lo.extend(b.iter().map(|x| x.0));
        hi.extend(b.iter().map(|x| x.1));
    }
    if (0..2).any(|k| hi[k] <= lo[k]) {
        return Err(format!("the exit's widest shares {widest:?} are under the least asked, {}", settings.share_least));
    }
    let mut x: Vec<f64> = (0..m).map(|j| 0.0_f64.clamp(lo[j], hi[j])).collect();
    for k in 0..2 {
        x[k] = spoken_shares[k].clamp(lo[k], hi[k]);
    }
    let width: Vec<f64> = (0..m).map(|j| hi[j] - lo[j]).collect();
    let mut r = problem.all(t, &x).ok_or("the fit's start is refused: a vowel with fewer resonances than are held")?;
    let first = cost(&r);
    let mut c = first;
    let mut lambda = DAMPING_FIRST;
    let mut steps = 0;
    while steps < settings.steps {
        steps += 1;
        let mut jac: Vec<Vec<Vec<f64>>> = vec![Vec::new(); m];
        for j in 0..m {
            if j == 2 {
                set_exit_shares(t, [x[0], x[1]]);
            }
            let h = settings.difference_share * width[j];
            for h in [h, -h] {
                let mut q = x.clone();
                q[j] += h;
                if q[j] < lo[j] || q[j] > hi[j] {
                    continue;
                }
                let moved = if j < 2 {
                    problem.all(t, &q)
                } else {
                    let v = (j - 2) / nm;
                    problem.residuals(t, v, &q[2 + v * nm..2 + (v + 1) * nm]).map(|rv| {
                        let mut all = r.clone();
                        all[v] = rv;
                        all
                    })
                };
                if let Some(rq) = moved {
                    jac[j] = rq.iter().zip(&r).map(|(a, b)| a.iter().zip(b).map(|(y, z)| (y - z) / h).collect()).collect();
                    break;
                }
            }
        }
        let flat = |col: &Vec<Vec<f64>>| -> Vec<f64> { if col.is_empty() { vec![0.0; r.iter().map(Vec::len).sum()] } else { col.iter().flatten().copied().collect() } };
        let cols: Vec<Vec<f64>> = jac.iter().map(flat).collect();
        let rf: Vec<f64> = r.iter().flatten().copied().collect();
        let mut a = vec![0.0; m * m];
        let mut g = vec![0.0; m];
        for i in 0..m {
            g[i] = -cols[i].iter().zip(&rf).map(|(p, q)| p * q).sum::<f64>();
            for j in i..m {
                let s: f64 = cols[i].iter().zip(&cols[j]).map(|(p, q)| p * q).sum();
                a[i * m + j] = s;
                a[j * m + i] = s;
            }
        }
        let largest = (0..m).map(|i| a[i * m + i]).fold(0.0, f64::max);
        let mut accepted = false;
        while lambda < DAMPING_MOST {
            let mut damped = a.clone();
            for i in 0..m {
                damped[i * m + i] += lambda * a[i * m + i] + RIDGE * largest.max(f64::MIN_POSITIVE);
            }
            let Some(d) = cholesky_solve(&mut damped, &g, m) else {
                lambda *= DAMPING_FACTOR;
                continue;
            };
            let q: Vec<f64> = (0..m).map(|j| (x[j] + d[j]).clamp(lo[j], hi[j])).collect();
            if let Some(rq) = problem.all(t, &q) {
                let c1 = cost(&rq);
                if c1 < c {
                    accepted = c1 < c * (1.0 - LEAST_GAIN);
                    (x, r, c) = (q, rq, c1);
                    lambda = (lambda / DAMPING_FACTOR).max(DAMPING_LEAST);
                    break;
                }
            }
            lambda *= DAMPING_FACTOR;
        }
        if !accepted {
            break;
        }
    }
    set_exit_shares(t, [x[0], x[1]]);
    let mut fitted = Vec::with_capacity(nv);
    for (v, spoken) in spoken.into_iter().enumerate() {
        let moves: [f64; MOVED.len()] = std::array::from_fn(|k| problem.shape(v, &x[2 + v * nm..2 + (v + 1) * nm])[MOVED[k]] - problem.shapes[v][MOVED[k]]);
        let sung = problem.heard(t, v, &moves).ok_or_else(|| format!("{}: fewer than {} resonances sung", vowels[v], settings.formants))?;
        fitted.push(FittedVowel { vowel: vowels[v].to_string(), tongue_body: [problem.shapes[v][TCX], problem.shapes[v][TCY]], moves, bounds: bounds[v], spoken, sung });
    }
    Ok(Fitted { shares: [x[0], x[1]], spoken_shares, vowels: fitted, cost: [first, c], steps })
}

/**
    A voice type's lower tract as fitted (voices/lower-tract.json `types`): its exit's shares, and each fitted vowel's
    spoken tongue body and moves, by its parameters' names. */
#[derive(Clone, Debug, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct Laid {
    pub exit_shares: [f64; 2],
    pub vowels: Vec<LaidVowel>,
}

#[derive(Clone, Debug, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct LaidVowel {
    pub vowel: String,
    pub tongue_body: [f64; 2],
    pub moves: BTreeMap<String, f64>,
}

/// A voice type's fitted lower tract, read from voices/lower-tract.json.
pub fn laid(voice_type: &str) -> Result<Laid, String> {
    let path = format!("{}/voices/lower-tract.json", crate::home());
    let text = std::fs::read_to_string(&path).map_err(|e| format!("{path}: {e}"))?;
    let file: serde_json::Value = serde_json::from_str(&text).map_err(|e| format!("{path}: {e}"))?;
    let entry = file["types"].get(voice_type).ok_or_else(|| format!("{path}: no lower tract fitted for a {voice_type}"))?;
    serde_json::from_value(entry.clone()).map_err(|e| format!("{path}: types.{voice_type}: {e}"))
}

/**
    A body's lower tract laid as its voice type's was fitted: its exit at the fitted shares (within its own widest), and
    each of its shapes moved as the fitted vowels nearest it by the tongue body's place were, weighed by the inverse
    square of the distance -- each fitted vowel's own shape, anchored at the body's own tongue body for it, exactly as
    fitted -- a vowel's shape by all of MOVED, another's by its lower tract's alone; each within its parameter's range. */
pub fn lay(t: &mut VocalTract, laid: &Laid) -> Result<(), String> {
    let widest = widest_shares(t);
    set_exit_shares(t, [laid.exit_shares[0].min(widest[0]).max(0.0), laid.exit_shares[1].min(widest[1]).max(0.0)]);
    let mut anchors: Vec<([f64; 2], [f64; NUM_PARAMS])> = Vec::with_capacity(laid.vowels.len());
    for v in &laid.vowels {
        let at = t.shape(&v.vowel).map_or(v.tongue_body, |p| [p[TCX], p[TCY]]);
        let mut moves = [0.0; NUM_PARAMS];
        for (name, x) in &v.moves {
            let i = t.param.iter().position(|p| p.name == *name).ok_or_else(|| format!("{}: no parameter {name}", v.vowel))?;
            if !MOVED.contains(&i) {
                return Err(format!("{}: {name} is not a lower tract's move", v.vowel));
            }
            moves[i] = *x;
        }
        anchors.push((at, moves));
    }
    if anchors.is_empty() {
        return Ok(());
    }
    let range: Vec<(f64, f64)> = t.param.iter().map(|p| (p.min, p.max)).collect();
    for (name, p) in t.shapes.iter_mut() {
        let own = name.strip_suffix("-raw").unwrap_or(name);
        let moved: &[usize] = if is_vowel_shape(own) { &MOVED } else { &LOWER_TRACT };
        let d = interpolated(&anchors, [p[TCX], p[TCY]]);
        for &i in moved {
            p[i] = (p[i] + d[i]).clamp(range[i].0, range[i].1);
        }
    }
    Ok(())
}

/**
    The moves at a tongue body's place: the anchors' weighed by the inverse square of their distance, an anchor's own at
    it. */
fn interpolated(anchors: &[([f64; 2], [f64; NUM_PARAMS])], at: [f64; 2]) -> [f64; NUM_PARAMS] {
    let mut sum = [0.0; NUM_PARAMS];
    let mut weights = 0.0;
    for (a, moves) in anchors {
        let d2 = (a[0] - at[0]).powi(2) + (a[1] - at[1]).powi(2);
        if d2 < AT_AN_ANCHOR_CM2 {
            return *moves;
        }
        let w = 1.0 / d2;
        weights += w;
        for (s, m) in sum.iter_mut().zip(moves) {
            *s += w * m;
        }
    }
    sum.map(|s| s / weights)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::blend::{synthesis_home, voices_file, Voices};
    use crate::v24::speaker::Speaker;

    fn jd2() -> Option<VocalTract> {
        let voices = Voices::read(&voices_file()).unwrap();
        let home = synthesis_home();
        let file = voices.file(&home, "JD2").unwrap();
        if !std::path::Path::new(&file).exists() {
            eprintln!("skipped: JD2's file is not on this machine ({home})");
            return None;
        }
        Some(Speaker::read(&file).unwrap().tract)
    }

    fn file() -> serde_json::Value {
        serde_json::from_str(&std::fs::read_to_string(format!("{}/voices/lower-tract.json", crate::home())).unwrap()).unwrap()
    }

    /**
        JD2's [a]: its exit above its folds, the area under it some tenth of the hypopharynx's over it, as 2.4's
        narrowing larynx makes it (docs/VOCAL_TRACT.md, "The larynx tube's flare"). */
    #[test]
    fn a_shapes_lower_tract_is_measured() {
        let Some(mut t) = jd2() else { return };
        let a = t.shape("a").unwrap();
        t.calculate(&a);
        let m = measures(&t, 0.17, 1.0);
        assert!(m.exit_cm > 0.5 && m.exit_cm < 4.0, "{m:?}");
        assert!(m.ratio() > 0.02 && m.ratio() < 0.25, "{m:?}");
    }

    /// The exit laid at a share is read back at it; widened, the area under it grows and the ratio with it.
    #[test]
    fn the_exit_is_widened() {
        let Some(mut t) = jd2() else { return };
        let (own, widest) = (exit_shares(&t), widest_shares(&t));
        assert!(own[0] < widest[0] && own[1] < widest[1], "{own:?} {widest:?}");
        let a = t.shape("a").unwrap();
        t.calculate(&a);
        let before = measures(&t, 0.17, 1.0);
        let wider = [0.5 * (own[0] + widest[0]), 0.5 * (own[1] + widest[1])];
        set_exit_shares(&mut t, wider);
        assert!(exit_shares(&t).iter().zip(&wider).all(|(x, y)| (x - y).abs() < 1e-12));
        t.calculate(&a);
        let after = measures(&t, 0.17, 1.0);
        assert!(after.ela_cm2 > 1.5 * before.ela_cm2 && after.ratio() > before.ratio(), "{before:?} {after:?}");
    }

    /**
        Laid, each fitted vowel's shape is moved exactly as it was fitted; a vowel between them by a blend of theirs; a
        consonant's tongue body is left where it was. */
    #[test]
    fn a_fit_is_laid() {
        let Some(mut t) = jd2() else { return };
        let before = t.clone();
        let laid = Laid {
            exit_shares: exit_shares(&t),
            vowels: vec![
                LaidVowel { vowel: "a".into(), tongue_body: [0.0, 0.0], moves: [("HY".to_string(), -0.4), ("TCX".to_string(), 0.2)].into() },
                LaidVowel { vowel: "i".into(), tongue_body: [0.0, 0.0], moves: [("HY".to_string(), -0.2), ("TRX".to_string(), -0.1)].into() },
            ],
        };
        lay(&mut t, &laid).unwrap();
        let (a0, a1) = (before.shape("a").unwrap(), t.shape("a").unwrap());
        assert!((a1[HY] - (a0[HY] - 0.4).max(t.param[HY].min)).abs() < 1e-12 && (a1[TCX] - a0[TCX] - 0.2).abs() < 1e-12);
        let (i0, i1) = (before.shape("i").unwrap(), t.shape("i").unwrap());
        assert!((i1[TRX] - (i0[TRX] - 0.1).max(t.param[TRX].min)).abs() < 1e-12 && i1[TCX] == i0[TCX]);
        let (e0, e1) = (before.shape("e").unwrap(), t.shape("e").unwrap());
        assert!(e1[HY] < e0[HY] && e1[HY] > e0[HY] - 0.4 - 1e-12, "{} {}", e0[HY], e1[HY]);
        let consonant = before.shapes.iter().find(|(n, _)| n.contains('(')).map(|(n, _)| n.clone()).unwrap();
        let (c0, c1) = (before.shape(&consonant).unwrap(), t.shape(&consonant).unwrap());
        assert!(c1[TCX] == c0[TCX] && c1[TCY] == c0[TCY] && c1[HY] < c0[HY], "{consonant}");
    }

    /**
        The configuration is read: its measures for each vowel sung, its fit's settings, and every voice type's fit
        (voices/voice-types.json), so that any singer can be asked its lower tract: laid, and its sung vowels' ratio of
        ELA to HPA within `WITHIN_DEVIATIONS` of the singers' mean. */
    #[test]
    fn the_configuration_is_read() {
        const WITHIN_DEVIATIONS: f64 = 2.0;
        let f = file();
        let measured: Measured = serde_json::from_value(f["measured"].clone()).unwrap();
        assert!(["a", "e", "i", "o", "u"].iter().all(|v| measured.vowels[*v].log_ratio[1] > 0.0 && measured.vowels[*v].log_hpa_mm2[1] > 0.0));
        let s: Settings = serde_json::from_value(f["fit"].clone()).unwrap();
        assert!(s.formants > 0 && s.cents_per_deviation > 0.0 && s.steps > 0 && s.share_least > 0.0 && s.difference_share > 0.0 && s.difference_share < 0.1);
        let types: serde_json::Value = serde_json::from_str(&std::fs::read_to_string(format!("{}/voices/voice-types.json", crate::home())).unwrap()).unwrap();
        for name in types["presets"].as_object().unwrap().keys() {
            let l = laid(name).unwrap();
            assert!(l.exit_shares.iter().all(|s| *s > 0.0) && !l.vowels.is_empty(), "{name}");
            for v in f["types"][name]["fitted"]["vowels"].as_array().unwrap() {
                let (vowel, ratio) = (v["vowel"].as_str().unwrap(), v["sung"]["ratio"].as_f64().unwrap());
                let sung = &measured.vowels[vowel];
                let off = (ratio.ln() - sung.log_ratio[0]) / sung.log_ratio[1];
                assert!(off.abs() < WITHIN_DEVIATIONS, "{name} [{vowel}]: ELA/HPA {ratio}, {off:.2} deviations off the singers'");
            }
        }
    }

    /**
        Fitted, each vowel's moves stand within its bounds (the owner, 24 November 2026: "We shouldn't be allowing
        tunings to take parameters out of reasonable bounds"): its tongue's root and body within what the body's own
        vowels span, its larynx's lowering within the measured singers' least and most. Two steps on JD2's [i] and [e],
        whose tongue's root the unbounded fit had taken past every spoken vowel's on the men's bodies. */
    #[test]
    fn the_fit_holds_its_moves_within_bounds() {
        const NEAR: f64 = 1e-12;
        let Some(mut t) = jd2() else { return };
        let f = file();
        let measured: Measured = serde_json::from_value(f["measured"].clone()).unwrap();
        let settings = Settings { steps: 2, ..serde_json::from_value(f["fit"].clone()).unwrap() };
        let vowels: Vec<[f64; NUM_PARAMS]> = t.shapes.iter().filter(|(n, _)| is_vowel_shape(n)).map(|(_, p)| *p).collect();
        let fitted = fit(&mut t, &["i", "e"], &measured, &settings, false).unwrap();
        for v in &fitted.vowels {
            let spoken = t.shape(&v.vowel).unwrap();
            let [least, most] = measured.vowels[&v.vowel].lowering_span_mm;
            for (k, &i) in MOVED.iter().enumerate() {
                let (lo, hi) = if i == HY {
                    (-most / MM_PER_CM, -least / MM_PER_CM)
                } else {
                    let (a, b) = vowels.iter().map(|p| p[i]).fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), x| (a.min(x), b.max(x)));
                    (a - spoken[i], b - spoken[i])
                };
                let (name, bounds, moved) = (&t.param[i].name, v.bounds[k], v.moves[k]);
                assert!(bounds.0 >= lo - NEAR && bounds.1 <= hi + NEAR, "[{}] {name}: bounds {bounds:?}, the span {lo} to {hi}", v.vowel);
                assert!(moved >= bounds.0 - NEAR && moved <= bounds.1 + NEAR, "[{}] {name}: moved {moved}, outside {bounds:?}", v.vowel);
            }
        }
    }

    /**
        Every voice type's kept fit holds each vowel's moves within the bounds it was fitted in, its larynx's lowering
        within the measured singers' least and most (`move_bounds`). */
    // (The file keeps five places.)
    #[test]
    fn every_types_kept_moves_stand_within_their_bounds() {
        const PRINTED: f64 = 1e-5;
        let f = file();
        let measured: Measured = serde_json::from_value(f["measured"].clone()).unwrap();
        let (mut read, mut outside) = (0, Vec::new());
        for (name, kept) in f["types"].as_object().unwrap() {
            let laid: Laid = serde_json::from_value(kept.clone()).unwrap();
            for (v, record) in laid.vowels.iter().zip(kept["fitted"]["vowels"].as_array().unwrap()) {
                assert_eq!(record["vowel"].as_str(), Some(v.vowel.as_str()), "{name}");
                let [least, most] = measured.vowels[&v.vowel].lowering_span_mm;
                for (p, x) in &v.moves {
                    read += 1;
                    let b = &record["bounds"][p];
                    let Some((lo, hi)) = b[0].as_f64().zip(b[1].as_f64()) else {
                        outside.push(format!("{name}'s [{}] {p}: no bounds kept", v.vowel));
                        continue;
                    };
                    let measured_ok = p != "HY" || (lo >= -most / MM_PER_CM - PRINTED && hi <= -least / MM_PER_CM + PRINTED);
                    if !measured_ok || *x < lo - PRINTED || *x > hi + PRINTED {
                        outside.push(format!("{name}'s [{}] {p} moved {x}, within {lo} to {hi}", v.vowel));
                    }
                }
            }
        }
        assert!(read > 0 && outside.is_empty(), "{read} read; {}", outside.join("; "));
    }

    /**
        Two steps of the fit on JD2's [a] lower its cost, widening its exit toward the singers' ratio, its first
        resonances held. */
    #[test]
    fn the_fit_moves_toward_the_singers() {
        let Some(mut t) = jd2() else { return };
        let f = file();
        let measured: Measured = serde_json::from_value(f["measured"].clone()).unwrap();
        let settings = Settings { steps: 2, ..serde_json::from_value(f["fit"].clone()).unwrap() };
        let own = exit_shares(&t);
        let fitted = fit(&mut t, &["a"], &measured, &settings, false).unwrap();
        assert!(fitted.cost[1] < fitted.cost[0], "{:?}", fitted.cost);
        assert!(fitted.shares[0] > own[0] || fitted.shares[1] > own[1], "{:?} from {own:?}", fitted.shares);
        let v = &fitted.vowels[0];
        assert!(v.sung.measures.ratio() > v.spoken.measures.ratio(), "{v:?}");
    }
}
