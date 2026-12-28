/*
    A fold's section as MRI measures it, and the motions it answers the air with (research/VOCALWIND_DEEPER_MODELS.md
    1.6, *The fold's own section*), in the place of src/v24/section.rs's rectangle.

    The section, across the fibres midway along the folds, y toward the midline and z up, from the thyroarytenoid's
    medial edge: the muscle between a straight line it is held along, from its lateral corner down to its lower one, and
    two parabolas that meet at that edge; the cover on both, its lateral half the ligament's and its medial half the
    mucosa's, held where it ends (L. Wu & Z. Zhang 2016, doi:10.1121/1.4959599). Its tissue is incompressible and its
    fibres do not stretch as it swings, as the rectangle's (D. A. Berry & I. R. Titze 1996, doi:10.1121/1.416975), so
    its displacement is a stream function's; along the folds it is a half sine between the cartilages.

    With the air on every face of it, what the air does to it follows with nothing chosen: the same pressure on every
    face does no work on a body whose volume is kept, however hard it presses. A breath stopped above the folds leaves
    them at rest, where folds pressed on their medial face alone are blown open by it.

    The stream function is psi = (d e)^2 P_i P_j, d the distance from the held line and e the height over the cover's
    lower end, Legendre's polynomials over the box the outline lies in. Lengths are the section's at rest; stretched,
    its height and its depth shrink as the law has them, and the function is read on the shrunken section with the
    displacement toward the midline kept, so that a motion's travel at a share of the folds' height is the same number
    at every strain.

    The fold keeps WEDGE_MOTIONS combinations of those terms that no posture changes: of its answers to pushes on the
    face and over the upper margin, at a voice's frequencies and a few postures, the directions that carry most (their
    proper orthogonal decomposition: L. Sirovich 1987, doi:10.1090/qam/910462). A congruence keeps what a passive body
    is: its mass, its stiffness and its loss in them are smooth functions of the posture and positive at each, and so
    between any two of them. No mode is followed from one posture to the next, where two modes cross and change
    places. */
use super::constants::PI;
use super::section::{gauss, legendre, own_motions};
use std::sync::OnceLock;
use musebots_registry::arithmetic::{PAIR, QUADRUPLE, TRIPLE, TWO};

pub mod own;

/*
    (Its numbers, each with what it is and where it comes from, in acoustics/tract.json's `foldsWedge`.) */
include!(concat!(env!("OUT_DIR"), "/tract-v24-wedge.rs"));

/// The heights the air reads the face at.
pub const HEIGHTS: usize = WEDGE_FACE_HEIGHTS.len();
/// The motions the fold keeps, and the numbers of a symmetric table of them, its lower triangle by rows.
pub const MOTIONS: usize = WEDGE_MOTIONS;
pub const PAIRS: usize = MOTIONS * (MOTIONS + 1) / 2;
/// The stream function's terms.
const TERMS: usize = (WEDGE_ORDER + 1) * (WEDGE_ORDER + 1);
/// What the air pushes on: the face at each height, and the breath's side above the upper margin.
const PUSHED: usize = HEIGHTS + 1;

const HALF: f64 = 0.5;
/// Of a half sine along the folds' length, one over its mean, squared, times its square's mean: pi^2 / 8.
const ALONG_THE_FOLDS: f64 = PI * PI / 8.0;
/// The plane's strain energy's term of a tissue pressed with its fibres unstretched and its volume kept: 4 mu u_y^2.
const PRESSED_OVER_SHEAR: f64 = 4.0;

/// The fold's tissues: the muscle, the ligament, the mucosa on the medial face, and the rest of the mucosa.
pub const TISSUES: usize = 4;
const MUSCLE: usize = 0;
const LIGAMENT: usize = 1;
const FACE_MUCOSA: usize = 2;
const MUCOSA: usize = 3;

/**
    What holds each tissue along its fibres (dyn/cm2): the fibres' stress, which stores what it takes and loses
    nothing, and the shear along them, in which the tissue is strained. */
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Along {
    pub stress: [f64; TISSUES],
    pub slid: [f64; TISSUES],
}

/**
    A fold as it stands: its length (cm), its section's depth and height over the measured man's at rest, its
    tissue's density (g/cm3), what holds its tissues along their fibres, the muscle's and the ligament's damping ratio
    and the mucosa's, by the frequency it swings at. */
pub struct Stands {
    pub length: f64,
    pub depth: f64,
    pub height: f64,
    pub density: f64,
    pub along: Along,
    pub damping: f64,
    pub mucosa_damping: fn(f64) -> f64,
}

/// A point of the section, or a direction in it: toward the midline, up.
type Point = [f64; PAIR];

fn between(a: Point, b: Point, w: f64) -> Point {
    [a[0] + (b[0] - a[0]) * w, a[1] + (b[1] - a[1]) * w]
}

/// The stretches of the outline: the fold's upper face, and its medial face and what is under it.
#[derive(Clone, Copy)]
enum Outline {
    Upper,
    Medial,
}

impl Outline {
    /**
        The muscle's edge and the cover's outer one at `w` along the stretch -- from the lateral end of the upper face
        to the medial edge, from that edge down to the lower end -- each with its slope by `w`: the paper's parabolas,
        run by the square root of what is left of them so that both edges are at one height along the medial face. */
    fn at(self, w: f64) -> [(Point, Point); PAIR] {
        let ([ay, az], [cy, cz]) = (WEDGE_LATERAL_CM, WEDGE_INFERIOR_CM);
        let (over, under, q) = (WEDGE_COVER_ABOVE_CM, WEDGE_COVER_UNDER_CM, 1.0 - w);
        match self {
            Outline::Upper => {
                let (rise, falls) = (TWO * q - q * q, -TWO * (1.0 - q));
                [([ay * q, az * rise], [-ay, az * falls]), ([over + (ay - over) * q, (az + over) * rise], [over - ay, (az + over) * falls])]
            }
            Outline::Medial => {
                let (z, falls, outer) = (cz * (1.0 - q * q), TWO * cz * q, cy + under);
                [([cy * w, z], [cy, falls]), ([outer + (over - outer) * q, z], [outer - over, falls])]
            }
        }
    }

    /// The place along the medial face `under` below the medial edge (cm).
    fn down(under: f64) -> f64 {
        1.0 - (1.0 + under / WEDGE_INFERIOR_CM[1]).max(0.0).sqrt()
    }
}

/// How far behind the medial edge the cover's face lies `under` below it (cm), as measured.
pub fn behind(under: f64) -> f64 {
    WEDGE_COVER_ABOVE_CM - Outline::Medial.at(Outline::down(under))[1].0[0]
}

/**
    The stream function's terms at some points: each term's slope up and its slope across there, its second slopes'
    mixed one, up and across, each a row by the points. */
struct Rows {
    up: Vec<Vec<f64>>,
    across: Vec<Vec<f64>>,
    mixed: Vec<Vec<f64>>,
    up_twice: Vec<Vec<f64>>,
    across_twice: Vec<Vec<f64>>,
}

/// What a term is said by: its value, its two slopes and its three second ones.
const SAID: usize = 6;

/// The stream function's terms at a point, each with its slopes (`Rows`'s order), its own value first.
fn terms([y, z]: Point) -> Vec<[f64; SAID]> {
    let ([ay, az], [cy, cz]) = (WEDGE_LATERAL_CM, WEDGE_INFERIOR_CM);
    let long = (cy - ay).hypot(cz - az);
    let (a, b) = ((az - cz) / long, (cy - ay) / long);
    let (across, up) = (TWO / (WEDGE_COVER_ABOVE_CM - ay.min(cy)), TWO / (az + WEDGE_COVER_ABOVE_CM - cz));
    let (d, e) = ((y - cy) * a + (z - cz) * b, z - cz);
    let (py, dy, ddy) = legendre(WEDGE_ORDER, (y - ay.min(cy)) * across - 1.0);
    let (pz, dz, ddz) = legendre(WEDGE_ORDER, e * up - 1.0);
    let (q, qy, qz, qyz, qzz) = (d * e, a * e, b * e + d, a, TWO * b);
    let (w, wy, wz) = (q * q, TWO * q * qy, TWO * q * qz);
    let (wyy, wzz, wyz) = (TWO * qy * qy, TWO * qz * qz + TWO * q * qzz, TWO * qy * qz + TWO * q * qyz);
    (0..TERMS)
        .map(|t| {
            let (i, j) = (t / (WEDGE_ORDER + 1), t % (WEDGE_ORDER + 1));
            let (f, fy, fz) = (py[i] * pz[j], dy[i] * across * pz[j], py[i] * dz[j] * up);
            let (fyy, fzz, fyz) = (ddy[i] * across * across * pz[j], py[i] * ddz[j] * up * up, dy[i] * across * dz[j] * up);
            [
                w * f,
                wz * f + w * fz,
                wy * f + w * fy,
                wyz * f + wy * fz + wz * fy + w * fyz,
                wzz * f + TWO * wz * fz + w * fzz,
                wyy * f + TWO * wy * fy + w * fyy,
            ]
        })
        .collect()
}

/// The points the section's integrals are taken at: each with its area (cm2), and each tissue's own a run of them.
struct Points {
    at: Vec<Point>,
    area: Vec<f64>,
    runs: Vec<(usize, std::ops::Range<usize>)>,
}

impl Points {
    /**
        Over a fold whose medial face is `face` tall (cm): Gauss-Legendre's along each stretch of the outline and
        across each tissue there. The muscle's is spread from the held line, its parting under the medial edge; the
        medial face's mucosa is the cover's outer half down to the face's end. */
    fn over(face: f64) -> Points {
        let ([ay, az], [cy, cz]) = (WEDGE_LATERAL_CM, WEDGE_INFERIOR_CM);
        let long = (cy - ay).powi(2) + (cz - az).powi(2);
        let parting = -(ay * (cy - ay) + az * (cz - az)) / long;
        let (along, muscle, cover) = (gauss(WEDGE_POINTS_ALONG), gauss(WEDGE_POINTS_MUSCLE), gauss(WEDGE_POINTS_COVER));
        let cuts = [0.0, Outline::down(face), Outline::down(TWO * face), 1.0];
        let stretches = std::iter::once((Outline::Upper, 0.0, 1.0)).chain(cuts.windows(PAIR).map(|w| (Outline::Medial, w[0], w[1])));
        let mut found: Vec<(usize, Point, f64)> = Vec::new();
        for (stretch, from, to) in stretches {
            let held = |w: f64| {
                let share = if matches!(stretch, Outline::Upper) { parting * w } else { parting + (1.0 - parting) * w };
                (between(WEDGE_LATERAL_CM, WEDGE_INFERIOR_CM, share), if matches!(stretch, Outline::Upper) { parting } else { 1.0 - parting })
            };
            for &(node, weight) in &along {
                let w = from + (to - from) * HALF * (node + 1.0);
                let ([(inner, inner_by), (outer, outer_by)], (wall, runs)) = (stretch.at(w), held(w));
                let wall_by = [runs * (cy - ay), runs * (cz - az)];
                let (half, half_by) = (between(inner, outer, HALF), between(inner_by, outer_by, HALF));
                let on_the_face = matches!(stretch, Outline::Medial) && from == 0.0;
                let layers = [(MUSCLE, &muscle, (wall, wall_by), (inner, inner_by)), (LIGAMENT, &cover, (inner, inner_by), (half, half_by)), (if on_the_face { FACE_MUCOSA } else { MUCOSA }, &cover, (half, half_by), (outer, outer_by))];
                for (tissue, rule, (near, near_by), (far, far_by)) in layers {
                    for &(node, share) in rule {
                        let r = HALF * (node + 1.0);
                        let (by, out) = (between(near_by, far_by, r), [far[0] - near[0], far[1] - near[1]]);
                        let area = (by[0] * out[1] - by[1] * out[0]).abs() * HALF * weight * (to - from) * HALF * share;
                        found.push((tissue, between(near, far, r), area));
                    }
                }
            }
        }
        found.sort_by_key(|&(tissue, ..)| tissue);
        let runs = (0..TISSUES).map(|t| (t, found.partition_point(|&(of, ..)| of < t)..found.partition_point(|&(of, ..)| of <= t))).collect();
        Points { at: found.iter().map(|&(_, at, _)| at).collect(), area: found.iter().map(|&(.., area)| area).collect(), runs }
    }

    /**
        The tissue's shear modulus across its fibres at each point (dyn/cm2), a modulus `per_shear` times it: the
        muscle's one, the cover's by its height, `firm` times what was measured, the medial face `face` tall. */
    fn sheared(&self, face: f64, per_shear: f64, firm: f64) -> Vec<f64> {
        const DYN_CM2_PER_PA: f64 = 10.0;
        let [over, on, under] = WEDGE_COVER_MODULI_PA;
        let cover = |z: f64| {
            if z >= 0.0 {
                on + (over - on) * (z / WEDGE_COVER_ABOVE_CM).min(1.0)
            } else {
                on + (under - on) * ((-z - face) / face).clamp(0.0, 1.0)
            }
        };
        let muscle = &self.runs[MUSCLE].1;
        self.at.iter().enumerate().map(|(i, p)| DYN_CM2_PER_PA / per_shear * if muscle.contains(&i) { WEDGE_MUSCLE_MODULUS_PA } else { firm * cover(p[1]) }).collect()
    }
}

impl Rows {
    /// The stream function's terms, or with `kept` their combinations (each a row of its own), at the points.
    fn at(points: &Points, kept: Option<&[Vec<f64>]>) -> Rows {
        let found: Vec<Vec<[f64; SAID]>> = points.at.iter().map(|&p| terms(p)).collect();
        let row = |slope: usize| -> Vec<Vec<f64>> {
            match kept {
                None => (0..TERMS).map(|t| found.iter().map(|f| f[t][slope]).collect()).collect(),
                Some(kept) => kept.iter().map(|k| found.iter().map(|f| k.iter().zip(f).map(|(k, f)| k * f[slope]).sum()).collect()).collect(),
            }
        };
        let [_, up, across, mixed, up_twice, across_twice]: [Vec<Vec<f64>>; SAID] = std::array::from_fn(row);
        Rows { up, across, mixed, up_twice, across_twice }
    }
}

/**
    A set of motions' integrals over the section, each a square table of them: of their shear across the fibres by the
    tissue's modulus there, in the part of the fold whose loss is the whole fold's and in the mucosa (its four parts
    going each its own way as the section shrinks), and of their travel toward the midline and up, by tissue. */
#[derive(Clone, Debug, PartialEq)]
struct Integrals {
    n: usize,
    sheared: [[Vec<f64>; QUADRUPLE]; PAIR],
    travels: [[Vec<f64>; PAIR]; TISSUES],
}

/// A set of motions' mass, stiffness and strained stiffness -- the whole fold's loss's, the mucosa's -- each square.
struct Laid {
    mass: Vec<f64>,
    stiff: Vec<f64>,
    strained: [Vec<f64>; PAIR],
}

impl Integrals {
    fn of(points: &Points, rows: &Rows, sheared: &[f64]) -> Integrals {
        let n = rows.up.len();
        let table = |a: &[Vec<f64>], b: &[Vec<f64>], weight: &[f64], run: &std::ops::Range<usize>| -> Vec<f64> {
            let weighed: Vec<Vec<f64>> = b.iter().map(|b| run.clone().map(|i| b[i] * weight[i]).collect()).collect();
            let mut out = vec![0.0; n * n];
            for p in 0..n {
                for q in 0..n {
                    out[p * n + q] = a[p][run.clone()].iter().zip(&weighed[q]).map(|(a, b)| a * b).sum();
                }
            }
            out
        };
        let stiff: Vec<f64> = sheared.iter().zip(&points.area).map(|(mu, area)| mu * area).collect();
        let part = |from: usize, to: usize| {
            let run = points.runs[from].1.start..points.runs[to].1.end;
            let mut crossed = table(&rows.up_twice, &rows.across_twice, &stiff, &run);
            let turned = crossed.clone();
            for p in 0..n {
                for q in 0..n {
                    crossed[p * n + q] = HALF * (turned[p * n + q] + turned[q * n + p]);
                }
            }
            [table(&rows.mixed, &rows.mixed, &stiff, &run), table(&rows.up_twice, &rows.up_twice, &stiff, &run), crossed, table(&rows.across_twice, &rows.across_twice, &stiff, &run)]
        };
        let travels = std::array::from_fn(|t| [table(&rows.up, &rows.up, &points.area, &points.runs[t].1), table(&rows.across, &rows.across, &points.area, &points.runs[t].1)]);
        Integrals { n, sheared: [part(MUSCLE, LIGAMENT), part(FACE_MUCOSA, MUCOSA)], travels }
    }

    /**
        The motions of a fold that stands so. With its depth and its height s_y and s_z times the measured one's at
        rest, a motion psi(Y, Z) of the section at rest moves it psi_Z toward the midline and -(s_z / s_y) psi_Y up,
        and shears it by psi_YZ / s_y and psi_ZZ / s_z - (s_z / s_y^2) psi_YY. */
    fn laid(&self, fold: &Stands) -> Laid {
        let (depth, height) = (fold.depth, fold.height);
        let (slant, whole) = (height / depth, ALONG_THE_FOLDS * fold.length * depth * height);
        let by = [PRESSED_OVER_SHEAR / (depth * depth), 1.0 / (height * height), -TWO / (depth * depth), slant * slant / (depth * depth)];
        let string = (PI / fold.length) * (PI / fold.length);
        let mut out = Laid { mass: vec![0.0; self.n * self.n], stiff: vec![0.0; self.n * self.n], strained: [vec![0.0; self.n * self.n], vec![0.0; self.n * self.n]] };
        let add = |to: &mut [f64], from: &[f64], by: f64| to.iter_mut().zip(from).for_each(|(to, from)| *to += by * from);
        for (part, tables) in self.sheared.iter().enumerate() {
            for (table, by) in tables.iter().zip(by) {
                add(&mut out.stiff, table, whole * by);
                add(&mut out.strained[part], table, whole * by);
            }
        }
        for (tissue, tables) in self.travels.iter().enumerate() {
            let part = (tissue == FACE_MUCOSA || tissue == MUCOSA) as usize;
            for (table, by) in tables.iter().zip([1.0, slant * slant]) {
                add(&mut out.mass, table, whole * by * fold.density);
                add(&mut out.stiff, table, whole * by * string * (fold.along.stress[tissue] + fold.along.slid[tissue]));
                add(&mut out.strained[part], table, whole * by * string * fold.along.slid[tissue]);
            }
        }
        out
    }
}

/**
    What a set of motions does where the air pushes: each height's opening, then the room it gives the air over the
    upper margin (the stream function there: what the fold's upper face sinks by), each on the section at rest. The
    air reads the face as straight between its heights, so that the heights' openings are those of the straight pieces
    nearest the face's own opening all along it (least squares): the push on the pieces is then the push on the face,
    its volume theirs, and nothing gathers the push of a stretch at one point, to which soft tissue gives way without
    end as its motions are laid finer. */
/*
    (the sums along each stretch: of the pieces' levers' products, and of each lever with each term's opening) */
fn pushed(face: f64, kept: Option<&[Vec<f64>]>) -> [Vec<f64>; PUSHED] {
    let mut levers = [0.0; HEIGHTS * (HEIGHTS + 1) / 2];
    let mut opened = vec![[0.0; HEIGHTS]; TERMS];
    for k in 0..HEIGHTS - 1 {
        let (from, to) = (WEDGE_FACE_HEIGHTS[k] * face, WEDGE_FACE_HEIGHTS[k + 1] * face);
        for (node, weight) in gauss(WEDGE_POINTS_ALONG) {
            let next = HALF * (node + 1.0);
            let (lever, weight) = ([1.0 - next, next], HALF * weight * (from - to));
            let (at, by) = Outline::Medial.at(Outline::down(from + (to - from) * next))[1];
            levers[pair(k, k)] += weight * lever[0] * lever[0];
            levers[pair(k + 1, k)] += weight * lever[1] * lever[0];
            levers[pair(k + 1, k + 1)] += weight * lever[1] * lever[1];
            for (sums, t) in opened.iter_mut().zip(terms(at)) {
                let opens = -(t[2] * by[0] / by[1] + t[1]);
                (sums[k], sums[k + 1]) = (sums[k] + weight * lever[0] * opens, sums[k + 1] + weight * lever[1] * opens);
            }
        }
    }
    factor(HEIGHTS, &mut levers);
    opened.iter_mut().for_each(|sums| solve(HEIGHTS, &levers, sums));
    let margin = terms(Outline::Medial.at(0.0)[1].0);
    std::array::from_fn(|k| {
        let row: Vec<f64> = if k == HEIGHTS { margin.iter().map(|t| t[0]).collect() } else { opened.iter().map(|sums| sums[k]).collect() };
        match kept {
            None => row,
            Some(kept) => kept.iter().map(|k| dot(k, &row)).collect(),
        }
    })
}

/**
    The upper margin's own share of the mean of the face's opening over the folds' thickness, and the other heights':
    the trapezium's over the heights from the thickness under the margin up to it. */
pub fn medial_shares() -> [f64; HEIGHTS] {
    let mut out = [0.0; HEIGHTS];
    for k in 1..HEIGHTS {
        let (from, to) = (WEDGE_FACE_HEIGHTS[k - 1].min(1.0), WEDGE_FACE_HEIGHTS[k].min(1.0));
        out[k - 1] += HALF * (from - to);
        out[k] += HALF * (from - to);
    }
    out
}

/// A symmetric table's lower triangle by rows, and where a pair is in it.
#[inline(always)]
pub fn pair(p: usize, q: usize) -> usize {
    let (high, low) = (p.max(q), p.min(q));
    high * (high + 1) / 2 + low
}

/// How many sums a product is taken in side by side.
const LANES: usize = 8;

#[inline(always)]
pub fn dot(a: &[f64], b: &[f64]) -> f64 {
    let (mut sums, a, b) = ([0.0; LANES], a.chunks_exact(LANES), b.chunks_exact(LANES));
    let last: f64 = a.remainder().iter().zip(b.remainder()).map(|(a, b)| a * b).sum();
    for (a, b) in a.zip(b) {
        for k in 0..LANES {
            sums[k] += a[k] * b[k];
        }
    }
    sums.iter().sum::<f64>() + last
}

/**
    `table`'s factor in its place, both a lower triangle by rows: L^T L = the table, which is positive -- its last
    motion taken out first, so that every sum runs along a row. */
#[inline]
pub fn factor(n: usize, table: &mut [f64]) {
    for p in (0..n).rev() {
        let (before, row) = table.split_at_mut(p * (p + 1) / 2);
        let row = &mut row[..=p];
        let own = row[p].max(f64::MIN_POSITIVE).sqrt();
        row[p] = own;
        row[..p].iter_mut().for_each(|a| *a /= own);
        for q in 0..p {
            let share = row[q];
            before[q * (q + 1) / 2..=q * (q + 1) / 2 + q].iter_mut().zip(&*row).for_each(|(to, a)| *to -= share * a);
        }
    }
}

/// The system of a table `factor` has taken, solved in `x`'s place.
#[inline]
pub fn solve(n: usize, factor: &[f64], x: &mut [f64]) {
    let row = |p: usize| &factor[p * (p + 1) / 2..=p * (p + 1) / 2 + p];
    for p in (0..n).rev() {
        let (before, own) = x.split_at_mut(p);
        own[0] /= row(p)[p];
        let own = own[0];
        before.iter_mut().zip(row(p)).for_each(|(x, a)| *x -= a * own);
    }
    for p in 0..n {
        x[p] = (x[p] - dot(&row(p)[..p], &x[..p])) / row(p)[p];
    }
}

/// A symmetric table (its lower triangle) times a vector, added to `out`.
pub fn times(n: usize, table: &[f64], x: &[f64], out: &mut [f64]) {
    for p in 0..n {
        let row = &table[p * (p + 1) / 2..=p * (p + 1) / 2 + p];
        out[p] += dot(row, &x[..=p]);
        let own = x[p];
        out[..p].iter_mut().zip(row).for_each(|(o, a)| *o += a * own);
    }
}

/**
    What a damped fold answers steady pushes with: `held` its stiffness less its inertia and its loss, a square table of
    complex numbers (symmetric, its loss positive, so that it is eliminated in order without a pivot looked for), and
    each push real. Each answer its part in step with the push and its part a quarter turn off it. */
fn answers(n: usize, mut held: Vec<[f64; PAIR]>, pushes: &[Vec<f64>]) -> Vec<[Vec<f64>; PAIR]> {
    let by = |[a, b]: [f64; PAIR], [c, d]: [f64; PAIR]| [a * c - b * d, a * d + b * c];
    let inverse = |[a, b]: [f64; PAIR]| [a / (a * a + b * b), -b / (a * a + b * b)];
    let mut right: Vec<Vec<[f64; PAIR]>> = pushes.iter().map(|push| push.iter().map(|x| [*x, 0.0]).collect()).collect();
    for k in 0..n {
        let pivot = inverse(held[k * n + k]);
        let row: Vec<[f64; PAIR]> = held[k * n..(k + 1) * n].to_vec();
        for i in k + 1..n {
            let share = by(held[i * n + k], pivot);
            for (to, from) in held[i * n + k..(i + 1) * n].iter_mut().zip(&row[k..]) {
                let taken = by(share, *from);
                *to = [to[0] - taken[0], to[1] - taken[1]];
            }
            for x in &mut right {
                let taken = by(share, x[k]);
                x[i] = [x[i][0] - taken[0], x[i][1] - taken[1]];
            }
        }
    }
    right
        .into_iter()
        .map(|mut x| {
            for k in (0..n).rev() {
                let known = (k + 1..n).fold([0.0; PAIR], |sum, j| {
                    let own = by(held[k * n + j], x[j]);
                    [sum[0] + own[0], sum[1] + own[1]]
                });
                x[k] = by([x[k][0] - known[0], x[k][1] - known[1]], inverse(held[k * n + k]));
            }
            [x.iter().map(|x| x[0]).collect(), x.iter().map(|x| x[1]).collect()]
        })
        .collect()
}

fn packed(n: usize, square: &[f64]) -> Vec<f64> {
    (0..n).flat_map(|p| (0..=p).map(move |q| square[p * n + q])).collect()
}

/**
    What a fold answers a steady even push on its medial face with, its mass and stiffness lower triangles by rows: the
    pitch the folds sound at (Hz), by the frequency of the shape that push gives them, and how stiff they stand against
    it on its mean opening (dyn/cm). */
fn slowly(n: usize, mass: &[f64], stiff: &[f64], pushed: &[Vec<f64>; PUSHED]) -> [f64; PAIR] {
    let shares = medial_shares();
    let push: Vec<f64> = (0..n).map(|m| (0..HEIGHTS).map(|k| shares[k] * pushed[k][m]).sum()).collect();
    let (mut held, mut slow, mut carried) = (stiff.to_vec(), push.clone(), vec![0.0; n]);
    factor(n, &mut held);
    solve(n, &held, &mut slow);
    times(n, mass, &slow, &mut carried);
    let yields = dot(&push, &slow);
    [WEDGE_SOUNDS_OVER * (yields / dot(&slow, &carried)).sqrt() / (2.0 * PI), 1.0 / yields]
}

/**
    A fold's own motions at a posture, all its numbers in one row so that one posture is laid between others by a
    sum: their mass (g) and stiffness (dyn/cm) and their loss (g/s: a force on their speeds), one fold's, each a
    lower triangle; each height's opening by each motion, the mean along the folds; the room each gives the air over
    the upper margin (cm2: a volume a unit of the motion, one fold's); the pitch the folds sound at (Hz); and the
    stiffness of a steady even push on their medial face, on its mean opening (dyn/cm). */
#[derive(Clone, Debug, PartialEq)]
pub struct Posture {
    numbers: Vec<f64>,
}

const NUMBERS: usize = 3 * PAIRS + PUSHED * MOTIONS + 2;

impl Default for Posture {
    fn default() -> Posture {
        Posture { numbers: vec![0.0; NUMBERS] }
    }
}

impl Posture {
    pub fn mass(&self) -> &[f64] {
        &self.numbers[..PAIRS]
    }

    pub fn stiff(&self) -> &[f64] {
        &self.numbers[PAIRS..PAIR * PAIRS]
    }

    pub fn lossy(&self) -> &[f64] {
        &self.numbers[PAIR * PAIRS..TRIPLE * PAIRS]
    }

    /// Each motion's opening of the face at height `k`.
    pub fn opens(&self, k: usize) -> &[f64] {
        &self.numbers[TRIPLE * PAIRS + k * MOTIONS..TRIPLE * PAIRS + (k + 1) * MOTIONS]
    }

    /// The room each motion gives the air over the upper margin.
    pub fn above(&self) -> &[f64] {
        self.opens(HEIGHTS)
    }

    pub fn sounding_hz(&self) -> f64 {
        self.numbers[NUMBERS - PAIR]
    }

    pub fn held(&self) -> f64 {
        self.numbers[NUMBERS - 1]
    }

    /**
        The motions a set of integrals gives a fold that stands so, pushed at by the air as `pushed` says. Its loss is
        each of its own modes' -- the tissues' damping ratios, each on its share of the energy the mode stores where
        its tissue is strained, the mucosa's at the mode's own frequency -- laid back on the motions kept (E. E. Ungar
        & E. M. Kerwin 1962, doi:10.1121/1.1918227). */
    fn of(integrals: &Integrals, pushed: &[Vec<f64>; PUSHED], fold: &Stands) -> Posture {
        let n = integrals.n;
        let laid = integrals.laid(fold);
        let mut lossy = vec![0.0; n * n];
        let full = |table: &[f64], u: &[f64]| -> Vec<f64> { (0..n).map(|p| dot(&table[p * n..(p + 1) * n], u)).collect() };
        for (square, mode) in own_motions(n, &laid.mass, &laid.stiff) {
            let omega = square.max(0.0).sqrt();
            let ratios = [fold.damping, (fold.mucosa_damping)(omega / (2.0 * PI))];
            let ratio: f64 = laid.strained.iter().zip(ratios).map(|(part, ratio)| ratio * dot(&mode, &full(part, &mode))).sum::<f64>() / square;
            let carried = full(&laid.mass, &mode);
            for p in 0..n {
                for q in 0..n {
                    lossy[p * n + q] += TWO * ratio * omega * carried[p] * carried[q];
                }
            }
        }
        let (mass, stiff) = (packed(n, &laid.mass), packed(n, &laid.stiff));
        let answered = slowly(n, &mass, &stiff, pushed);
        let over = fold.height * fold.length;
        let numbers = mass.into_iter().chain(stiff).chain(packed(n, &lossy)).chain(pushed[..HEIGHTS].iter().flatten().copied()).chain(pushed[HEIGHTS].iter().map(|a| over * a)).chain(answered).collect();
        Posture { numbers }
    }
}

/**
    A fold's section on the motions it keeps (`kept`, each a combination of the stream function's terms); its medial
    face `face` tall at rest in the measured section's own size, its moduli `per_shear` times its shear moduli, its
    cover's `firm` times the measured ones. */
#[derive(Clone, Debug, PartialEq)]
pub struct Wedge {
    per_shear: f64,
    firm: f64,
    face: f64,
    kept: Vec<Vec<f64>>,
}

/**
    That fold keeping one share of its thickness: its integrals and what the air's pushes do to it there, and at each
    strain and activity it is asked for the pitch it sounds at and its whole posture, each found when first read. */
#[derive(Clone, Debug, PartialEq)]
struct Slice {
    integrals: Integrals,
    pushed: [Vec<f64>; PUSHED],
    pitches: Vec<OnceLock<f64>>,
    postures: Vec<OnceLock<Posture>>,
}

impl Wedge {
    /**
        A fold whose medial face is `face` tall at rest (cm) in the measured section's own size, its moduli `per_shear`
        times its shear moduli, its cover's `firm` times the measured ones; `stands` says how it stands at a strain and an activity. The motions kept: its answers
        to the air's pushes at the frequencies WEDGE_ANSWERED_HZ and the postures WEDGE_ANSWERED_AT, and of what they
        span the directions that carry most of them all, each answer weighed half way between its own size and one, so
        that neither the slack fold's large slow answers nor its small quick ones are all that is kept. */
    /*
        (each answer the damped fold's: its loss at each frequency as each tissue's share of its stiffness)

        (the directions: the answers' sums of squares, a square table by the terms in the mass's own measure, whose
        largest motions they are) */
    pub fn of(face: f64, per_shear: f64, firm: f64, stands: impl Fn(f64, f64) -> Stands) -> Wedge {
        let n = TERMS;
        let mut carried = vec![0.0; n * n];
        let mut whole = None;
        for at in WEDGE_ANSWERED_AT.chunks(TRIPLE) {
            let (fold, face) = (stands(at[0], at[1]), at[2] * face);
            let points = Points::over(face);
            let laid = Integrals::of(&points, &Rows::at(&points, None), &points.sheared(face, per_shear, firm)).laid(&fold);
            let push = pushed(face, None);
            let measure = whole.get_or_insert_with(|| packed(n, &laid.mass));
            for hz in WEDGE_ANSWERED_HZ {
                let omega = 2.0 * PI * hz;
                let lost = if hz > 0.0 { [TWO * fold.damping, TWO * (fold.mucosa_damping)(hz)] } else { [0.0; PAIR] };
                let held: Vec<[f64; PAIR]> = (0..n * n).map(|i| [laid.stiff[i] - omega * omega * laid.mass[i], lost[0] * laid.strained[0][i] + lost[1] * laid.strained[1][i]]).collect();
                for answer in answers(n, held, &push) {
                    let mut momentum = [vec![0.0; n], vec![0.0; n]];
                    for part in 0..PAIR {
                        times(n, measure, &answer[part], &mut momentum[part]);
                    }
                    let weight = (dot(&answer[0], &momentum[0]) + dot(&answer[1], &momentum[1])).sqrt();
                    for part in &momentum {
                        for p in 0..n {
                            let own = part[p] / weight;
                            carried[p * n..(p + 1) * n].iter_mut().zip(part).for_each(|(c, x)| *c += own * x);
                        }
                    }
                }
            }
        }
        let measure = whole.unwrap_or_default();
        let square: Vec<f64> = (0..n * n).map(|i| measure[pair(i / n, i % n)]).collect();
        let mut kept = own_motions(n, &square, &carried);
        kept.sort_by(|a, b| b.0.total_cmp(&a.0));
        Wedge { per_shear, firm, face, kept: kept.into_iter().take(MOTIONS).map(|(_, x)| x).collect() }
    }

    /// The fold keeping `thinned` of its thickness, `count` postures of it to be read.
    fn slice(&self, thinned: f64, count: usize) -> Slice {
        let face = thinned * self.face;
        let points = Points::over(face);
        Slice {
            integrals: Integrals::of(&points, &Rows::at(&points, Some(&self.kept)), &points.sheared(face, self.per_shear, self.firm)),
            pushed: pushed(face, Some(&self.kept)),
            pitches: vec![OnceLock::new(); count],
            postures: vec![OnceLock::new(); count],
        }
    }
}

/**
    The postures of a fold over its strain, its thyroarytenoid's activity and the share of its thickness it keeps, on a
    grid, each of its points found when first read, read straight between them: every number of a posture between two
    is between theirs, its mass, its stiffness and its loss positive as theirs are. */
#[derive(Clone, Debug, PartialEq)]
pub struct Postures {
    wedge: Wedge,
    strains: (f64, f64, usize),
    activities: usize,
    thinned_step: f64,
    slices: Vec<OnceLock<Slice>>,
}

impl Postures {
    /**
        A fold's postures at `strains` (the least, the most and how many), `activities` steps of the activity from none
        to its whole, and `slices` of the share of the thickness kept, from the whole down by `thinned_step`. */
    pub fn new(wedge: Wedge, strains: (f64, f64, usize), activities: usize, thinned_step: f64, slices: usize) -> Postures {
        Postures { wedge, strains, activities, thinned_step, slices: vec![OnceLock::new(); slices] }
    }

    /// How many shares of the thickness kept it is laid for.
    pub fn slices(&self) -> usize {
        self.slices.len()
    }

    /**
        The points of the grid about a strain, an activity and a share of the thickness kept, held at its ends, each
        given to `each` with its slice, its place in it, its strain and activity, and its share of what is read. */
    fn about(&self, [strain, activity, thinned]: [f64; TRIPLE], mut each: impl FnMut(&Slice, usize, [f64; PAIR], f64)) {
        let (least, most, count) = self.strains;
        let place = |x: f64, last: usize| {
            let x = x.clamp(0.0, last as f64);
            let i = (x as usize).min(last.saturating_sub(1));
            [(i, 1.0 - (x - i as f64)), (i + 1, x - i as f64)]
        };
        let last = count - 1;
        for (k, thin) in place((1.0 - thinned) / self.thinned_step, self.slices.len() - 1).into_iter().filter(|(_, w)| *w > 0.0) {
            let slice = self.slices[k].get_or_init(|| self.wedge.slice(1.0 - k as f64 * self.thinned_step, count * (self.activities + 1)));
            for (i, stretched) in place((strain - least) / (most - least) * last as f64, last).into_iter().filter(|(_, w)| *w > 0.0) {
                for (a, active) in place(activity * self.activities as f64, self.activities).into_iter().filter(|(_, w)| *w > 0.0) {
                    each(slice, i * (self.activities + 1) + a, [least + (most - least) * i as f64 / last as f64, a as f64 / self.activities as f64], thin * stretched * active);
                }
            }
        }
    }

    /// The posture there, laid in `into`; `stands` says how the fold stands at a strain and an activity.
    pub fn read(&self, at: [f64; TRIPLE], stands: impl Fn(f64, f64) -> Stands, into: &mut Posture) {
        into.numbers.fill(0.0);
        self.about(at, |slice, n, [strain, ta], share| {
            let found = slice.postures[n].get_or_init(|| Posture::of(&slice.integrals, &slice.pushed, &stands(strain, ta)));
            into.numbers.iter_mut().zip(&found.numbers).for_each(|(to, from)| *to += share * from);
        });
    }

    /// The pitch the folds sound at there (Hz): the posture's own number, found without the rest of it.
    pub fn sounding_hz(&self, at: [f64; TRIPLE], stands: impl Fn(f64, f64) -> Stands) -> f64 {
        let mut out = 0.0;
        self.about(at, |slice, n, [strain, ta], share| {
            out += share * slice.pitches[n].get_or_init(|| {
                let (n, laid) = (slice.integrals.n, slice.integrals.laid(&stands(strain, ta)));
                slowly(n, &packed(n, &laid.mass), &packed(n, &laid.stiff), &slice.pushed)[0]
            });
        });
        out
    }
}

#[cfg(test)]
mod tests {
    use super::super::masses::MeasuredLaw;
    use super::*;

    const FACE: f64 = 0.3;
    const PER_SHEAR: f64 = 3.9;

    fn mans(strain: f64, ta: f64) -> Stands {
        MeasuredLaw::for_size(1.0).with_the_cover_as_measured().stands_at(strain, ta)
    }

    fn integrals(face: f64, kept: Option<&[Vec<f64>]>) -> Integrals {
        let points = Points::over(face);
        Integrals::of(&points, &Rows::at(&points, kept), &points.sheared(face, PER_SHEAR, 1.0))
    }

    /**
        The section's lowest motions at a man's posture, his thyroarytenoid at a tenth, against a finite element mesh
        of the same outline and tissues, a scratch calculation of ours of 22 December 2026 (its first four, Hz). */
    #[test]
    fn its_motions_are_a_mesh_s() {
        let laid = integrals(FACE, None).laid(&mans(0.0, 0.1));
        let mut hz: Vec<f64> = own_motions(TERMS, &laid.mass, &laid.stiff).iter().map(|(square, _)| square.max(0.0).sqrt() / (2.0 * PI)).collect();
        hz.sort_by(f64::total_cmp);
        for (got, mesh) in hz.iter().zip([99.0, 114.7, 124.7, 138.9]) {
            assert!((got / mesh - 1.0).abs() < 0.01, "{:?} Hz, the mesh's 99.0, 114.7, 124.7 and 138.9", &hz[..4]);
        }
    }

    /// What the pushes on a posture's face and over its margin move there, at a frequency: a table, complex.
    fn moved(posture: (&[f64], &[f64], &[f64]), push: &[Vec<f64>; PUSHED], hz: f64) -> Vec<[f64; 2]> {
        let (n, omega) = (push[0].len(), 2.0 * PI * hz);
        let (mass, stiff, lossy) = posture;
        let held = (0..n * n).map(|i| [stiff[pair(i / n, i % n)] - omega * omega * mass[pair(i / n, i % n)], omega * lossy[pair(i / n, i % n)]]).collect();
        answers(n, held, push).iter().flat_map(|answer| push.iter().map(|push| [dot(push, &answer[0]), dot(push, &answer[1])]).collect::<Vec<_>>()).collect()
    }

    /**
        The motions kept answer the air as the whole basis does, most at postures none of them was chosen at: how far
        off, of the whole answer, at a voice's frequencies. */
    #[test]
    fn the_motions_kept_answer_as_the_whole() {
        let wedge = Wedge::of(FACE, PER_SHEAR, 1.0, mans);
        let frequencies = [60.0, 100.0, 150.0, 200.0, 300.0, 450.0, 700.0, 1000.0];
        let (mut worst, mut mean) = ([0.0f64; 8], [0.0; 8]);
        let postures = [(-0.05, 0.1), (0.0, 0.1), (0.05, 0.2), (0.1, 0.1), (0.1, 0.4), (0.3, 0.05), (0.4, 0.3)];
        for thinned in [1.0, 0.7] {
            let whole = Wedge { kept: (0..TERMS).map(|t| (0..TERMS).map(|u| (t == u) as u8 as f64).collect()).collect(), ..wedge.clone() };
            for (strain, ta) in postures {
                let face = thinned * FACE;
                let at = |wedge: &Wedge| {
                    let push = pushed(face, Some(&wedge.kept));
                    let posture = Posture::of(&integrals(face, Some(&wedge.kept)), &push, &mans(strain, ta));
                    let pairs = wedge.kept.len() * (wedge.kept.len() + 1) / 2;
                    frequencies.map(|hz| moved((&posture.numbers[..pairs], &posture.numbers[pairs..2 * pairs], &posture.numbers[2 * pairs..3 * pairs]), &push, hz))
                };
                let (kept, all) = (at(&wedge), at(&whole));
                for (k, (a, b)) in kept.iter().zip(&all).enumerate() {
                    let size = |x: &[[f64; 2]]| x.iter().map(|[a, b]| a * a + b * b).sum::<f64>().sqrt();
                    let off = size(&a.iter().zip(b).map(|(a, b)| [a[0] - b[0], a[1] - b[1]]).collect::<Vec<_>>()) / size(b);
                    worst[k] = worst[k].max(off);
                    mean[k] += off / (2 * postures.len()) as f64;
                }
            }
        }
        assert!(worst.iter().all(|off| *off < 0.2) && mean.iter().all(|off| *off < 0.1), "off by at most {worst:.3?}, by {mean:.3?} on the mean");
    }
}
