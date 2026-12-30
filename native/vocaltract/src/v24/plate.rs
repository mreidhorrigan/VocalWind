/*
    The glottis's air on the paper's plate (vtl-stream medial=plate; research/VOCALWIND_DEEPER_MODELS.md 1.6, *Its
    design*), where the two steps lay each mass's section even. One straight medial surface runs through the folds' two
    masses, each at the middle of its region -- the lower mass's thickness from the entrance, the upper's above it -- so
    that an even pressure pushes them with the paper's shares, L p zn and L p (T - zn) (I. R. Titze & B. H. Story 2002,
    doi:10.1121/1.1496080; B. H. Story's LeTalker 1.22, calc_pressures.m). Each height's opening is the triangle along
    the folds' length that each section's is in the two steps (VocalTractLab 2.4's triangular glottis, `part_of`): the
    folds meet at the front and stand apart at the vocal processes by the rest there -- the law's at the lower margin
    and at the upper, joined straight (Titze & Story's xi01 and xi02) -- pressed folds parallel; the chink beside it.

    The air's energy is the whole column's, 1/2 rho Q(z)^2 / a(z) over the depth, a held to the least area the engine
    holds; with the squeezed air's own inertia left out, as the exchange leaves it, that is the edge's momentum's, of
    inertance rho times the integral of 1/a (`Stored`, the energy pass): a smooth function of the masses' places, whose
    change over a move is the moving air's push on them. Its losses (`PlateAir`, the loss pass): the entrance's and the
    exit's, 2.4's, on the openings and flows there; past the narrowest height the flow separates where the opening
    first reaches PLATE_SEPARATION_RATIO times the narrowest's, and beyond, the jet keeps the pressure it separated at --
    a loss spread along the separated walls, rho a'/a^3 times the flow squared where the opening widens (a flow down
    the mirror); and 2.4's viscous law spread along the depth, exact in the walls' rates. Each loss's flow is the flow
    at the regions' junction plus what the walls displace between there and where it sits, by the wave law's share of
    a plug in each region.

    The integrals along the depth are exact where the opening is straight in it, else by Gauss-Legendre's rule on each
    smooth piece -- split where the opening's form changes, where it crosses the least area, and for the losses where
    their laws change -- its sub-pieces graded geometrically toward where the opening closes. */
use super::constants::{AC_EXPONENT, AC_FREQUENCY_HZ, AC_R0, AMBIENT_DENSITY_CGS, DC_EXPONENT, DC_R0, PI, REF_AREA_CM2};
use super::passive::viscous_per_length;
use super::tds::MIN_AREA_CM2;
use std::sync::OnceLock;

/*
    (Its numbers, each with what it is and where it comes from, in acoustics/tract.json's `foldsPlate`:
    PLATE_SEPARATION_RATIO, PLATE_GAUSS_POINTS and PLATE_GRADED_PIECES.) */
include!(concat!(env!("OUT_DIR"), "/tract-v24-plate.rs"));

/// Gauss-Legendre's points on each sub-piece.
pub(super) const N: usize = PLATE_GAUSS_POINTS;
const HALF: f64 = 0.5;
const A_THIRD: f64 = 1.0 / 3.0;
const A_QUARTER: f64 = 0.25;
/// The gap between the folds: twice each fold's half-width.
const BOTH_FOLDS: f64 = 2.0;
/**
    Of half a square's mean: where a pass beyond the midline runs straight from a to b along the folds' length, half
    its square's mean is (a^2 + ab + b^2)/6; a triangle's closed part's, -s^3/(6 r). */
pub(super) const A_SIXTH: f64 = 1.0 / 6.0;
/**
    Simpson's weights, of a piece's length: each end's and the middle's (exact where the integrand is a square in
    the depth). */
pub(super) const SIMPSON_END: f64 = 1.0 / 6.0;
pub(super) const SIMPSON_MIDDLE: f64 = 4.0 / 6.0;
/**
    Where the opening's change over a straight piece, over its opening at the piece's start, is under this, log(1 +
    d)/d is taken by its series to d^3/4: the next term, d^4/5, is then under a 64-bit float's last place. */
const SERIES_UNDER: f64 = 1e-4;
/**
    Newton's rounds for each root of the Legendre polynomial, from Tricomi's first guess cos(pi (i + 3/4)/(n + 1/2)):
    five or six find each to a 64-bit float's last place. */
const LEGENDRE_ROUNDS: usize = 100;
const TRICOMI_SHIFT: f64 = 0.75;

/**
    Gauss-Legendre's rule on [-1, 1] with M points, no more than N: its nodes, rising, and weights; and its integral matrix, the
    integral from -1 to each node of the polynomial through the M values there, as weights on the values (exact where
    the integrand is a polynomial of degree under M): with the Legendre series through the values, each P_m's
    integral Q_0 = t + 1 and Q_m = (P_{m+1} - P_{m-1}) / (2m + 1). */
pub(super) struct Rule<const M: usize = N> {
    pub(super) nodes: [f64; M],
    pub(super) weights: [f64; M],
    pub(super) within: [[f64; M]; M],
}

/// The Legendre polynomials P_0 to P_{N+1} at t, by Bonnet's recurrence.
fn legendre(t: f64) -> [f64; N + 2] {
    let mut p = [0.0; N + 2];
    p[0] = 1.0;
    p[1] = t;
    for m in 1..=N {
        p[m + 1] = ((2 * m + 1) as f64 * t * p[m] - m as f64 * p[m - 1]) / (m + 1) as f64;
    }
    p
}

/// The plate's own rule, of N points.
pub(super) fn rule() -> &'static Rule {
    static RULE: OnceLock<Rule> = OnceLock::new();
    RULE.get_or_init(Rule::of)
}

impl<const M: usize> Rule<M> {
    // (the roots found from the top down, kept rising)
    pub(super) fn of() -> Rule<M> {
        let n = M as f64;
        let slope = |t: f64, p: &[f64; N + 2]| n * (t * p[M] - p[M - 1]) / (t * t - 1.0);
        let (mut nodes, mut weights) = ([0.0; M], [0.0; M]);
        for i in 0..M {
            let mut t = (PI * (i as f64 + TRICOMI_SHIFT) / (n + HALF)).cos();
            for _ in 0..LEGENDRE_ROUNDS {
                let p = legendre(t);
                let step = p[M] / slope(t, &p);
                t -= step;
                if step.abs() <= f64::EPSILON {
                    break;
                }
            }
            let d = slope(t, &legendre(t));
            nodes[M - 1 - i] = t;
            weights[M - 1 - i] = 2.0 / ((1.0 - t * t) * d * d);
        }
        let within = std::array::from_fn(|i| {
            let q = legendre(nodes[i]);
            std::array::from_fn(|j| {
                let p = legendre(nodes[j]);
                weights[j] * (0..M).map(|m| (m as f64 + HALF) * p[m] * if m == 0 { nodes[i] + 1.0 } else { (q[m + 1] - q[m - 1]) / (2 * m + 1) as f64 }).sum::<f64>()
            })
        });
        Rule { nodes, weights, within }
    }
}

/**
    A piece's sub-pieces, from `from` to `to`, their lengths geometric in a measure that runs straight from `first` to
    `last` over it (both above nothing) -- each sub-piece's measure the last's times the same -- even where the two
    are equal; `n` of them. */
pub(super) fn graded(from: f64, to: f64, first: f64, last: f64, n: usize) -> impl Iterator<Item = (f64, f64)> {
    let l = if n <= 1 { 0.0 } else { ((last - first) / first).ln_1p() };
    let denominator = if l == 0.0 { 1.0 } else { l.exp_m1() };
    let mut previous = from;
    (1..=n).map(move |i| {
        let next = if i == n {
            to
        } else {
            let f = i as f64 / n as f64;
            from + (to - from) * if l == 0.0 { f } else { (l * f).exp_m1() / denominator }
        };
        (std::mem::replace(&mut previous, next), next)
    })
}

/// The mean of 1/a over a piece along which a runs straight from `a` to `b` (both above nothing): log(b/a)/(b - a).
pub(super) fn mean_inverse(a: f64, b: f64) -> f64 {
    let d = (b - a) / a;
    if d.abs() < SERIES_UNDER {
        (1.0 - d * (HALF - d * (A_THIRD - A_QUARTER * d))) / a
    } else {
        d.ln_1p() / (a * d)
    }
}

/**
    The opening at which 2.4's viscous law changes from its acoustic part to its flow's (cm2): where the two are
    equal, the larger taken (`viscous_per_length`). */
pub(super) fn viscous_crossover() -> f64 {
    REF_AREA_CM2 * (DC_R0 / (AC_R0 * AC_FREQUENCY_HZ.sqrt())).powf(1.0 / (DC_EXPONENT - AC_EXPONENT))
}

/// The roots of a t^2 + b t + c, real ones, by the form that keeps both to their last places.
pub(super) fn roots(a: f64, b: f64, c: f64) -> [Option<f64>; 2] {
    if a == 0.0 {
        return [(b != 0.0).then(|| -c / b), None];
    }
    let disc = b * b - 4.0 * a * c;
    if disc < 0.0 {
        return [None, None];
    }
    let q = -HALF * (b + if b < 0.0 { -disc.sqrt() } else { disc.sqrt() });
    [Some(q / a), (q != 0.0).then(|| c / q)]
}

/// A line along the depth: its value at the entrance and its slope (per cm).
#[derive(Clone, Copy, Debug)]
pub(super) struct Line {
    pub(super) at: f64,
    pub(super) slope: f64,
}

impl Line {
    pub(super) fn of(&self, z: f64) -> f64 {
        self.at + self.slope * z
    }

    /// Where it crosses nothing, strictly between `from` and `to`, if it does.
    pub(super) fn root(&self, from: f64, to: f64) -> Option<f64> {
        let z = -self.at / self.slope;
        (self.slope != 0.0 && z > from && z < to).then_some(z)
    }
}

/**
    How the folds stand at a height, along their length: a triangle open whole (its swing over nothing), open behind
    and closed in front, closed whole; pressed (its rest under nothing), parallel apart or met. */
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Kind {
    Open,
    Partial,
    Shut,
    Parallel,
    Pressed,
}

/**
    At a height with swing `s` and rest `r` (cm): open where the front and the back both stand apart, closed where
    neither does, as 2.4's triangle has it (`part_of`). */
pub(super) fn kind(s: f64, r: f64) -> Kind {
    let u = s + r;
    if r >= 0.0 {
        if s > 0.0 {
            Kind::Open
        } else if u <= 0.0 {
            Kind::Shut
        } else {
            Kind::Partial
        }
    } else if u > 0.0 {
        Kind::Parallel
    } else {
        Kind::Pressed
    }
}

/**
    The plate at one height: its opening between the folds (cm2, the chink's not with it) and the opening's slope along
    the depth (cm); its open length and its closed length along the folds (cm); and the contact's energy there for a
    unit of its spring, half the pass beyond the midline squared, its mean along the length (cm2), and that energy's
    slope by the swing (cm). */
#[derive(Clone, Copy, Debug)]
pub(super) struct Height {
    pub(super) area: f64,
    pub(super) rising: f64,
    pub(super) open: f64,
    pub(super) closed: f64,
    pub(super) pass: f64,
    pub(super) presses: f64,
}

impl Height {
    /**
        The folds at a height of the kind given (the kind they stand in there, `kind`), their cords `cord` long, their
        swing `s` and rest `r` there and their slopes along the depth. A triangle open behind is laid by its open and
        closed shares of the length, q = u/r and -s/r: where the folds stand so -- the back's rest over nothing, the
        swing not, their sum over nothing -- the sum is under the rest, so that each share lies within [0, 1] to the
        last place and every form of the triangle is bounded, nothing divided by a rest that is nothing: its opening
        L u q, the opening's slope L q (2 u' - q r'), its open length L q and closed L (-s/r), the contact's
        s^2 (-s/r) / 6. */
    pub(super) fn of(cord: f64, kind: Kind, s: f64, r: f64, ds: f64, dr: f64) -> Height {
        let l = cord;
        let (u, du) = (s + r, ds + dr);
        match kind {
            Kind::Open => Height { area: l * (BOTH_FOLDS * s + r), rising: l * (BOTH_FOLDS * ds + dr), open: l, closed: 0.0, pass: 0.0, presses: 0.0 },
            Kind::Parallel => Height { area: BOTH_FOLDS * l * u, rising: BOTH_FOLDS * l * du, open: l, closed: 0.0, pass: 0.0, presses: 0.0 },
            Kind::Partial => {
                let (open, shut) = (u / r, -s / r);
                Height { area: l * u * open, rising: l * open * (BOTH_FOLDS * du - open * dr), open: l * open, closed: l * shut, pass: A_SIXTH * s * s * shut, presses: HALF * s * shut }
            }
            Kind::Shut => Height { area: 0.0, rising: 0.0, open: 0.0, closed: l, pass: A_SIXTH * (u * u + u * s + s * s), presses: HALF * (u + s) },
            Kind::Pressed => Height { area: 0.0, rising: 0.0, open: 0.0, closed: l, pass: HALF * u * u, presses: u },
        }
    }
}

/**
    A piece of the depth on which the plate is of one kind, its opening wholly held to the least the engine holds or
    wholly not (`floored`). */
#[derive(Clone, Copy, Debug)]
pub(super) struct Piece {
    pub(super) from: f64,
    pub(super) to: f64,
    pub(super) kind: Kind,
    pub(super) floored: bool,
}

/**
    The places a stretch of the depth is cut at, rising, its two ends the first and the last: no more than its three
    lines' crossings of nothing, or a piece's turn and its crossings of two openings, twice each, ask. */
pub(super) struct Cuts {
    at: [f64; Cuts::MOST],
    n: usize,
}

impl Cuts {
    pub(super) const MOST: usize = 8;

    pub(super) fn between(from: f64, to: f64) -> Cuts {
        let mut at = [to; Cuts::MOST];
        at[0] = from;
        Cuts { at, n: 2 }
    }

    /// Cut at `z` too, where it lies within and is not cut there already.
    pub(super) fn add(&mut self, z: Option<f64>) {
        let Some(z) = z.filter(|z| *z > self.at[0] && *z < self.at[self.n - 1]) else { return };
        let after = self.at[..self.n].iter().position(|at| *at >= z).unwrap_or(self.n);
        if self.at[after] != z && self.n < Cuts::MOST {
            self.at.copy_within(after..self.n, after + 1);
            self.at[after] = z;
            self.n += 1;
        }
    }

    /// Each piece between two cuts, rising, given to `each`.
    pub(super) fn each(&self, mut each: impl FnMut(f64, f64)) {
        for w in self.at[..self.n].windows(2) {
            if w[1] > w[0] {
                each(w[0], w[1]);
            }
        }
    }
}

/**
    A straight stretch of the folds' faces: the cords' length (cm), the chink's area beside them (cm2), and the swing's,
    the rest's and their sum's lines along the depth. */
#[derive(Clone, Copy, Debug)]
pub(super) struct Slit {
    pub(super) cord: f64,
    pub(super) chink: f64,
    pub(super) rear_slope: f64,
    pub(super) lines: [Line; 3],
}

impl Slit {
    /**
        The folds at height `z`, as they stand there: at a piece's end, as they stand where the piece meets the next, so
        that each kind's form is asked only where the folds stand in that kind -- where the rest and the swing both come
        to nothing at the end of a triangle open behind, the folds there meet along their whole length. */
    pub(super) fn at(&self, z: f64) -> Height {
        let [s, r, _] = self.lines;
        let (s_z, r_z) = (s.of(z), r.of(z));
        Height::of(self.cord, kind(s_z, r_z), s_z, r_z, s.slope, r.slope)
    }

    /**
        The piece from `from` to `to`, of the kind the folds stand in at its middle: one kind along it wherever the
        depth is cut where the swing, the rest and their sum cross nothing, and its own where rounding leaves a piece
        a few last places long on the other side of a cut. */
    pub(super) fn piece(&self, from: f64, to: f64) -> Piece {
        let [s, r, _] = self.lines;
        let middle = HALF * (from + to);
        let (s_m, r_m) = (s.of(middle), r.of(middle));
        let kind = kind(s_m, r_m);
        Piece { from, to, kind, floored: Height::of(self.cord, kind, s_m, r_m, s.slope, r.slope).area + self.rear(middle) < MIN_AREA_CM2 }
    }

    /** Add the posterior passage to the opening along the fold.
    Its intercept is kept separately so straight passages use the
    original integration rules. */
    pub(super) fn rear(&self, z: f64) -> f64 {
        self.chink + self.rear_slope * z
    }

    /** Where the total area reaches the given target plus the
    intercept of the rear passage. On a partly closed piece solve
    L u² = (target − slope z) r about the piece's middle. */
    pub(super) fn reaching(&self, kind: Kind, target: f64, from: f64, to: f64) -> [Option<f64>; 2] {
        let ([s, r, u], l, slope) = (self.lines, self.cord, self.rear_slope);
        match kind {
            Kind::Open => [Line { at: l * (BOTH_FOLDS * s.at + r.at) - target, slope: l * (BOTH_FOLDS * s.slope + r.slope) + slope }.root(from, to), None],
            Kind::Parallel => [Line { at: BOTH_FOLDS * l * u.at - target, slope: BOTH_FOLDS * l * u.slope + slope }.root(from, to), None],
            Kind::Partial => {
                let m = HALF * (from + to);
                let (um, rm, y) = (u.of(m), r.of(m), target - slope * m);
                let a = l * u.slope * u.slope + slope * r.slope;
                let b = BOTH_FOLDS * l * um * u.slope + slope * rm - y * r.slope;
                roots(a, b, l * um * um - y * rm).map(|t| t.map(|t| m + t).filter(|&z| z > from && z < to))
            }
            Kind::Shut | Kind::Pressed => [Line { at: -target, slope }.root(from, to), None],
        }
    }

    /** A partial piece turns where the derivative of L u²/r plus
    the slope of the rear opening vanishes. Multiply by r² before
    finding the roots. A uniform opening factors out u. */
    fn turns(&self, from: f64, to: f64, cuts: &mut Cuts) {
        let ([_, r, u], slope) = (self.lines, self.rear_slope);
        if slope == 0. {
            cuts.add(Line { at: BOTH_FOLDS * u.slope * r.at - u.at * r.slope, slope: u.slope * r.slope }.root(from, to));
            return
        }
        let m = HALF * (from + to);
        let (um, rm) = (u.of(m), r.of(m));
        let q = self.cord * u.slope * u.slope + slope * r.slope;
        let c = self.cord * um * (BOTH_FOLDS * u.slope * rm - um * r.slope) + slope * rm * rm;
        for t in roots(q * r.slope, BOTH_FOLDS * q * rm, c).into_iter().flatten() {
            cuts.add(Some(m + t));
        }
    }

    /**
        The stretch's pieces between two heights, rising, each given to `each`: cut where the swing, the rest and their
        sum cross nothing, each piece of one kind; then where its opening crosses the least the engine holds; and with
        `losses`, where a loss's law changes along it -- where a triangle open behind turns, and where 2.4's viscous
        law turns from its acoustic part to its flow's, at the opening `crossover`. */
    pub(super) fn pieces(&self, from: f64, to: f64, losses: Option<f64>, mut each: impl FnMut(Piece)) {
        let ([s, r, u], chink) = (self.lines, self.chink);
        let mut cuts = Cuts::between(from, to);
        for line in [s, r, u] {
            cuts.add(line.root(from, to));
        }
        for w in cuts.at[..cuts.n].windows(2) {
            let (from, to) = (w[0], w[1]);
            if to <= from {
                continue;
            }
            let m = HALF * (from + to);
            let stands = kind(s.of(m), r.of(m));
            let mut inner = Cuts::between(from, to);
            let least_rear = self.rear(from).min(self.rear(to));
            if least_rear < MIN_AREA_CM2 {
                self.reaching(stands, MIN_AREA_CM2 - chink, from, to).into_iter().for_each(|z| inner.add(z));
            }
            if let Some(crossover) = losses {
                if stands == Kind::Partial {
                    self.turns(from, to, &mut inner);
                }
                if crossover > least_rear {
                    self.reaching(stands, crossover - chink, from, to).into_iter().for_each(|z| inner.add(z));
                }
            }
            for v in inner.at[..inner.n].windows(2) {
                if v[1] > v[0] {
                    each(self.piece(v[0], v[1]));
                }
            }
        }
    }

    /// The opening on a piece at height `z` (cm2): the chink's with it, held to the least the engine holds.
    pub(super) fn opening(&self, piece: &Piece, z: f64) -> f64 {
        if piece.floored {
            MIN_AREA_CM2
        } else {
            (self.at(z).area + self.rear(z)).max(MIN_AREA_CM2)
        }
    }

    /**
        A piece's grading: its measure at its two ends, and how many sub-pieces. Where a triangle open behind closes,
        its opening runs as u^2: the measure is u and the u at which that opening is the chink's or the least the
        engine holds, u_s = sqrt(that r / L), so that the sub-pieces are fine where the opening closes and coarse
        where it is open; where the opening is straight and not held, the opening itself; else one even piece. (The
        rest at the middle of a triangle's piece is over nothing, its kind laid there; u_s is its root times the rest
        of it, so that it is over nothing too, down to the least rest a float holds.) */
    pub(super) fn grading(&self, piece: &Piece) -> (f64, f64, usize) {
        let [_, r, u] = self.lines;
        match piece.kind {
            Kind::Partial => {
                let at = HALF * (piece.from + piece.to);
                let held = r.of(at).sqrt() * (self.rear(at).max(MIN_AREA_CM2) / self.cord).sqrt();
                (u.of(piece.from).max(0.0) + held, u.of(piece.to).max(0.0) + held, PLATE_GRADED_PIECES)
            }
            _ if !piece.floored && (self.rear_slope != 0. || matches!(piece.kind, Kind::Open | Kind::Parallel)) => (self.opening(piece, piece.from), self.opening(piece, piece.to), PLATE_GRADED_PIECES),
            _ => (1.0, 1.0, 1),
        }
    }
}

/**
    The folds as the plate lays them for a step: the cords' length (cm); each region's depth -- the lower mass's
    thickness from the entrance, the upper's above it (cm); the glottis's half-width at rest at the vocal processes at
    the entrance and at the exit (cm; the law's at the lower margin and at the upper, or the two masses' rests); the
    chink's area (cm2); and each mass's contact spring, one fold's (dyn/cm), spread over its region's depth. */
#[derive(Clone, Copy, Debug)]
pub struct Plate {
    pub cord: f64,
    pub thickness: [f64; 2],
    pub rest: [f64; 2],
    pub chink: f64,
    pub contact: [f64; 2],
}

/**
    The energy pass at the masses' places (`Plate::stored`): each region's integral of 1/a over its depth (1/cm), the
    edge's inertance rho times their sum; each region's volume between the folds, the chink's with it (cm3), and its
    slope by each mass's place (cm2: [region][mass]); one fold's contact's energy (erg); each region's closed part,
    its closed length over its depth (cm2); and the least open length in each region (cm). */
#[derive(Clone, Copy, Debug, Default)]
pub struct Stored {
    pub inertance: [f64; 2],
    pub volume: [f64; 2],
    pub slopes: [[f64; 2]; 2],
    pub contact: f64,
    pub closed: [f64; 2],
    pub least_open: [f64; 2],
}

/**
    The loss pass at the masses' places (`Plate::air`): the openings at the entrance and at the exit, and the least
    anywhere along the depth -- within it where the plate is twisted (cm2, each held to the least the engine holds);
    each region's share of a plug (the wave law's); the weights of the walls' rates -- each mass's speed, cm/s -- in
    each loss's flow (cm2): the entrance's, the exit's, the separated jet's up and down; the separation's
    coefficients, up and down (dPa over (cm3/s)^2); the viscous resistance along the depth (dPa s/cm3), its cross
    terms with the walls' rates (dPa s/cm) and its square's ([mass 0 0, 0 1, 1 1], dPa s cm); and the heights the
    flow separates at, up and down (cm from the entrance). */
#[derive(Clone, Copy, Debug, Default)]
pub struct PlateAir {
    pub ends: [f64; 2],
    pub least: f64,
    pub share: [f64; 2],
    pub entrance: [f64; 2],
    pub exit: [f64; 2],
    pub forward: f64,
    pub forward_with: [f64; 2],
    pub backward: f64,
    pub backward_with: [f64; 2],
    pub resist: f64,
    pub viscous_with: [f64; 2],
    pub viscous_squared: [f64; 3],
    pub separates: [f64; 2],
}

/**
    The loss pass's sums over one region, each integrand with the cumulative D_k (the walls' displacing slope from the
    entrance) once and twice: the folds' own opening's, the chink's not with it (nothing where they meet, to the last
    place); the viscous law's; the separated jet's up and down. */
#[derive(Clone, Copy, Debug, Default)]
struct Sums {
    open: f64,
    viscous: f64,
    viscous_d: [f64; 2],
    viscous_dd: [f64; 3],
    up: f64,
    up_d: [f64; 2],
    down: f64,
    down_d: [f64; 2],
}

impl Plate {
    fn depth(&self) -> f64 {
        self.thickness[0] + self.thickness[1]
    }

    /// The masses' heights from the entrance: each at the middle of its region.
    pub fn heights(&self) -> [f64; 2] {
        [HALF * self.thickness[0], self.thickness[0] + HALF * self.thickness[1]]
    }

    /// Each mass's lever at height z: its share of the swing there.
    fn levers(&self, z: f64) -> [f64; 2] {
        let [z1, z2] = self.heights();
        let h = z2 - z1;
        [(z2 - z) / h, (z - z1) / h]
    }

    /// The rest's line along the depth.
    fn rest_line(&self) -> Line {
        Line { at: self.rest[0], slope: (self.rest[1] - self.rest[0]) / self.depth() }
    }

    /**
        Where mass `i` meets the other fold at its own height: its swing that closes the folds there, the rest there
        negated. */
    pub fn meets(&self, i: usize) -> f64 {
        -self.rest_line().of(self.heights()[i])
    }

    /// The medial surface's swing, the rest and their sum along the depth, at the masses' places `x` (cm).
    fn lines(&self, x: [f64; 2]) -> [Line; 3] {
        let [z1, z2] = self.heights();
        let slope = (x[1] - x[0]) / (z2 - z1);
        let s = Line { at: x[0] - slope * z1, slope };
        let r = self.rest_line();
        [s, r, Line { at: s.at + r.at, slope: s.slope + r.slope }]
    }

    /// The plate's one straight face at the masses' places `x` (cm).
    fn slit(&self, x: [f64; 2]) -> Slit {
        Slit { cord: self.cord, chink: self.chink, rear_slope: 0., lines: self.lines(x) }
    }

    /// The plate's pieces along the depth (`Slit::pieces`), cut at the regions' junction too.
    fn pieces(&self, slit: &Slit, losses: bool) -> Vec<Piece> {
        let crossover = losses.then(viscous_crossover);
        let mut out = Vec::new();
        for (from, to) in [(0.0, self.thickness[0]), (self.thickness[0], self.depth())] {
            slit.pieces(from, to, crossover, |piece| out.push(piece));
        }
        out
    }

    /**
        The energy pass at the masses' places `x` (cm): what the air's energy and the walls' volumes are (`Stored`),
        exact where the opening is straight in the depth, by Gauss-Legendre's rule where a triangle is open behind.
        The same function wherever it is asked at the same places, so that every change of it over a move is the
        change of one energy. */
    /*
        (its region where it starts: the depth is cut at the regions' junction, so that no piece crosses it, and
        a piece a last place long under it, its middle rounding to it, is the lower region's still)

        (the least open length along the region, its pieces' ends with it, as its narrowest opening takes them:
        where the swing and the rest come to nothing at one height, the folds meet there along their whole
        length, and only the chink is open) */
    pub fn stored(&self, x: [f64; 2]) -> Stored {
        let slit = self.slit(x);
        let (cord, chink, junction) = (self.cord, self.chink, self.thickness[0]);
        let held = chink.max(MIN_AREA_CM2);
        let rule = rule();
        let mut out = Stored { least_open: [cord; 2], ..Stored::default() };
        for p in self.pieces(&slit, false) {
            let (span, middle) = (p.to - p.from, HALF * (p.from + p.to));
            let region = (p.from >= junction) as usize;
            let ends = [slit.at(p.from), slit.at(p.to)];
            out.least_open[region] = out.least_open[region].min(ends[0].open).min(ends[1].open);
            match p.kind {
                Kind::Open | Kind::Parallel => {
                    let (a, b) = (ends[0].area, ends[1].area);
                    out.volume[region] += span * (HALF * (a + b) + chink);
                    out.inertance[region] += if p.floored { span / MIN_AREA_CM2 } else { span * mean_inverse((a + chink).max(MIN_AREA_CM2), (b + chink).max(MIN_AREA_CM2)) };
                    let lever = self.levers(middle);
                    for k in 0..2 {
                        out.slopes[region][k] += BOTH_FOLDS * cord * span * lever[k];
                    }
                }
                Kind::Shut | Kind::Pressed => {
                    out.volume[region] += span * chink;
                    out.inertance[region] += span / held;
                    out.closed[region] += span * cord;
                    out.least_open[region] = 0.0;
                    out.contact += self.contact[region] / self.thickness[region] * span * (SIMPSON_END * (ends[0].pass + ends[1].pass) + SIMPSON_MIDDLE * slit.at(middle).pass);
                }
                Kind::Partial => {
                    let spring = self.contact[region] / self.thickness[region];
                    let (first, last, n) = slit.grading(&p);
                    for (a, b) in graded(p.from, p.to, first, last, n) {
                        let (half, centre) = (HALF * (b - a), HALF * (a + b));
                        for j in 0..N {
                            let z = centre + half * rule.nodes[j];
                            let w = half * rule.weights[j];
                            let h = slit.at(z);
                            let opening = if p.floored { MIN_AREA_CM2 } else { (h.area + chink).max(MIN_AREA_CM2) };
                            out.volume[region] += w * (h.area + chink);
                            out.inertance[region] += w / opening;
                            let lever = self.levers(z);
                            for k in 0..2 {
                                out.slopes[region][k] += w * BOTH_FOLDS * h.open * lever[k];
                            }
                            out.closed[region] += w * h.closed;
                            out.contact += w * spring * h.pass;
                        }
                    }
                }
            }
        }
        out
    }

    /**
        The loss pass at the masses' places `x` (cm), the wave law's speed `wave` (cm/s) and the masses' speeds over
        the last step `swing` (cm/s), by which each region's share of a plug is laid (`PlateAir`). */
    /*
        (the narrowest opening, the first height of it: each piece is straight, or turns no more within it, so that
        it is at a piece's end)

        where the flow separates up -- the first height past the narrowest where the opening reaches the target --
        and down, the last under it

        (the walls' displacing slope from the entrance, D_k, as it runs; and at the regions' junction)

        (each region's walls' slopes, by the masses' places: what the region's volume changes by)

        (each region's share of a plug: of what its walls displace at the masses' last speeds, the part that leaves
        its own opening -- its mean, the chink's not with it -- no faster than the folds' contact travels; none
        where the folds meet along all of it)

        (each loss's integrals against R_k = D_k(junction) - D_k(z), the flow's slope by each mass's speed at each
        height, by the region's share: f R_k = D_k(junction) f - f D_k) */
    pub fn air(&self, x: [f64; 2], wave: f64, swing: [f64; 2]) -> PlateAir {
        let slit = self.slit(x);
        let (chink, junction, depth) = (self.chink, self.thickness[0], self.depth());
        let mut pieces = self.pieces(&slit, true);
        let mut narrowest = (f64::INFINITY, 0.0);
        for p in &pieces {
            for z in [p.from, p.to] {
                let a = slit.opening(p, z);
                if a < narrowest.0 {
                    narrowest = (a, z);
                }
            }
        }
        let (least, at) = narrowest;
        let target = PLATE_SEPARATION_RATIO * least;
        let crossing = |p: &Piece| slit.reaching(p.kind, target - chink, p.from, p.to);
        let up = pieces.iter().filter(|p| p.from >= at).find(|p| slit.opening(p, p.to) >= target).map_or(depth, |p| crossing(p).into_iter().flatten().fold(p.to, f64::min));
        let down = pieces.iter().rev().filter(|p| p.to <= at).find(|p| slit.opening(p, p.from) >= target).map_or(0.0, |p| crossing(p).into_iter().flatten().fold(p.from, f64::max));
        for z in [up, down] {
            if let Some(i) = pieces.iter().position(|p| p.from < z && z < p.to) {
                let p = pieces[i];
                pieces[i] = slit.piece(p.from, z);
                pieces.insert(i + 1, slit.piece(z, p.to));
            }
        }
        let rule = rule();
        let rho = AMBIENT_DENSITY_CGS;
        let mut sums = [Sums::default(); 2];
        let (mut d, mut at_junction, mut passed) = ([0.0; 2], [0.0; 2], false);
        for p in &pieces {
            let region = (p.from >= junction) as usize;
            if region == 1 && !passed {
                (at_junction, passed) = (d, true);
            }
            let (separated_up, separated_down) = (p.from >= up, p.to <= down);
            let (first, last, n) = slit.grading(p);
            let sum = &mut sums[region];
            for (a, b) in graded(p.from, p.to, first, last, n) {
                let (half, centre) = (HALF * (b - a), HALF * (a + b));
                let mut grows = [[0.0; 2]; N];
                let mut laws = [(0.0, 0.0, 0.0, 0.0); N];
                for j in 0..N {
                    let z = centre + half * rule.nodes[j];
                    let h = slit.at(z);
                    let lever = self.levers(z);
                    grows[j] = [BOTH_FOLDS * h.open * lever[0], BOTH_FOLDS * h.open * lever[1]];
                    let (opening, rising) = if p.floored { (MIN_AREA_CM2, 0.0) } else { ((h.area + chink).max(MIN_AREA_CM2), h.rising) };
                    let cubed = opening * opening * opening;
                    let jet_up = if separated_up { rho * rising.max(0.0) / cubed } else { 0.0 };
                    let jet_down = if separated_down { rho * (-rising).max(0.0) / cubed } else { 0.0 };
                    laws[j] = (h.area, viscous_per_length(opening), jet_up, jet_down);
                }
                for i in 0..N {
                    let w = half * rule.weights[i];
                    let di: [f64; 2] = std::array::from_fn(|k| d[k] + half * (0..N).map(|j| rule.within[i][j] * grows[j][k]).sum::<f64>());
                    let (open, viscous, jet_up, jet_down) = laws[i];
                    sum.open += w * open;
                    sum.viscous += w * viscous;
                    sum.up += w * jet_up;
                    sum.down += w * jet_down;
                    for k in 0..2 {
                        sum.viscous_d[k] += w * viscous * di[k];
                        sum.up_d[k] += w * jet_up * di[k];
                        sum.down_d[k] += w * jet_down * di[k];
                    }
                    sum.viscous_dd[0] += w * viscous * di[0] * di[0];
                    sum.viscous_dd[1] += w * viscous * di[0] * di[1];
                    sum.viscous_dd[2] += w * viscous * di[1] * di[1];
                }
                for k in 0..2 {
                    d[k] += half * (0..N).map(|j| rule.weights[j] * grows[j][k]).sum::<f64>();
                }
            }
        }
        let slopes = [at_junction, [d[0] - at_junction[0], d[1] - at_junction[1]]];
        let share: [f64; 2] = std::array::from_fn(|i| {
            let own = sums[i].open / self.thickness[i];
            let displaced = (slopes[i][0] * swing[0] + slopes[i][1] * swing[1]).abs();
            if own <= 0.0 {
                0.0
            } else if displaced > wave * own {
                wave * own / displaced
            } else {
                1.0
            }
        });
        let along = |i: usize, whole: f64, with: [f64; 2]| -> [f64; 2] { std::array::from_fn(|k| share[i] * (at_junction[k] * whole - with[k])) };
        let mut out = PlateAir { ends: [slit.opening(&pieces[0], 0.0), slit.opening(&pieces[pieces.len() - 1], depth)], least, share, separates: [up, down], ..PlateAir::default() };
        out.entrance = [share[0] * slopes[0][0], share[0] * slopes[0][1]];
        out.exit = [-share[1] * slopes[1][0], -share[1] * slopes[1][1]];
        let (mut forward, mut backward) = ([0.0; 2], [0.0; 2]);
        for (i, sum) in sums.iter().enumerate() {
            out.resist += sum.viscous;
            out.forward += sum.up;
            out.backward += sum.down;
            let (v, f, b) = (along(i, sum.viscous, sum.viscous_d), along(i, sum.up, sum.up_d), along(i, sum.down, sum.down_d));
            for k in 0..2 {
                out.viscous_with[k] += v[k];
                forward[k] += f[k];
                backward[k] += b[k];
            }
            let n = at_junction;
            let squared = |k: usize, j: usize, dd: f64| n[k] * n[j] * sum.viscous - n[k] * sum.viscous_d[j] - n[j] * sum.viscous_d[k] + dd;
            let shared = share[i] * share[i];
            out.viscous_squared[0] += shared * squared(0, 0, sum.viscous_dd[0]);
            out.viscous_squared[1] += shared * squared(0, 1, sum.viscous_dd[1]);
            out.viscous_squared[2] += shared * squared(1, 1, sum.viscous_dd[2]);
        }
        if out.forward > 0.0 {
            out.forward_with = [forward[0] / out.forward, forward[1] / out.forward];
        }
        if out.backward > 0.0 {
            out.backward_with = [backward[0] / out.backward, backward[1] / out.backward];
        }
        out
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Folds near a man's at speech: cords 1.3 cm long, the regions 0.18 and 0.12 cm deep.
    fn plate(rest: [f64; 2], chink: f64) -> Plate {
        Plate { cord: 1.3, thickness: [0.18, 0.12], rest, chink, contact: [4.0e3, 3.0e3] }
    }

    /**
        The places, rests and chinks the passes are held to fine integration at: open and diverging, open and
        converging, a triangle closing from the front at the top and at the bottom, closed whole with no chink, pressed
        folds parallel and met, a rest crossing nothing along the depth, a chink under the least area the engine holds
        (the opening held to it within a triangle closing), and the swing's root at the regions' junction; and the
        folds at rest, their rest coming to nothing at the upper margin (a reading's first step, where the folds there
        meeting along their whole length once made a not-a-number), at the lower, within the depth and all along it;
        and the swing's root and the rest's together at the regions' junction. */
    fn cases() -> Vec<([f64; 2], [f64; 2], f64)> {
        vec![
            ([0.005, 0.02], [0.01, 0.006], 0.02),
            ([0.02, 0.002], [0.01, 0.006], 0.0),
            ([0.01, -0.004], [0.01, 0.006], 0.02),
            ([-0.015, 0.01], [0.012, 0.004], 0.003),
            ([-0.03, -0.03], [0.01, 0.006], 0.0),
            ([0.008, 0.002], [-0.005, -0.01], 0.01),
            ([0.002, 0.004], [0.01, -0.01], 0.02),
            ([-0.006, -0.002], [0.01, 0.008], 5e-5),
            ([-0.004, 0.004], [0.01, 0.006], 0.0),
            ([-0.0099, -0.0061], [0.01, 0.006], 0.0),
            ([0.0, 0.0], [0.003235, 0.0], 0.0062),
            ([0.0, 0.0], [0.0, 0.006], 0.003),
            ([0.0, 0.0], [0.01, -0.005], 0.02),
            ([0.0, 0.0], [0.0, 0.0], 0.01),
            ([0.006, -0.004], [0.009, -0.006], 0.01),
        ]
    }

    /// The plate at height z by its kind there, without its pieces.
    fn finely(p: &Plate, x: [f64; 2], z: f64) -> Height {
        let [s, r, _] = p.lines(x);
        Height::of(p.cord, kind(s.of(z), r.of(z)), s.of(z), r.of(z), s.slope, r.slope)
    }

    /**
        The depth cut at `cuts` (the regions' junction among them), each cut piece in `cells` even cells: their middles,
        their lengths and their regions, rising. */
    fn cells(p: &Plate, cuts: &[f64], cells: usize) -> Vec<(f64, f64, usize)> {
        let mut at: Vec<f64> = [0.0, p.thickness[0], p.depth()].iter().chain(cuts).copied().filter(|z| (0.0..=p.depth()).contains(z)).collect();
        at.sort_by(f64::total_cmp);
        at.dedup();
        let mut out = Vec::new();
        for w in at.windows(2) {
            let dz = (w[1] - w[0]) / cells as f64;
            for i in 0..cells {
                let z = w[0] + (i as f64 + 0.5) * dz;
                out.push((z, dz, (z >= p.thickness[0]) as usize));
            }
        }
        out
    }

    fn near(a: f64, b: f64, share: f64, floor: f64) -> bool {
        (a - b).abs() <= share * a.abs().max(b.abs()) + floor
    }

    /**
        Gauss-Legendre's rule integrates a polynomial of degree 2N - 1 exactly over [-1, 1], and its integral matrix one
        of degree under N from -1 to each node. */
    #[test]
    fn the_rule_is_gauss_legendre_s() {
        let rule = rule();
        for m in 0..2 * N as i32 {
            let sum: f64 = (0..N).map(|j| rule.weights[j] * rule.nodes[j].powi(m)).sum();
            let exact = if m % 2 == 0 { 2.0 / (m + 1) as f64 } else { 0.0 };
            assert!((sum - exact).abs() < 1e-14, "t^{m}: {sum}, not {exact}");
        }
        for m in 0..N as i32 {
            for i in 0..N {
                let t = rule.nodes[i];
                let sum: f64 = (0..N).map(|j| rule.within[i][j] * rule.nodes[j].powi(m)).sum();
                let exact = (t.powi(m + 1) - (-1.0f64).powi(m + 1)) / (m + 1) as f64;
                assert!((sum - exact).abs() < 1e-13, "t^{m} from -1 to {t}: {sum}, not {exact}");
            }
        }
    }

    /**
        Each height's plate as the folds' length has it: the opening the gap's integral along the length -- twice the
        half-width where it is over nothing, the folds meeting at the front and apart at the back by the rest, pressed
        folds parallel -- the closed length where it is under, and the contact's energy half the pass squared's mean. */
    #[test]
    fn each_height_is_the_triangle_along_the_folds() {
        let p = plate([0.0; 2], 0.0);
        let n = 200_000;
        for r in [0.03, 0.01, 1e-4, 0.0, -0.005, -0.02] {
            for s in [-0.05, -0.02, -0.009, -0.003, 0.0, 0.002, 0.01, 0.04] {
                let (mut area, mut closed, mut pass) = (0.0, 0.0, 0.0);
                for i in 0..n {
                    let along = (i as f64 + 0.5) / n as f64;
                    let half_width = if r >= 0.0 { s + r * along } else { s + r };
                    if half_width > 0.0 {
                        area += 2.0 * half_width;
                    } else {
                        closed += 1.0;
                        pass += 0.5 * half_width * half_width;
                    }
                }
                let (area, closed, pass) = (p.cord * area / n as f64, p.cord * closed / n as f64, pass / n as f64);
                let h = Height::of(p.cord, kind(s, r), s, r, 0.0, 0.0);
                assert!(near(h.area, area, 1e-8, 1e-12), "s {s}, r {r}: the opening {}, along the length {area}", h.area);
                assert!(near(h.closed, closed, 0.0, 1e-5 * p.cord), "s {s}, r {r}: the closed length {}, along the length {closed}", h.closed);
                assert!(near(h.pass, pass, 1e-8, 1e-15), "s {s}, r {r}: the contact's {}, along the length {pass}", h.pass);
                assert!((h.open + h.closed - p.cord).abs() < 1e-12, "s {s}, r {r}: open and closed are the length");
            }
        }
    }

    /**
        The energy pass is the fine integral of the plate along its depth: each region's inertance, volume and its
        slopes, closed part and least open length, and the contact's energy. */
    /*
        (and at its margins, the regions' junction and where the swing, the rest or their sum cross nothing:
        where two of them come to nothing at one height, the folds meet there along their whole length)

        (each region's slope is its volume's, by each mass's place. The opening at each height is convex in the
        swing there, so that each region's volume is convex in each mass's place, and its slope lies between
        its changes over a step either side, each over the step: wherever the opening's curvature jumps or
        grows without bound -- the swing crossing nothing, the rest coming to nothing -- where a difference
        taken across the place would stand off the slope by the curvature's part. The two changes lie within a
        ten-thousandth of the region's whole slope, 2 L by its depth, of each other: some millionths where the
        folds stand clear of where they meet, and where the rest comes to nothing at a margin -- the opening's
        curvature there as one over the rest -- the step times its logarithm's some tens of millionths. Where the
        swing and the rest sum to nothing all along the depth, the folds met with nothing between them, the volume
        has a corner, parting them opening it and closing them not: its slope any between the two) */
    #[test]
    fn the_energy_pass_is_the_fine_integral() {
        for (x, rest, chink) in cases() {
            let p = plate(rest, chink);
            let got = p.stored(x);
            let mut fine = Stored { least_open: [p.cord; 2], ..Stored::default() };
            let roots: Vec<f64> = p.lines(x).iter().filter_map(|l| l.root(0.0, p.depth())).collect();
            for (z, dz, i) in cells(&p, &roots, 400_000) {
                let h = finely(&p, x, z);
                fine.inertance[i] += dz / (h.area + chink).max(MIN_AREA_CM2);
                fine.volume[i] += dz * (h.area + chink);
                let lever = p.levers(z);
                for k in 0..2 {
                    fine.slopes[i][k] += dz * BOTH_FOLDS * h.open * lever[k];
                }
                fine.closed[i] += dz * h.closed;
                fine.contact += dz * p.contact[i] / p.thickness[i] * h.pass;
                fine.least_open[i] = fine.least_open[i].min(h.open);
            }
            for z in [0.0, p.thickness[0], p.depth()].into_iter().chain(roots.iter().copied()) {
                for (i, within) in [z <= p.thickness[0], z >= p.thickness[0]].into_iter().enumerate() {
                    if within {
                        fine.least_open[i] = fine.least_open[i].min(finely(&p, x, z).open);
                    }
                }
            }
            let case = format!("x {x:?}, rest {rest:?}, chink {chink}");
            for i in 0..2 {
                assert!(near(got.inertance[i], fine.inertance[i], 1e-8, 0.0), "{case}: region {i}'s inertance {}, finely {}", got.inertance[i], fine.inertance[i]);
                assert!(near(got.volume[i], fine.volume[i], 1e-9, 1e-15), "{case}: region {i}'s volume {}, finely {}", got.volume[i], fine.volume[i]);
                assert!(near(got.closed[i], fine.closed[i], 1e-9, 1e-15), "{case}: region {i}'s closed part {}, finely {}", got.closed[i], fine.closed[i]);
                assert!(near(got.least_open[i], fine.least_open[i], 0.0, 1e-4 * p.cord), "{case}: region {i}'s least open length {}, finely {}", got.least_open[i], fine.least_open[i]);
                for k in 0..2 {
                    assert!(near(got.slopes[i][k], fine.slopes[i][k], 1e-9, 1e-15), "{case}: region {i}'s slope by mass {k} {}, finely {}", got.slopes[i][k], fine.slopes[i][k]);
                }
            }
            assert!(near(got.contact, fine.contact, 1e-9, 1e-15), "{case}: the contact's energy {}, finely {}", got.contact, fine.contact);
            let [_, _, u] = p.lines(x);
            let corner = u.at == 0.0 && u.slope == 0.0;
            for k in 0..2 {
                let h = 1e-8;
                let (mut above, mut below) = (x, x);
                above[k] += h;
                below[k] -= h;
                let (a, b) = (p.stored(above), p.stored(below));
                for i in 0..2 {
                    let (under, over) = ((got.volume[i] - b.volume[i]) / h, (a.volume[i] - got.volume[i]) / h);
                    assert!(under - 1e-9 <= got.slopes[i][k] && got.slopes[i][k] <= over + 1e-9, "{case}: region {i}'s slope by mass {k} {}, its volume's between {under} and {over}", got.slopes[i][k]);
                    assert!(corner || over - under <= 1e-4 * BOTH_FOLDS * p.cord * p.thickness[i], "{case}: region {i}'s volume by mass {k}: its changes either side {under} and {over} far apart");
                }
            }
        }
    }

    /**
        Open folds pushed by an even pressure: each mass by the paper's share, the cords' length times its region's
        depth, the two folds' edges moving the opening at every height (twice that, the volume's slope). */
    #[test]
    fn an_even_pressure_pushes_each_mass_with_its_region_s_share() {
        for (x, rest) in [([0.01, 0.012], [0.01, 0.006]), ([0.012, 0.03], [0.0, 0.02]), ([0.03, 0.02], [-0.001, 0.0])] {
            let p = plate(rest, 0.01);
            let got = p.stored(x);
            for k in 0..2 {
                let whole = got.slopes[0][k] + got.slopes[1][k];
                assert!(near(whole, BOTH_FOLDS * p.cord * p.thickness[k], 1e-12, 0.0), "x {x:?}: mass {k}'s whole slope {whole}, not {}", BOTH_FOLDS * p.cord * p.thickness[k]);
            }
        }
    }

    /**
        The loss pass is the fine integral of the losses along the depth, each on the flow at its height -- the flow at
        the regions' junction plus what the walls displace between there and the height, by the region's share: the
        viscous law's and the separated jet's up and down, the entrance's and the exit's weights; the viscous loss's
        square never under nothing. */
    /*
        (the walls' displacing slope from the entrance at each cell's middle, and at the junction)

        (the viscous loss on every flow and every rate of the walls, never under nothing) */
    #[test]
    fn the_loss_pass_is_the_fine_integral() {
        let (wave, swing) = (300.0, [40.0, -25.0]);
        for (x, rest, chink) in cases() {
            let p = plate(rest, chink);
            let got = p.air(x, wave, swing);
            let [up, down] = got.separates;
            let mut cuts: Vec<f64> = p.lines(x).iter().filter_map(|l| l.root(0.0, p.depth())).collect();
            cuts.extend([up, down]);
            let cells = cells(&p, &cuts, 200_000);
            let (mut d, mut ds, mut junction, mut open) = ([0.0; 2], Vec::with_capacity(cells.len()), None, [0.0; 2]);
            for &(z, dz, i) in &cells {
                if i == 1 && junction.is_none() {
                    junction = Some(d);
                }
                let h = finely(&p, x, z);
                let lever = p.levers(z);
                let grows = [BOTH_FOLDS * h.open * lever[0], BOTH_FOLDS * h.open * lever[1]];
                ds.push([d[0] + HALF * dz * grows[0], d[1] + HALF * dz * grows[1]]);
                d = [d[0] + dz * grows[0], d[1] + dz * grows[1]];
                open[i] += dz * h.area;
            }
            let junction = junction.expect("the upper region has depth");
            let slopes = [junction, [d[0] - junction[0], d[1] - junction[1]]];
            let share: [f64; 2] = std::array::from_fn(|i| {
                let own = open[i] / p.thickness[i];
                let displaced = (slopes[i][0] * swing[0] + slopes[i][1] * swing[1]).abs();
                if own <= 0.0 { 0.0 } else { (wave * own / displaced).min(1.0) }
            });
            let mut fine = PlateAir::default();
            let (mut forward, mut backward) = ([0.0; 2], [0.0; 2]);
            for (&(z, dz, i), di) in cells.iter().zip(&ds) {
                let h = finely(&p, x, z);
                let floored = h.area + chink < MIN_AREA_CM2;
                let (a, rising) = if floored { (MIN_AREA_CM2, 0.0) } else { (h.area + chink, h.rising) };
                let reach = [share[i] * (junction[0] - di[0]), share[i] * (junction[1] - di[1])];
                let viscous = viscous_per_length(a);
                fine.resist += dz * viscous;
                for k in 0..2 {
                    fine.viscous_with[k] += dz * viscous * reach[k];
                }
                fine.viscous_squared[0] += dz * viscous * reach[0] * reach[0];
                fine.viscous_squared[1] += dz * viscous * reach[0] * reach[1];
                fine.viscous_squared[2] += dz * viscous * reach[1] * reach[1];
                let cubed = a * a * a;
                if z >= up {
                    let jet = AMBIENT_DENSITY_CGS * rising.max(0.0) / cubed;
                    fine.forward += dz * jet;
                    forward = [forward[0] + dz * jet * reach[0], forward[1] + dz * jet * reach[1]];
                }
                if z <= down {
                    let jet = AMBIENT_DENSITY_CGS * (-rising).max(0.0) / cubed;
                    fine.backward += dz * jet;
                    backward = [backward[0] + dz * jet * reach[0], backward[1] + dz * jet * reach[1]];
                }
            }
            let case = format!("x {x:?}, rest {rest:?}, chink {chink}");
            for i in 0..2 {
                assert!(near(got.share[i], share[i], 1e-8, 1e-12), "{case}: region {i}'s share {}, finely {}", got.share[i], share[i]);
            }
            assert!(near(got.resist, fine.resist, 1e-7, 0.0), "{case}: the viscous resistance {}, finely {}", got.resist, fine.resist);
            let scale = fine.resist * p.cord * p.depth();
            for k in 0..2 {
                assert!(near(got.viscous_with[k], fine.viscous_with[k], 1e-6, 1e-9 * scale), "{case}: the viscous law's weight by mass {k} {}, finely {}", got.viscous_with[k], fine.viscous_with[k]);
                assert!(near(got.entrance[k], share[0] * slopes[0][k], 1e-8, 1e-15), "{case}: the entrance's weight by mass {k} {}", got.entrance[k]);
                assert!(near(got.exit[k], -share[1] * slopes[1][k], 1e-8, 1e-15), "{case}: the exit's weight by mass {k} {}", got.exit[k]);
                assert!(near(got.forward_with[k] * got.forward, forward[k], 1e-5, 1e-9 * (fine.forward * p.cord * p.depth() + 1e-30)), "{case}: the jet's weight up by mass {k}");
                assert!(near(got.backward_with[k] * got.backward, backward[k], 1e-5, 1e-9 * (fine.backward * p.cord * p.depth() + 1e-30)), "{case}: the jet's weight down by mass {k}");
            }
            for j in 0..3 {
                assert!(near(got.viscous_squared[j], fine.viscous_squared[j], 1e-6, 1e-9 * scale * p.cord * p.depth()), "{case}: the viscous law's square's {j}: {}, finely {}", got.viscous_squared[j], fine.viscous_squared[j]);
            }
            assert!(near(got.forward, fine.forward, 1e-5, 1e-12), "{case}: the jet's loss up {}, finely {}", got.forward, fine.forward);
            assert!(near(got.backward, fine.backward, 1e-5, 1e-12), "{case}: the jet's loss down {}, finely {}", got.backward, fine.backward);
            for (y, v) in [(1.0, [0.0, 0.0]), (100.0, [-30.0, 50.0]), (-20.0, [10.0, 10.0]), (0.0, [1.0, -1.0]), (5.0, [-200.0, 100.0])] {
                let lost = got.resist * y * y + 2.0 * y * (got.viscous_with[0] * v[0] + got.viscous_with[1] * v[1]) + got.viscous_squared[0] * v[0] * v[0] + 2.0 * got.viscous_squared[1] * v[0] * v[1] + got.viscous_squared[2] * v[1] * v[1];
                assert!(lost >= -1e-12 * (got.resist * y * y + 1.0), "{case}: the viscous loss {lost} on flow {y} and rates {v:?}");
            }
        }
    }

    /**
        Where the flow separates: past the narrowest height, where the opening first reaches 1.2 times the narrowest's
        -- diverging open folds, a share of the way up from the entrance; converging, at the exit, with no jet's loss
        within -- and for a flow down the mirror. */
    #[test]
    fn the_flow_separates_past_the_narrowest() {
        let p = plate([0.01, 0.006], 0.02);
        let [s, r, _] = p.lines([0.012, 0.02]);
        let opening = |z: f64| p.cord * (BOTH_FOLDS * s.of(z) + r.of(z)) + p.chink;
        let air = p.air([0.012, 0.02], 300.0, [0.0; 2]);
        let rising = p.cord * (BOTH_FOLDS * s.slope + r.slope);
        let up = (PLATE_SEPARATION_RATIO - 1.0) * opening(0.0) / rising;
        assert!((air.separates[0] - up).abs() < 1e-12, "diverging: separated at {}, not {up}", air.separates[0]);
        assert_eq!(air.separates[1], 0.0, "diverging: a flow down separates at the entrance");
        assert!(air.forward > 0.0 && air.backward == 0.0);
        let [s, r, _] = p.lines([0.02, 0.01]);
        let air = p.air([0.02, 0.01], 300.0, [0.0; 2]);
        assert_eq!(air.separates[0], p.depth(), "converging: separated at the exit");
        assert_eq!(air.forward, 0.0, "converging: no jet's loss within");
        let opening = |z: f64| p.cord * (BOTH_FOLDS * s.of(z) + r.of(z)) + p.chink;
        let falling = p.cord * (BOTH_FOLDS * s.slope + r.slope);
        let down = p.depth() + (PLATE_SEPARATION_RATIO - 1.0) * opening(p.depth()) / falling;
        assert!((air.separates[1] - down).abs() < 1e-12, "converging: a flow down separated at {}, not {down}", air.separates[1]);
        assert!(air.backward > 0.0);
    }

    /**
        The openings the air enters and leaves by, and the least along the depth (`PlateAir`): the fine plate's at its
        margins and its fine minimum, in every case and for a plate twisted so that it is narrowest within -- a
        triangle closing from the front, its rest falling twentyfold up the depth and its open back's length by 0.7,
        narrowest some two thirds of the way up at some three quarters of the entrance's opening. */
    #[test]
    fn the_openings_are_its_margins_and_its_least_anywhere() {
        let twisted = ([-0.01479, -0.00444], [0.024, 0.0012], 0.0);
        for (x, rest, chink) in cases().into_iter().chain([twisted]) {
            let p = plate(rest, chink);
            let air = p.air(x, 300.0, [0.0; 2]);
            let at = |z: f64| (finely(&p, x, z).area + chink).max(MIN_AREA_CM2);
            let case = format!("x {x:?}, rest {rest:?}, chink {chink}");
            for (end, z) in [(air.ends[0], 0.0), (air.ends[1], p.depth())] {
                assert!(near(end, at(z), 1e-9, 0.0), "{case}: the opening at {z} cm {end}, finely {}", at(z));
            }
            let least = cells(&p, &[], 4_000).iter().fold(air.ends[0].min(air.ends[1]), |least, &(z, _, _)| least.min(at(z)));
            assert!(air.least <= least * (1.0 + 1e-12) && near(air.least, least, 1e-6, 0.0), "{case}: the least opening {}, finely {least}", air.least);
        }
        let p = plate(twisted.1, twisted.2);
        let air = p.air(twisted.0, 300.0, [0.0; 2]);
        assert!(air.least < 0.8 * air.ends[0].min(air.ends[1]), "twisted: the least opening {}, the margins' {:?}", air.least, air.ends);
    }

    /**
        Wherever the folds stand -- each mass's place and each margin's rest at nothing, a last place either side of
        it, or apart or pressed; the chink none, under the least area the engine holds or over it -- every value either
        pass gives is a number: each kind's form is asked only where the folds stand in that kind, and is bounded there. */
    #[test]
    fn every_way_the_folds_stand_is_a_number() {
        let places = [-0.02, -0.004, -1e-12, 0.0, 1e-12, 0.004, 0.02];
        for chink in [0.0, 5e-5, 0.0062] {
            for [r0, r1, x0, x1] in (0..places.len().pow(4)).map(|n| std::array::from_fn::<f64, 4, _>(|k| places[n / places.len().pow(k as u32) % places.len()])) {
                let p = plate([r0, r1], chink);
                let (got, air) = (p.stored([x0, x1]), p.air([x0, x1], 300.0, [40.0, -25.0]));
                let stored = [got.inertance.as_slice(), &got.volume, &got.slopes[0], &got.slopes[1], &[got.contact], &got.closed, &got.least_open].concat();
                let lost = [air.ends.as_slice(), &[air.least], &air.share, &air.entrance, &air.exit, &[air.forward], &air.forward_with, &[air.backward], &air.backward_with, &[air.resist], &air.viscous_with, &air.viscous_squared, &air.separates].concat();
                assert!(stored.iter().chain(&lost).all(|v| v.is_finite()), "rest {:?}, x {:?}, chink {chink}: {got:?} {air:?}", [r0, r1], [x0, x1]);
            }
        }
    }

    /**
        The energy pass is the fine integral wherever the folds stand, the lower mass swept through every way the plate
        can stand with the upper held: its inertance, volumes and contact never jump where its pieces change. */
    #[test]
    fn the_energy_pass_holds_as_the_folds_sweep() {
        for (rest, chink, upper) in [([0.01, 0.006], 0.0, -0.002), ([0.012, -0.004], 0.003, 0.004), ([-0.004, -0.008], 0.02, 0.006)] {
            let p = plate(rest, chink);
            for step in 0..=120 {
                let x = [-0.03 + 0.0005 * step as f64, upper];
                let got = p.stored(x);
                let roots: Vec<f64> = p.lines(x).iter().filter_map(|l| l.root(0.0, p.depth())).collect();
                let (mut inertance, mut volume, mut contact) = (0.0, 0.0, 0.0);
                for (z, dz, i) in cells(&p, &roots, 40_000) {
                    let h = finely(&p, x, z);
                    inertance += dz / (h.area + chink).max(MIN_AREA_CM2);
                    volume += dz * (h.area + chink);
                    contact += dz * p.contact[i] / p.thickness[i] * h.pass;
                }
                let case = format!("rest {rest:?}, chink {chink}, x {x:?}");
                assert!(near(got.inertance[0] + got.inertance[1], inertance, 1e-6, 0.0), "{case}: the inertance {}, finely {inertance}", got.inertance[0] + got.inertance[1]);
                assert!(near(got.volume[0] + got.volume[1], volume, 1e-8, 1e-15), "{case}: the volume {}, finely {volume}", got.volume[0] + got.volume[1]);
                assert!(near(got.contact, contact, 1e-7, 1e-12), "{case}: the contact's {}, finely {contact}", got.contact);
            }
        }
    }
}
