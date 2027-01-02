/*
    The folds on their section as MRI measures it (src/v24/wedge.rs, src/v24/face.rs; vtl-stream section=measured;
    research/VOCALWIND_DEEPER_MODELS.md 1.6, *The fold's own section*): what the law from measured larynges gives that
    section, and the folds stepped on it as one body with the air. */
use super::super::face::{Face, Losses, Slopes, Stood, CROSSED};
use super::super::wedge::own::{Motions, Own};
use super::super::wedge::{behind, dot, factor, medial_shares, pair, solve, times, Along, Posture, Postures, Stands, Wedge, HEIGHTS, MOTIONS, PAIRS, WEDGE_FACE_HEIGHTS, WEDGE_HELD_FOR_S, WEDGE_MUSCLE_MODULUS_PA, WEDGE_REST_DISTANCE_CM, WEDGE_SOUNDS_OVER};
use super::*;
use crate::tally::{Bracket, Piece};
use musebots_registry::arithmetic::{PAIR, QUADRUPLE, TRIPLE, TWO};

/// The numbers of the folds a section is laid for (`wedge_key`).
const KEY: usize = 8;
/// The sums over the folds' motions that a step's end is told by (`Ended`).
const ENDED: usize = 7;

/**
    The law's folds on that section: the numbers it was laid for (`key`: laid again where they change) and its
    postures over the strain, the thyroarytenoid's activity and the share of its thickness kept. */
#[derive(Clone, Debug, PartialEq)]
pub(super) struct Measured {
    key: [f64; KEY],
    postures: Postures,
}

impl MeasuredLaw {
    /**
        The same law with the folds' section as measured, the air on every face of it, in the place of the rectangle
        lumped from its modes (`lumped_from_its_section`): the cover as measured, no body of its own beside it, the
        tissue's loss the rectangle's, and the folds at rest the measured gap apart (WEDGE_REST_DISTANCE_CM). Its
        tables made again. */
    pub fn with_its_section_as_measured(mut self) -> MeasuredLaw {
        (self.cover_measured, self.body, self.strung_to_wall, self.margin_radiates, self.damping) = (true, false, false, false, SECTION_DAMPING_RATIOS);
        (self.sectioned, self.own_modes, self.lc) = (None, false, Self::adducted_to(WEDGE_REST_DISTANCE_CM));
        self.wedged = Some(self.measured_section());
        self.tabulate();
        self
    }

    /// Whether the folds stand on their section as measured.
    pub fn is_wedged(&self) -> bool {
        self.wedged.is_some()
    }

    /// The numbers of the folds the section is laid for.
    pub(super) fn wedge_key(&self) -> [f64; KEY] {
        [self.rest_length, self.rest_thickness, self.mucosa_depth, self.ligament_depth, self.muscle_depth, self.damping[0], self.stiffness, self.force]
    }

    /// The section laid for the law's folds, its postures yet to be read.
    pub(super) fn measured_section(&self) -> Measured {
        let slices = ((1.0 - SECTION_LEAST_THINNED) / SECTION_THINNED_STEP).round() as usize + 1;
        let wedge = Wedge::of(LAW_REST_THICKNESS_CM[0], MODULUS_PER_SHEAR * (1.0 + LAW_COVER_TRANSVERSE_POISSON), self.stiffness, |strain, ta| self.stands_at(strain, ta));
        Measured { key: self.wedge_key(), postures: Postures::new(wedge, self.section_strains(), LAW_MUSCLE_STEPS, SECTION_THINNED_STEP, slices) }
    }

    /// The section laid again where the law's folds have changed since it was.
    pub(super) fn lay_measured_section(&mut self) {
        if self.wedged.as_ref().is_some_and(|w| w.key != self.wedge_key()) {
            self.wedged = Some(self.measured_section());
        }
    }

    /// The folds' length at a strain (cm), and their section's depth and height over the measured man's at rest.
    fn sizes_at(&self, strain: f64) -> [f64; TRIPLE] {
        [
            self.rest_length * (1.0 + strain),
            (self.muscle_depth + self.ligament_depth + self.mucosa_depth) / (LAW_MUSCLE_DEPTH_CM[0] + LAW_LIGAMENT_DEPTH_CM[0] + LAW_MUCOSA_DEPTH_CM[0]) / (1.0 + LAW_DEPTH_STRAIN * strain),
            self.rest_thickness / LAW_REST_THICKNESS_CM[0] / (1.0 + LAW_THICKNESS_STRAIN * strain),
        ]
    }

    /**
        The folds' faces at a strain, keeping `thinned` of their thickness, `rest` the glottis's half-widths at the vocal
        processes at the lower margin and the upper: the law's posture stands the medial face, from one margin to the
        other, and under it the face falls away behind the folds' line as the section measured does; pressed together
        they stand on the cover's tissue across its fibres, over its depth, `stiffened` times (the flutter's). */
    fn face_at(&self, strain: f64, thinned: f64, stiffened: f64, rest: [f64; PAIR], chink: f64) -> Face {
        let [cord, depth, height] = self.sizes_at(strain);
        let own = thinned * LAW_REST_THICKNESS_CM[0];
        let cover = self.contact_depth(strain);
        Face {
            cord,
            heights: WEDGE_FACE_HEIGHTS.map(|under| (WEDGE_FACE_HEIGHTS[0] - under) * own * height),
            rest: WEDGE_FACE_HEIGHTS.map(|under| rest[1] + (rest[0] - rest[1]) * under.min(1.0)),
            behind: WEDGE_FACE_HEIGHTS.map(|under| if under > 1.0 { depth * (behind(under * own) - behind(own)) } else { 0.0 }),
            chink,
            rear_slope: 0.,
            pressed: stiffened * self.across().0 / cover,
            finely: true,
        }
    }

    /// The folds' length at a strain and the depths of the glottis's two sections between them (cm).
    pub(super) fn glottis_at(&self, strain: f64, thinned: f64) -> (f64, [f64; PAIR]) {
        let face = self.face_at(strain, thinned, 1.0, [0.0; PAIR], 0.0);
        (face.cord, face.depths())
    }

    /**
        The law's folds at a strain, the thyroarytenoid at the activity `ta`, as their section takes them: their length;
        their section's depth and height over the measured man's at rest, a body's own by the law's depths and its
        thickness, shrunk by the law as they lengthen; each tissue's fibres' stress and its shear along them -- the
        muscle's stress active and passive (the rules' eqs. 51 and 53) with its own modulus's shear, the ligament's
        and the mucosa's by the rules, and on the medial face the stress measured on human covers there
        (`measured_cover_stress`), with their shears as measured, each times the folds' own (`stiffness`, `force`); and the
        tissue's loss, the mucosa's a rheometer's. */
    pub(in crate::v24) fn stands_at(&self, strain: f64, ta: f64) -> Stands {
        let [greatest, best, falls] = LAW_MUSCLE_ACTIVE;
        let active = self.force * ta * DYN_CM2_PER_KPA * greatest * (1.0 - falls * (strain - best) * (strain - best)).max(0.0);
        let across = DYN_CM2_PER_PA * WEDGE_MUSCLE_MODULUS_PA / (MODULUS_PER_SHEAR * (1.0 + LAW_COVER_TRANSVERSE_POISSON));
        let (ligament, mucosa) = (DYN_CM2_PER_PA * LAW_LIGAMENT_SHEAR_ALONG_PA, DYN_CM2_PER_PA * LAW_COVER_SHEAR_ALONG_PA);
        let ([length, depth, height], firm) = (self.sizes_at(strain), self.stiffness);
        Stands {
            length,
            depth,
            height,
            density: LAW_TISSUE_DENSITY,
            along: Along {
                stress: [active + passive_stress(&LAW_MUSCLE, strain), firm * passive_stress(&LAW_LIGAMENT, strain), firm * measured_cover_stress(strain), firm * passive_stress(&self.mucosa, strain)],
                slid: [across, firm * ligament, firm * mucosa, firm * mucosa],
            },
            damping: self.damping[0],
            mucosa_damping,
        }
    }

    /// The folds' posture at a strain, an activity and a share of their thickness kept, laid in `into`.
    pub(super) fn read_posture(&self, strain: f64, ta: f64, thinned: f64, into: &mut Posture) {
        self.postures().read([strain, ta, thinned], |strain, ta| self.stands_at(strain, ta), into);
    }

    fn postures(&self) -> &Postures {
        let Some(wedged) = &self.wedged else { panic!("the law's folds do not stand on their section as measured") };
        &wedged.postures
    }

    /// The pitch the folds sound at there (Hz).
    pub(super) fn sounding_hz_with(&self, strain: f64, ta: f64, thinned: f64) -> f64 {
        self.postures().sounding_hz([strain, ta, thinned], |strain, ta| self.stands_at(strain, ta))
    }

    /// How many steps of the share of the thickness kept the section is laid for.
    pub(super) fn wedge_slices(&self) -> Option<usize> {
        self.wedged.as_ref().map(|w| w.postures.slices())
    }
}

/// A number at each of the face's heights.
type Along4 = [f64; HEIGHTS];

/// `x` and `share` of `by` with it, height by height.
#[inline(always)]
fn past(x: &Along4, by: &Along4, share: f64) -> Along4 {
    std::array::from_fn(|k| x[k] + share * by[k])
}

/// What two numbers at each height come to together, summed over them.
#[inline(always)]
fn over(a: &Along4, b: &Along4) -> f64 {
    a.iter().zip(b).map(|(a, b)| a * b).sum()
}

/// A symmetric table over the heights (its lower triangle by rows) times a number at each.
#[inline(always)]
fn crossed(table: &[f64; CROSSED], x: &Along4) -> Along4 {
    std::array::from_fn(|k| (0..HEIGHTS).map(|q| table[pair(k, q)] * x[q]).sum())
}

/// `wedge::factor` of a table over the heights.
#[inline(always)]
fn factored(mut table: [f64; CROSSED]) -> [f64; CROSSED] {
    for p in (0..HEIGHTS).rev() {
        let own = table[pair(p, p)].max(f64::MIN_POSITIVE).sqrt();
        table[pair(p, p)] = own;
        for q in 0..p {
            table[pair(p, q)] /= own;
        }
        for q in 0..p {
            for i in 0..=q {
                table[pair(q, i)] -= table[pair(p, q)] * table[pair(p, i)];
            }
        }
    }
    table
}

/// `wedge::solve` of what `factored` gives.
#[inline(always)]
fn answered_by(factor: &[f64; CROSSED], mut x: Along4) -> Along4 {
    for p in (0..HEIGHTS).rev() {
        x[p] /= factor[pair(p, p)];
        for q in 0..p {
            x[q] -= factor[pair(p, q)] * x[p];
        }
    }
    for p in 0..HEIGHTS {
        let known: f64 = (0..p).map(|q| factor[pair(p, q)] * x[q]).sum();
        x[p] = (x[p] - known) / factor[pair(p, p)];
    }
    x
}

/**
    A function's slopes over a move, its slopes at the move's middle turned along the move by as much as gives its
    whole change back (O. Gonzalez 1996, doi:10.1007/BF02440162): `slopes` at the middle, `change` its change,
    `move_by` the move. */
#[inline(always)]
fn over_the_move(slopes: &Along4, change: f64, move_by: &Along4) -> Along4 {
    let long = over(move_by, move_by);
    if long <= EXCHANGE_LEAST_MOVE_CM * EXCHANGE_LEAST_MOVE_CM {
        return *slopes;
    }
    past(slopes, move_by, (change - over(slopes, move_by)) / long)
}

/**
    A fold's motions as its steps are solved in them: those its section keeps, together -- the posture read last, and the
    table each step's system is taken in -- or, a step being a sample long, that posture's own (src/v24/wedge/own.rs),
    each by itself: each one's share of the system, the posture they were laid from, where it was read (a strain, an
    activity and a share of the thickness kept) and how long ago (s). Of either, what the motions go on to unforced. */
#[derive(Clone, Debug)]
enum Swung {
    Kept { posture: Posture, table: Vec<f64>, free: Motions },
    Own { own: Box<Own>, system: [Motions; PAIR], posture: Posture, at: [f64; TRIPLE], since_s: f64 },
}

impl Swung {
    fn by(own: bool) -> Swung {
        let posture = Posture::default();
        if own {
            Swung::Own { own: Box::default(), system: [[0.0; MOTIONS]; PAIR], posture, at: [f64::NAN; TRIPLE], since_s: f64::INFINITY }
        } else {
            Swung::Kept { posture, table: vec![0.0; PAIRS], free: [0.0; MOTIONS] }
        }
    }

    /**
        The posture stood at `at` for a step: read, and its own motions laid from it no oftener than WEDGE_HELD_FOR_S,
        the fold's `places` and its `momentum` carried to them, what the posture makes of them led on from the last one's
        over that long (`Own::lead`). -> what is left for the masses and the stiffnesses to
        follow: the pitch it sounds at there over that of the posture they are laid from. */
    fn stand(&mut self, law: &MeasuredLaw, to: [f64; TRIPLE], dt: f64, places: [&mut Motions; PAIR], momentum: &mut Motions) -> f64 {
        let [strain, ta, thinned] = to;
        match self {
            Swung::Kept { posture, .. } => law.read_posture(strain, ta, thinned, posture),
            Swung::Own { own, posture, at, since_s, .. } => {
                if *since_s < WEDGE_HELD_FOR_S {
                    *since_s += dt;
                    own.lead((1.0 - *since_s / WEDGE_HELD_FOR_S).max(0.0));
                }
                if *at != to && *since_s >= WEDGE_HELD_FOR_S {
                    law.read_posture(strain, ta, thinned, posture);
                    own.lay(posture, places, momentum);
                    (*at, *since_s) = (to, 0.0);
                }
                return law.sounding_hz_with(strain, ta, thinned) / own.sounding_hz();
            }
        }
        1.0
    }

    fn held(&self) -> f64 {
        match self {
            Swung::Kept { posture, .. } => posture.held(),
            Swung::Own { own, .. } => own.held(),
        }
    }

    fn sounding_hz(&self) -> f64 {
        match self {
            Swung::Kept { posture, .. } => posture.sounding_hz(),
            Swung::Own { own, .. } => own.sounding_hz(),
        }
    }

    /**
        A step begun, the fold's motions at their `place`, after their `last` move and with the momentum `carried`: its
        system laid, 2 M / dt + dt K / 2 + D, the masses over the `flutter` and the stiffnesses times it, and what the
        motions make of it for the face (`Begun`). */
    fn begin(&mut self, dt: f64, flutter: f64, relative_mass: f64, [place, last, carried]: [&Motions; TRIPLE]) -> Begun {
        let (heavy, stiff) = (BOTH_FOLDS * relative_mass / (dt * flutter), HALF * dt * flutter);
        match self {
            Swung::Own { own, system, .. } => alone::begin(own, system, dt * flutter, heavy, stiff, BOTH_FOLDS / dt, [place, last, carried]),
            Swung::Kept { posture, table, free } => {
                for (to, ((mass, stiffness), lossy)) in table.iter_mut().zip(posture.mass().iter().zip(posture.stiff()).zip(posture.lossy())) {
                    *to = heavy * mass + stiff * stiffness + lossy;
                }
                factor(MOTIONS, table);
                *free = carried.map(|c| BOTH_FOLDS / dt * c);
                times(MOTIONS, posture.stiff(), &std::array::from_fn::<f64, MOTIONS, _>(|m| dt * flutter * (HALF * last[m] - TWO * place[m])), free);
                times(MOTIONS, posture.lossy(), &last.map(|x| -x), free);
                solve(MOTIONS, table, free);
                let answers = Self::answers(posture, table);
                let onto = |x: &[f64]| -> Along4 { std::array::from_fn(|k| dot(posture.opens(k), x)) };
                let over = |x: &[f64]| dot(posture.above(), x);
                let mut answered = [0.0; CROSSED];
                for k in 0..HEIGHTS {
                    for q in 0..=k {
                        answered[pair(k, q)] = dot(posture.opens(k), &answers[q]);
                    }
                }
                Begun { x: onto(place), went: onto(last), over: [over(place), over(last)], answered, from_above: onto(&answers[HEIGHTS]), itself: over(&answers[HEIGHTS]), unforced: onto(&*free), unforced_over: over(&*free) }
            }
        }
    }

    /// The motions a push at each height gives, and one from above.
    fn answers(posture: &Posture, table: &[f64]) -> [Motions; HEIGHTS + 1] {
        std::array::from_fn(|k| {
            let mut answer: Motions = std::array::from_fn(|m| posture.opens(k)[m]);
            solve(MOTIONS, table, &mut answer);
            answer
        })
    }

    /// The step's motions, pushed at each height and from above by `through`: the fold's place, its last move and its momentum's measure carried to its end (`Ended`).
    fn end(&self, flutter: f64, relative_mass: f64, [place, last, carried]: [&mut Motions; TRIPLE], through: &[f64; HEIGHTS + 1]) -> Ended {
        match self {
            Swung::Own { own, system, .. } => alone::end(own, system, flutter, relative_mass, [place, last, carried], through),
            Swung::Kept { posture, table, free } => {
                let mut moved = *free;
                for (answer, through) in Self::answers(posture, table).iter().zip(through) {
                    moved.iter_mut().zip(answer).for_each(|(to, a)| *to += through * a);
                }
                let at: Motions = std::array::from_fn(|m| place[m] + MIDDLE_OF_A_STEP * moved[m]);
                let stood_at: Motions = std::array::from_fn(|m| place[m] - MIDDLE_OF_A_STEP * last[m]);
                let on = |table: &[f64], by: f64, x: &Motions| -> Motions {
                    let mut out = [0.0; MOTIONS];
                    times(MOTIONS, table, x, &mut out);
                    out.map(|o| by * o)
                };
                let carries = on(posture.mass(), relative_mass / flutter, &moved);
                let whole: Motions = std::array::from_fn(|m| moved[m] + last[m]);
                let out = Ended {
                    strained: dot(&at, &on(posture.stiff(), flutter, &at)),
                    strained_middle: dot(&stood_at, &on(posture.stiff(), flutter, &stood_at)),
                    resisted: dot(&whole, &on(posture.lossy(), 1.0, &whole)),
                    last_carried: dot(last, &carries),
                    was_carried: dot(carried, &moved),
                    moving: dot(&moved, &carries),
                    over: dot(posture.above(), &moved),
                };
                *place = std::array::from_fn(|m| place[m] + moved[m]);
                (*last, *carried) = (moved, carries);
                out
            }
        }
    }
}

/**
    What a fold's motions make of a step for its face, before its move is found: where it stands (`x`) and its last move
    (`went`); how much an impulse at each height moves each (`answered`) and one from above (`from_above`); what the
    motions go on to unforced (`unforced`); and the room over the upper margin that each of these gives the air: of the
    place and the last move (`over`), of a push from above (`itself`) and of the unforced motions (`unforced_over`). */
struct Begun {
    x: Along4,
    went: Along4,
    over: [f64; PAIR],
    answered: [f64; CROSSED],
    from_above: Along4,
    itself: f64,
    unforced: Along4,
    unforced_over: f64,
}

/**
    What a step's motions leave for its books: twice what their stiffness holds at the middle of this move and at the
    last one's; their loss on both moves together; their momenta's measures on the moves, this one's on the last and
    on this, the last's on this; and the room this move gives the air over the upper margin. */
struct Ended {
    strained: f64,
    strained_middle: f64,
    resisted: f64,
    last_carried: f64,
    was_carried: f64,
    moving: f64,
    over: f64,
}

/// `Swung::begin` and `Swung::end` where each motion is stepped by itself: passes over them two by two, their sums each in a register.
mod alone {
    use super::super::super::passive::fused;
    use super::*;

    const LANES: usize = 2;
    const RUNS: usize = MOTIONS / LANES;
    const _: () = assert!(RUNS * LANES == MOTIONS);
    type Lanes = [f64; LANES];

    /// The pairs of the heights and the upper margin, a triangle by rows.
    const PUSHES: usize = HEIGHTS + 1;
    const CROSSES: [(usize, usize); PUSHES * (PUSHES + 1) / 2] = {
        let mut of = [(0, 0); PUSHES * (PUSHES + 1) / 2];
        let (mut i, mut k) = (0, 0);
        while i < of.len() {
            of[i] = (k, i - k * (k + 1) / 2);
            i += 1;
            if of[i - 1].1 == k {
                k += 1;
            }
        }
        of
    };

    #[inline(always)]
    fn lanes(x: &Motions, run: usize) -> Lanes {
        std::array::from_fn(|k| x[run * LANES + k])
    }

    #[inline(always)]
    fn each(f: impl FnMut(usize) -> f64) -> Lanes {
        std::array::from_fn(f)
    }

    #[inline(always)]
    fn add(to: &mut Lanes, a: &Lanes, b: &Lanes) {
        *to = each(|k| fused(a[k], b[k], to[k]));
    }

    #[inline(always)]
    fn put(to: &mut Motions, run: usize, x: &Lanes) {
        to[run * LANES..(run + 1) * LANES].copy_from_slice(x);
    }

    #[inline(always)]
    fn sums<const N: usize>(of: &[Lanes; N]) -> [f64; N] {
        std::array::from_fn(|i| of[i].iter().sum())
    }

    /// `system`: each motion's own share of the step's system, and what it goes on to unforced; `held` dt times the flutter, `shoves` two folds' over dt.
    #[inline(never)]
    pub(super) fn begin(own: &Own, system: &mut [Motions; PAIR], held: f64, heavy: f64, stiff: f64, shoves: f64, [place, last, carried]: [&Motions; TRIPLE]) -> Begun {
        let (square, lossy) = (own.square(), own.lossy());
        let opens: [&Motions; PUSHES] = std::array::from_fn(|k| own.opens(k));
        let [answer, free] = system;
        for run in 0..RUNS {
            let (square, lossy, place, last, carried) = (lanes(square, run), lanes(lossy, run), lanes(place, run), lanes(last, run), lanes(carried, run));
            let answers = each(|k| 1.0 / (fused(stiff, square[k], heavy) + lossy[k]));
            let goes = each(|k| fused(shoves, carried[k], fused(square[k], held * (HALF * last[k] - TWO * place[k]), -lossy[k] * last[k])) * answers[k]);
            put(answer, run, &answers);
            put(free, run, &goes);
        }
        let mut stands = [[[0.0; LANES]; PUSHES]; TRIPLE];
        for run in 0..RUNS {
            let opens: [Lanes; PUSHES] = std::array::from_fn(|k| lanes(opens[k], run));
            for (to, of) in stands.iter_mut().zip([lanes(place, run), lanes(last, run), lanes(free, run)]) {
                for k in 0..PUSHES {
                    add(&mut to[k], &opens[k], &of);
                }
            }
        }
        let mut answered = [[0.0; LANES]; CROSSES.len()];
        for run in 0..RUNS {
            let answer = lanes(answer, run);
            let opens: [Lanes; PUSHES] = std::array::from_fn(|k| lanes(opens[k], run));
            let answers: [Lanes; PUSHES] = std::array::from_fn(|k| each(|l| opens[k][l] * answer[l]));
            for i in 0..CROSSES.len() {
                add(&mut answered[i], &answers[CROSSES[i].0], &opens[CROSSES[i].1]);
            }
        }
        let ([x, went, unforced], answered) = (stands.map(|of| sums(&of)), sums(&answered));
        let heights = |of: &[f64; PUSHES]| -> Along4 { std::array::from_fn(|k| of[k]) };
        Begun {
            x: heights(&x),
            went: heights(&went),
            over: [x[HEIGHTS], went[HEIGHTS]],
            answered: std::array::from_fn(|i| answered[i]),
            from_above: std::array::from_fn(|k| answered[pair(HEIGHTS, k)]),
            itself: answered[pair(HEIGHTS, HEIGHTS)],
            unforced: heights(&unforced),
            unforced_over: unforced[HEIGHTS],
        }
    }

    #[inline(never)]
    pub(super) fn end(own: &Own, [answer, free]: &[Motions; PAIR], flutter: f64, relative_mass: f64, [place, last, carried]: [&mut Motions; TRIPLE], through: &[f64; PUSHES]) -> Ended {
        let (square, lossy) = (own.square(), own.lossy());
        let opens: [&Motions; PUSHES] = std::array::from_fn(|k| own.opens(k));
        let lighter = relative_mass / flutter;
        let mut books = [[0.0; LANES]; ENDED];
        for run in 0..RUNS {
            let opens: [Lanes; PUSHES] = std::array::from_fn(|k| lanes(opens[k], run));
            let mut pushed = [0.0; LANES];
            for k in 0..PUSHES {
                pushed = each(|l| fused(through[k], opens[k][l], pushed[l]));
            }
            let (answer, free, square, lossy) = (lanes(answer, run), lanes(free, run), lanes(square, run), lanes(lossy, run));
            let (stood, was, momentum) = (lanes(place, run), lanes(last, run), lanes(carried, run));
            let moved = each(|k| fused(pushed[k], answer[k], free[k]));
            let carries = each(|k| moved[k] * lighter);
            let at = each(|k| fused(MIDDLE_OF_A_STEP, moved[k], stood[k]));
            let stood_at = each(|k| fused(-MIDDLE_OF_A_STEP, was[k], stood[k]));
            let whole = each(|k| moved[k] + was[k]);
            add(&mut books[0], &each(|k| square[k] * at[k]), &at);
            add(&mut books[1], &each(|k| square[k] * stood_at[k]), &stood_at);
            add(&mut books[2], &each(|k| lossy[k] * whole[k]), &whole);
            add(&mut books[3], &was, &carries);
            add(&mut books[4], &momentum, &moved);
            add(&mut books[5], &moved, &carries);
            add(&mut books[6], &opens[HEIGHTS], &moved);
            put(place, run, &each(|k| stood[k] + moved[k]));
            put(last, run, &moved);
            put(carried, run, &carries);
        }
        let [strained, strained_middle, resisted, last_carried, was_carried, moving, over] = sums(&books);
        Ended { strained: flutter * strained, strained_middle: flutter * strained_middle, resisted, last_carried, was_carried, moving, over }
    }
}

mod paired;

/** Keep independent momenta when two sides are requested. The previous
gap movement for extrapolation and the work account belong to the pair. */
#[derive(Clone, Debug)]
pub(super) struct Standing {
    sides: paired::Sides,
    went: Option<Along4>,
    books: Option<Books>,
}

impl Standing {
    fn at_rest(own: bool, separate: bool) -> Standing {
        Standing { sides: paired::Sides::at_rest(own, separate), went: None, books: None }
    }
}

/**
    What a step keeps of its books for the next (both folds'): the air's room below the folds and above, at the step's
    end and at the end of the step before it (cm3); the folds' whole energy (erg), and of it what their tissue
    holds and what their contact and its stiffening hold. */
#[derive(Clone, Copy, Debug)]
struct Books {
    ends: [[f64; PAIR]; PAIR],
    energy: f64,
    strained: f64,
    pressed: f64,
}

/**
    The glottis's edge's own step on the face: the flow between its sections at the step's middle, the edge's whole
    drop, what its losses take and of that its jet's (dPa cm3/s), what they push the walls with at each height (dyn),
    and the squeezed air's own damping of the walls (dyn s/cm, a symmetric table over the heights), as `PlateEdge`. */
struct FaceEdge {
    y: f64,
    drop: f64,
    lost: f64,
    jet: f64,
    react: Along4,
    squeezed: [f64; CROSSED],
}

/// The edge's own step (`plate_edge`, over the face's heights): the walls' mean speeds `speed` at them (cm/s), the flow looked for first at `was`, where it is known near one.
#[inline(always)]
fn face_edge(of: &Losses, jets: &[(f64, Along4, bool); QUADRUPLE], speed: &Along4, inertia: f64, drive: f64, was: Option<f64>) -> FaceEdge {
    let along = over(&of.viscous_with, speed);
    let (lin, given) = (inertia + of.resist, drive - along);
    let losses = std::array::from_fn::<Loss, QUADRUPLE, _>(|i| Loss { c: jets[i].0, with: over(&jets[i].1, speed), up: jets[i].2 });
    let y = was.map_or_else(|| middle_flow(lin, &losses, given), |was| middle_flow_from(was, lin, &losses, given));
    let on = crossed(&of.viscous_squared, speed);
    let mut out = FaceEdge { y, drop: of.resist * y + along, lost: of.resist * y * y + TWO * y * along + over(&on, speed), jet: 0.0, react: std::array::from_fn(|k| -of.viscous_with[k] * y - on[k]), squeezed: of.viscous_squared };
    let (mut answering, mut cross) = (lin, of.viscous_with);
    for ((c, weights, _), loss) in jets.iter().zip(&losses) {
        if !loss.awake(y) {
            continue;
        }
        let q = y + loss.with;
        let (taken, slope) = (c * q * q.abs(), TWO * c * q.abs());
        (out.drop, out.lost, out.jet, answering) = (out.drop + taken, out.lost + taken * q, out.jet + taken * q, answering + slope);
        out.react = past(&out.react, weights, -taken);
        cross = past(&cross, weights, slope);
        for k in 0..HEIGHTS {
            for j in 0..=k {
                out.squeezed[pair(k, j)] += slope * weights[k] * weights[j];
            }
        }
    }
    for k in 0..HEIGHTS {
        for j in 0..=k {
            out.squeezed[pair(k, j)] = HALF * (out.squeezed[pair(k, j)] - cross[k] * cross[j] / answering);
        }
    }
    out
}

/// A round of the step: where a move of the face leaves the folds and the air, and the forces between them.
struct Round {
    stood: Stood,
    ends: Stood,
    pressures: [f64; PAIR],
    light: f64,
    edge: FaceEdge,
    pushed: Along4,
    leftover: Along4,
}

/// The rounds' next move, `solved` the last one's answer to a move `apart` from it, `before` the answer and that of the round before: along the way from the one answer to the other, to where what is left of them is least (D. G. Anderson 1965, doi:10.1145/321296.321305, of one round before).
#[inline(always)]
fn carried_on(solved: &Along4, apart: &Along4, before: Option<(Along4, Along4)>) -> Along4 {
    let Some((answered, left)) = before else { return *solved };
    let changed = past(apart, &left, -1.0);
    let long = over(&changed, &changed);
    if long <= 0.0 {
        return *solved;
    }
    past(solved, &past(solved, &answered, -1.0), -over(apart, &changed) / long)
}

impl Masses {
    /** If the four surface points stall in the fixed-point iteration,
    differentiate the actual residual impulses. A Newton trial
    is accepted only when it reduces their largest magnitude. */
    fn try_newton(
        point: &Along4,
        prior: &Along4,
        here: &Round,
        round: &impl Fn(&Along4, Option<f64>) -> (Along4, Round),
        rounds: &mut u32,
    ) -> Option<(Along4, Along4, Round)> {
        let mut jacobian = [[0.; HEIGHTS]; HEIGHTS];
        for j in 0..HEIGHTS {
            let h = EXCHANGE_NEWTON_STEP * (point[j].abs() + prior[j].abs()) + EXCHANGE_LEAST_MOVE_CM;
            let mut trial = *point;
            trial[j] += h;
            let shifted = round(&trial, Some(here.edge.y)).1.leftover;
            *rounds += 1;
            for i in 0..HEIGHTS {
                jacobian[i][j] = (shifted[i] - here.leftover[i]) / h;
            }
        }
        let correction = solve_small(jacobian, here.leftover, true);
        if !correction.iter().all(|x| x.is_finite()) { return None }
        let worst = |f: &Round| f.leftover.iter().fold(0.0_f64, |m, x| m.max(x.abs()));
        let mut share = 1.;
        while share >= EXCHANGE_LEAST_SHARE && *rounds < EXCHANGE_MOST_ROUNDS as u32 {
            let trial = past(point, &correction, -share);
            let (solved, found) = round(&trial, Some(here.edge.y));
            *rounds += 1;
            if found.leftover.iter().all(|x| x.is_finite()) && worst(&found) < worst(here) {
                return Some((trial, solved, found))
            }
            share *= HALF;
        }
        None
    }

    /**
        One step as one body with the air (`step_exchange`, whose account of the air and of the books this keeps), the
        folds on their measured section. One fold's motions r have mass, stiffness and loss M, K, D, and move the face
        at its heights by x = P r; the breath below pushes on the room b each motion takes from it, the air above on a.
        Both folds' momentum changes over the step by the forces at its middle:
          2 M moved / dt - 2 M' last / dt = -dt K (place + middle) - D (moved + last) + dt (P^T f + 2 b p + 2 a p'),
        `middle` and `place` the middles of the last move and of this one, M' the mass as the last step laid it, p and
        p' the pressures of the nodes below and above. So the face answers what the air does to it, f at its heights,
        through one small table, C = dt P L^-1 P^T, L = 2 M / dt + dt K / 2 + D, and the step is found in the face's
        own moves; the motions follow.

        The forces on the face: each node's pressure on the change of its room; the moving air's, by the change of the
        glottis's inertance; the contact's and the stiffening's, each its potential's change -- all by one function of
        the place each, its slopes over the move (`over_the_move`) -- and the losses', taken once, where the step
        begins, on the flows the walls' mean speeds and the glottis's own give. Where the folds have met there they
        displace nothing, and no squeezed air stands between them to be found. The losses' slopes by the walls'
        speeds, the flow answering them, stand in the system with the contact's resistance: a Kelvin-Voigt tissue's
        over the closed part, the time its own the damping ratio's at the pitch the folds sound at. */
    /*
        (the posture's numbers with the flutter on them: the masses over it, the stiffnesses times it)

        (the room below is what the room above and the face's openings leave: the tissue's volume is kept)

        (the face's answer: how an impulse at each height moves each, and its inverse, what a move asks)

        (where the step is a sample long the edge meets its nodes as the network leaves them, `GlottisAir::nodes`: with
        what the round's move takes from the two rooms, and what more of it the folds pass from the one to the other
        as those pressures lift their upper faces, `lifts`, its part known and by each pressure; and the move is looked for
        first where the last two lead)

        (the books: `relaid`, the muscles' work on the folds as their numbers change where they stand, their mass at
        the momentum held; and through them on the air, the rooms and the edge's inertance likewise)

        If the trial stalls, centre the volume gradient between the two full steps and the storage and
        contact gradients between the half steps. At a reversal the two endpoints can coincide far from
        the last position, where the usual predictor reads them. The losses stay fixed throughout.
        Failure to descend in the Newton search is also a stall. Check the current work error
        against the same roundoff floor before abandoning that answer for a fresh start. */
    pub(super) fn step_measured(&mut self, dt: f64, f0: f64, flutter_percent: f64, rest: [f64; PAIR], chink_cm2: f64, air: &GlottisAir) -> Exchanged {
        let [fluttered, told] = self.fluttering(dt, f0, flutter_percent);
        let mut standing = self.standing.take().unwrap_or_else(|| Box::new(Standing::at_rest(air.nodes.is_some(), self.bilateral.is_some())));
        let Standing { sides, went: went_before, books } = &mut *standing;
        let Some(law) = &self.measured else { panic!("the folds do not stand on their section as measured") };
        let (strain, ta) = self.note_at(law, told);
        let thinned = self.edge_fraction(law);
        let laying = Bracket::begin();
        let [stiffens, omega] = sides.stand(law, [strain, ta, thinned], dt, self.fluttered(), self.bilateral.as_deref());
        laying.end(Piece::Posture, 0);
        let mut face = Face { finely: air.nodes.is_none(), ..law.face_at(strain, thinned, self.fluttered(), rest, chink_cm2.max(0.0)) };
        if self.posterior_taper != 0. { face.taper_rear(self.posterior_taper); }
        if let Some(meter) = &self.exposure { face.pressed *= meter.retained(); }
        let shares = medial_shares();

        let laying = Bracket::begin();
        let Begun { x, went, over: from, answered, from_above, itself, unforced, unforced_over } = sides.begin(dt);
        laying.end(Piece::Posture, 0);
        let books = *books;
        let (before, middle) = (past(&x, &went, -1.0), past(&x, &went, -HALF));
        let speed = went.map(|w| w / dt);
        let wave = EXCHANGE_CONTACT_WAVELENGTH_CM * self.told(f0);
        let laying = Bracket::begin();
        let (slopes, losses): (Slopes, Losses) = face.laid(&x, wave, &speed);
        laying.end(Piece::Face, 0);
        let (stood_before, stood_middle) = (face.stood(&before), face.stood(&middle));
        let jets = {
            let lost = |k: f64, narrow: f64, wide: f64| (1.0 - k) * HALF * AMBIENT_DENSITY_CGS * (1.0 / (narrow * narrow) - 1.0 / (wide * wide)).max(0.0);
            [(lost(air.recovered[0], losses.ends[0], air.beside[0]), losses.entrance, false), (lost(air.recovered[1], losses.ends[1], air.beside[1]), losses.exit, true), (losses.forward, losses.forward_with, true), (losses.backward, losses.backward_with, false)]
        };

        let room: Along4 = std::array::from_fn(|k| {
            let to = |j: usize| face.heights[j.min(HEIGHTS - 1)];
            HALF * face.cord * (to(k + 1) - to(k.saturating_sub(1)))
        });
        let from_below = past(&crossed(&answered, &room), &from_above, 1.0).map(|w| -w);
        let answers = factored(answered);
        let asked: [Along4; HEIGHTS] = std::array::from_fn(|k| answered_by(&answers, std::array::from_fn(|j| (j == k) as u8 as f64)));
        let asks = |x: &Along4| -> Along4 { std::array::from_fn(|k| over(&asked[k], x)) };

        let relaxes = TWO * LAW_CONTACT_DAMPING_RATIO * WEDGE_SOUNDS_OVER / omega;
        let resisted = slopes.closed.map(|c| relaxes * face.pressed * c);
        let memory = self.cover_memory.as_mut().map(|m| m.stretch(law, strain));
        let stiffened = |at: &Along4| {
            let y = over(&shares, at);
            A_QUARTER * stiffens * y.powi(QUADRUPLE as i32) + memory.map_or(0., |s| s.held(y)[0])
        };
        let fibre_force = |at: &Along4| {
            let y = over(&shares, at);
            stiffens * y.powi(TRIPLE as i32) + memory.map_or(0., |s| s.held(y)[1])
        };
        let mean = over(&shares, &x);
        let extra = memory.map_or(0., |s| s.held(mean)[1]);
        let stiffening = shares.map(|share| share * stiffens * mean.powi(TRIPLE as i32) + share * extra);
        let holds = |x: &Along4, stood: &Stood| stood.contact + stiffened(x);
        let held_middle = holds(&middle, &stood_middle);
        let held_slopes: Along4 = std::array::from_fn(|k| slopes.contact[k] + stiffening[k]);
        let inertance = |stood: &Stood| stood.inertance[0] + stood.inertance[1];
        let spent = |inertance: f64| -air.relaid(1.0 / (AMBIENT_DENSITY_CGS * inertance));
        let inertance_middle = inertance(&stood_middle);
        let spent_middle = spent(inertance_middle);

        let rooms = |stood: &Stood, x: &Along4, up: f64| [stood.volume[0] - BOTH_FOLDS * (up + over(&room, x)), stood.volume[1] + BOTH_FOLDS * up];
        let rooms_now = books.map_or_else(|| rooms(&face.stood(&x), &x, from[0]), |books| books.ends[0]);
        let lifts = air.nodes.map(|_| {
            let lifted = |forced: &Along4| over(&from_above, forced);
            [unforced_over - lifted(&asks(&unforced)), -TWO * dt * (lifted(&asks(&from_below)) + lifted(&room) + itself), TWO * dt * (itself - lifted(&asks(&from_above)))]
        });

        let round = |moved: &Along4, was: Option<f64>, centred: bool| -> (Along4, Round) {
            let (next, at, whole) = (past(&x, moved, 1.0), past(&x, moved, HALF), past(moved, &went, 1.0));
            let half = whole.map(|w| HALF * w);
            let standing = Bracket::begin();
            let (stood, ends) = (face.stood(&at), face.stood(&next));
            standing.end(Piece::Stands, 0);
            let light = 1.0 / (AMBIENT_DENSITY_CGS * inertance(&stood));
            let inertia = TWO / (light * dt);
            let met = air.nodes.zip(lifts).map(|(nodes, [known, below, above])| {
                let rooms_next = rooms(&ends, &next, from[0] + known + over(&from_above, &asks(moved)));
                nodes.meet(light, 0.0, air.momentum, std::array::from_fn(|i| rooms_next[i] - rooms_now[i]), [0.0, BOTH_FOLDS * below, BOTH_FOLDS * above])
            });
            let held = if met.is_none() { air.corrected(light) } else { [0.0; PAIR] };
            let (inertia, drive) = met.map_or((inertia, held[0] - held[1] + inertia * light * air.momentum), |met| (met.inertia, met.drive));
            let [resists, pushes] = air.struck;
            let edge = face_edge(&losses, &jets, &half.map(|h| h / dt), inertia + resists, drive - pushes, was);
            let [below, above] = met.map_or(held, |met| met.pressures(edge.y));
            let (volume, inertia_slope, holding_slope) = if centred {
                let delta = past(moved, &went, -1.);
                let centre = past(&x, &delta, A_QUARTER);
                let volume = face.laid(&past(&x, &delta, HALF), wave, &speed).0.volume;
                let here = face.laid(&centre, wave, &speed).0;
                let pull = fibre_force(&centre);
                let holding = std::array::from_fn(|k| here.contact[k] + shares[k] * pull);
                (volume, here.inertance, holding)
            } else {
                (slopes.volume, slopes.inertance, held_slopes)
            };
            let rooms: [Along4; PAIR] = std::array::from_fn(|i| over_the_move(&volume[i], ends.volume[i] - stood_before.volume[i], &whole));
            let narrows = inertance(&stood) - inertance_middle;
            let across = EXCHANGE_NEWTON_STEP * inertance_middle;
            let moving = if narrows.abs() > across * EXCHANGE_NEWTON_STEP { (spent(inertance(&stood)) - spent_middle) / narrows } else { (spent(inertance_middle + across) - spent(inertance_middle - across)) / (TWO * across) };
            let narrowing = over_the_move(&inertia_slope, narrows, &half);
            let holding = over_the_move(&holding_slope, holds(&at, &stood) - held_middle, &half);
            let pushed: Along4 = std::array::from_fn(|k| below * rooms[0][k] + above * rooms[1][k] + moving * narrowing[k] + edge.react[k] - BOTH_FOLDS * holding[k]);
            let carried_on: Along4 = std::array::from_fn(|k| unforced[k] + TWO * dt * (below * from_below[k] + above * from_above[k]));
            let (asked_free, held_back) = (asks(&carried_on), crossed(&resisted, &went));
            let mut system: [f64; CROSSED] = std::array::from_fn(|i| edge.squeezed[i] + resisted[i]);
            for k in 0..HEIGHTS {
                for q in 0..=k {
                    system[pair(k, q)] += asked[k][q];
                }
            }
            let squeezed = crossed(&edge.squeezed, moved);
            let still: Along4 = std::array::from_fn(|k| asked_free[k] + dt * pushed[k] + squeezed[k] - held_back[k]);
            let now = crossed(&system, moved);
            let solved = answered_by(&factored(system), still);
            let leftover: Along4 = std::array::from_fn(|k| now[k] - still[k]);
            (solved, Round { stood, ends, pressures: [below, above], light, edge, pushed, leftover })
        };

        let ahead = air.nodes.is_some();
        let (mut moved, mut rounds, mut reach) = (went, 1, f64::INFINITY);
        if let (true, Some(before)) = (ahead, *went_before) {
            moved = past(&moved, &past(&went, &before, -1.0), 1.0);
        }
        let mut centred = false;
        let (mut solved, mut found) = round(&moved, None, centred);
        let mut answered_before = None;
        let (mut attempted, mut descending) = (false, false);
        loop {
            let apart = past(&solved, &moved, -1.0);
            let step = apart.iter().fold(0.0f64, |most, d| most.max(d.abs()));
            let near = (0..HEIGHTS).all(|k| apart[k].abs() <= EXCHANGE_SETTLED * (solved[k].abs() + moved[k].abs()) + EXCHANGE_SETTLED_CM);
            let half = past(&moved, &went, 1.0).map(|w| HALF * w);
            let unmet = over(&found.leftover.map(f64::abs), &half.map(f64::abs)) / dt;
            let worth = over(&found.pushed.map(f64::abs), &half.map(f64::abs));
            let at_floor = unmet <= EXCHANGE_FLOOR_ERG + EXCHANGE_FLOOR * worth;
            if near || (step >= HALF * reach && at_floor) {
                break;
            }
            if rounds >= EXCHANGE_MOST_ROUNDS as u32 {
                self.unsettled += 1;
                break;
            }
            let stalled = rounds >= EXCHANGE_PLAIN_ROUNDS as u32 && step >= HALF * reach;
            if (descending || stalled) && rounds + (HEIGHTS as u32) < EXCHANGE_MOST_ROUNDS as u32 {
                if !attempted {
                    self.newton_steps += 1;
                    attempted = true;
                }
                if let Some(better) = Self::try_newton(&moved, &went, &found, &|p, y| round(p, y, centred), &mut rounds) {
                    (moved, solved, found) = better;
                    answered_before = None;
                    reach = step;
                    descending = true;
                    continue;
                }
                if at_floor { break }
                if !centred && rounds < EXCHANGE_MOST_ROUNDS as u32 {
                    centred = true;
                    moved = went;
                    (solved, found) = round(&moved, None, centred);
                    rounds += 1;
                    answered_before = None;
                    reach = f64::INFINITY;
                    descending = true;
                    continue;
                }
                descending = false;
                if rounds >= EXCHANGE_MOST_ROUNDS as u32 {
                    self.unsettled += 1;
                    break;
                }
            }
            let next = if ahead { carried_on(&solved, &apart, answered_before) } else { solved };
            (answered_before, moved, reach) = (Some((solved, apart)), next, step);
            (solved, found) = round(&moved, ahead.then_some(found.edge.y), centred);
            rounds += 1;
        }

        let Round { stood, ends, pressures: [below, above], light, edge, pushed, leftover } = found;
        let whole = past(&moved, &went, 1.0);
        let impulse = {
            let resisting = crossed(&resisted, &whole);
            std::array::from_fn::<f64, HEIGHTS, _>(|k| dt * pushed[k] - resisting[k] + leftover[k])
        };
        let through: [f64; HEIGHTS + 1] = std::array::from_fn(|k| if k < HEIGHTS { impulse[k] - TWO * dt * below * room[k] } else { TWO * dt * (above - below) });
        let laying = Bracket::begin();
        let ended = sides.end(&through);
        laying.end(Piece::Posture, 0);
        let (strained, strained_middle) = (ended.strained, ended.strained_middle);
        let viscous = over(&whole, &crossed(&resisted, &whole));
        let release = self.exposure.as_mut().map_or(0., |meter| {
            meter.step(dt, law.contact_depth(strain), &face, &x, &whole, &slopes, &stood, viscous / (TWO * dt))
        });
        let release = release + self.cover_memory.as_mut().zip(memory).map_or(0., |(m, span)| {
            m.advance(span, over(&shares, &past(&x, &moved, HALF)), dt)
        });
        let lost = (ended.resisted + viscous) / (TWO * dt) + release;
        let next = past(&x, &moved, 1.0);
        let rooms_before = rooms(&stood_before, &before, from[0] - from[1]);
        let rooms_next = rooms(&ends, &next, from[0] + ended.over);
        let first = books.is_none();
        let books = books.unwrap_or_else(|| Books { ends: [rooms_now, rooms_before], energy: strained_middle + BOTH_FOLDS * held_middle, strained: strained_middle, pressed: BOTH_FOLDS * held_middle });
        let reweighed = (ended.last_carried - ended.was_carried) / (dt * dt);
        let onto_folds = strained_middle - books.strained + BOTH_FOLDS * held_middle - books.pressed - reweighed;
        let onto_air = -HALF * (below * (rooms_before[0] - books.ends[1][0]) + above * (rooms_before[1] - books.ends[1][1])) - spent_middle;
        let pressed = BOTH_FOLDS * holds(&past(&x, &moved, HALF), &stood) - release;
        let energy = ended.moving / (dt * dt) + strained + pressed;
        let given = energy - books.energy + lost - onto_folds;
        let residual = HALF * over(&leftover, &whole) / dt;
        let step = GlottisStep { centred: edge.y, momentum: (TWO * edge.y - light * air.momentum) / light, lost: dt * edge.y * edge.drop, jet: dt * edge.jet };
        let beyond = dt * edge.lost - step.lost;
        let sunk = std::array::from_fn(|i| rooms_next[i] - books.ends[0][i]);

        let two = |x: &Along4| [x[1], x[HEIGHTS - 1]];
        (self.before, self.now, self.moved, self.middle) = (two(&x), two(&next), two(&moved), two(&past(&x, &moved, HALF)));
        *went_before = Some(went);
        standing.books = Some(Books { ends: [rooms_next, books.ends[0]], energy, strained, pressed });
        self.standing = Some(standing);
        self.steps += 1;
        self.read_cycle(dt, fluttered, f0);
        let depths = face.depths();
        let behind = face.rear_means();
        let parts = Parts { open_length: stood.least_open, contact_length: std::array::from_fn(|i| stood.closed[i] / depths[i]), mean_open_width: std::array::from_fn(|i| (stood.volume[i] / depths[i] - behind[i]) / face.cord), mean_contact_z: [0.0; PAIR] };
        let geometry = Geometry { lengths: depths, areas: std::array::from_fn(|i| depths[i] / stood.inertance[i]), cord_length: face.cord, parts, openings: stood.ends, least: stood.least, rear_at_least: stood.rear_at_least };
        Exchanged { geometry, sunk, edge: step, energy, initial: if first { books.energy } else { 0.0 }, lost, muscles: [onto_folds, onto_air], given, residual, beyond, rounds, escaped: 0.0 }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const DT: f64 = 1.0 / 240_000.0;

    /// A man's folds on their measured section, standing at a strain and an activity, no pitch asked of them.
    fn standing(strain: f64, ta: f64) -> Masses {
        let mut law = MeasuredLaw::for_size(1.0).with_the_cover_as_measured();
        (law.body, law.strung_to_wall, law.margin_radiates, law.damping) = (false, false, false, SECTION_DAMPING_RATIOS);
        law.wedged = Some(law.measured_section());
        let mut folds = Masses::default();
        (folds.exact, folds.centred, folds.wave, folds.plate) = (true, true, true, true);
        folds.measured = Some(law);
        folds.stood = Some((strain, ta, 0.0));
        folds
    }

    /// The breath below and above, two reservoirs no flow moves, the pressures given by the time.
    fn blown(folds: &mut Masses, rest: impl Fn(f64) -> [f64; 2], breath: impl Fn(f64) -> [f64; 2], seconds: f64, mut each: impl FnMut(f64, &Exchanged)) {
        let (mut momentum, mut laid) = (0.0, None);
        for n in 0..(seconds / DT) as usize {
            let t = n as f64 * DT;
            let light = laid.unwrap_or(1.0);
            let air = GlottisAir { dt: DT, own: [1e12; 2], now: breath(t), momentum, laid: light, beside: [2.0, 1.0], recovered: [0.5, 0.2], ..GlottisAir::default() };
            let moved = folds.step_exchange(DT, 139.0, 0.0, rest(t), 0.0, &air);
            momentum = moved.edge.momentum;
            laid = Some(1.0 / (AMBIENT_DENSITY_CGS * (moved.geometry.lengths[0] / moved.geometry.areas[0] + moved.geometry.lengths[1] / moved.geometry.areas[1])));
            each(t, &moved);
        }
    }

    /** With equal muscle drives isolate the pressure load at a
    complete seal and at two increasingly open vocal processes. */
    #[test]
    fn a_sealed_margin_takes_work_only_from_the_pressurised_air() {
        for gap in [[0.,0.], [0.005,0.], [0.005,0.010]] {
            let mut folds = standing(0.05, 0.3);
            let mut worst = 0.0_f64;
            let mut received = 0.0;
            let mut dissipated = 0.0;
            let mut most = 0.0_f64;
            let mut last = [0.; 4];
            blown(&mut folds, |_| gap, |t| [20000. * (t / 0.02).min(1.), 0.], 0.04, |_, s| {
                worst = worst.max(s.residual.abs());
                received += s.given + s.muscles.iter().sum::<f64>();
                dissipated += s.lost;
                most = most.max(s.geometry.least);
                last = [s.energy, s.geometry.least, s.geometry.openings[0], s.geometry.openings[1]];
            });
            let motion = folds.displacement();
            eprintln!("process {gap:.5?} cm, late lower/upper {motion:.8?} cm, maximum throat {most:.8} cm², last energy/throat/entrance/exit {last:.8?}, given {received:.8} lost {dissipated:.8} erg, worst {worst:.2e}, unresolved {}", folds.unsettled);
            assert!(last[0].is_finite() && dissipated >= 0.);
            assert!((last[0] + dissipated - received).abs() < 1e-9 * received.abs().max(1.));
            assert!(worst < 1e-9 * received.abs().max(1.));
            assert_eq!(folds.unsettled, 0);
        }
    }

    /// What a stretch of time showed of the folds: how often a second they came open, and the most and the mean of their flow (cm3/s).
    #[derive(Clone, Copy, Default)]
    struct Shown {
        opened: f64,
        most: f64,
        mean: f64,
    }

    /// The folds at rest under a breath risen over 20 ms, a pressure over them from `shut` to `open` (s): what each fiftieth of a second showed, every step's equation closed to rounding and every one settled.
    fn shown(strain: f64, ta: f64, breath: f64, seconds: f64, (shut, open): (f64, f64)) -> Vec<Shown> {
        const EACH_S: f64 = 0.02;
        const OPEN_CM2: f64 = 0.01;
        let mut folds = standing(strain, ta);
        let upper = WEDGE_REST_DISTANCE_CM * HALF;
        let mut out = vec![Shown::default(); (seconds / EACH_S).round() as usize];
        let (mut before, mut peak, mut worst) = (0.0, 0.0f64, 0.0f64);
        let over = |t: f64| if t > shut && t < open { breath } else { 0.0 };
        blown(&mut folds, |_| [HALF * upper, upper], |t| [breath * (t / EACH_S).min(1.0), over(t)], seconds, |t, moved| {
            let k = ((t / EACH_S) as usize).min(out.len() - 1);
            let opened = before <= OPEN_CM2 && moved.geometry.least > OPEN_CM2;
            out[k].opened += if opened { 1.0 / EACH_S } else { 0.0 };
            out[k].most = out[k].most.max(moved.edge.centred);
            out[k].mean += moved.edge.centred * DT / EACH_S;
            before = moved.geometry.least;
            (peak, worst) = (peak.max(moved.energy), worst.max(moved.residual.abs()));
        });
        assert_eq!(folds.unsettled, 0);
        assert!(worst <= 1e-12 * peak, "a step's equation left {worst:e} of {peak:e}");
        out
    }

    /** At rest with no breath they stay; at a speaking pressure they begin to swing by themselves within a tenth of a second and go on at a man's pitch, shutting off the flow each cycle. */
    #[test]
    fn the_measured_folds_begin_to_swing_at_a_speaking_pressure() {
        let still = shown(0.05, 0.3, 0.0, 0.06, (1.0, 1.0));
        assert!(still.iter().all(|s| s.opened == 0.0 && s.most.abs() < 1e-6), "{:?}", still.iter().map(|s| s.most).collect::<Vec<_>>());
        let voiced = shown(0.05, 0.3, 8000.0, 0.24, (1.0, 1.0));
        let late = &voiced[6..];
        let hz = late.iter().map(|s| s.opened).sum::<f64>() / late.len() as f64;
        let (most, mean) = (late.iter().fold(0.0f64, |m, s| m.max(s.most)), late.iter().map(|s| s.mean).sum::<f64>() / late.len() as f64);
        assert!((70.0..200.0).contains(&hz) && mean > 20.0 && most > 3.0 * mean, "{hz} Hz, {mean} cm3/s of {most}");
    }

    /** A closure over them that takes the breath's pressure stops the flow and leaves them where they rest: let go, they swing again within 40 ms, as strongly as before. */
    #[test]
    fn a_closure_leaves_them_at_rest_and_the_voice_comes_back() {
        let shown = shown(0.05, 0.3, 8000.0, 0.36, (0.2, 0.28));
        let most = |from: f64, to: f64| shown[(from / 0.02).round() as usize..(to / 0.02).round() as usize].iter().fold(0.0f64, |m, s| m.max(s.most));
        let before = most(0.14, 0.2);
        assert!(most(0.24, 0.28) < 0.1 * before && most(0.32, 0.36) > 0.8 * before, "{before}: {} in the closure, {} after", most(0.24, 0.28), most(0.32, 0.36));
    }
}
