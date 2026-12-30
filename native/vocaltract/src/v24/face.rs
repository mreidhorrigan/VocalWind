/*
    The glottis's air along the folds' faces as their section is measured (src/v24/wedge.rs): the plate's own air
    (src/v24/plate.rs, which says each term and why) on a face of several straight stretches, from under the folds'
    medial faces, where the breath comes in, to their upper margins. Each height the face is read at has its swing, its
    rest at the vocal processes and how far behind the folds' line it lies all along them; between two heights all
    three run straight. The glottis's two sections meet at one of them, WEDGE_JUNCTION.

    Two passes. `stood`: what the air's and the contact's energies and the walls' volumes are where the folds stand,
    whose changes over a move are what the move is worked against. `laid`: those numbers' slopes by the swing at every
    height, and the losses, each on its own flow, where a step begins. */
use super::constants::AMBIENT_DENSITY_CGS;
use super::passive::{viscous_per_length, viscous_side_by_side};
use super::plate::{graded, mean_inverse, rule, viscous_crossover, Kind, Line, Piece, Rule, Slit, PLATE_GRADED_PIECES, PLATE_SEPARATION_RATIO, SIMPSON_END, SIMPSON_MIDDLE};
use super::tds::MIN_AREA_CM2;
use super::wedge::{pair, HEIGHTS, WEDGE_COARSE_LAID, WEDGE_COARSE_POINTS, WEDGE_COARSE_STOOD, WEDGE_COARSE_WIDENS, WEDGE_JUNCTION};
use std::sync::OnceLock;
use musebots_registry::arithmetic::{PAIR, QUADRUPLE};

mod quick;

const HALF: f64 = 0.5;
/// The gap between the folds: twice each fold's half-width.
const BOTH_FOLDS: f64 = 2.0;
/// The face's straight stretches, and room for the pieces each is cut into (`Slit::pieces`), which it may pass.
const STRETCHES: usize = HEIGHTS - 1;
const PIECES: usize = 8;
/// The heights' pairs, of a symmetric table of them.
pub const CROSSED: usize = HEIGHTS * (HEIGHTS + 1) / 2;

/**
    The folds' faces as a step lays them: the cords' length (cm); each height from the entrance, rising (cm, the first
    nothing), with the glottis's half-width at rest there at the vocal processes (cm) and how far behind the folds'
    line the face lies all along them (cm); the chink's area at entry (cm2) and its slope (cm) along the flow, and one fold's contact's spring on its area, by how
    far it is pressed past the midline (dyn/cm3). `finely`: read by the plate's own rule; else, for a step a sample long,
    by one of fewer points (WEDGE_COARSE_POINTS). */
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Face {
    pub cord: f64,
    pub heights: [f64; HEIGHTS],
    pub rest: [f64; HEIGHTS],
    pub behind: [f64; HEIGHTS],
    pub chink: f64,
    pub rear_slope: f64,
    pub pressed: f64,
    pub finely: bool,
}

/// The rule a face is read by for a step a sample long.
fn coarse() -> &'static Rule<WEDGE_COARSE_POINTS> {
    static RULE: OnceLock<Rule<WEDGE_COARSE_POINTS>> = OnceLock::new();
    RULE.get_or_init(Rule::of)
}

/**
    Where the folds stand: each section's integral of 1/a over its depth (1/cm); its volume between the folds, the
    chink's with it (cm3); one fold's contact's energy (erg); each section's closed part (cm2) and least open length
    (cm); and the openings the air enters and leaves by, and the least anywhere (cm2, each held to the least the engine
    holds). */
#[derive(Clone, Copy, Debug, Default)]
pub struct Stood {
    pub inertance: [f64; PAIR],
    pub volume: [f64; PAIR],
    pub contact: f64,
    pub closed: [f64; PAIR],
    pub least_open: [f64; PAIR],
    pub ends: [f64; PAIR],
    pub least: f64,
    pub rear_at_least: f64,
}

/**
    The slopes by the swing at each height: of the two sections' integrals of 1/a summed (1/cm2), of each section's
    volume (cm2), of one fold's contact's energy (dyn); and how much of the closed part each pair of heights carries
    (cm2: its integral with both their levers). */
#[derive(Clone, Copy, Debug, Default)]
pub struct Slopes {
    pub inertance: [f64; HEIGHTS],
    pub volume: [[f64; HEIGHTS]; PAIR],
    pub contact: [f64; HEIGHTS],
    pub closed: [f64; CROSSED],
}

/**
    The losses, as the plate's (`PlateAir`): each section's share of a plug; the walls' speeds' weights in each loss's
    flow (cm2) at every height -- the entrance's, the exit's, the separated jet's up and down; the separation's two
    coefficients (dPa over (cm3/s)^2); the viscous resistance (dPa s/cm3), its terms with the speeds (dPa s/cm) and
    their square's (dPa s cm); the openings the entrance's and the exit's losses are of (cm2); and the heights the flow
    separates at, up and down (cm from the entrance). */
#[derive(Clone, Copy, Debug, Default)]
pub struct Losses {
    pub ends: [f64; PAIR],
    pub share: [f64; PAIR],
    pub entrance: [f64; HEIGHTS],
    pub exit: [f64; HEIGHTS],
    pub forward: f64,
    pub forward_with: [f64; HEIGHTS],
    pub backward: f64,
    pub backward_with: [f64; HEIGHTS],
    pub resist: f64,
    pub viscous_with: [f64; HEIGHTS],
    pub viscous_squared: [f64; CROSSED],
    pub separates: [f64; PAIR],
}

/**
    The losses' sums over one section, each integrand with the walls' displacing slope from the entrance once and, the
    viscous law's, twice: the folds' own opening's; the viscous law's; the separated jet's up and down. */
#[derive(Clone, Copy, Debug, Default)]
struct Sums {
    open: f64,
    viscous: f64,
    viscous_d: [f64; HEIGHTS],
    viscous_dd: [f64; CROSSED],
    up: f64,
    up_d: [f64; HEIGHTS],
    down: f64,
    down_d: [f64; HEIGHTS],
}

/// The glottis's section a stretch of the face is in.
fn section(stretch: usize) -> usize {
    (stretch >= WEDGE_JUNCTION) as usize
}

/**
    The plate's first separation in the direction of flow. Each piece runs one way in area, so its two ends suffice.
    A measured face can widen between two narrow margins. The flow in that widening has only passed the first margin.
    Choosing the least area of the whole face dropped its entire jet whenever the other margin became narrower. */
#[inline]
fn first_expansion(pieces: impl Iterator<Item = (usize, [f64; PAIR])>) -> Option<(usize, f64)> {
    let mut least = f64::INFINITY;
    for (i, [from, to]) in pieces {
        least = least.min(from);
        let target = PLATE_SEPARATION_RATIO * least;
        if to >= target {
            return Some((i, target));
        }
    }
    None
}

impl Face {
    /// Each section's depth (cm).
    pub fn depths(&self) -> [f64; PAIR] {
        [self.heights[WEDGE_JUNCTION], self.heights[HEIGHTS - 1] - self.heights[WEDGE_JUNCTION]]
    }

    /** The chink control gives the minimum of the rear opening in cm².
    A positive taper widens towards the pharynx and a negative one
    towards the trachea. The opposite edge adds |taper| times the
    minimum. Keep that geometry fixed through the air and tissue step. */
    pub fn taper_rear(&mut self, taper: f64) {
        let change = self.chink * taper;
        self.chink -= change.min(0.);
        self.rear_slope = change / self.heights[HEIGHTS - 1];
    }

    /** The mean rear opening beside each section is excluded when
    reporting the width of the moving part of the folds. */
    pub fn rear_means(&self) -> [f64; PAIR] {
        let edges = [0., self.heights[WEDGE_JUNCTION], self.heights[HEIGHTS - 1]];
        std::array::from_fn(|i| self.chink + self.rear_slope * HALF * (edges[i] + edges[i + 1]))
    }

    /// The face's stretch between height `j` and the next, the folds' swing at the heights `x` (cm).
    fn stretch(&self, j: usize, x: &[f64; HEIGHTS]) -> Slit {
        let (from, long) = (self.heights[j], self.heights[j + 1] - self.heights[j]);
        let line = |a: f64, b: f64| {
            let slope = (b - a) / long;
            Line { at: a - slope * from, slope }
        };
        let (s, r) = (line(x[j] + self.behind[j], x[j + 1] + self.behind[j + 1]), line(self.rest[j], self.rest[j + 1]));
        Slit { cord: self.cord, chink: self.chink, rear_slope: self.rear_slope, lines: [s, r, Line { at: s.at + r.at, slope: s.slope + r.slope }] }
    }

    /// The share of the swing at height `j` and at the next in the swing at `z`, between them.
    fn levers(&self, j: usize, z: f64) -> [f64; PAIR] {
        let (from, to) = (self.heights[j], self.heights[j + 1]);
        let next = (z - from) / (to - from);
        [1.0 - next, next]
    }

    /**
        Where the folds stand with the swing `x` at the heights (cm): exact where the opening is straight, by
        Gauss-Legendre's rule where a triangle is open behind. The same function wherever it is asked at the same
        places, so that every change of it over a move is the change of one energy. */
    pub fn stood(&self, x: &[f64; HEIGHTS]) -> Stood {
        if self.quickly() {
            self.stood_quickly(x)
        } else if self.finely {
            self.stood_by(x, rule(), PLATE_GRADED_PIECES)
        } else {
            self.stood_by(x, coarse(), WEDGE_COARSE_STOOD)
        }
    }

    fn stood_by<const M: usize>(&self, x: &[f64; HEIGHTS], rule: &Rule<M>, most: usize) -> Stood {
        let (cord, chink) = (self.cord, self.chink);
        let held = chink.max(MIN_AREA_CM2);
        let mut out = Stood { least_open: [cord; PAIR], least: f64::INFINITY, ..Stood::default() };
        for j in 0..STRETCHES {
            let (slit, i) = (self.stretch(j, x), section(j));
            let turns = Some(if self.rear_slope == 0. { chink } else { 0. });
            slit.pieces(self.heights[j], self.heights[j + 1], turns, |p| {
                let (span, middle) = (p.to - p.from, HALF * (p.from + p.to));
                let ends = [slit.at(p.from), slit.at(p.to)];
                out.least_open[i] = out.least_open[i].min(ends[0].open).min(ends[1].open);
                let openings: [f64; PAIR] = std::array::from_fn(|j| {
                    if p.floored { MIN_AREA_CM2 } else { (ends[j].area + slit.rear([p.from, p.to][j])).max(MIN_AREA_CM2) }
                });
                for (a, z) in openings.into_iter().zip([p.from, p.to]) {
                    if a < out.least {
                        out.least = a;
                        out.rear_at_least = slit.rear(z);
                    }
                }
                if j == 0 && p.from == self.heights[0] {
                    out.ends[0] = openings[0];
                }
                out.ends[1] = openings[1];
                match p.kind {
                    Kind::Open | Kind::Parallel => {
                        out.volume[i] += span * (HALF * (ends[0].area + ends[1].area) + slit.rear(middle));
                        out.inertance[i] += if p.floored { span / MIN_AREA_CM2 } else { span * mean_inverse(openings[0], openings[1]) };
                    }
                    Kind::Shut | Kind::Pressed => {
                        out.volume[i] += span * slit.rear(middle);
                        out.inertance[i] += if self.rear_slope == 0. {
                            span / held
                        } else {
                            span * mean_inverse(openings[0], openings[1])
                        };
                        out.closed[i] += span * cord;
                        out.least_open[i] = 0.0;
                        out.contact += self.pressed * cord * span * (SIMPSON_END * (ends[0].pass + ends[1].pass) + SIMPSON_MIDDLE * slit.at(middle).pass);
                    }
                    Kind::Partial => {
                        let (first, last, n) = slit.grading(&p);
                        for (a, b) in graded(p.from, p.to, first, last, n.min(most)) {
                            let (half, centre) = (HALF * (b - a), HALF * (a + b));
                            for k in 0..M {
                                let z = centre + half * rule.nodes[k];
                                let (h, w, chink) = (slit.at(z), half * rule.weights[k], slit.rear(z));
                                out.volume[i] += w * (h.area + chink);
                                out.inertance[i] += w / if p.floored { MIN_AREA_CM2 } else { (h.area + chink).max(MIN_AREA_CM2) };
                                out.closed[i] += w * h.closed;
                                out.contact += w * self.pressed * cord * h.pass;
                            }
                        }
                    }
                }
            });
        }
        out
    }

    /**
        The slopes and the losses where the folds stand with the swing `x` at the heights (cm), the wave law's speed
        `wave` (cm/s) and the swing's speed over the last step `speed` (cm/s), by which each section's share of a plug
        is laid. */
    pub fn laid(&self, x: &[f64; HEIGHTS], wave: f64, speed: &[f64; HEIGHTS]) -> (Slopes, Losses) {
        static CROSSOVER: OnceLock<f64> = OnceLock::new();
        let crossover = *CROSSOVER.get_or_init(viscous_crossover);
        if self.quickly() {
            self.laid_quickly(x, wave, speed, crossover)
        } else if self.finely {
            self.laid_by(x, wave, speed, crossover, rule(), PLATE_GRADED_PIECES)
        } else {
            self.laid_by(x, wave, speed, crossover, coarse(), WEDGE_COARSE_LAID)
        }
    }

    /*
        (the walls' displacing slope from the entrance as it runs, and at the sections' junction) */
    fn laid_by<const M: usize>(&self, x: &[f64; HEIGHTS], wave: f64, speed: &[f64; HEIGHTS], crossover: f64, rule: &Rule<M>, most: usize) -> (Slopes, Losses) {
        let (cord, chink) = (self.cord, self.chink);
        let stretches: [Slit; STRETCHES] = std::array::from_fn(|j| self.stretch(j, x));
        let mut pieces: Vec<(usize, Piece)> = Vec::with_capacity(PIECES * STRETCHES);
        for (j, slit) in stretches.iter().enumerate() {
            slit.pieces(self.heights[j], self.heights[j + 1], Some(crossover), |piece| pieces.push((j, piece)));
        }
        let openings = |(i, (j, p)): (usize, &(usize, Piece))| (i, [p.from, p.to].map(|z| stretches[*j].opening(p, z)));
        let crossing = |i: usize, target: f64| {
            let (j, p) = &pieces[i];
            stretches[*j].reaching(p.kind, target - chink, p.from, p.to).into_iter().flatten()
        };
        let depth = self.heights[HEIGHTS - 1];
        let ordered = pieces.iter().enumerate().map(openings);
        let up = first_expansion(ordered.clone()).map_or(depth, |(i, target)| crossing(i, target).fold(pieces[i].1.to, f64::min));
        let from_above = ordered.rev().map(|(i, [a, b])| (i, [b, a]));
        let down = first_expansion(from_above).map_or(0.0, |(i, target)| crossing(i, target).fold(pieces[i].1.from, f64::max));
        for z in [up, down] {
            if let Some(i) = pieces.iter().position(|(_, p)| p.from < z && z < p.to) {
                let (j, p) = pieces[i];
                pieces[i] = (j, stretches[j].piece(p.from, z));
                pieces.insert(i + 1, (j, stretches[j].piece(z, p.to)));
            }
        }
        let mut slopes = Slopes::default();
        let mut sums = [Sums::default(); PAIR];
        let mut displaced = [[0.0; HEIGHTS]; PAIR];
        for (j, p) in &pieces {
            let (j, slit, i) = (*j, &stretches[*j], section(*j));
            let (separated_up, separated_down) = (p.from >= up, p.to <= down);
            let (first, last, n) = slit.grading(p);
            let n = if self.finely || first.max(last) > WEDGE_COARSE_WIDENS * WEDGE_COARSE_WIDENS * first.min(last) { n.min(most) } else { 1 };
            let (sum, along) = (&mut sums[i], &mut displaced[i]);
            for (a, b) in graded(p.from, p.to, first, last, n) {
                let (half, centre) = (HALF * (b - a), HALF * (a + b));
                let mut grows = [[0.0; PAIR]; M];
                let mut laws = [[0.0; QUADRUPLE]; M];
                for k in 0..M {
                    let z = centre + half * rule.nodes[k];
                    let (h, lever, w) = (slit.at(z), self.levers(j, z), half * rule.weights[k]);
                    grows[k] = [BOTH_FOLDS * h.open * lever[0], BOTH_FOLDS * h.open * lever[1]];
                    let (opening, rising) = if p.floored { (MIN_AREA_CM2, 0.0) } else { ((h.area + slit.rear(z)).max(MIN_AREA_CM2), h.rising + self.rear_slope) };
                    let cubed = opening * opening * opening;
                    let jet = |widens: f64, separated: bool| if separated { AMBIENT_DENSITY_CGS * widens.max(0.0) / cubed } else { 0.0 };
                    laws[k] = [h.area, viscous_per_length(opening), jet(rising, separated_up), jet(-rising, separated_down)];
                    for m in 0..PAIR {
                        slopes.contact[j + m] += w * self.pressed * cord * h.presses * lever[m];
                        if !p.floored {
                            slopes.inertance[j + m] -= w * grows[k][m] / (opening * opening);
                        }
                    }
                    slopes.closed[pair(j, j)] += w * h.closed * lever[0] * lever[0];
                    slopes.closed[pair(j, j + 1)] += w * h.closed * lever[0] * lever[1];
                    slopes.closed[pair(j + 1, j + 1)] += w * h.closed * lever[1] * lever[1];
                }
                for k in 0..M {
                    let w = half * rule.weights[k];
                    let mut to_here = *along;
                    for m in 0..PAIR {
                        to_here[j + m] += half * (0..M).map(|q| rule.within[k][q] * grows[q][m]).sum::<f64>();
                    }
                    let [open, viscous, jet_up, jet_down] = laws[k].map(|law| w * law);
                    sum.open += open;
                    sum.viscous += viscous;
                    sum.up += jet_up;
                    sum.down += jet_down;
                    for m in 0..HEIGHTS {
                        sum.viscous_d[m] += viscous * to_here[m];
                        sum.up_d[m] += jet_up * to_here[m];
                        sum.down_d[m] += jet_down * to_here[m];
                        for q in 0..=m {
                            sum.viscous_dd[pair(m, q)] += viscous * to_here[m] * to_here[q];
                        }
                    }
                }
                for m in 0..PAIR {
                    along[j + m] += half * (0..M).map(|q| rule.weights[q] * grows[q][m]).sum::<f64>();
                }
            }
        }
        let ends = [stretches[0].opening(&pieces[0].1, 0.0), stretches[STRETCHES - 1].opening(&pieces[pieces.len() - 1].1, depth)];
        self.gathered(slopes, &sums, &displaced, ends, [up, down], wave, speed)
    }

    /**
        A face's slopes and losses from its sections' sums and what each displaces: `ends` the openings the entrance's and
        the exit's losses are of, `separates` the heights the flow separates at. */
    /*
        (each section's share of a plug: of what its walls displace at the last speeds, the part that leaves its own
        opening -- its mean, the chink's not with it -- no faster than the folds' contact travels; none where the folds
        meet along all of it) */
    fn gathered(&self, mut slopes: Slopes, sums: &[Sums; PAIR], displaced: &[[f64; HEIGHTS]; PAIR], ends: [f64; PAIR], separates: [f64; PAIR], wave: f64, speed: &[f64; HEIGHTS]) -> (Slopes, Losses) {
        slopes.volume = *displaced;
        let long = self.depths();
        let share: [f64; PAIR] = std::array::from_fn(|i| {
            let own = sums[i].open / long[i];
            let leaves = displaced[i].iter().zip(speed).map(|(a, v)| a * v).sum::<f64>().abs();
            if own <= 0.0 {
                0.0
            } else if leaves > wave * own {
                wave * own / leaves
            } else {
                1.0
            }
        });
        let mut out = Losses { ends, share, separates, ..Losses::default() };
        out.entrance = displaced[0].map(|a| share[0] * a);
        out.exit = displaced[1].map(|a| -share[1] * a);
        let (mut forward, mut backward) = ([0.0; HEIGHTS], [0.0; HEIGHTS]);
        for (i, sum) in sums.iter().enumerate() {
            let junction = if i == 0 { displaced[0] } else { [0.0; HEIGHTS] };
            (out.resist, out.forward, out.backward) = (out.resist + sum.viscous, out.forward + sum.up, out.backward + sum.down);
            for m in 0..HEIGHTS {
                out.viscous_with[m] += share[i] * (junction[m] * sum.viscous - sum.viscous_d[m]);
                forward[m] += share[i] * (junction[m] * sum.up - sum.up_d[m]);
                backward[m] += share[i] * (junction[m] * sum.down - sum.down_d[m]);
                for q in 0..=m {
                    out.viscous_squared[pair(m, q)] += share[i] * share[i] * (junction[m] * junction[q] * sum.viscous - junction[m] * sum.viscous_d[q] - junction[q] * sum.viscous_d[m] + sum.viscous_dd[pair(m, q)]);
                }
            }
        }
        if out.forward > 0.0 {
            out.forward_with = forward.map(|f| f / out.forward);
        }
        if out.backward > 0.0 {
            out.backward_with = backward.map(|b| b / out.backward);
        }
        (slopes, out)
    }
}

#[cfg(test)]
mod tests {
    use super::super::plate::Plate;
    use super::*;

    /// Folds near a man's at speech: their cords 1.4 cm long, the face from 0.6 cm under the upper margin.
    fn face(rest: [f64; HEIGHTS], behind: f64, chink: f64) -> Face {
        Face { cord: 1.4, heights: [0.0, 0.3, 0.45, 0.6], rest, behind: [behind, 0.0, 0.0, 0.0], chink, rear_slope: 0., pressed: 2.0e5, finely: true }
    }

    fn near(a: f64, b: f64, share: f64, floor: f64) -> bool {
        (a - b).abs() <= share * a.abs().max(b.abs()) + floor
    }

    /** For a closed membranous glottis, mirroring a posterior
    passage preserves its volume and inertance and exchanges the
    directions of separation. With partial contact, check the
    derivative of stored air energy against the wall gradient. */
    #[test]
    fn posterior_passage_separates_in_the_expanding_direction() {
        let a = 0.02;
        let x = [-0.01; HEIGHTS];
        let make = |t| {
            let mut f = face([0.; HEIGHTS], 0., a);
            f.taper_rear(t);
            f
        };
        let mut jets = Vec::new();
        for t in [1., -1.] {
            let f = make(t);
            let h = f.heights[HEIGHTS - 1];
            let p = f.stood(&x);
            let loss = f.laid(&x, 300., &[0.; HEIGHTS]).1;
            assert!(near(p.least, a, 1e-12, 0.));
            assert!(near(p.rear_at_least, a, 1e-12, 0.));
            let mut g = crate::v24::masses::Geometry {
                cord_length: f.cord, least: p.least, rear_at_least: p.rear_at_least, ..Default::default()
            };
            let back = 0.4;
            let radius = a / back;
            let half = (back * back + radius * radius).sqrt() + radius;
            assert!(near(g.jet_span(Some(back)), half, 1e-12, 0.));
            assert_eq!(g.jet_span(None), f.cord);
            g.least = 2. * a;
            let mixed = 2. * g.least / g.jet_span(Some(back));
            assert!(near(mixed, a / f.cord + a / half, 1e-12, 0.));
            assert!(near(p.inertance.iter().sum(), h * 2.0_f64.ln() / a, 1e-12, 0.));
            assert!(near(p.volume.iter().sum(), h * a * 1.5, 1e-12, 0.));
            for (v, (d, r)) in p.volume.into_iter().zip(f.depths().into_iter().zip(f.rear_means())) {
                assert!(near(v, d * r, 1e-12, 0.));
            }
            assert_eq!(loss.share, [0.; PAIR]);
            if t > 0. {
                assert_eq!(loss.backward, 0.);
                jets.push(loss.forward);
            } else {
                assert_eq!(loss.forward, 0.);
                jets.push(loss.backward);
            }
            let mut f = face([0.01; HEIGHTS], 0., a);
            f.taper_rear(t);
            let x = [-0.009, -0.002, -0.011, 0.003];
            let slope = f.laid(&x, 300., &[0.; HEIGHTS]).0;
            for j in 0..HEIGHTS {
                let total = |dx: f64| {
                    let mut moved = x;
                    moved[j] += dx;
                    f.stood(&moved).inertance.iter().sum::<f64>()
                };
                let dx = 1e-7;
                let derivative = (total(dx) - total(-dx)) / (2. * dx);
                assert!(near(derivative, slope.inertance[j], 1e-6, 1e-7), "{t} {j} {derivative} {slope:?}");
            }
        }
        assert!(jets[0] > 0. && near(jets[0], jets[1], 1e-7, 0.), "{jets:?}");
    }

    /**
        At two narrow margins enclosing a wider middle, either flow separates inside. Moving the opposite margin
        past equality cannot remove the jet from the widening or change the loss at its own margin. */
    #[test]
    fn a_second_throat_cannot_cancel_the_first_jet() {
        for finely in [true, false] {
            let f = Face { finely, ..face([0.0; HEIGHTS], 0.0, 0.0062) };
            let measured = |a, b| f.laid(&[a, 0.12, 0.12, b], 300.0, &[0.0; HEIGHTS]).1;
            let at = measured(0.06, 0.06);
            assert!(at.forward > 0.0 && at.backward > 0.0, "{at:?}");
            assert!(at.separates[0] > f.heights[0] && at.separates[0] < f.heights[1]);
            assert!(at.separates[1] > f.heights[2] && at.separates[1] < f.heights[3]);
            for other in [0.0599, 0.0601] {
                let up = measured(0.06, other);
                let down = measured(other, 0.06);
                assert_eq!(up.separates[0], at.separates[0]);
                assert_eq!(down.separates[1], at.separates[1]);
                assert!(near(up.forward, at.forward, 1e-12, 0.0));
                assert!(near(down.backward, at.backward, 1e-12, 0.0));
            }
        }
    }

    /**
        A face whose heights lie on one line is the plate's: every number of both passes, the plate's two masses' each
        its heights' by their levers. */
    #[test]
    fn a_straight_face_is_the_plate() {
        for (y, rest, chink) in [([0.005, 0.02], [0.01, 0.006], 0.02), ([0.02, 0.002], [0.01, 0.006], 0.0), ([0.01, -0.004], [0.01, 0.006], 0.02), ([-0.015, 0.01], [0.012, 0.004], 0.003), ([-0.03, -0.03], [0.01, 0.006], 0.0), ([0.008, 0.002], [-0.005, -0.01], 0.01), ([-0.004, 0.004], [0.01, 0.006], 0.0)] {
            let plate = Plate { cord: 1.4, thickness: [0.45, 0.15], rest, chink, contact: [2.0e5 * 1.4 * 0.45, 2.0e5 * 1.4 * 0.15] };
            let [z1, z2] = plate.heights();
            let heights = [0.0, 0.3, 0.45, 0.6];
            let levers = heights.map(|z| [(z2 - z) / (z2 - z1), (z - z1) / (z2 - z1)]);
            let along = |y: [f64; 2]| levers.map(|[a, b]| a * y[0] + b * y[1]);
            let f = Face { cord: 1.4, heights, rest: heights.map(|z| rest[0] + (rest[1] - rest[0]) * z / 0.6), behind: [0.0; HEIGHTS], chink, rear_slope: 0., pressed: 2.0e5, finely: true };
            let (x, speed) = (along(y), along([40.0, -25.0]));
            let (stored, air) = (plate.stored(y), plate.air(y, 300.0, [40.0, -25.0]));
            let (stood, (slopes, lost)) = (f.stood(&x), f.laid(&x, 300.0, &speed));
            let case = format!("{y:?} at rest {rest:?}, chink {chink}");
            let by_masses = |of: &[f64; HEIGHTS]| -> [f64; 2] { std::array::from_fn(|k| (0..HEIGHTS).map(|m| of[m] * levers[m][k]).sum()) };
            for i in 0..2 {
                assert!(near(stood.inertance[i], stored.inertance[i], 1e-9, 0.0) && near(stood.volume[i], stored.volume[i], 1e-12, 1e-18) && near(stood.closed[i], stored.closed[i], 1e-10, 1e-14), "{case}: {stood:?}, the plate's {stored:?}");
                assert!(near(stood.ends[i], air.ends[i], 1e-9, 0.0) && near(lost.share[i], air.share[i], 1e-9, 1e-12), "{case}: {lost:?}, the plate's {air:?}");
                let volume = by_masses(&slopes.volume[i]);
                for k in 0..2 {
                    assert!(near(volume[k], stored.slopes[i][k], 1e-9, 1e-12), "{case}: section {i}'s slope {volume:?}, the plate's {:?}", stored.slopes[i]);
                }
            }
            assert!(near(stood.contact, stored.contact, 1e-10, 1e-15) && near(stood.least, air.least, 1e-9, 0.0), "{case}: the contact {} and the least {}, the plate's {} and {}", stood.contact, stood.least, stored.contact, air.least);
            assert!(near(lost.resist, air.resist, 1e-6, 0.0) && near(lost.forward, air.forward, 1e-5, 1e-12) && near(lost.backward, air.backward, 1e-5, 1e-12), "{case}: {lost:?}, the plate's {air:?}");
            let scale = air.resist * 1.4 * 0.6;
            for (ours, plates, size) in [(lost.entrance, air.entrance, 1.0), (lost.exit, air.exit, 1.0), (lost.viscous_with, air.viscous_with, scale)] {
                let ours = by_masses(&ours);
                assert!((0..2).all(|k| near(ours[k], plates[k], 1e-6, 1e-8 * size)), "{case}: {ours:?}, the plate's {plates:?}");
            }
            let squared = |k: usize, l: usize| (0..HEIGHTS).flat_map(|m| (0..HEIGHTS).map(move |q| (m, q))).map(|(m, q)| levers[m][k] * levers[q][l] * lost.viscous_squared[pair(m, q)]).sum::<f64>();
            for (j, (k, l)) in [(0, 0), (0, 1), (1, 1)].into_iter().enumerate() {
                assert!(near(squared(k, l), air.viscous_squared[j], 1e-5, 1e-8 * scale), "{case}: the viscous law's square {}, the plate's {}", squared(k, l), air.viscous_squared[j]);
            }
        }
    }

    /// The slopes are the changes of what they are the slopes of, either side of the place, wherever the folds stand.
    #[test]
    fn its_slopes_are_its_changes() {
        const STEP: f64 = 1e-7;
        for (x, rest, chink) in [([0.01, 0.004, -0.002, 0.003], [0.007; HEIGHTS], 0.006), ([0.02, -0.003, -0.004, -0.001], [0.009, 0.009, 0.007, 0.005], 0.006), ([0.0, -0.02, -0.02, 0.01], [0.007; HEIGHTS], 0.006), ([-0.01, -0.03, -0.02, -0.012], [0.007; HEIGHTS], 0.006), ([0.03, 0.001, -0.02, -0.03], [0.01, 0.01, 0.005, -0.004], 0.01)] {
            let f = face(rest, 0.068, chink);
            let (slopes, _) = f.laid(&x, 300.0, &[0.0; HEIGHTS]);
            for m in 0..HEIGHTS {
                let at = |by: f64| {
                    let mut x = x;
                    x[m] += by;
                    f.stood(&x)
                };
                let (over, under) = (at(STEP), at(-STEP));
                let change = |of: fn(&Stood) -> f64| (of(&over) - of(&under)) / (2.0 * STEP);
                let got = [slopes.inertance[m], slopes.volume[0][m], slopes.volume[1][m], slopes.contact[m]];
                let from = [change(|s| s.inertance[0] + s.inertance[1]), change(|s| s.volume[0]), change(|s| s.volume[1]), change(|s| s.contact)];
                let scale = [slopes.inertance.iter().map(|a| a.abs()).sum::<f64>(), 1.4 * 0.6, 1.4 * 0.6, slopes.contact.iter().map(|a| a.abs()).sum::<f64>()];
                for (k, (got, from)) in got.into_iter().zip(from).enumerate() {
                    assert!(near(got, from, 1e-4, 1e-5 * scale[k]), "{x:?}, rest {rest:?}: slope {k} at height {m} {got}, its change {from}");
                }
            }
        }
    }

    /**
        Over a swing's cycle the face read by the rule of a step a sample long is the face, its heights a little after one
        another: its passages, its contact, the slopes and the losses, each of its own size, and closer where air always
        has a chink to pass by than where the folds shut to nothing. */
    #[test]
    fn read_by_fewer_points_it_is_the_face() {
        const CYCLE: usize = 64;
        const LATE: [f64; HEIGHTS] = [0.0, 0.5, 0.8, 1.1];
        let off = |a: &[f64], b: &[f64], least: f64| a.iter().zip(b).map(|(a, b)| (a - b) * (a - b)).sum::<f64>().sqrt() / a.iter().map(|a| a * a).sum::<f64>().sqrt().max(least);
        for (chink, wide, stands, loses) in [(0.0062, 0.05, 1e-5, 2e-3), (0.0062, 0.09, 1e-5, 2e-3), (0.02, 0.005, 1e-5, 2e-3), (0.0, 0.05, 0.02, 0.03)] {
            let mut worst = [0.0f64; 8];
            for n in 0..CYCLE {
                let turn = std::f64::consts::TAU * n as f64 / CYCLE as f64;
                let (x, speed) = (LATE.map(|late| wide * (0.2 + (turn - late).sin())), LATE.map(|late| 700.0 * wide * (turn - late).cos()));
                let fine = face([0.0074, 0.0073, 0.007, 0.0067], 0.068, chink);
                let few = Face { finely: false, ..fine };
                let (at, by_few) = (fine.stood(&x), few.stood(&x));
                let ((slopes, lost), (slopes_few, lost_few)) = (fine.laid(&x, 300.0, &speed), few.laid(&x, 300.0, &speed));
                let found = [
                    off(&at.inertance, &by_few.inertance, 0.0),
                    off(&at.volume, &by_few.volume, 0.0),
                    off(&[at.contact], &[by_few.contact], 1e-6),
                    off(&slopes.inertance, &slopes_few.inertance, 1.0),
                    off(&slopes.volume.concat(), &slopes_few.volume.concat(), 0.1),
                    off(&[lost.resist], &[lost_few.resist], 0.0),
                    off(&[lost.forward, lost.backward], &[lost_few.forward, lost_few.backward], 1e-6),
                    off(&lost.viscous_with, &lost_few.viscous_with, lost.resist),
                ];
                worst = std::array::from_fn(|k| worst[k].max(found[k]));
            }
            assert!(worst[..3].iter().all(|w| *w < stands) && worst[3..].iter().all(|w| *w < loses), "chink {chink}, a swing of {wide} cm: {worst:?}");
        }
    }

    /**
        Read quickly a face is what it is read by the same few points one after another, wherever the folds stand: apart,
        met, a triangle open behind, pressed, twisted, wide enough for a breath, and with each height's place at nothing
        or a last place either side of it. The viscous terms with the walls' speeds are differences of sums as large as the
        resistance times what the walls displace, and agree to that. */
    #[test]
    fn read_quickly_it_is_the_same_face() {
        let places = [-0.03, -0.006, -1e-12, 0.0, 0.0031, 0.0513, 0.307];
        let few = |of: &Face, x: &[f64; HEIGHTS], speed: &[f64; HEIGHTS]| (of.stood_by(x, coarse(), WEDGE_COARSE_STOOD), of.laid_by(x, 300.0, speed, viscous_crossover(), coarse(), WEDGE_COARSE_LAID));
        let mut worst = [0.0f64; 2];
        for chink in [MIN_AREA_CM2, 0.0062, 0.1] {
            for rest in [[0.0067, 0.0068, 0.0071, 0.0074], [0.08, 0.081, 0.083, 0.086], [-0.03, -0.0298, -0.0297, -0.0295], [-0.002, -0.001, 0.0005, 0.004]] {
                for n in 0..places.len().pow(4) {
                    let x: [f64; HEIGHTS] = std::array::from_fn(|k| places[n / places.len().pow(k as u32) % places.len()] * (1.0 + 0.1 * k as f64));
                    let (f, speed) = (Face { finely: false, ..face(rest, 0.068, chink) }, [40.0, -25.0, 10.0, 60.0]);
                    let (at, (slopes, lost)) = (f.stood(&x), f.laid(&x, 300.0, &speed));
                    let (at_few, (slopes_few, lost_few)) = few(&f, &x, &speed);
                    let stands = |s: &Stood| [s.inertance.to_vec(), s.volume.to_vec(), vec![s.contact], s.closed.to_vec(), s.least_open.to_vec(), s.ends.to_vec(), vec![s.least]];
                    let loses = |s: &Slopes, l: &Losses| [s.inertance.to_vec(), s.volume.concat(), s.contact.to_vec(), s.closed.to_vec(), l.ends.to_vec(), l.share.to_vec(), l.entrance.to_vec(), l.exit.to_vec(), vec![l.forward], l.forward_with.to_vec(), vec![l.backward], l.backward_with.to_vec(), vec![l.resist], l.viscous_with.to_vec(), l.viscous_squared.to_vec(), l.separates.to_vec()];
                    let least = [1e-6; 7];
                    let displaces = lost.resist * f.cord * f.heights[HEIGHTS - 1];
                    let small = [1e-6, 1e-6, 1e-3, 1e-6, 1e-9, 1e-6, 1e-6, 1e-6, 1e-6, 1e-6, 1e-6, 1e-6, 1e-6, displaces, displaces, 1e-6];
                    let off = |a: &[f64], b: &[f64], least: f64| a.iter().zip(b).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max) / a.iter().chain(b).fold(least, |m, a| m.max(a.abs()));
                    for (k, (a, b)) in stands(&at).iter().zip(&stands(&at_few)).enumerate() {
                        let off = off(a, b, least[k]);
                        assert!(off < 1e-9, "where it stands, {k}: {a:?}, one after another {b:?}, at {x:?} from {rest:?}, chink {chink}");
                        worst[0] = worst[0].max(off);
                    }
                    for (k, (a, b)) in loses(&slopes, &lost).iter().zip(&loses(&slopes_few, &lost_few)).enumerate() {
                        let off = off(a, b, small[k]);
                        assert!(off < 1e-9, "its slopes and losses, {k}: {a:?}, one after another {b:?}, at {x:?} from {rest:?}, chink {chink}");
                        worst[1] = worst[1].max(off);
                    }
                }
            }
        }
        println!("where it stands within {:.1e}, its slopes and losses within {:.1e}", worst[0], worst[1]);
    }

    /**
        Wherever the folds stand -- each height's place and each margin's rest at nothing, a last place either side of
        it, or apart or pressed -- every value either pass gives is a number, and the losses take from every flow. */
    #[test]
    fn every_way_the_folds_stand_is_a_number() {
        let places = [-0.02, -1e-12, 0.0, 0.004];
        for chink in [0.0, 5e-5, 0.0062] {
            for n in 0..places.len().pow(6) {
                let [a, b, c, d, low, high] = std::array::from_fn::<f64, 6, _>(|k| places[n / places.len().pow(k as u32) % places.len()]);
                let f = face([low, low, HALF * (low + high), high], 0.068, chink);
                let (stood, (slopes, lost)) = (f.stood(&[a, b, c, d]), f.laid(&[a, b, c, d], 300.0, &[40.0, -25.0, 10.0, 0.0]));
                let values = [stood.inertance.as_slice(), &stood.volume, &[stood.contact, stood.least], &stood.closed, &stood.least_open, &stood.ends, &slopes.inertance, &slopes.volume[0], &slopes.volume[1], &slopes.contact, &slopes.closed, &lost.share, &lost.entrance, &lost.exit, &lost.forward_with, &lost.backward_with, &lost.viscous_with, &lost.viscous_squared, &[lost.forward, lost.backward, lost.resist], &lost.separates].concat();
                assert!(values.iter().all(|v| v.is_finite()), "{:?} at rest {low} and {high}, chink {chink}: {stood:?} {slopes:?} {lost:?}", [a, b, c, d]);
                assert!(lost.resist > 0.0 && lost.forward >= 0.0 && lost.backward >= 0.0 && stood.inertance.iter().all(|m| *m > 0.0));
            }
        }
    }
}
