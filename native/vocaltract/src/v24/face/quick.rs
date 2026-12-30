/*
    The face's two passes for a step a sample long (src/v24/face.rs): the numbers `stood_by` and `laid_by` give by the rule
    of fewer points, to rounding, each stretch worked by how the folds stand on it. Apart along their whole length, or
    met, as they are through most of a cycle, the opening is straight there and what the stretch holds is known without
    points; where a triangle is open behind, and for the losses' laws, the rule's few points are taken side by side. What
    the walls displace from the entrance up is followed for a stretch's own two heights and joined with the others' once.

    Only where the chink stands over the least opening the engine holds, so that none is ever held to it: folds pressed
    shut with no chink are read by `stood_by` and `laid_by`. */
use super::super::plate::{kind, Cuts, Height, A_SIXTH};
use super::*;
use musebots_registry::arithmetic::{PAIR, TRIPLE};

/// The rule's points on a sub-piece, side by side.
type Points = [f64; WEDGE_COARSE_POINTS];
/// The most parts a face's stretches come in: `Cuts` holds no more to a stretch, and the flow separates in two.
const MOST_PARTS: usize = Cuts::MOST * STRETCHES + 2;

/// A stretch of the face by the share of the way up it: the swing and the rest at its two heights, and its length (cm).
#[derive(Clone, Copy)]
struct Run {
    swing: [f64; PAIR],
    rest: [f64; PAIR],
    long: f64,
}

/// A part of stretch `run`, from one share of the way up it to another, on which the folds stand in one way; the opening at its ends (cm2).
#[derive(Clone, Copy)]
struct Part {
    run: usize,
    from: f64,
    to: f64,
    kind: Kind,
    openings: [f64; PAIR],
}

/// The parts of a face, rising.
struct Parts {
    at: [Part; MOST_PARTS],
    n: usize,
}

impl Parts {
    /// Part `i` cut in two at `t`, where its opening is `opening`.
    fn cut(&mut self, i: usize, t: f64, opening: f64) {
        self.at.copy_within(i..self.n, i + 1);
        self.n += 1;
        let [lower, upper] = [self.at[i].openings[0], self.at[i].openings[1]];
        (self.at[i].to, self.at[i].openings) = (t, [lower, opening]);
        (self.at[i + 1].from, self.at[i + 1].openings) = (t, [opening, upper]);
    }
}

/// What runs straight between two values, at a share of the way.
#[inline(always)]
fn along(ends: [f64; PAIR], t: f64) -> f64 {
    ends[0] + (ends[1] - ends[0]) * t
}

/// The open share of a triangle open behind: what stands apart there, `apart`, over its rest; from none to its whole.
#[inline(always)]
fn open_share(apart: f64, rest: f64) -> f64 {
    let apart = apart.max(0.0);
    apart / rest.max(apart).max(f64::MIN_POSITIVE)
}

/// Simpson's sum of what is a square in the share of the way, from one share to another.
#[inline(always)]
fn squarely(from: f64, to: f64, of: impl Fn(f64) -> f64) -> f64 {
    SIMPSON_END * (of(from) + of(to)) + SIMPSON_MIDDLE * of(HALF * (from + to))
}

#[inline(always)]
fn sum(x: &Points) -> f64 {
    x.iter().sum()
}

#[inline(always)]
fn each(f: impl FnMut(usize) -> f64) -> Points {
    std::array::from_fn(f)
}

impl Run {
    fn apart(&self) -> [f64; PAIR] {
        [self.swing[0] + self.rest[0], self.swing[1] + self.rest[1]]
    }

    /// The folds at a share of the way up, standing there as `kind`: `Height`, its slopes along the depth.
    #[inline(always)]
    fn at(&self, cord: f64, kind: Kind, t: f64) -> Height {
        Height::of(cord, kind, along(self.swing, t), along(self.rest, t), (self.swing[1] - self.swing[0]) / self.long, (self.rest[1] - self.rest[0]) / self.long)
    }

    /// The opening's line over the stretch, by its two heights, where the folds stand apart along their whole length (cm2).
    #[inline(always)]
    fn straight(&self, cord: f64, kind: Kind) -> [f64; PAIR] {
        let ([a, b], [c, d]) = (self.swing, self.rest);
        let rest = if kind == Kind::Open { 1.0 } else { BOTH_FOLDS };
        [cord * (BOTH_FOLDS * a + rest * c), cord * (BOTH_FOLDS * b + rest * d)]
    }

    /// The opening between them at a share of the way up (cm2), nothing where rounding would leave less at a part's end.
    #[inline(always)]
    fn area(&self, cord: f64, kind: Kind, t: f64) -> f64 {
        match kind {
            Kind::Open | Kind::Parallel => along(self.straight(cord, kind), t).max(0.0),
            Kind::Partial => {
                let (u, r) = (along(self.apart(), t), along(self.rest, t));
                cord * u.max(0.0) * open_share(u, r)
            }
            Kind::Shut | Kind::Pressed => 0.0,
        }
    }

    /// The stretch's parts, each given to `each` with its ends and how the folds stand there: cut where the swing, the rest and their sum cross nothing.
    #[inline(always)]
    fn parts(&self, mut each: impl FnMut(f64, f64, Kind)) {
        let [a, b, c] = [self.swing, self.rest, self.apart()].map(|[a, b]| if a * b < 0.0 { a / (a - b) } else { 1.0 });
        let mut from = 0.0;
        for to in [a.min(b).min(c), a.min(b).max(a.max(b).min(c)), a.max(b).max(c), 1.0] {
            if to > from {
                let t = HALF * (from + to);
                each(from, to, kind(along(self.swing, t), along(self.rest, t)));
                from = to;
            }
        }
    }

    /// The stretch as the plate has it, its depth the share of the way up.
    fn slit(&self, cord: f64, chink: f64) -> Slit {
        Slit { cord, chink, rear_slope: 0., lines: [self.swing, self.rest, self.apart()].map(|[a, b]| Line { at: a, slope: b - a }) }
    }
}

/// One law's losses along a stretch: their sum, and that with what the walls displace from the entrance to there by the speed of each of the stretch's two heights.
#[derive(Clone, Copy, Default)]
struct Law {
    own: f64,
    with: [f64; PAIR],
}

impl Law {
    /// A sub-piece's points added, the law's value at each by its weight, `to_there` what is displaced to each. -> each value with that once.
    #[inline(always)]
    fn add(&mut self, law: &Points, to_there: &[Points; PAIR]) -> [Points; PAIR] {
        let once: [Points; PAIR] = std::array::from_fn(|m| each(|k| law[k] * to_there[m][k]));
        self.own += sum(law);
        self.with = [self.with[0] + sum(&once[0]), self.with[1] + sum(&once[1])];
        once
    }

    /// The stretch's sums joined to its section's, with what the heights under its own two have displaced.
    #[inline(always)]
    fn join(&self, j: usize, displaced: &[f64; HEIGHTS], own: &mut f64, with: &mut [f64; HEIGHTS]) {
        *own += self.own;
        for m in 0..j {
            with[m] += self.own * displaced[m];
        }
        (with[j], with[j + 1]) = (with[j] + self.with[0], with[j + 1] + self.with[1]);
    }
}

impl Face {
    /// Whether the face is read here: for a step a sample long, and no opening of it ever held to the engine's least.
    #[inline(always)]
    pub(super) fn quickly(&self) -> bool {
        !self.finely && self.chink >= MIN_AREA_CM2 && self.rear_slope == 0.
    }

    #[inline(always)]
    fn run(&self, j: usize, x: &[f64; HEIGHTS]) -> Run {
        Run { swing: [x[j] + self.behind[j], x[j + 1] + self.behind[j + 1]], rest: [self.rest[j], self.rest[j + 1]], long: self.heights[j + 1] - self.heights[j] }
    }

    /// `stood_by` by the rule of fewer points, one sub-piece to a triangle open behind.
    #[inline(never)]
    pub(super) fn stood_quickly(&self, x: &[f64; HEIGHTS]) -> Stood {
        let (rule, cord, chink) = (coarse(), self.cord, self.chink);
        let mut out = Stood { rear_at_least: chink, least_open: [cord; PAIR], least: f64::INFINITY, ..Stood::default() };
        for j in 0..STRETCHES {
            let (run, i) = (self.run(j, x), section(j));
            run.parts(|from, to, kind| {
                let span = (to - from) * run.long;
                let areas = [run.area(cord, kind, from), run.area(cord, kind, to)];
                let openings = areas.map(|area| area + chink);
                out.least = out.least.min(openings[0]).min(openings[1]);
                if j == 0 && from == 0.0 {
                    out.ends[0] = openings[0];
                }
                out.ends[1] = openings[1];
                match kind {
                    Kind::Open | Kind::Parallel => {
                        out.volume[i] += span * (HALF * (areas[0] + areas[1]) + chink);
                        out.inertance[i] += span * mean_inverse(openings[0], openings[1]);
                    }
                    Kind::Shut | Kind::Pressed => {
                        out.volume[i] += span * chink;
                        out.inertance[i] += span / chink;
                        out.closed[i] += span * cord;
                        out.least_open[i] = 0.0;
                        out.contact += self.pressed * cord * span * squarely(from, to, |t| run.at(cord, kind, t).pass);
                    }
                    Kind::Partial => {
                        let (half, centre) = (HALF * (to - from), HALF * (from + to));
                        let t = each(|k| centre + half * rule.nodes[k]);
                        let (s, r) = (each(|k| along(run.swing, t[k])), each(|k| along(run.rest, t[k])));
                        let open = each(|k| open_share(s[k] + r[k], r[k]));
                        let opening = each(|k| cord * (s[k] + r[k]).max(0.0) * open[k] + chink);
                        let weight = each(|k| half * run.long * rule.weights[k]);
                        let shut = each(|k| weight[k] * cord * (1.0 - open[k]));
                        out.volume[i] += sum(&each(|k| weight[k] * opening[k]));
                        out.inertance[i] += sum(&each(|k| weight[k] / opening[k]));
                        out.closed[i] += sum(&shut);
                        out.contact += self.pressed * A_SIXTH * sum(&each(|k| shut[k] * s[k] * s[k]));
                        for t in [from, to] {
                            out.least_open[i] = out.least_open[i].min(cord * open_share(along(run.apart(), t), along(run.rest, t)));
                        }
                    }
                }
            });
        }
        out
    }

    /// The face's parts for the losses: `Run::parts`, cut also where a triangle open behind turns and where 2.4's viscous law does, at the opening `crossover`.
    fn parted(&self, runs: &[Run; STRETCHES], crossover: f64) -> Parts {
        let mut parts = Parts { at: [Part { run: 0, from: 0.0, to: 0.0, kind: Kind::Shut, openings: [self.chink; PAIR] }; MOST_PARTS], n: 0 };
        for (j, run) in runs.iter().enumerate() {
            run.parts(|from, to, kind| {
                let opening = |t: f64| run.area(self.cord, kind, t) + self.chink;
                let mut add = |from: f64, to: f64| {
                    parts.at[parts.n] = Part { run: j, from, to, kind, openings: [opening(from), opening(to)] };
                    parts.n += 1;
                };
                let [[u, widens], [r, rests]] = [run.apart(), run.rest].map(|[a, b]| [a, b - a]);
                let turn = if kind == Kind::Partial { Line { at: BOTH_FOLDS * widens * r - u * rests, slope: widens * rests }.root(from, to) } else { None };
                let most = [Some(from), turn, Some(to)].into_iter().flatten().map(opening).fold(0.0, f64::max);
                if turn.is_none() && most <= crossover {
                    return add(from, to);
                }
                let mut cuts = Cuts::between(from, to);
                cuts.add(turn);
                run.slit(self.cord, self.chink).reaching(kind, crossover - self.chink, from, to).into_iter().for_each(|t| cuts.add(t));
                cuts.each(add);
            });
        }
        parts
    }

    /// `laid_by` by the rule of fewer points, two sub-pieces to a part whose opening changes along it.
    /*
        (the first widening to the plate's target in each direction, as in `Face::laid_by`)

        (a part held shut lets nothing more be displaced along it: its law's sum its value times its length)

        (the sub-pieces' lengths geometric in the opening, or, a triangle open behind, in what stands apart with the
        half-width at which its opening is the chink's, as `Slit::grading` has them)

        (what the walls displace to a point: by its closed form where they are apart along their whole length, else by the
        rule's integral matrix) */
    #[inline(never)]
    pub(super) fn laid_quickly(&self, x: &[f64; HEIGHTS], wave: f64, speed: &[f64; HEIGHTS], crossover: f64) -> (Slopes, Losses) {
        let (rule, cord, chink) = (coarse(), self.cord, self.chink);
        let runs: [Run; STRETCHES] = std::array::from_fn(|j| self.run(j, x));
        let mut parts = self.parted(&runs, crossover);
        let ends = [parts.at[0].openings[0], parts.at[parts.n - 1].openings[1]];
        let height = |part: &Part, t: f64| self.heights[part.run] + t * runs[part.run].long;
        let reached = |part: &Part, target: f64| runs[part.run].slit(cord, chink).reaching(part.kind, target - chink, part.from, part.to).into_iter().flatten();
        let mut separates = [self.heights[HEIGHTS - 1], 0.0];
        let (mut over_up, mut under_down) = (parts.n, 0);
        if let Some((i, target)) = first_expansion((0..parts.n).map(|i| (i, parts.at[i].openings))) {
            let part = parts.at[i];
            let t = reached(&part, target).fold(part.to, f64::min);
            (separates[0], over_up) = (height(&part, t), i + 1);
            if t < part.to {
                parts.cut(i, t, target);
            }
        }
        if let Some((i, target)) = first_expansion((0..parts.n).rev().map(|i| {
            let [a, b] = parts.at[i].openings;
            (i, [b, a])
        })) {
            let part = parts.at[i];
            let t = reached(&part, target).fold(part.from, f64::max);
            (separates[1], under_down) = (height(&part, t), i);
            if t > part.from {
                parts.cut(i, t, target);
                if i < over_up {
                    over_up += 1;
                }
                under_down += 1;
            }
        }

        let (mut slopes, mut sums, mut displaced) = (Slopes::default(), [Sums::default(); PAIR], [[0.0; HEIGHTS]; PAIR]);
        let mut next = 0;
        for (j, run) in runs.iter().enumerate() {
            let i = section(j);
            let mut to_here = [displaced[i][j], displaced[i][j + 1]];
            let (mut viscous, mut jet_up, mut jet_down, mut both) = (Law::default(), Law::default(), Law::default(), [0.0; TRIPLE]);
            let first = next;
            while next < parts.n && parts.at[next].run == j {
                next += 1;
            }
            for (n, part) in parts.at[first..next].iter().enumerate() {
                let (Part { from, to, kind, openings, .. }, n) = (*part, first + n);
                if matches!(kind, Kind::Shut | Kind::Pressed) {
                    let span = (to - from) * run.long;
                    let own = span * viscous_per_length(chink);
                    let once = to_here.map(|d| own * d);
                    viscous.own += own;
                    viscous.with = [viscous.with[0] + once[0], viscous.with[1] + once[1]];
                    both = [both[0] + once[0] * to_here[0], both[1] + once[0] * to_here[1], both[2] + once[1] * to_here[1]];
                    let levers = |t: f64| [1.0 - t, t];
                    for m in 0..PAIR {
                        slopes.contact[j + m] += self.pressed * cord * span * squarely(from, to, |t| run.at(cord, kind, t).presses * levers(t)[m]);
                        for q in 0..=m {
                            slopes.closed[pair(j + m, j + q)] += cord * span * squarely(from, to, |t| levers(t)[m] * levers(t)[q]);
                        }
                    }
                    continue;
                }
                let partial = kind == Kind::Partial;
                let measure = if partial {
                    let held = (along(run.rest, HALF * (from + to)) * chink / cord).sqrt();
                    [from, to].map(|t| (along(run.apart(), t).max(0.0) + held).sqrt())
                } else {
                    openings.map(f64::sqrt)
                };
                let middle = from + (to - from) * measure[0] / (measure[0] + measure[1]);
                let widens = measure[0].max(measure[1]) > WEDGE_COARSE_WIDENS * measure[0].min(measure[1]);
                for [from, to] in if widens { [[from, middle], [middle, to]] } else { [[from, to], [to, to]] } {
                    if to <= from {
                        continue;
                    }
                    let (half, centre) = (HALF * (to - from), HALF * (from + to));
                    let t = each(|k| centre + half * rule.nodes[k]);
                    let weight = each(|k| half * run.long * rule.weights[k]);
                    let levers = [each(|k| 1.0 - t[k]), t];
                    let (area, rising, grows, to_there): (Points, Points, [Points; PAIR], [Points; PAIR]);
                    if partial {
                        let (s, r) = (each(|k| along(run.swing, t[k])), each(|k| along(run.rest, t[k])));
                        let u = each(|k| (s[k] + r[k]).max(0.0));
                        let open = each(|k| open_share(u[k], r[k]));
                        let [widens, rests] = [run.apart(), run.rest].map(|[a, b]| (b - a) / run.long);
                        area = each(|k| cord * u[k] * open[k]);
                        rising = each(|k| cord * open[k] * (BOTH_FOLDS * widens - open[k] * rests));
                        grows = std::array::from_fn(|m| each(|k| BOTH_FOLDS * cord * open[k] * levers[m][k]));
                        to_there = std::array::from_fn(|m| each(|k| to_here[m] + half * run.long * sum(&each(|q| rule.within[k][q] * grows[m][q]))));
                        let shut = each(|k| weight[k] * cord * (1.0 - open[k]));
                        for m in 0..PAIR {
                            slopes.contact[j + m] += self.pressed * HALF * sum(&each(|k| shut[k] * s[k] * levers[m][k]));
                            for q in 0..=m {
                                slopes.closed[pair(j + m, j + q)] += sum(&each(|k| shut[k] * levers[m][k] * levers[q][k]));
                            }
                        }
                    } else {
                        let swings = BOTH_FOLDS * cord;
                        let line = run.straight(cord, kind);
                        area = each(|k| along(line, t[k]));
                        rising = [(line[1] - line[0]) / run.long; WEDGE_COARSE_POINTS];
                        grows = std::array::from_fn(|m| each(|k| swings * levers[m][k]));
                        let reach = each(|k| swings * run.long * (t[k] - from));
                        let mean = each(|k| HALF * (t[k] + from));
                        to_there = [each(|k| to_here[0] + reach[k] * (1.0 - mean[k])), each(|k| to_here[1] + reach[k] * mean[k])];
                    }
                    let opening = each(|k| area[k] + chink);
                    let over = each(|k| 1.0 / opening[k]);
                    let squared = each(|k| over[k] * over[k]);
                    sums[i].open += sum(&each(|k| weight[k] * area[k]));
                    let law = viscous_side_by_side(&opening);
                    let once = viscous.add(&each(|k| weight[k] * law[k]), &to_there);
                    both[0] += sum(&each(|k| once[0][k] * to_there[0][k]));
                    both[1] += sum(&each(|k| once[0][k] * to_there[1][k]));
                    both[2] += sum(&each(|k| once[1][k] * to_there[1][k]));
                    let jet = |way: f64| each(|k| weight[k] * AMBIENT_DENSITY_CGS * (way * rising[k]).max(0.0) * squared[k] * over[k]);
                    if n >= over_up {
                        jet_up.add(&jet(1.0), &to_there);
                    }
                    if n < under_down {
                        jet_down.add(&jet(-1.0), &to_there);
                    }
                    for m in 0..PAIR {
                        let displaces = each(|k| weight[k] * grows[m][k]);
                        slopes.inertance[j + m] -= sum(&each(|k| displaces[k] * squared[k]));
                        to_here[m] += sum(&displaces);
                    }
                }
            }
            let (before, sums) = (displaced[i], &mut sums[i]);
            viscous.join(j, &before, &mut sums.viscous, &mut sums.viscous_d);
            jet_up.join(j, &before, &mut sums.up, &mut sums.up_d);
            jet_down.join(j, &before, &mut sums.down, &mut sums.down_d);
            for m in 0..j {
                for q in 0..=m {
                    sums.viscous_dd[pair(m, q)] += viscous.own * before[m] * before[q];
                }
                sums.viscous_dd[pair(j, m)] += viscous.with[0] * before[m];
                sums.viscous_dd[pair(j + 1, m)] += viscous.with[1] * before[m];
            }
            for (at, own) in [(pair(j, j), both[0]), (pair(j + 1, j), both[1]), (pair(j + 1, j + 1), both[2])] {
                sums.viscous_dd[at] += own;
            }
            (displaced[i][j], displaced[i][j + 1]) = (to_here[0], to_here[1]);
        }
        self.gathered(slopes, &sums, &displaced, ends, separates, wave, speed)
    }
}
