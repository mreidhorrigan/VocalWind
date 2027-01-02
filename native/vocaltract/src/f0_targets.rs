/*
    The reader's F0 tier as targets fitted to its contour (15 November 2026, fit targets to the read
    contour; the languages session, whose reader it is, agreeing). The reader's contour -- eSpeak NG's vowels' measured
    F0 with lines between, over the document's pitches (ssml.rs) -- is the pitch as heard. Given to the engine as its
    targets, it was approached at the F0 time constant: delayed some five of them and narrowed wherever it moved faster
    (research/RESEARCH_BACKLOG.md, "A read contour smoothed twice"). Here each of its pieces, point to point, is one target
    (a value and a slope, at the tier's own time constant), and the targets are those that make the engine's own approach
    pass nearest the contour where the engine samples its curves, every 2.5 ms: v24::gestural param_curve, the fifth-order
    critically damped system as 2.4 plays it (2.3's the same at one time constant), while the utterance is spoken: the
    rules' pause after its phones, where a contour falls back to the document's pitch outside a <prosody>, and the tail
    the engine plays the last target on through keep the contour's own lines. The curve is linear in the targets,
    each column of the system the engine's own curve for one target's value or slope (`shares`), so the targets are linear least
    squares: once an utterance, no search. A target has to do with those alone that begin before its share is gone, so that a
    text takes as many times longer than a phrase as it is longer. They are the least squares within bounds: each target's slope within the
    tier's range (2.4's 200 st/s, 2.3's 80) and its line, where the engine reads it (`reads`), within the pitches the
    voice has (`range`) -- the reader asks no pitch its voice has not, in its tail either (`run_on`) -- found, where the
    least with no bound lies beyond one, by the active set method (`least_within`). A target the samples hardly decide
    (a piece within a sample of the next) keeps nearly its contour's own line: the squares weigh it a millionth, by
    what it moves the curve, toward that line. */
use crate::gestural::{f0_st, Gesture, GestureSequence, Target};
use crate::cholesky::{cholesky_solve, Banded};
use crate::v24::gestural::{param_curve, shares, APPROACH_ORDER, CURVE_SAMPLING_RATE, SLOPE, VALUE};

/// How strongly each target is drawn to its contour's own line, as a share of what it moves the curve.
const TOWARD_CONTOUR: f64 = 1e-6;

/// A piece's targets among the unknowns: its value, then its slope.
const PER_PIECE: usize = 2;

/// How far beyond a bound a solved line may lie and count as at it (st; st/s): the squares' rounding.
const AT_A_BOUND: f64 = 1e-9;

/// How far under none a held bound's pull may lie, as a share of the greatest, and count as none: their rounding.
const NO_PULL: f64 = 1e-12;

/**
    The most bounds taken up or let go for each target fitted, and as many again: a stop for a rounding's circle, many
    times what the method takes. The lines lie within the bounds at every one. */
const BOUND_MOVES: usize = 8;

/// How many pieces are brought to their least at a time (`least_of_all`): each but the first and the last half of them twice a round.
const TOGETHER: usize = 16;

/// How little a round may move any target for it to be the last: a hundredth of a cent, and as much a second. Each moves them some hundred times less than the one before.
const SETTLED: f64 = 1e-4;

/// A piece's value and slope among `x`, the pieces' targets in their order.
fn line_of(x: &[f64], piece: usize) -> (f64, f64) {
    (x[PER_PIECE * piece], x[PER_PIECE * piece + 1])
}

/// A piece's value and slope laid among them.
fn lay(x: &mut [f64], piece: usize, line: (f64, f64)) {
    (x[PER_PIECE * piece], x[PER_PIECE * piece + 1]) = line;
}

/// The samples a tier's curve is played at over its length: every 2.5 ms from its start through its end.
pub fn samples(tier: &[Gesture]) -> usize {
    let length: f64 = tier.iter().map(|g| g.duration_s).sum();
    (length * CURVE_SAMPLING_RATE as f64) as usize + 1
}

/// A tier's gestures as the engine's targets.
fn targets(tier: &[Gesture]) -> Vec<Target> {
    tier.iter().map(|g| Target { duration: g.duration_s, value: g.d_val, slope: g.slope, tau_s: g.tau_s, ..Target::default() }).collect()
}

/// The engine's curve for a tier (st) at its first `n` samples.
pub fn approach(tier: &[Gesture], n: usize) -> Vec<f64> {
    let mut curve = vec![0.0; n];
    if tier.is_empty() || n == 0 {
        return curve;
    }
    param_curve(&mut targets(tier), &mut curve, n - 1);
    curve
}

/// What a target's value or slope of 1 moves of the samples weighed: from which of them on, and by how much each, until it is gone to a number's rounding.
#[derive(Default)]
struct Column {
    first: usize,
    moves: Vec<f64>,
}

impl Column {
    /// Its samples times another's, added up.
    fn by(&self, other: &Column) -> f64 {
        let from = self.first.max(other.first);
        let after = |c: &Column| c.moves.len().min(from - c.first);
        self.moves[after(self)..].iter().zip(&other.moves[after(other)..]).map(|(x, y)| x * y).sum()
    }
}

/**
    The contour a tier of lines draws (each piece from its value at its start, at its slope) at its first `n` samples,
    each sample on the piece the engine's walk gives it (one on a cut the earlier piece's), the last piece's line
    continued beyond it. */
pub fn contour(tier: &[Gesture], n: usize) -> Vec<f64> {
    let mut out = Vec::with_capacity(n);
    if tier.is_empty() {
        return vec![0.0; n];
    }
    let (mut k, mut start) = (0, 0.0);
    for i in 0..n {
        let t = i as f64 / CURVE_SAMPLING_RATE as f64;
        while k + 1 < tier.len() && t > start + tier[k].duration_s {
            start += tier[k].duration_s;
            k += 1;
        }
        out.push(tier[k].d_val + (t - start) * tier[k].slope);
    }
    out
}

/**
    What of a piece's line a bound is on: the line where the engine first reads it, the line where it last does, or
    its slope. */
#[derive(Clone, Copy, Debug, PartialEq)]
enum Measure {
    First,
    Last,
    Slope,
}

/// Every measure of a line.
const MEASURES: &[Measure] = &[Measure::First, Measure::Last, Measure::Slope];

/**
    One bound of a fitted piece's line: of which piece (among those fitted), on which of its measures, and whether
    from above. */
#[derive(Clone, Copy, Debug, PartialEq)]
struct Bound {
    piece: usize,
    measure: Measure,
    upper: bool,
}

/**
    The bounds of the fitted pieces' lines: where the engine reads each (`reads`), and the values and the slopes they
    are held within. */
#[derive(Clone)]
struct Bounds {
    reads: Vec<(f64, f64)>,
    values: (f64, f64),
    slopes: (f64, f64),
}

impl Bounds {
    /// A measure's weights on its piece's value and slope.
    fn weights(&self, piece: usize, measure: Measure) -> (f64, f64) {
        match measure {
            Measure::First => (1.0, self.reads[piece].0),
            Measure::Last => (1.0, self.reads[piece].1),
            Measure::Slope => (0.0, 1.0),
        }
    }

    /// A bound's level.
    fn level(&self, b: Bound) -> f64 {
        let range = if b.measure == Measure::Slope { self.slopes } else { self.values };
        if b.upper {
            range.1
        } else {
            range.0
        }
    }

    /// A bound as what its line is to be no less than: its weights and its level, turned over for one from above.
    fn least(&self, b: Bound) -> ((f64, f64), f64) {
        let ((value, slope), level) = (self.weights(b.piece, b.measure), self.level(b));
        if b.upper {
            ((-value, -slope), -level)
        } else {
            ((value, slope), level)
        }
    }

    /// How far within a bound a line (its value, its slope) lies; under none, beyond it.
    fn room(&self, b: Bound, line: (f64, f64)) -> f64 {
        let ((value, slope), level) = self.least(b);
        value * line.0 + slope * line.1 - level
    }

    /// Whether every piece's line lies within every bound, to the squares' rounding.
    fn hold(&self, lines: &[f64]) -> bool {
        (0..self.reads.len()).all(|piece| MEASURES.iter().all(|&measure| [false, true].iter().all(|&upper| self.room(Bound { piece, measure, upper }, line_of(lines, piece)) >= -AT_A_BOUND)))
    }

    /**
        A line laid exactly on the bounds held of its piece (none, one or two of `held`): on one, its slope kept and
        its value the bound's (its value kept, where the bound is its slope's); on two, where they meet. */
    fn laid_on(&self, piece: usize, held: &[Bound], line: (f64, f64)) -> (f64, f64) {
        let on: Vec<Bound> = held.iter().copied().filter(|b| b.piece == piece).collect();
        let read = |b: Bound| self.weights(piece, b.measure).1;
        match on[..] {
            [b] if b.measure == Measure::Slope => (line.0, self.level(b)),
            [b] => (self.level(b) - read(b) * line.1, line.1),
            [a, b] => {
                let (a, b) = if a.measure == Measure::Slope { (b, a) } else { (a, b) };
                let slope = if b.measure == Measure::Slope { self.level(b) } else { (self.level(b) - self.level(a)) / (read(b) - read(a)) };
                (self.level(a) - read(a) * slope, slope)
            }
            _ => line,
        }
    }
}

/**
    The least squares within bounds, by the active set method (J. Nocedal & S. J. Wright, Numerical Optimization, 2nd
    ed., Springer 2006, algorithm 16.3, doi:10.1007/978-0-387-40065-5): from `start`, every piece's line within every
    bound, toward the least on the bounds held -- none at first -- as far as the first bound met on the way, which is
    held from there; at the least on those held, the bound whose pull is the wrong way -- it holds the squares up -- is
    let go; where none is, that is the least within the bounds. `free` is the least with no bound and `squares` their
    matrix's factor: the least on the bounds held is the free one moved by each held bound's pull, so much that it
    lies on them. */
/*
    (each held bound's way of moving every target, kept beside it: what the squares' matrix takes to its weights)

    (the pulls: what brings the free least onto every held bound at once)

    (the way there: as far as the first bound met) */
fn least_within(bounds: &Bounds, free: &[f64], squares: &Banded, start: Vec<f64>) -> Vec<f64> {
    let (k, pieces) = (free.len(), bounds.reads.len());
    let way = |b: Bound| {
        let mut on = vec![0.0; k];
        lay(&mut on, b.piece, bounds.least(b).0);
        squares.solved(&on)
    };
    let mut x = start;
    let (mut held, mut ways): (Vec<Bound>, Vec<Vec<f64>>) = Default::default();
    for _ in 0..BOUND_MOVES * (k + 1) {
        let q = held.len();
        let mut among = vec![0.0; q * q];
        let mut short = vec![0.0; q];
        for (c, &b) in held.iter().enumerate() {
            let ((value, slope), level) = bounds.least(b);
            for d in 0..q {
                let moved = line_of(&ways[d], b.piece);
                among[c * q + d] = value * moved.0 + slope * moved.1;
            }
            let stands = line_of(free, b.piece);
            short[c] = level - (value * stands.0 + slope * stands.1);
        }
        let Some(pulls) = (if q == 0 { Some(Vec::new()) } else { cholesky_solve(&mut among, &short, q) }) else { break };
        let mut least = free.to_vec();
        for (way, pull) in ways.iter().zip(&pulls) {
            for j in 0..k {
                least[j] += pull * way[j];
            }
        }
        for piece in 0..pieces {
            let laid = bounds.laid_on(piece, &held, line_of(&least, piece));
            lay(&mut least, piece, laid);
        }
        let (mut step, mut met) = (1.0, None);
        for piece in 0..pieces {
            for &measure in MEASURES {
                for upper in [false, true] {
                    let b = Bound { piece, measure, upper };
                    if held.contains(&b) {
                        continue;
                    }
                    let (now, there) = (bounds.room(b, line_of(&x, piece)).max(0.0), bounds.room(b, line_of(&least, piece)));
                    if there < -AT_A_BOUND && now / (now - there) < step {
                        (step, met) = (now / (now - there), Some(b));
                    }
                }
            }
        }
        match met {
            Some(b) => {
                for j in 0..k {
                    x[j] += step * (least[j] - x[j]);
                }
                held.push(b);
                ways.push(way(b));
                for piece in 0..pieces {
                    let laid = bounds.laid_on(piece, &held, line_of(&x, piece));
                    lay(&mut x, piece, laid);
                }
            }
            None => {
                x = least;
                let greatest = pulls.iter().fold(0.0f64, |m, pull| m.max(pull.abs()));
                let wrong = (0..q).filter(|&c| pulls[c] < -NO_PULL * greatest).min_by(|&c, &d| pulls[c].total_cmp(&pulls[d]));
                match wrong {
                    Some(c) => {
                        held.remove(c);
                        ways.remove(c);
                    }
                    None => return x,
                }
            }
        }
    }
    x
}

/**
    The least squares within bounds of however long a tier, of `product` the squares' matrix's places, none further than `reach`
    from its diagonal, and `right` its right side: so many pieces after another brought to their own least with the others
    left where they stand (`least_within`), and round again until no target moves. The squares are convex and every bound is
    on one piece alone, so that what no pieces together would better is the least of all. */
fn least_of_all(bounds: &Bounds, product: &impl Fn(usize, usize) -> f64, reach: usize, right: &[f64], start: Vec<f64>) -> Vec<f64> {
    let (k, pieces) = (right.len(), bounds.reads.len());
    let mut x = start;
    let together: Vec<(std::ops::Range<usize>, Bounds, Banded)> = (0..pieces)
        .step_by(TOGETHER / PER_PIECE)
        .map(|first| {
            let bounds = Bounds { reads: bounds.reads[first..pieces.min(first + TOGETHER)].to_vec(), ..*bounds };
            let (begin, n) = (PER_PIECE * first, PER_PIECE * bounds.reads.len());
            let squares = Banded::factored(n, reach.min(n - 1), |p, q| product(begin + p, begin + q)).expect("what is positive definite is so in part");
            (begin..begin + n, bounds, squares)
        })
        .collect();
    for _ in 0..BOUND_MOVES * (pieces + 1) {
        let mut moved = 0.0f64;
        for (own, bounds, squares) in &together {
            let others = |p: usize| (p.saturating_sub(reach)..k.min(p + reach + 1)).filter(|q| !own.contains(q)).map(|q| product(p, q) * x[q]).sum::<f64>();
            let free = squares.solved(&own.clone().map(|p| right[p] - others(p)).collect::<Vec<f64>>());
            let least = if bounds.hold(&free) { free } else { least_within(bounds, &free, squares, x[own.clone()].to_vec()) };
            moved = x[own.clone()].iter().zip(&least).map(|(was, is)| (is - was).abs()).fold(moved, f64::max);
            x[own.clone()].copy_from_slice(&least);
        }
        if moved < SETTLED {
            break;
        }
    }
    x
}

/**
    The values a reader may ask of a voice (st): its F0 tier's range, which a score's gestures are held to, within the
    pitches the voice has (`pitches`, Hz: its glottis's pitch control's least and most). */
pub fn range(tier: &GestureSequence, pitches: (f64, f64)) -> Result<(f64, f64), String> {
    let values = (tier.min_value.max(f0_st(pitches.0)), tier.max_value.min(f0_st(pitches.1)));
    if values.0 > values.1 {
        return Err(format!("the voice's pitches, {} to {} Hz, lie outside its F0 tier's range, {} to {} st", pitches.0, pitches.1, tier.min_value, tier.max_value));
    }
    Ok(values)
}

/**
    How far on from its start (s) the engine reads each piece's line, as it enters the piece and as it leaves it. The
    engine's approach comes to a line itself, not to behind it: it is the line read ahead by the approach's order of
    time constants -- five of them -- and passed through as many lags of one time constant each, and a lag's output is
    a mean of what came into it. So a curve lies within a range where every line, read so, does, and where it starts:
    it starts on its first piece's line, at that line's own start. */
fn reads(lines: &[Gesture]) -> Vec<(f64, f64)> {
    let ahead = |g: &Gesture| APPROACH_ORDER as f64 * g.tau_s;
    lines.iter().enumerate().map(|(i, g)| (if i == 0 { 0.0 } else { ahead(g) }, g.duration_s + ahead(g))).collect()
}

/**
    A line from `value` at `slope` brought within `values` where it is read (`read`, s on from its start, first and
    last): there each to the nearest of them, the line between; one within them already is itself. */
fn within(value: f64, slope: f64, read: (f64, f64), values: (f64, f64)) -> (f64, f64) {
    let (first, last) = (value + slope * read.0, value + slope * read.1);
    let inside = |x: f64| x >= values.0 && x <= values.1;
    if inside(first) && inside(last) {
        return (value, slope);
    }
    let (first, last) = (first.clamp(values.0, values.1), last.clamp(values.0, values.1));
    let slope = (last - first) / (read.1 - read.0);
    (first - slope * read.0, slope)
}

/**
    A tier played on to `until` (s from its start) -- the engine plays a tier's last target on, at its slope, wherever
    its score outlasts it: a reading's tail -- kept within `values`: where its last line, read as the engine reads it
    (`reads`), would leave them before then, the tier is given that line to where it meets their edge and the edge from
    there, a target of its own, so that the pitch asked comes to the edge and rests; a line that stays within them is
    left as it is. */
// (how long past its end the line read meets the edge: never, where it is level or the edge is none)
pub fn run_on(tier: &mut Vec<Gesture>, until: f64, values: (f64, f64)) {
    let length: f64 = tier.iter().map(|g| g.duration_s).sum();
    let Some(last) = tier.last_mut() else { return };
    let read = last.d_val + last.slope * (last.duration_s + APPROACH_ORDER as f64 * last.tau_s);
    let edge = if last.slope < 0.0 { values.0 } else { values.1 };
    let meets = if last.slope == 0.0 { f64::INFINITY } else { ((edge - read) / last.slope).max(0.0) };
    if !(length + meets < until) {
        return;
    }
    last.duration_s += meets;
    let rests = Gesture { duration_s: until - length - meets, d_val: edge, slope: 0.0, ..last.clone() };
    tier.push(rests);
}

/**
    The tier whose approach passes nearest the contour `lines` draws where it is `heard` (s from the tier's start: its
    first phone's start to its last's end): the same pieces, lengths and time constants, each piece's value and slope
    fitted, its slope within `slopes` (the tier's range, st/s) and its line, read as the engine reads it (`reads`),
    within `values` (st: the tier's range within the pitches the voice has, `range`): the least squares within those
    bounds (`least_within`), and where the least with no bound lies within them, that. A piece wholly after the heard
    -- the rules' pause, and the engine plays the last target on through the score's tail -- moves none of its samples
    and keeps its contour's line, as the reader's lines did, brought within the values; one before it is fitted for
    what it leaves the first phone.

    The values bound the targets and so the curve, at the curve's own pace (a tier of one time constant, as the
    reader's is) -- where a curve held to a range itself stops dead at its edge. Until 6 December 2026 only the slopes
    were held, each at its range and the rest solved again: a piece the samples hardly decide went where the squares
    sent it (in one read utterance to 15.65 Hz, to 2,865.64 Hz and to -792.771 st), and the pitch asked dived to the
    glottis's own floor of 40 Hz, which held it there at once: the folds' length, laid by the pitch, stopped in a step,
    a click (research/VOCALWIND_DEEPER_MODELS.md, *The reader asks no pitch its voice has not*). */
/*
    (The samples weighed: those within the heard.)

    Each target's value's and slope's column: the engine's curve with that one 1 and the rest 0.

    (A piece that moves no sample keeps its contour's line, brought within the values; the rest are fitted.)

    The squares: the columns' products, each target drawn toward its contour's line by what it moves, no two that share
    no sample; and their least with no bound.

    Within the bounds as it is, that is the fit; else the least within them, from itself brought within them. */
pub fn fitted(lines: &[Gesture], slopes: (f64, f64), values: (f64, f64), heard: (f64, f64)) -> Vec<Gesture> {
    let n = samples(lines);
    let rate = CURVE_SAMPLING_RATE as f64;
    let last = (heard.1 * rate).floor();
    let to = if last >= (n - 1) as f64 { n } else if last < 0.0 { 0 } else { last as usize + 1 };
    let from = ((heard.0 * rate).ceil().max(0.0) as usize).min(to);
    let times: Vec<f64> = (from..to).map(|i| i as f64 / rate).collect();
    let (wanted, targets, reads) = (contour(lines, n), targets(lines), reads(lines));
    let column = |piece: usize, unit: (f64, f64)| {
        let mut c = Column::default();
        shares(&targets, 0.0, (piece, unit), &times, f64::EPSILON, &mut |i, moves| {
            if c.moves.is_empty() {
                c.first = i;
            }
            c.moves.push(moves);
        });
        c
    };
    let (fitted, columns): (Vec<usize>, Vec<[Column; PER_PIECE]>) = (0..lines.len()).map(|i| (i, [VALUE, SLOPE].map(|unit| column(i, unit)))).filter(|(_, own)| own.iter().all(|c| c.by(c) != 0.0)).unzip();
    let columns: Vec<Column> = columns.into_iter().flatten().collect();
    let mut out = lines.to_vec();
    for (g, &read) in out.iter_mut().zip(&reads) {
        (g.d_val, g.slope) = within(g.d_val, g.slope, read, values);
    }
    let k = columns.len();
    if k == 0 {
        return out;
    }
    let own: Vec<f64> = fitted.iter().flat_map(|&i| [lines[i].d_val, lines[i].slope]).collect();
    let toward: Vec<f64> = columns.iter().map(|c| TOWARD_CONTOUR * c.by(c)).collect();
    let right: Vec<f64> = (0..k).map(|p| columns[p].moves.iter().zip(&wanted[from + columns[p].first..]).map(|(x, z)| x * z).sum::<f64>() + toward[p] * own[p]).collect();
    let reach = (0..k).map(|p| columns.partition_point(|c| c.first < columns[p].first + columns[p].moves.len()).saturating_sub(p + 1)).max().unwrap_or(0);
    let rows: Vec<Vec<f64>> = (0..k).map(|p| (p.saturating_sub(reach)..=p).map(|q| columns[p].by(&columns[q]) + if p == q { toward[p] } else { 0.0 }).collect()).collect();
    let product = |p: usize, q: usize| rows[p.max(q)][rows[p.max(q)].len() - 1 - p.abs_diff(q)];
    let free = Banded::factored(k, reach, product).expect("the targets' normal equations, drawn toward the contour, are positive definite").solved(&right);
    let bounds = Bounds { reads: fitted.iter().map(|&i| reads[i]).collect(), values, slopes };
    let brought = |x: &[f64], piece: usize| {
        let (value, slope) = line_of(x, piece);
        within(value, slope.clamp(slopes.0, slopes.1), bounds.reads[piece], values)
    };
    let least = if bounds.hold(&free) { free } else { least_of_all(&bounds, &product, reach, &right, (0..fitted.len()).flat_map(|piece| <[f64; PER_PIECE]>::from(brought(&free, piece))).collect()) };
    for (piece, &i) in fitted.iter().enumerate() {
        (out[i].d_val, out[i].slope) = brought(&least, piece);
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    const TAU: f64 = 0.0196;
    const SLOPES: (f64, f64) = (-200.0, 200.0);
    /// (Heard throughout.)
    const ALL: (f64, f64) = (0.0, f64::INFINITY);
    /// (Any value asked: a voice of every pitch.)
    const ANY: (f64, f64) = (f64::NEG_INFINITY, f64::INFINITY);

    /// A tier of lines through (time s, st) points, at the measured time constant.
    fn lines(points: &[(f64, f64)]) -> Vec<Gesture> {
        points.windows(2).map(|w| Gesture { duration_s: w[1].0 - w[0].0, d_val: w[0].1, slope: (w[1].1 - w[0].1) / (w[1].0 - w[0].0), s_val: String::new(), tau_s: TAU, neutral: false }).collect()
    }

    fn rms(a: &[f64], b: &[f64]) -> f64 {
        (a.iter().zip(b).map(|(x, y)| (x - y) * (x - y)).sum::<f64>() / a.len() as f64).sqrt()
    }

    /// The sample at the curve's highest, in seconds, and its value.
    fn peak(c: &[f64]) -> (f64, f64) {
        let (i, v) = c.iter().enumerate().fold((0, f64::MIN), |m, (i, &v)| if v > m.1 { (i, v) } else { m });
        (i as f64 / CURVE_SAMPLING_RATE as f64, v)
    }

    /*
        (One line cut in four: the engine follows its first target exactly, and the next continue it.)

        (Each target within a hundredth of a cent and a hundredth of a semitone a second of its line, the rounding the
        normal equations allow; the curve itself within a millionth of a semitone.) */
    #[test]
    fn a_line_the_engine_follows_is_its_own_target() {
        let tier = lines(&[(0.0, 84.0), (0.13, 85.3), (0.2, 86.0), (0.41, 88.1), (0.6, 90.0)]);
        let fit = fitted(&tier, SLOPES, ANY, ALL);
        for (f, t) in fit.iter().zip(&tier) {
            assert!((f.d_val - t.d_val).abs() < 1e-4 && (f.slope - t.slope).abs() < 1e-2, "{f:?} for {t:?}");
        }
        let n = samples(&tier);
        assert!(rms(&approach(&fit, n), &contour(&tier, n)) < 1e-6);
    }

    /*
        (A rise of 4 st over 120 ms to an accent and a fall of 6 over 200 ms, level between: the contour's own lines,
        approached, peak late and low; the fitted targets' approach passes nearest the contour.) */
    #[test]
    fn an_accent_on_time_and_at_its_height() {
        let tier = lines(&[(0.0, 84.0), (0.2, 84.0), (0.32, 88.0), (0.52, 82.0), (0.9, 82.0)]);
        let n = samples(&tier);
        let want = contour(&tier, n);
        let plain = approach(&tier, n);
        let fit = fitted(&tier, SLOPES, ANY, ALL);
        let got = approach(&fit, n);
        let (e_plain, e_fit) = (rms(&plain, &want), rms(&got, &want));
        let ((t_plain, p_plain), (t_fit, p_fit)) = (peak(&plain), peak(&got));
        println!("rms {e_plain:.3} -> {e_fit:.3} st; peak {t_plain:.4} s {p_plain:.2} st -> {t_fit:.4} s {p_fit:.2} st (the contour's 0.32, 88)");
        for g in &fit {
            println!("  {:.3} s: {:.2} st, {:.1} st/s", g.duration_s, g.d_val, g.slope);
        }
        assert!(e_fit < e_plain / 4.0, "rms {e_plain} -> {e_fit}");
        assert!((t_fit - 0.32).abs() < (t_plain - 0.32).abs() / 4.0, "peak at {t_plain} -> {t_fit}");
        assert!((p_fit - 88.0).abs() < (p_plain - 88.0).abs() / 2.0, "peak {p_plain} -> {p_fit}");
        assert!(fit.iter().all(|g| g.slope >= SLOPES.0 && g.slope <= SLOPES.1));
    }

    /*
        (A step of 7 st within 10 ms, as a <prosody pitch> begins: its pieces' fitted slopes would pass the tier's
        range; those are held at it and the rest solved again, still nearer than the contour's own lines.) */
    #[test]
    fn a_slope_beyond_the_tier_is_held_at_its_range() {
        let tier = lines(&[(0.0, 80.0), (0.25, 80.0), (0.26, 87.0), (0.6, 87.0), (0.61, 80.0), (0.9, 80.0)]);
        let n = samples(&tier);
        let want = contour(&tier, n);
        let fit = fitted(&tier, SLOPES, ANY, ALL);
        assert!(fit.iter().all(|g| g.slope >= SLOPES.0 - 1e-12 && g.slope <= SLOPES.1 + 1e-12), "{fit:?}");
        assert!(fit.iter().any(|g| (g.slope.abs() - SLOPES.1).abs() < 1e-12), "none held: {fit:?}");
        let (e_plain, e_fit) = (rms(&approach(&tier, n), &want), rms(&approach(&fit, n), &want));
        let speed = |c: &[f64]| c.windows(2).map(|w| (w[1] - w[0]).abs() * CURVE_SAMPLING_RATE as f64).fold(0.0, f64::max);
        println!("rms {e_plain:.3} -> {e_fit:.3} st; fastest {:.0} -> {:.0} st/s", speed(&approach(&tier, n)), speed(&approach(&fit, n)));
        for g in &fit {
            println!("  {:.3} s: {:.2} st, {:.1} st/s", g.duration_s, g.d_val, g.slope);
        }
        assert!(e_fit < e_plain, "rms {e_plain} -> {e_fit}");
    }

    /*
        (The test document's "Sie sind süß." at +5 st: 65 ms of the rules before its first phone, at the document's
        pitch outside the <prosody>; its phones; the rules' 50 ms pause after them, back at that pitch. Fitted
        throughout, the pause drew the last vowel's held part down (2.3's 30 ms and its slopes to 80 st/s, and 2.4's)
        and its target, decided by two samples, went to -177 st, played on through the tail; fitted where it is
        spoken, the vowel holds its pitch and the pause keeps its line.) */
    #[test]
    fn the_pause_after_the_phones_keeps_its_line() {
        let level = 86.38;
        for (tau, slopes) in [(0.03, (-80.0, 80.0)), (TAU, SLOPES)] {
            let tier: Vec<Gesture> = [(0.065, 81.38), (0.778, level), (0.05, 81.38)].iter().map(|&(d, v)| Gesture { duration_s: d, d_val: v, slope: 0.0, s_val: String::new(), tau_s: tau, neutral: false }).collect();
            let n = samples(&tier);
            let worst = |fit: &[Gesture]| approach(fit, n)[240..337].iter().map(|c| c - level).fold(0.0f64, |m, x| if x.abs() > m.abs() { x } else { m });
            let (throughout, spoken) = (fitted(&tier, slopes, ANY, ALL), fitted(&tier, slopes, ANY, (0.065, 0.843)));
            println!("tau {tau}: the last vowel off its pitch by {:+.3} st fitted throughout, {:+.3} where spoken", worst(&throughout), worst(&spoken));
            assert!(worst(&throughout).abs() > 0.5 && worst(&spoken).abs() < 0.05, "{throughout:?} {spoken:?}");
            assert_eq!((spoken[2].d_val, spoken[2].slope), (81.38, 0.0));
        }
    }

    /**
        The reading test's second utterance, "Is that true?" (test/audio/vocaltract.test.mjs, "VocalWind reads SSML"),
        as the reader laid it on 6 December 2026: its contour's seven lines (s, st, st/s, to the thousandth) at the
        test's 30 ms, its phones heard from 0.1 to 0.831 s. A voice of pitches from 40 Hz, its F0 tier's range to 108 st. */
    fn read_utterance() -> (Vec<Gesture>, (f64, f64), (f64, f64)) {
        let pieces = [(0.1, 79.789, 8.68), (0.029, 80.657, 8.68), (0.225, 80.909, 1.58), (0.393, 81.264, -3.91), (0.055, 79.729, 39.39), (0.029, 81.895, -6.89), (0.1, 81.695, -6.89)];
        let tier = pieces.iter().map(|&(d, v, s)| Gesture { duration_s: d, d_val: v, slope: s, s_val: String::new(), tau_s: 0.03, neutral: false }).collect();
        (tier, (0.1, 0.831), (f0_st(40.0), 108.0))
    }

    /// The furthest a tier's lines pass `values` (st) where the engine reads them (under none: how far within).
    fn lines_past(tier: &[Gesture], values: (f64, f64)) -> f64 {
        tier.iter().zip(reads(tier)).flat_map(|(g, read)| [g.d_val + g.slope * read.0, g.d_val + g.slope * read.1]).map(|x| (values.0 - x).max(x - values.1)).fold(f64::NEG_INFINITY, f64::max)
    }

    /**
        The reader asks no pitch its voice has not. Fitted within its slopes alone, that utterance's short pieces --
        29 and 55 ms where the engine's approach takes some 150 -- go where the squares send them, octaves beyond any
        voice, and the approach, played on through the pause and the tail, dives through the voice's floor. Fitted
        within the voice's pitches, every target's line lies within them where the engine reads it; so does the
        approach, through a tail of 0.4 s; and it is still nearer the contour, where it is heard, than the contour's own
        lines approached. */
    /*
        (the defect: a target more than an octave beyond the voice, and the approach under its floor)

        (the fit within the voice's pitches: its lines within them to the rounding of a line read, its slopes in
        the tier's, its approach within them through the tail) */
    #[test]
    fn the_reader_asks_no_pitch_its_voice_has_not() {
        let (tier, heard, values) = read_utterance();
        let (n, tail) = (samples(&tier), (0.4 * CURVE_SAMPLING_RATE as f64) as usize);
        let want = contour(&tier, n);
        let (from, to) = ((heard.0 * CURVE_SAMPLING_RATE as f64).ceil() as usize, (heard.1 * CURVE_SAMPLING_RATE as f64).floor() as usize + 1);
        let off = |fit: &[Gesture]| rms(&approach(fit, n)[from..to], &want[from..to]);
        let lowest = |fit: &[Gesture]| approach(fit, n + tail).iter().copied().fold(f64::INFINITY, f64::min);
        let highest = |fit: &[Gesture]| approach(fit, n + tail).iter().copied().fold(f64::NEG_INFINITY, f64::max);
        let (free, bound) = (fitted(&tier, SLOPES, ANY, heard), fitted(&tier, SLOPES, values, heard));
        println!("its slopes held alone: the lines {:.3} st past the voice's pitches, the approach {:.3} to {:.3} st, {:.4} st off the contour where heard", lines_past(&free, values), lowest(&free), highest(&free), off(&free));
        println!("within the voice's:    the lines {:.3} st past them, the approach {:.3} to {:.3} st, {:.4} st off the contour (its own lines approached {:.4})", lines_past(&bound, values), lowest(&bound), highest(&bound), off(&bound), off(&tier));
        for (f, b) in free.iter().zip(&bound) {
            println!("  {:.3} s: {:.3} st at {:.2} st/s -> {:.3} st at {:.2} st/s", f.duration_s, f.d_val, f.slope, b.d_val, b.slope);
        }
        assert!(lines_past(&free, values) > 12.0 && lowest(&free) < values.0, "its slopes held alone: {free:?}");
        assert!(lines_past(&bound, values) < 1e-9, "{bound:?}");
        assert!(bound.iter().all(|g| g.slope >= SLOPES.0 && g.slope <= SLOPES.1), "{bound:?}");
        assert!(lowest(&bound) >= values.0 - 1e-9 && highest(&bound) <= values.1 + 1e-9, "the approach {} to {} st", lowest(&bound), highest(&bound));
        assert!(off(&bound) < off(&tier), "{} st off the contour, its own lines approached {}", off(&bound), off(&tier));
    }

    /**
        A contour that itself asks what the voice has not -- a <prosody> an octave and a half under a low voice, its
        pause back at the document's pitch -- is fitted within the voice's pitches too, the piece kept at its own line
        brought within them; and one within them throughout is fitted as it was, to the bit. */
    #[test]
    fn a_contour_beyond_the_voice_is_fitted_within_it() {
        let values = (f0_st(40.0), 108.0);
        let piece = |d: f64, v: f64, s: f64| Gesture { duration_s: d, d_val: v, slope: s, s_val: String::new(), tau_s: TAU, neutral: false };
        let tier = vec![piece(0.065, 81.38, 0.0), piece(0.4, 62.0, -6.0), piece(0.378, 59.6, 0.0), piece(0.05, 59.6, -40.0)];
        let fit = fitted(&tier, SLOPES, values, (0.065, 0.843));
        let n = samples(&tier);
        let low = approach(&fit, n + 160).iter().copied().fold(f64::INFINITY, f64::min);
        println!("the lines {:.3e} st past the voice's pitches, the approach's lowest {:.4} st for a floor of {:.4}", lines_past(&fit, values), low, values.0);
        assert!(lines_past(&fit, values) < 1e-9 && low >= values.0 - 1e-9, "{fit:?}");
        assert_eq!((fit[3].d_val, fit[3].slope), (values.0, 0.0), "the pause's own line brought within");
        let tier = lines(&[(0.0, 84.0), (0.2, 84.0), (0.32, 88.0), (0.52, 82.0), (0.9, 82.0)]);
        let (any, within_them) = (fitted(&tier, SLOPES, ANY, ALL), fitted(&tier, SLOPES, values, ALL));
        assert!(any.iter().zip(&within_them).all(|(a, b)| a.d_val == b.d_val && a.slope == b.slope), "{any:?} {within_them:?}");
    }

    /**
        A tier played on through a tail comes to the edge of the voice's pitches and rests there: its last line, falling
        40 st/s from 78 st, would as the engine reads it pass a floor of 40 Hz 155 ms into the tail, and the pitch asked
        stand some 6 st under that floor at the tail's end; run on, the tier has that line to there and the floor after,
        its approach the same to the bit until then and never under the floor. A line that stays within them is left as
        it is. */
    /*
        (where the line read meets the floor, s from the tier's start: its piece's end and what is left to the floor)

        (a rising line to the ceiling the same; a line within them, and a level one, as they are) */
    #[test]
    fn a_tier_played_on_rests_at_the_edge_of_the_voices_pitches() {
        let values = (f0_st(40.0), 108.0);
        let piece = |d: f64, v: f64, s: f64| Gesture { duration_s: d, d_val: v, slope: s, s_val: String::new(), tau_s: TAU, neutral: false };
        let tier = vec![piece(0.3, 84.0, 0.0), piece(0.1, 78.0, -40.0)];
        let (until, mut run) = (0.8, tier.clone());
        run_on(&mut run, until, values);
        let read = 78.0 - 40.0 * (0.1 + APPROACH_ORDER as f64 * TAU);
        let meets = 0.4 + (values.0 - read) / -40.0;
        assert_eq!(run.len(), 3, "{run:?}");
        assert!((run[1].duration_s - (meets - 0.3)).abs() < 1e-12 && (run[1].d_val, run[1].slope) == (78.0, -40.0), "{run:?}");
        assert!((run[2].duration_s - (until - meets)).abs() < 1e-12 && (run[2].d_val, run[2].slope) == (values.0, 0.0), "{run:?}");
        let n = (until * CURVE_SAMPLING_RATE as f64) as usize + 1;
        let (left, kept) = (approach(&tier, n), approach(&run, n));
        let met = (meets * CURVE_SAMPLING_RATE as f64).floor() as usize;
        let low = |c: &[f64]| c.iter().copied().fold(f64::INFINITY, f64::min);
        println!("the line read meets the floor {:.4} s into the tail; left to run the approach falls to {:.3} st, run on to {:.4} st for a floor of {:.4}", meets - 0.4, low(&left), low(&kept), values.0);
        assert!(left[..=met] == kept[..=met], "the approach before the line meets the floor");
        assert!(low(&left) < values.0 - 5.0 && low(&kept) >= values.0, "left {} st, run on {} st", low(&left), low(&kept));
        let mut rising = vec![piece(0.3, 100.0, 0.0), piece(0.1, 100.0, 20.0)];
        run_on(&mut rising, until, values);
        assert!(rising.len() == 3 && (rising[2].d_val, rising[2].slope) == (values.1, 0.0), "{rising:?}");
        for last in [piece(0.1, 78.0, -8.0), piece(0.1, 78.0, 0.0)] {
            let mut stays = vec![piece(0.3, 84.0, 0.0), last];
            run_on(&mut stays, until, values);
            assert!(stays.len() == 2 && stays[1].duration_s == 0.1, "{stays:?}");
        }
    }

    /**
        However long a text is, its targets are the least squares within their bounds: of a hundred and fifty pieces as short and as
        long as speech's, in a voice so narrow that many stand at its edges, none moved by itself, up or down or steeper or flatter as far as
        its bounds allow, brings the engine's own curve nearer the contour. */
    #[test]
    fn no_target_of_a_long_text_would_fit_better() {
        const PIECES: usize = 150;
        const MOVED: f64 = 0.02;
        let along = |k: usize, by: f64| (k as f64 * by).fract();
        let points: Vec<(f64, f64)> = (0..=PIECES).scan(0.0, |t, k| { *t += if k == 0 { 0.0 } else { 0.005 + 0.12 * along(k, 0.618034) }; Some((*t, 80.0 + 9.0 * along(k, 0.414214))) }).collect();
        let (tier, values) = (lines(&points), (82.0, 87.0));
        let fit = fitted(&tier, SLOPES, values, ALL);
        let (n, read) = (samples(&tier), reads(&tier));
        let want = contour(&tier, n);
        let off = |fit: &[Gesture]| approach(fit, n).iter().zip(&want).map(|(x, y)| (x - y).powi(2)).sum::<f64>();
        let stands = off(&fit);
        let mut at_an_edge = 0;
        for (k, own) in fit.iter().enumerate() {
            for (value, slope) in [(MOVED, 0.0), (-MOVED, 0.0), (0.0, MOVED), (0.0, -MOVED)] {
                let (d_val, slope) = within(own.d_val + value, (own.slope + slope).clamp(SLOPES.0, SLOPES.1), read[k], values);
                at_an_edge += usize::from((d_val, slope) == (own.d_val, own.slope));
                let mut other = fit.clone();
                other[k] = Gesture { d_val, slope, ..own.clone() };
                assert!(off(&other) > stands - 1e-5, "piece {k} moved to {d_val} st at {slope} st/s: {} for {stands}", off(&other));
            }
        }
        assert!(at_an_edge > PIECES / 4, "{at_an_edge} ways shut");
        assert!(lines_past(&fit, values) < 1e-9);
    }
}
