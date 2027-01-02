/*
    Carry an area function to the active vocal tract and check its resonances on the engine.
    Compare the logarithms of the mean areas of equal intervals. The velum stays at the original opening.
    See research/VOCALWIND_LANGUAGES.md, design 2 and Rhotic vowels, and languages/carry.json. */
use crate::inventory::language_file;
use crate::cholesky::cholesky_solve;
use crate::coils;
use crate::v24::tds::{Options, TdsModel, TubeCoefficients};
use crate::v24::tract::{TractTube, VocalTract as Tract24, LD, LP, NUM_PARAMS, VO};
use crate::v24::tube::{Articulator, Tube, FIRST_PHARYNX_SECTION, MIN_AREA_CM2};
use serde::Deserialize;
use std::sync::OnceLock;
use musebots_registry::arithmetic::{HALF, PAIR, QUADRUPLE, TRIPLE};

/**
    How many equal stretches of the tract's length the area functions are compared over: at 400, a 2.4 speaker's own
    vowel laid on its own tube by its profile keeps its first four resonances within 40 cents (JD2; at 100, the fourth
    moved up to 113), the larynx's short sections being the finest of its features. */
pub const INTERVALS: usize = 400;

/// An area function: the tract's length and each equal stretch's mean area (its volume over its length), by its log.
#[derive(Clone, Debug)]
pub struct Profile {
    pub length_cm: f64,
    pub log_area: Vec<f64>,
}

/**
    Each stretch's mean area (its volume over its length) of sections laid end to end from the glottis, the stretches'
    edges given as places along them (from 0 to their whole length). */
// (Each section's volume shared among the stretches it overlaps.)
pub fn mean_areas(lengths_cm: &[f64], areas_cm2: &[f64], edges: &[f64]) -> Vec<f64> {
    let mut volume = vec![0.0; edges.len() - 1];
    let mut at = 0.0;
    for (&l, &a) in lengths_cm.iter().zip(areas_cm2) {
        let (begin, end) = (at, at + l);
        for (k, v) in volume.iter_mut().enumerate() {
            let overlap = end.min(edges[k + 1]) - begin.max(edges[k]);
            if overlap > 0.0 {
                *v += overlap * a;
            }
        }
        at = end;
    }
    volume.iter().enumerate().map(|(k, v)| v / (edges[k + 1] - edges[k])).collect()
}

/// The profile of sections end to end from the glottis (their lengths and areas), over `n` equal stretches.
pub fn profile(lengths_cm: &[f64], areas_cm2: &[f64], n: usize) -> Profile {
    let length_cm: f64 = lengths_cm.iter().sum();
    let edges: Vec<f64> = (0..=n).map(|k| length_cm * k as f64 / n as f64).collect();
    Profile { length_cm, log_area: mean_areas(lengths_cm, areas_cm2, &edges).iter().map(|a| a.max(MIN_AREA_CM2).ln()).collect() }
}

/// The 2.4 tract's profile for a shape, and its tube.
pub fn profile_24(tract: &mut Tract24, params: &[f64], n: usize) -> (Profile, TractTube) {
    tract.calculate(params);
    let t = tract.tube();
    (profile(&t.length_cm, &t.area_cm2, n), t)
}

/// A shape carried: the target's parameters, the rms of the log areas' differences (by stretch), and the steps taken.
#[derive(Clone, Debug)]
pub struct Carried {
    pub params: [f64; NUM_PARAMS],
    pub rms_log_area: f64,
    pub steps: usize,
}

fn cost(a: &Profile, b: &Profile) -> f64 {
    a.log_area.iter().zip(&b.log_area).map(|(x, y)| (x - y).powi(2)).sum()
}

/**
    The target's parameters whose profile is the source's, from `start`, the velum's opening held at `velum` (within its
    range). */
/*
    The Jacobian of the log areas by each free parameter, by a forward difference of a ten-thousandth of its range
    (backward where the range ends). */
pub fn carry(target: &mut Tract24, source: &Profile, start: &[f64; NUM_PARAMS], velum: f64, max_steps: usize) -> Carried {
    let n = source.log_area.len();
    let range: Vec<(f64, f64)> = target.param.iter().map(|p| (p.min, p.max)).collect();
    let clamp = |p: &mut [f64; NUM_PARAMS]| {
        for (x, &(lo, hi)) in p.iter_mut().zip(&range) {
            *x = x.clamp(lo, hi);
        }
    };
    let free: Vec<usize> = (0..NUM_PARAMS).filter(|&k| k != VO).collect();
    let m = free.len();
    let mut p = *start;
    p[VO] = velum;
    clamp(&mut p);
    let mut now = profile_24(target, &p, n).0;
    let mut c = cost(&now, source);
    let mut lambda = settings().lambda[0];
    let mut steps = 0;
    while steps < max_steps {
        steps += 1;
        let mut jac = vec![vec![0.0; n]; m];
        for (c_, &k) in free.iter().enumerate() {
            let h = settings().difference_share * (range[k].1 - range[k].0);
            let h = if p[k] + h > range[k].1 { -h } else { h };
            let mut q = p;
            q[k] += h;
            let moved = profile_24(target, &q, n).0;
            for i in 0..n {
                jac[c_][i] = (moved.log_area[i] - now.log_area[i]) / h;
            }
        }
        let r: Vec<f64> = (0..n).map(|i| source.log_area[i] - now.log_area[i]).collect();
        let mut a = vec![0.0; m * m];
        let mut g = vec![0.0; m];
        for i in 0..m {
            g[i] = (0..n).map(|t| jac[i][t] * r[t]).sum();
            for j in 0..m {
                a[i * m + j] = (0..n).map(|t| jac[i][t] * jac[j][t]).sum();
            }
        }
        let largest = (0..m).map(|i| a[i * m + i]).fold(0.0, f64::max);
        let mut accepted = false;
        while lambda < settings().lambda[1] {
            let mut damped = a.clone();
            for i in 0..m {
                damped[i * m + i] += lambda * a[i * m + i] + settings().ridge * largest.max(1e-300);
            }
            let Some(d) = cholesky_solve(&mut damped, &g, m) else {
                lambda *= 10.0;
                continue;
            };
            let mut q = p;
            for (c_, &k) in free.iter().enumerate() {
                q[k] += d[c_];
            }
            clamp(&mut q);
            let tried = profile_24(target, &q, n).0;
            let c1 = cost(&tried, source);
            if c1 < c {
                accepted = c1 < c * (1.0 - 1e-9);
                p = q;
                now = tried;
                c = c1;
                lambda = (lambda / 10.0).max(1e-9);
                break;
            }
            lambda *= 10.0;
        }
        if !accepted {
            break;
        }
    }
    Carried { params: p, rms_log_area: (c / n as f64).sqrt(), steps }
}

/**
    The source's profile laid on the target's tube: each of its sections, at its place along the tube as a fraction of its
    length, given the source's mean area there -- the shape as the target would have it were the carrying exact, for the
    acoustics to compare against. (On the tube's own sections, not equal ones: the 2.4 engine couples the piriform
    fossae to the fifth section wherever it falls, so a tube laid out otherwise sounds otherwise -- 100 to 200 cents at
    the third and fourth resonances of JD2's vowels, on equal sections.) */
// (a measured area function is its passage: nothing of the target's own contacts lies beside it)
pub fn laid(on: &TractTube, source: &Profile) -> TractTube {
    let length_cm: f64 = on.length_cm.iter().sum();
    let m = source.log_area.len();
    let lengths = vec![length_cm / m as f64; m];
    let areas: Vec<f64> = source.log_area.iter().map(|x| x.exp()).collect();
    let mut edges = vec![0.0];
    for l in &on.length_cm {
        edges.push(edges.last().unwrap() + l);
    }
    let mut t = on.clone();
    for (i, a) in mean_areas(&lengths, &areas, &edges).into_iter().enumerate() {
        t.area_cm2[i] = a;
    }
    t.cut_off_cm2 = [0.0; crate::v24::tract::NUM_TUBE_SECTIONS];
    t
}

/// The grid on which a response's magnitude is searched for its peaks (languages/carry.json).
fn step_hz() -> f64 {
    settings().step_hz
}

/**
    The glottis's two sections on the tube, lower and upper: their lengths (cm, the folds' depth along the flow) and
    their areas (cm^2). */
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct GlottisSections {
    pub lengths_cm: [f64; 2],
    pub areas_cm2: [f64; 2],
}

/// The glottis shut, as the network's resonances are read by default: each section 0.3 cm long, at the least area.
pub const SHUT_GLOTTIS: GlottisSections = GlottisSections { lengths_cm: [0.3, 0.3], areas_cm2: [MIN_AREA_CM2, MIN_AREA_CM2] };

/**
    The flow radiated at the lips and nostrils of a 2.4 tube (its glottis as `glottis` lays it) in the 2.4 engine at
    its own rate, its noise sources off, after one impulse of flow at the glottis: a quarter of a second of it, and the
    rate. */
fn impulse_response(geometry: &TractTube, glottis: &GlottisSections, options: impl Fn(&mut Options)) -> (Vec<f64>, f64) {
    let mut tube = Tube::new();
    tube.set_from_tract(geometry);
    tube.set_glottis_sections(&glottis.lengths_cm, &glottis.areas_cm2);
    let mut tds = TdsModel::new();
    tds.options.generate_noise_sources = false;
    options(&mut tds.options);
    tds.reset_motion();
    tds.set_tube(&tube, false);
    let rate = 1.0 / tds.time_step;
    let samples = (0.25 * rate) as usize;
    let mut response = Vec::with_capacity(samples);
    let mut coefficients = TubeCoefficients::default();
    tds.tube_coefficients(&mut coefficients);
    for s in 0..samples {
        tds.set_flow_source(if s == 0 { 1.0 } else { 0.0 }, FIRST_PHARYNX_SECTION as i32);
        let r = tds.proceed_time_step_with(&coefficients);
        response.push(r.mouth + r.nostrils);
    }
    (response, rate)
}

/// What Goertzel's recursion carries on of its last value at a frequency.
fn carried(hz: f64, rate: f64) -> f64 {
    2.0 * (2.0 * std::f64::consts::PI * hz / rate).cos()
}

/// A response's magnitude at a frequency (Goertzel's recursion).
fn magnitude(response: &[f64], hz: f64, rate: f64) -> f64 {
    let coeff = carried(hz, rate);
    let (mut s1, mut s2) = (0.0, 0.0);
    for &x in response {
        let s0 = x + coeff * s1 - s2;
        s2 = s1;
        s1 = s0;
    }
    (s1 * s1 + s2 * s2 - coeff * s1 * s2).sqrt()
}

/** Independent Goertzel recurrences side by side. The time order and
the floating point operations of every bin are the scalar ones. Only the
final incomplete group uses the single-frequency routine. */
fn grid_magnitudes(response: &[f64], rate: f64, step: f64, bins: usize) -> Vec<f64> {
    const GROUP: usize = 16;
    let mut result = vec![0.; bins];
    let (groups, tail) = result.as_chunks_mut::<GROUP>();
    let first = groups.len() * GROUP + 1;
    for (group, values) in groups.iter_mut().enumerate() {
        let coefficients: [f64; GROUP] = std::array::from_fn(|i| carried((group * GROUP + i + 1) as f64 * step, rate));
        let mut now = [0.; GROUP];
        let mut before = [0.; GROUP];
        for &x in response {
            for i in 0..GROUP {
                let next = x + coefficients[i] * now[i] - before[i];
                before[i] = now[i];
                now[i] = next;
            }
        }
        for i in 0..GROUP {
            values[i] = (now[i] * now[i] + before[i] * before[i] - coefficients[i] * now[i] * before[i]).sqrt();
        }
    }
    for (value, k) in tail.iter_mut().zip(first..) {
        *value = magnitude(response, k as f64 * step, rate);
    }
    result
}

/// The response's peaks on the grid below `top_hz`, above 50 Hz: their frequencies.
fn grid_peaks(response: &[f64], rate: f64, top_hz: f64) -> Vec<f64> {
    let bins = (top_hz / step_hz()) as usize;
    if bins < TRIPLE { return Vec::new(); }
    let m = grid_magnitudes(response, rate, step_hz(), bins);
    (1..m.len() - 1).filter(|&i| m[i] > m[i - 1] && m[i] >= m[i + 1] && (i + 1) as f64 * step_hz() > settings().least_hz).map(|i| (i + 1) as f64 * step_hz()).collect()
}

/**
    The resonances below `top_hz` of a 2.4 tube (its glottis closed) in the 2.4 engine at its own rate, its noise sources
    off: the flow radiated at the lips and nostrils after one impulse of flow at the glottis, the local maxima of its
    magnitude on a 5 Hz grid (as examples/v24_resonances.rs). */
pub fn resonances(geometry: &TractTube, top_hz: f64) -> Vec<f64> {
    resonances_with(geometry, top_hz, |_| {})
}

/// The same, the engine's options changed first (a part of it turned off, to see what it does).
pub fn resonances_with(geometry: &TractTube, top_hz: f64, options: impl Fn(&mut Options)) -> Vec<f64> {
    let (response, rate) = impulse_response(geometry, &SHUT_GLOTTIS, options);
    grid_peaks(&response, rate, top_hz)
}

/**
    The resonances as `resonances` finds them, each refined between its grid's neighbours to a hundredth of a hertz (the
    same magnitude's greatest, by golden section): moving smoothly with the tube, for a search to take their derivatives. */
pub fn resonances_fine(geometry: &TractTube, top_hz: f64) -> Vec<f64> {
    resonances_fine_through(geometry, top_hz, &SHUT_GLOTTIS)
}

/**
    The same with the glottis held open as `glottis` lays it, the subglottal system below coupled through it: a static
    glottis, its sections' inertance alone, with none of a phonating glottis's flow resistance, so that it overstates how
    far the subglottal system pulls the tract's resonances against singers' read through the lips while they sing, whose
    glottis's effective cross section is averaged across a cycle (N. Henrich Bernardoni, J. Smith & J. Wolfe 2014,
    doi:10.1121/1.4836255, III.E; research/VOCALWIND_DEEPER_MODELS.md 1.12, *The register's own tract taken out*). */
pub fn resonances_fine_through(geometry: &TractTube, top_hz: f64, glottis: &GlottisSections) -> Vec<f64> {
    let (response, rate) = impulse_response(geometry, glottis, |_| {});
    let golden = (5f64.sqrt() - 1.0) / 2.0;
    grid_peaks(&response, rate, top_hz)
        .into_iter()
        .map(|peak| {
            let (mut a, mut b) = (peak - step_hz(), peak + step_hz());
            let (mut x1, mut x2) = (b - golden * (b - a), a + golden * (b - a));
            let (mut m1, mut m2) = (magnitude(&response, x1, rate), magnitude(&response, x2, rate));
            while b - a > settings().peak_within_hz {
                if m1 >= m2 {
                    (b, x2, m2) = (x2, x1, m1);
                    x1 = b - golden * (b - a);
                    m1 = magnitude(&response, x1, rate);
                } else {
                    (a, x1, m1) = (x1, x2, m2);
                    x2 = a + golden * (b - a);
                    m2 = magnitude(&response, x2, rate);
                }
            }
            (a + b) / 2.0
        })
        .collect()
}

/// How shapes are carried and tuned (languages/carry.json).
#[derive(Clone, Debug, Deserialize)]
pub struct Settings {
    pub steps: usize,
    pub top_hz: f64,
    pub step_hz: f64,
    pub least_hz: f64,
    pub peak_within_hz: f64,
    pub difference_share: f64,
    pub lambda: [f64; 2],
    pub ridge: f64,
    pub tune: Tuning,
    pub said: Said,
    pub weights: WeightSettings,
    pub poles: PoleSettings,
}

/**
    How a still tract's resonances are found on VocalWind's network (languages/carry.json `poles`; still.rs).

    `from_hz`, `to_hz`, `step_hz`: The grid its peaks are searched on.

    `width_hz`: How wide a peak's pole is guessed to be, where its search begins.

    `followed_cents`: How far a resonance may move from where the grid had it and still be followed from tube to tube.

    `apart_cents`: How near two are found that are taken as one. */
#[derive(Clone, Debug, Deserialize)]
pub struct PoleSettings {
    pub from_hz: f64,
    pub to_hz: f64,
    pub step_hz: f64,
    pub width_hz: f64,
    pub followed_cents: f64,
    pub apart_cents: f64,
}

/// How a shape is brought to a language's measured sound (languages/carry.json `said`; vowel_space.rs Sounded::said).
#[derive(Clone, Debug, Deserialize)]
pub struct Said {
    pub least_area_share: f64,
    pub steps: usize,
    pub cents_per_range: f64,
    pub difference_shares: Vec<f64>,
    pub settled_share: f64,
    pub aimed_past: usize,
    pub past_worth: f64,
    pub again_cents: f64,
    pub heard_cents: f64,
    pub again_from: usize,
}

/// How what a body's shapes count against one another is found (languages/carry.json `weights`; weights.rs).
#[derive(Clone, Debug, Deserialize)]
pub struct WeightSettings {
    pub against: Vec<String>,
    pub halvings: usize,
    pub apart_cents: f64,
    pub least_share: f64,
}

/// How a carried shape's resonances are tuned (languages/carry.json `tune`).
#[derive(Clone, Debug, Deserialize)]
pub struct Tuning {
    pub formants: usize,
    pub cents_per_range: f64,
    pub least_area_share: f64,
    pub kept_within_cents: f64,
    pub steps: usize,
    pub difference_share: f64,
    pub settled_share: f64,
}

pub fn settings() -> &'static Settings {
    static SETTINGS: OnceLock<Settings> = OnceLock::new();
    SETTINGS.get_or_init(|| serde_json::from_str(&language_file("carry.json", include_str!("../languages/carry.json"))).unwrap_or_else(|e| panic!("languages/carry.json: {e}")))
}

/// A tube's least area where its tongue, lower incisors or lower lip bound it: where a shape would close the tract.
pub fn least_closable_area(t: &TractTube) -> f64 {
    t.area_cm2
        .iter()
        .zip(&t.articulator)
        .filter(|(_, a)| matches!(a, Articulator::Tongue | Articulator::LowerIncisors | Articulator::LowerLip))
        .map(|(x, _)| *x)
        .fold(f64::INFINITY, f64::min)
}

/// The same by what bounds it: its tongue's tip, the last 2.2 cm as 2.4 has it; the tongue behind that; its lower incisors and lower lip; and the throat below the tongue, which the hyoid drawn back shuts.
pub fn least_closable_areas(t: &TractTube) -> [f64; QUADRUPLE] {
    let ends: Vec<f64> = t.length_cm.iter().scan(0.0, |end, length| { *end += length; Some(*end) }).collect();
    let tongue = t.articulator.iter().rposition(|a| *a == Articulator::Tongue).map_or(0.0, |i| ends[i]);
    let tip = tongue - crate::rules::rules24().closing.tongue_tip_region_cm;
    let mut least = [f64::INFINITY; QUADRUPLE];
    let root = t.articulator.iter().position(|a| *a == Articulator::Tongue).unwrap_or(0);
    for (i, by) in t.articulator.iter().enumerate() {
        let k = match by {
            Articulator::Tongue if ends[i] - HALF * t.length_cm[i] > tip => 0,
            Articulator::Tongue => 1,
            Articulator::LowerIncisors | Articulator::LowerLip => PAIR,
            _ if i < root => TRIPLE,
            _ => continue,
        };
        least[k] = least[k].min(t.area_cm2[i]);
    }
    least
}

/// A rounding from which a vowel is taken as rounded (its place on the chart: 0 spread, 1 rounded).
pub const ROUNDED_FROM: f64 = 0.5;

/**
    The bounds a vowel's tuning holds each of its parameters within (24 November 2026, keep fit parameters within
    plausible limits -- a child's vowels had reached their resonances
    through lips a millimetre apart, each parameter free over its whole mechanical range): the span that parameter has
    over the body's own measured vowels (`shapes`: its speakers' vowel shapes as this tract carries them, each with its
    rounding where its place on the chart gives one), with where the tuning starts (`start`: a shape begun outside
    that span stays where it is, and goes no further out), within the tract's own range (`range`). The lips' two
    parameters take the span of the vowels of the tuned vowel's own rounding (`rounding`; every vowel's where it is
    not given): a spread vowel's lips never close as a rounded one's do. A measured body's instances give the span
    (.claude/CLAUDE.md, "Physical models": "each part within the span its type's measured instances give"); a goal the
    tuning cannot reach inside it is a miss, said, and the model's to answer. */
pub fn reasonable_bounds(range: &[(f64, f64)], shapes: &[([f64; NUM_PARAMS], Option<f64>)], rounding: Option<f64>, start: &[f64; NUM_PARAMS]) -> Vec<(f64, f64)> {
    let rounded = |r: f64| r >= ROUNDED_FROM;
    (0..NUM_PARAMS)
        .map(|k| {
            let lips = k == LP || k == LD;
            let of_its_kind = |own: &Option<f64>| !lips || rounding.zip(*own).is_none_or(|(a, b)| rounded(a) == rounded(b));
            let (lo, hi) = shapes.iter().filter(|(_, own)| of_its_kind(own)).map(|(p, _)| p[k]).chain([start[k]]).fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), x| (lo.min(x), hi.max(x)));
            (lo.clamp(range[k].0, range[k].1), hi.clamp(range[k].0, range[k].1))
        })
        .collect()
}

/**
    A tract's whole ranges as a tuning's bounds: each parameter free as far as the tract lets it go. For a shape that
    follows a measurement of its own (an area function carried), never for a vowel's, whose bounds are its body's
    measured vowels' (`reasonable_bounds`). */
pub fn whole_ranges(target: &Tract24) -> Vec<(f64, f64)> {
    target.param.iter().map(|p| (p.min, p.max)).collect()
}

/**
    A shape tuned: its parameters, its first resonances and each one's miss in cents, its least closable area, its
    parameters' rms move from where it began (as shares of their ranges), the steps taken, and its misses' and its moves'
    sum of squares, each as `tune` weighs it. */
#[derive(Clone, Debug)]
pub struct Tuned {
    pub params: [f64; NUM_PARAMS],
    pub resonances_hz: Vec<f64>,
    pub cents: Vec<f64>,
    pub least_area_cm2: f64,
    pub moved: f64,
    pub steps: usize,
    pub weighs: f64,
}

/**
    A shape's first resonances brought to `goal_hz` on the 2.4 engine itself: its free parameters (all but those `held`:
    a carried shape's velum's opening, a vowel's lips and velum) moved by least squares (Levenberg-Marquardt) on each
    resonance's miss in cents (`resonances_fine`) and, so that it stays the shape it began as, each parameter's move
    from `start` as a share of its range (its whole range weighing `cents_per_range` cents); a shape whose least closable
    area is under `least_area_cm2` refused, as closing the tract, as is one with fewer resonances than its goal. Each
    derivative a forward difference of `difference_share` of its parameter's range (backward where the forward is refused
    or out of range). Where `within` is given, it stops once every resonance is within that many cents of its goal.
    Each free parameter is kept within `bounds` (`reasonable_bounds` for a vowel's; `whole_ranges` where the shape
    follows a measurement of its own), its move still weighed by its share of the tract's whole range; one standing at a
    bound that its descent would carry further out is held for that step, the others solved without it (the active set:
    solved with it, the step its bound then bent stalled the tuning short of what its bounds allow -- a girl of 5's /o/
    130 cents from its goal where they allow 108, M01's [ɝ] 43 where they allow 1, 26 November 2026). */
/*
    (a held parameter stays where it starts; a free one within its bounds, themselves within the tract's range)

    (Neither way allowed: the column left at nought, the parameter held this step.)

    (A parameter standing at one of its bounds whose descent would carry it further out is held this step, left
    out of the solve, so that the others take the step they would take with it held -- not one solved for a move
    its bound then refuses, which the clamp below bends: the active set of a bounded Levenberg-Marquardt.) */
#[allow(clippy::too_many_arguments)]
pub fn tune(target: &mut Tract24, start: &[f64; NUM_PARAMS], goal_hz: &[f64], least_area_cm2: f64, t: &Tuning, top_hz: f64, held: &[usize], within: Option<f64>, bounds: &[(f64, f64)]) -> Result<Tuned, String> {
    target.calculate(start);
    let throat = t.least_area_share * least_closable_areas(&target.tube())[TRIPLE];
    tune_read(target, start, start, &coils::Asked::default(), goal_hz, [least_area_cm2, least_area_cm2, least_area_cm2, throat], t, &mut |tube| resonances_fine(tube, top_hz), held, within, bounds)
}

/// The same, a tube's resonances (Hz) as `read` finds them: on 2.4's engine (`tune`), or on VocalWind's network (still.rs); the area each articulator is refused under its own (`least_closable_areas`); and the shape its moves are weighed from, `own`, where that is not its start, and where its coils are to stand, each one's distance from there a miss as a resonance's is (coils.rs `misses`).
#[allow(clippy::too_many_arguments)]
pub fn tune_read(target: &mut Tract24, start: &[f64; NUM_PARAMS], own: &[f64; NUM_PARAMS], coils: &coils::Asked, goal_hz: &[f64], least_areas_cm2: [f64; QUADRUPLE], t: &Tuning, read: &mut dyn FnMut(&TractTube) -> Vec<f64>, held: &[usize], within: Option<f64>, bounds: &[(f64, f64)]) -> Result<Tuned, String> {
    let whole: Vec<(f64, f64)> = target.param.iter().map(|p| (p.min, p.max)).collect();
    let range: Vec<(f64, f64)> = (0..NUM_PARAMS).map(|k| (bounds[k].0.max(whole[k].0), bounds[k].1.min(whole[k].1))).collect();
    let free: Vec<usize> = (0..NUM_PARAMS).filter(|k| !held.contains(k)).collect();
    let n = goal_hz.len();
    let width = |k: usize| whole[k].1 - whole[k].0;
    let mut measure = |p: &[f64; NUM_PARAMS]| -> Option<(Vec<f64>, Vec<f64>, f64)> {
        target.calculate(p);
        let tube = target.tube();
        if least_closable_areas(&tube).iter().zip(&least_areas_cm2).any(|(is, least)| is < least) {
            return None;
        }
        let least = least_closable_area(&tube);
        let f = read(&tube);
        if f.len() < n {
            return None;
        }
        let mut r: Vec<f64> = (0..n).map(|k| 1200.0 * (f[k] / goal_hz[k]).log2()).collect();
        r.extend(coils::misses(target, coils));
        r.extend(free.iter().map(|&k| t.cents_per_range * (p[k] - own[k]) / width(k)));
        Some((r, f[..n].to_vec(), least))
    };
    let sum = |r: &[f64]| r.iter().map(|x| x * x).sum::<f64>();
    let mut p = *start;
    for (k, x) in p.iter_mut().enumerate() {
        let (lo, hi) = if free.contains(&k) { range[k] } else { whole[k] };
        *x = x.clamp(lo, hi);
    }
    let (mut r, mut f, mut least) = measure(&p).ok_or_else(|| format!("its start is refused: fewer than {n} resonances, or its least closable areas under {least_areas_cm2:.3?} cm2"))?;
    let mut c = sum(&r);
    let (m, rows) = (free.len(), r.len());
    let mut lambda = settings().lambda[0];
    let mut steps = 0;
    while steps < t.steps {
        if within.is_some_and(|w| r[..n].iter().all(|c| c.abs() <= w)) {
            break;
        }
        steps += 1;
        let mut jac = vec![vec![0.0; rows]; m];
        for (ci, &k) in free.iter().enumerate() {
            let h = t.difference_share * width(k);
            for h in [h, -h] {
                let mut q = p;
                q[k] += h;
                if q[k] < range[k].0 || q[k] > range[k].1 {
                    continue;
                }
                if let Some((rq, _, _)) = measure(&q) {
                    for i in 0..rows {
                        jac[ci][i] = (rq[i] - r[i]) / h;
                    }
                    break;
                }
            }
        }
        let mut a = vec![0.0; m * m];
        let mut g = vec![0.0; m];
        for i in 0..m {
            g[i] = -(0..rows).map(|s| jac[i][s] * r[s]).sum::<f64>();
            for j in 0..m {
                a[i * m + j] = (0..rows).map(|s| jac[i][s] * jac[j][s]).sum();
            }
        }
        let active: Vec<bool> = free.iter().enumerate().map(|(ci, &k)| (p[k] <= range[k].0 && g[ci] < 0.0) || (p[k] >= range[k].1 && g[ci] > 0.0)).collect();
        for i in (0..m).filter(|&i| active[i]) {
            for j in 0..m {
                a[i * m + j] = 0.0;
                a[j * m + i] = 0.0;
            }
            g[i] = 0.0;
            a[i * m + i] = 1.0;
        }
        let largest = (0..m).map(|i| a[i * m + i]).fold(0.0, f64::max);
        let mut accepted = false;
        while lambda < settings().lambda[1] {
            let mut damped = a.clone();
            for i in 0..m {
                damped[i * m + i] += lambda * a[i * m + i] + settings().ridge * largest.max(1e-300);
            }
            let Some(d) = cholesky_solve(&mut damped, &g, m) else {
                lambda *= 10.0;
                continue;
            };
            let mut q = p;
            for (ci, &k) in free.iter().enumerate() {
                q[k] = (q[k] + d[ci]).clamp(range[k].0, range[k].1);
            }
            if let Some((rq, fq, lq)) = measure(&q) {
                let c1 = sum(&rq);
                if c1 < c {
                    accepted = c1 < c * (1.0 - t.settled_share);
                    (p, r, f, least, c) = (q, rq, fq, lq, c1);
                    lambda = (lambda / 10.0).max(1e-9);
                    break;
                }
            }
            lambda *= 10.0;
        }
        if !accepted {
            break;
        }
    }
    let moved = (free.iter().map(|&k| ((p[k] - own[k]) / width(k)).powi(2)).sum::<f64>() / m as f64).sqrt();
    Ok(Tuned { params: p, resonances_hz: f, cents: r[..n].to_vec(), least_area_cm2: least, moved, steps, weighs: c })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fixed_tube_and_grouped_grid_preserve_each_sample_and_bin() {
        use std::time::Instant;
        const BINS: usize = 803;
        let mut tds = TdsModel::new();
        tds.options.generate_noise_sources = false;
        let tube = Tube::new();
        tds.reset_motion();
        tds.set_tube(&tube, false);
        let rate = 1.0 / tds.time_step;
        let mut fixed = TdsModel::new();
        fixed.options.generate_noise_sources = false;
        fixed.reset_motion();
        fixed.set_tube(&tube, false);
        let mut k = TubeCoefficients::default();
        fixed.tube_coefficients(&mut k);
        let sample = |s: usize, tds: &mut TdsModel, fixed: Option<&TubeCoefficients>| {
            tds.set_flow_source(if s == 0 { 1. } else { 0. }, FIRST_PHARYNX_SECTION as i32);
            let r = match fixed {
                Some(k) => tds.proceed_time_step_with(k),
                None => tds.proceed_time_step(),
            };
            r.mouth + r.nostrils
        };
        let count = (0.25 * rate) as usize;
        let t = Instant::now();
        let reference: Vec<_> = (0..count).map(|s| sample(s, &mut tds, None)).collect();
        let plain = t.elapsed();
        let t = Instant::now();
        let response: Vec<_> = (0..count).map(|s| sample(s, &mut fixed, Some(&k))).collect();
        let held = t.elapsed();
        assert!(response.iter().any(|x| x.abs() > 0.));
        assert!(reference.iter().zip(&response).all(|(a,b)| a.to_bits() == b.to_bits()));
        let t = Instant::now();
        let singles: Vec<_> = (1..=BINS).map(|i| magnitude(&response, i as f64 * step_hz(), rate)).collect();
        let single = t.elapsed();
        let t = Instant::now();
        let grouped = grid_magnitudes(&response, rate, step_hz(), BINS);
        let together = t.elapsed();
        assert!(singles.iter().zip(&grouped).all(|(a,b)| a.to_bits() == b.to_bits()));
        eprintln!("tube {plain:?} -> {held:?}, grid {single:?} -> {together:?}");
    }

    /*
        Sections of uneven length: each stretch's mean area is its share of their volume.

        (The third stretch, 1.0 to 1.5 cm, is the narrow section alone.)

        (Nothing under the tube's least area.) */
    #[test]
    fn a_profile_keeps_the_volume() {
        let (lengths, areas) = ([1.0, 0.5, 2.5], [2.0, 0.1, 4.0]);
        let p = profile(&lengths, &areas, 8);
        assert!((p.length_cm - 4.0).abs() < 1e-12);
        let volume: f64 = p.log_area.iter().map(|x| x.exp() * 0.5).sum();
        assert!((volume - (2.0 + 0.05 + 10.0)).abs() < 1e-9, "{volume}");
        assert!((p.log_area[0] - 2f64.ln()).abs() < 1e-12);
        assert!((p.log_area[2] - 0.1f64.ln()).abs() < 1e-12);
        assert!(profile(&[1.0], &[0.0], 2).log_area.iter().all(|&x| x == MIN_AREA_CM2.ln()));
    }

    #[test]
    fn the_settings_are_read() {
        let s = settings();
        assert!(s.steps > 0 && s.top_hz > 0.0);
        let t = &s.tune;
        assert!(t.formants > 0 && t.steps > 0 && t.cents_per_range > 0.0 && t.kept_within_cents > 0.0);
        assert!(t.least_area_share > 0.0 && t.least_area_share <= 1.0 && t.difference_share > 0.0 && t.difference_share < 0.1);
    }

    /**
        A shape's resonances refined lie by their grid's, and tuning brings them to a goal near them; a shape narrower
        than its floor is refused. */
    /*
        (Within its body's measured vowels' span: a goal a fifth of an octave under [i]'s leaves each parameter
        inside its bounds, its lips no closer than the closest of the speaker's spread vowels'.)

        (and bounds as narrow as a point hold a parameter where it starts)

        (Its moves weighed from the speaker's own shape, one begun elsewhere comes back toward it.) */
    #[test]
    fn a_shape_is_tuned_on_the_engine() {
        use crate::blend::{synthesis_home, voices_file, Voices};
        use crate::v24::speaker::Speaker;
        let voices = Voices::read(&voices_file()).unwrap();
        let home = synthesis_home();
        if !std::path::Path::new(&voices.file(&home, "JD2").unwrap()).exists() {
            eprintln!("skipped: JD2's file is not on this machine ({home})");
            return;
        }
        let mut tract = Speaker::read(&voices.file(&home, "JD2").unwrap()).unwrap().tract;
        let start = tract.shape("a").unwrap();
        tract.calculate(&start);
        let tube = tract.tube();
        let (grid, fine) = (resonances(&tube, 4000.0), resonances_fine(&tube, 4000.0));
        assert_eq!(grid.len(), fine.len());
        assert!(grid.iter().zip(&fine).all(|(g, f)| (g - f).abs() <= step_hz()), "{grid:?} {fine:?}");
        let tuning = Tuning { formants: 2, steps: 6, ..settings().tune.clone() };
        let goal: Vec<f64> = fine.iter().take(2).map(|f| f * 2f64.powf(15.0 / 1200.0)).collect();
        let least = least_closable_area(&tube);
        let whole = whole_ranges(&tract);
        let tuned = tune(&mut tract, &start, &goal, 0.5 * least, &tuning, 4000.0, &[VO], None, &whole).unwrap();
        assert!(tuned.cents.iter().all(|c| c.abs() < 3.0), "{:?}", tuned.cents);
        assert!(tuned.least_area_cm2 >= 0.5 * least && tuned.moved > 0.0);
        assert!(tune(&mut tract, &start, &goal, 2.0 * least, &tuning, 4000.0, &[VO], None, &whole).is_err());
        let shapes: Vec<([f64; NUM_PARAMS], Option<f64>)> = tract.shapes.iter().filter(|(n, _)| crate::blend::is_vowel_shape(n)).map(|(n, p)| (*p, crate::blend::vowel_rounding(n))).collect();
        let start = tract.shape("i").unwrap();
        tract.calculate(&start);
        let fine = resonances_fine(&tract.tube(), 4000.0);
        let goal: Vec<f64> = fine.iter().take(2).map(|f| f * 2f64.powf(-240.0 / 1200.0)).collect();
        let bounds = reasonable_bounds(&whole, &shapes, crate::blend::vowel_rounding("i"), &start);
        let spread: Vec<f64> = shapes.iter().filter(|(_, r)| r.is_some_and(|r| r < ROUNDED_FROM)).map(|(p, _)| p[LD]).collect();
        let least_spread = spread.iter().cloned().fold(f64::INFINITY, f64::min);
        assert!((bounds[LD].0 - least_spread).abs() < 1e-12, "{:?} {least_spread}", bounds[LD]);
        let tuning = Tuning { formants: 2, steps: 12, ..settings().tune.clone() };
        let bounded = tune(&mut tract, &start, &goal, 0.5 * least, &tuning, 4000.0, &[VO], None, &bounds).unwrap();
        assert!((0..NUM_PARAMS).all(|k| bounded.params[k] >= bounds[k].0 - 1e-12 && bounded.params[k] <= bounds[k].1 + 1e-12), "{:?}", bounded.params);
        assert!(bounded.params[LD] >= least_spread - 1e-12, "its lips {} cm apart, the closest spread vowel's {least_spread}", bounded.params[LD]);
        let mut pinned = bounds.clone();
        pinned[LD] = (start[LD], start[LD]);
        let held = tune(&mut tract, &start, &goal, 0.5 * least, &tuning, 4000.0, &[VO], None, &pinned).unwrap();
        assert_eq!(held.params[LD], start[LD]);
        let tuning = Tuning { formants: 2, steps: 4, difference_share: 0.01, ..settings().tune.clone() };
        let its_own: Vec<f64> = fine.iter().take(2).copied().collect();
        let back = tune_read(&mut tract, &bounded.params, &start, &coils::Asked::default(), &its_own, [0.5 * least, 0.5 * least, 0.5 * least, 0.0], &tuning, &mut |tube| resonances_fine(tube, 4000.0), &[VO], None, &bounds).unwrap();
        assert!(back.moved < 0.7 * bounded.moved, "{} for {}", back.moved, bounded.moved);
    }

    /**
        The glottis shut reads the network's resonances as they always were read; held open, it couples the subglottal
        system's own resonances in among the tract's, and a hairline opening reads as shut. */
    // (The band read, Hz, and the open glottis's and the hairline's areas on both sections, cm^2.)
    #[test]
    fn an_open_glottis_couples_the_subglottal_system() {
        use crate::blend::{synthesis_home, voices_file, Voices};
        use crate::v24::speaker::Speaker;
        const BELOW_HZ: f64 = 2600.0;
        const OPEN_CM2: f64 = 0.3;
        const HAIRLINE_CM2: f64 = 0.01;
        let voices = Voices::read(&voices_file()).unwrap();
        let home = synthesis_home();
        if !std::path::Path::new(&voices.file(&home, "JD2").unwrap()).exists() {
            eprintln!("skipped: JD2's file is not on this machine ({home})");
            return;
        }
        let mut tract = Speaker::read(&voices.file(&home, "JD2").unwrap()).unwrap().tract;
        let shape = tract.shape("a").unwrap();
        tract.calculate(&shape);
        let tube = tract.tube();
        let below = |r: Vec<f64>| r.into_iter().filter(|f| *f < BELOW_HZ).collect::<Vec<_>>();
        let held = |area: f64| GlottisSections { lengths_cm: SHUT_GLOTTIS.lengths_cm, areas_cm2: [area; 2] };
        let shut = below(resonances_fine(&tube, BELOW_HZ));
        assert_eq!(shut, below(resonances_fine_through(&tube, BELOW_HZ, &SHUT_GLOTTIS)));
        let open = below(resonances_fine_through(&tube, BELOW_HZ, &held(OPEN_CM2)));
        assert!(open.len() > shut.len(), "shut {shut:?}, open {open:?}");
        let hairline = below(resonances_fine_through(&tube, BELOW_HZ, &held(HAIRLINE_CM2)));
        assert_eq!(hairline.len(), shut.len(), "shut {shut:?}, a hairline {hairline:?}");
        assert!(hairline.iter().zip(&shut).all(|(h, s)| (h - s).abs() <= step_hz()), "shut {shut:?}, a hairline {hairline:?}");
    }
}
