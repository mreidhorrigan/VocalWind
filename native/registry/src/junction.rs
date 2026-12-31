/*!
    A tone hole's junction in the engine's scheme, its coefficients from its masses as its hole stands (OpenWInD's
    tjunction.py TemporalJunction._precompute_constants: Step = M_Jdt^-1 M_J, Infl = -dt/2 M_Jdt^-1 T_J, M_Jdt = M_J +
    dt^2/4 T_J diag(2 alpha/dt) T_J^t). Its masses: its hole's shunt mass, and the share of its series mass the bore beside
    it did not take -- the bore took the least of its shut and its open (native/openwind-maker make.rs), so that what is
    left is never negative and its mass matrix is never indefinite -- that share the shut one's and the open one's in its
    opening: m11 = m_s + m_a / 4, m12 = m_s - m_a / 4 on its two flows. Two holes joined as one cross (make.rs crossed)
    carry each hole's share on its own mean flow through it, the slice's flow between them its own mass.

    As its hole opens or shuts, a share grows or falls. What air leaves a share leaves with its motion, so that the flows
    stand as they were; what air comes into one comes at rest, and the flows that take it up keep their momentum. So what
    moves a hole never gives its joint energy. Its flows kept as they stood both ways, a share that grew was given its
    energy from nowhere, that of the lightest one, nothing at one end of its hole's travel, without bound: a phrase
    slurred fast ran away (KNOWN_ISSUES MB-WIND-032).

    A T-joint's block: Step (4), Infl (6), its flows (2), its shunt mass, its series share shut and open, its step, its
    opening. A cross's: Step (9), Infl (12), its flows (3), its two shunt masses and its slice's, each hole's series
    share shut and open, its step, its two openings. */

use crate::arithmetic::{FOUR, PAIR, THREE, TWO};

/// A T-joint's block's length, and where its masses, step and opening lie in it.
pub const TJOINT_BLOCK: usize = 17;
pub const TJOINT_MASSES: usize = 12;
pub const TJOINT_DT: usize = 15;
pub const TJOINT_OPENING: usize = 16;
/// Where a T-joint's series share shut and open lie, after its shunt mass.
const TJOINT_SERIES_SHUT: usize = TJOINT_MASSES + 1;
const TJOINT_SERIES_OPEN: usize = TJOINT_MASSES + PAIR;

/// A cross's block's length, and where its masses, step and openings lie in it.
pub const CROSS_BLOCK: usize = 34;
pub const CROSS_MASSES: usize = 24;
/// Where a cross's holes' series shares lie, after its two shunt masses and its slice's.
const CROSS_SERIES: usize = CROSS_MASSES + CROSS_FLOWS;
pub const CROSS_DT: usize = 31;
pub const CROSS_OPENING: usize = 32;

/**
    A T-joint's pipes (the bore in, the bore out, its hole) and its flows; a cross's pipes (the bore in, the bore out,
    the upstream hole, the downstream one) and its flows. */
pub const TJOINT_PIPES: usize = THREE as usize;
pub const TJOINT_FLOWS: usize = TJOINT_PIPES - 1;
pub const CROSS_PIPES: usize = FOUR as usize;
pub const CROSS_FLOWS: usize = CROSS_PIPES - 1;
/**
    Where in a block its Infl begins, after its Step, a flow's row a flow's column; and its Infl's length, a flow's row a
    pipe's column. */
pub const TJOINT_STEP: usize = TJOINT_FLOWS * TJOINT_FLOWS;
const TJOINT_INFL: usize = TJOINT_FLOWS * TJOINT_PIPES;
pub const CROSS_STEP: usize = CROSS_FLOWS * CROSS_FLOWS;
pub const TJOINT_GAMMA: usize = TJOINT_STEP + TJOINT_INFL;
pub const CROSS_GAMMA: usize = CROSS_STEP + CROSS_FLOWS * CROSS_PIPES;
/// The scheme's half step, dt / 2, and its square's power: its M_Jdt's dt^2 / 4 and diag(2 alpha / dt).
const HALF_STEP: f64 = TWO;
const SQUARED: f64 = TWO;
const HALF_STEP_SQUARED: f64 = HALF_STEP * HALF_STEP;
/// A series mass's share on each of its two flows, a quarter: m_s +- m_a / 4, m_a / 2 on their difference.
const ON_A_FLOW: f64 = FOUR;

/** Junctions with one flow. The discontinuity has two ends and a
persistent flow after its Step and Infl. The switch has three ends,
zero series mass and a variable transmission. */
pub const PIPE_ENDS: usize = PAIR;
pub const SWITCH_PIPES: usize = THREE as usize;
pub const S_PHI: usize = 0;
pub const S_DT: usize = S_PHI + 1;
pub const S_INFL: usize = S_DT + 1;
pub const SWITCH_BLOCK: usize = S_INFL + SWITCH_PIPES;
pub const DISCONTINUITY_GAMMA: usize = 1 + PIPE_ENDS;
pub const DISCONTINUITY_BLOCK: usize = DISCONTINUITY_GAMMA + 1;

/** One row of the step or pressure matrix, summed in pipe order. */
#[inline(always)]
pub fn project(row: &[f64], input: &[f64]) -> f64 {
    debug_assert_eq!(row.len(), input.len());
    row.iter().zip(input).map(|(a, b)| a * b).sum()
}

/** Advance a discontinuity, T-joint or cross. The matrix layout in each
    block is Step, Infl, gamma. All midpoint flows use the old gamma.
    A switch has no inertia, so only the pressure projection applies. */
#[inline(always)]
pub fn advance<const FLOWS: usize, const PIPES: usize>(block: &mut [f64], pressure: [f64; PIPES]) -> [f64; FLOWS] {
    let (step, rest) = block.split_at_mut(FLOWS * FLOWS);
    let (influence, rest) = rest.split_at_mut(FLOWS * PIPES);
    let previous = &mut rest[..FLOWS];
    let middle = std::array::from_fn(|r| {
        project(&step[r * FLOWS..(r + 1) * FLOWS], previous)
            + project(&influence[r * PIPES..(r + 1) * PIPES], &pressure)
    });
    for (last, &now) in previous.iter_mut().zip(&middle) {
        *last = TWO * now - *last;
    }
    middle
}

/** TemporalJunctionDiscontinuity and TemporalJunctionSwitch in
OpenWInD's tjunction.py. Preserve the end order and intermediate
rounding of T diag(2 alpha/dt) T^t. */
#[inline]
fn single<const N: usize>(dt: f64, mass: f64, alpha: [f64; N], t: [f64; N]) -> (f64, [f64; N]) {
    let mut product = 0.0;
    for (a, factor) in alpha.into_iter().zip(t) {
        product += factor * (1.0 / (dt / (HALF_STEP * a))) * factor;
    }
    let inv = 1.0 / (mass + dt * dt / HALF_STEP_SQUARED * product);
    let c = -dt / HALF_STEP * inv;
    (inv * mass, t.map(|factor| c * factor))
}

/** Two pipes joined with nothing between them: the flow from one to the other for a unit of the pressure between them, each
    end meeting `alpha` of its own flow within the step. */
#[inline]
pub fn simple(alpha: [f64; PIPE_ENDS]) -> f64 {
    1.0 / (alpha[0] + alpha[1])
}

#[inline]
pub fn discontinuity(dt: f64, mass: f64, alpha: [f64; PIPE_ENDS]) -> [f64; DISCONTINUITY_GAMMA] {
    let (step, [left, right]) = single(dt, mass, alpha, [-1.0, 1.0]);
    [step, left, right]
}

pub fn mass_from_block(dt: f64, block: &[f64]) -> f64 {
    let step = block[0];
    let inverse = -HALF_STEP * block[DISCONTINUITY_GAMMA - 1] / dt;
    if step == 0.0 { 0.0 } else { step / inverse }
}

#[inline]
pub fn switch_shares(phi: f64) -> [f64; SWITCH_PIPES] {
    [1.0, -phi, phi - 1.0]
}

#[inline]
pub fn switch_coefficients(block: &mut [f64], alpha: [f64; SWITCH_PIPES]) {
    let (_, influence) = single(block[S_DT], 0.0, alpha, switch_shares(block[S_PHI]));
    block[S_INFL..SWITCH_BLOCK].copy_from_slice(&influence);
}

/// A series share at `opening`, from its shut and its open.
fn share(shut: f64, open: f64, opening: f64) -> f64 {
    shut + opening * (open - shut)
}

/** A T-joint's opening moved to `opening` in its block `b`, its flows as its air takes it (the module's: its series share is
    on their difference), and its Step and Infl there set. */
pub fn tjoint_moved(b: &mut [f64], alpha: [f64; TJOINT_PIPES], opening: f64) {
    let series = |b: &[f64]| share(b[TJOINT_SERIES_SHUT], b[TJOINT_SERIES_OPEN], b[TJOINT_OPENING]);
    let stood = series(b);
    b[TJOINT_OPENING] = opening;
    let stands = series(b);
    if stands > stood {
        let [left, right] = std::array::from_fn(|k| b[TJOINT_GAMMA + k]);
        let (through, across) = (left + right, (left - right) * (stood / stands));
        (b[TJOINT_GAMMA], b[TJOINT_GAMMA + 1]) = ((through + across) / TWO, (through - across) / TWO);
    }
    tjoint(b, alpha);
}

/// A T-joint's Step and Infl set in its block `b` from its masses, step and opening there, its ends' alphas `alpha`.
pub fn tjoint(b: &mut [f64], alpha: [f64; TJOINT_PIPES]) {
    let m_s = b[TJOINT_MASSES];
    let m_a = share(b[TJOINT_SERIES_SHUT], b[TJOINT_SERIES_OPEN], b[TJOINT_OPENING]);
    let (m11, m12) = (m_s + m_a / ON_A_FLOW, m_s - m_a / ON_A_FLOW);
    let dt = b[TJOINT_DT];
    let inv_end = alpha.map(|a| 1.0 / (dt / (HALF_STEP * a)));
    let kdt = dt.powf(SQUARED) / HALF_STEP_SQUARED;
    let mjdt = [m11 + kdt * (inv_end[0] + inv_end[2]), m12 + kdt * inv_end[2], m12 + kdt * inv_end[2], m11 + kdt * (inv_end[1] + inv_end[2])];
    let det = mjdt[0] * mjdt[3] - mjdt[1] * mjdt[2];
    let inv = [[mjdt[3] / det, -mjdt[1] / det], [-mjdt[2] / det, mjdt[0] / det]];
    let step = [inv[0][1].mul_add(m12, inv[0][0] * m11), inv[0][1].mul_add(m11, inv[0][0] * m12), inv[1][1].mul_add(m12, inv[1][0] * m11), inv[1][1].mul_add(m11, inv[1][0] * m12)];
    let x = |i: usize, j: usize| -dt / HALF_STEP * inv[i][j];
    let infl = [x(0, 0), x(0, 1), -x(0, 0) - x(0, 1), x(1, 0), x(1, 1), -x(1, 0) - x(1, 1)];
    b[..TJOINT_STEP].copy_from_slice(&step);
    b[TJOINT_STEP..TJOINT_GAMMA].copy_from_slice(&infl);
}

/// A cross's two holes' series shares at the openings in its block `b`.
fn cross_series(b: &[f64]) -> [f64; PAIR] {
    let [shut_a, open_a, shut_b, open_b] = std::array::from_fn(|k| b[CROSS_SERIES + k]);
    [share(shut_a, open_a, b[CROSS_OPENING]), share(shut_b, open_b, b[CROSS_OPENING + 1])]
}

/// A cross's masses on its flows, of its block `b`, its holes' series shares `series`.
fn cross_masses(b: &[f64], series: [f64; PAIR]) -> [[f64; CROSS_FLOWS]; CROSS_FLOWS] {
    let ([ma, mb, slice], [da, db]) = (std::array::from_fn(|k| b[CROSS_MASSES + k]), series.map(|share| share / ON_A_FLOW));
    [[ma + da, ma - da, 0.0], [ma - da, slice + ma + mb + da + db, db - mb], [0.0, db - mb, mb + db]]
}

/** A cross's openings moved to `openings` in its block `b`, its flows as its air takes it (the module's: first what leaves
    either hole's share, then what comes), and its Step and Infl there set. */
pub fn cross_moved(b: &mut [f64], alpha: [f64; CROSS_PIPES], openings: [f64; PAIR]) {
    let stood = cross_series(b);
    b[CROSS_OPENING..CROSS_BLOCK].copy_from_slice(&openings);
    let stands = cross_series(b);
    if stands.iter().zip(&stood).any(|(now, then)| now > then) {
        let flows: [f64; CROSS_FLOWS] = std::array::from_fn(|k| b[CROSS_GAMMA + k]);
        let left = cross_masses(b, std::array::from_fn(|k| stands[k].min(stood[k]))).map(|row| project(&row, &flows));
        let taken = inverse3(cross_masses(b, stands)).map(|row| project(&row, &left));
        b[CROSS_GAMMA..CROSS_MASSES].copy_from_slice(&taken);
    }
    cross(b, alpha);
}

/**
    A cross's Step and Infl set in its block `b` from its masses, step and openings there, its ends' alphas `alpha` (the
    bore in, the bore out, the upstream hole, the downstream one). */
pub fn cross(b: &mut [f64], alpha: [f64; CROSS_PIPES]) {
    let m_j = cross_masses(b, cross_series(b));
    let t = [[1.0, 0.0, -1.0, 0.0], [0.0, 0.0, -1.0, 1.0], [0.0, 1.0, 0.0, -1.0]];
    let dt = b[CROSS_DT];
    let kdt = dt.powf(SQUARED) / HALF_STEP_SQUARED;
    let mjdt: [[f64; CROSS_FLOWS]; CROSS_FLOWS] = std::array::from_fn(|i| std::array::from_fn(|j| m_j[i][j] + kdt * (0..CROSS_PIPES).map(|k| t[i][k] * HALF_STEP * alpha[k] / dt * t[j][k]).sum::<f64>()));
    let inv = inverse3(mjdt);
    for i in 0..CROSS_FLOWS {
        for j in 0..CROSS_FLOWS {
            b[CROSS_FLOWS * i + j] = (0..CROSS_FLOWS).map(|k| inv[i][k] * m_j[k][j]).sum();
        }
        for j in 0..CROSS_PIPES {
            b[CROSS_STEP + CROSS_PIPES * i + j] = (0..CROSS_FLOWS).map(|k| -dt / HALF_STEP * inv[i][k] * t[k][j]).sum();
        }
    }
}

/// A cross's flows' 3 by 3 matrix's inverse, by its cofactors.
fn inverse3(m: [[f64; CROSS_FLOWS]; CROSS_FLOWS]) -> [[f64; CROSS_FLOWS]; CROSS_FLOWS] {
    let c = |i: usize, j: usize| {
        let (r0, r1, c0, c1) = ((i + 1) % CROSS_FLOWS, (i + CROSS_FLOWS - 1) % CROSS_FLOWS, (j + 1) % CROSS_FLOWS, (j + CROSS_FLOWS - 1) % CROSS_FLOWS);
        m[r0][c0] * m[r1][c1] - m[r0][c1] * m[r1][c0]
    };
    let det = (0..CROSS_FLOWS).map(|j| m[0][j] * c(0, j)).sum::<f64>();
    std::array::from_fn(|i| std::array::from_fn(|j| c(j, i) / det))
}

#[cfg(test)]
mod tests {
    use super::*;

    /** However its holes move, a joint's flows hold no more than they held, whatever they were; and where no air leaves it
        they keep their momentum. */
    #[test]
    fn what_moves_a_hole_gives_its_joint_nothing() {
        let travel = [0.0, 1e-6, 0.3, 0.31, 1.0, 0.9, 0.0, 1.0, 0.5, 0.0, 1.0];
        let flow = |k: usize, n: usize| ((3 * k + n) as f64 + 0.5).sin() * 1e-3;
        for [shut, open] in [[40.0, 0.0], [0.0, 25.0], [40.0, 10.0]] {
            let mut t = vec![0.0; TJOINT_BLOCK];
            t[TJOINT_MASSES..TJOINT_DT].copy_from_slice(&[120.0, shut, open]);
            t[TJOINT_DT] = 1e-5;
            for (k, phi) in travel.into_iter().enumerate() {
                (0..TJOINT_FLOWS).for_each(|n| t[TJOINT_GAMMA + n] = flow(k, n));
                let parts = |t: &[f64]| {
                    let (through, across) = (t[TJOINT_GAMMA] + t[TJOINT_GAMMA + 1], t[TJOINT_GAMMA] - t[TJOINT_GAMMA + 1]);
                    let series = shut + t[TJOINT_OPENING] * (open - shut);
                    (120.0 * through * through + series / 4.0 * across * across, series, through, series * across)
                };
                let (held, stood, through, across) = parts(&t);
                tjoint_moved(&mut t, [3e-6, 2e-6, 5e-6], phi);
                let (holds, stands, on, still) = parts(&t);
                assert!(holds <= held * (1.0 + 1e-12) && (on - through).abs() < 1e-15, "{shut} {open} {phi}: {held} -> {holds}");
                assert!(stands < stood || (still - across).abs() < 1e-14, "{shut} {open} {phi}: its momentum {across} -> {still}");
            }
        }
        let mut c = vec![0.0; CROSS_BLOCK];
        c[CROSS_MASSES..CROSS_DT].copy_from_slice(&[120.0, 90.0, 30.0, 40.0, 0.0, 0.0, 25.0]);
        c[CROSS_DT] = 1e-5;
        for (k, one) in travel.into_iter().enumerate() {
            for (l, other) in travel.into_iter().enumerate() {
                (0..CROSS_FLOWS).for_each(|n| c[CROSS_GAMMA + n] = flow(k * travel.len() + l, n));
                let of = |c: &[f64]| {
                    let (x, series) = (&c[CROSS_GAMMA..CROSS_MASSES], cross_series(c));
                    let momentum = cross_masses(c, series).map(|row| project(&row, x));
                    (project(x, &momentum), series, momentum)
                };
                let (held, stood, before) = of(&c);
                cross_moved(&mut c, [3e-6, 2e-6, 5e-6, 4e-6], [one, other]);
                let (holds, stands, after) = of(&c);
                assert!(holds <= held * (1.0 + 1e-12), "{one} {other}: {held} -> {holds}");
                let grew = stands.iter().zip(&stood).all(|(now, then)| now >= then);
                assert!(!grew || before.iter().zip(&after).all(|(a, b)| (a - b).abs() < 1e-13), "{one} {other}: {before:?} -> {after:?}");
            }
        }
    }

    /**
        A T-joint and a cross at rest in their scheme: Step M_Jdt^-1 M_J and Infl -dt/2 M_Jdt^-1 T_J, so M_Jdt Step = M_J
        and M_Jdt Infl = -dt/2 T_J; the T-joint's series share on its flows' difference, its mass matrix's eigenvalues
        2 m_s and m_a / 2; a cross's each hole's on its own mean flow, its mass matrix positive at every opening. */
    #[test]
    fn its_coefficients_solve_its_scheme() {
        let alpha = [3.0e-6, 2.0e-6, 5.0e-6, 4.0e-6];
        let dt = 1.0e-5;
        let mut t = vec![0.0; TJOINT_BLOCK];
        t[TJOINT_MASSES..TJOINT_MASSES + 3].copy_from_slice(&[120.0, 40.0, 10.0]);
        t[TJOINT_DT] = dt;
        t[TJOINT_OPENING] = 0.25;
        tjoint(&mut t, [alpha[0], alpha[1], alpha[2]]);
        let m_a = 40.0 + 0.25 * (10.0 - 40.0);
        let m = [[120.0 + m_a / 4.0, 120.0 - m_a / 4.0], [120.0 - m_a / 4.0, 120.0 + m_a / 4.0]];
        let g = [2.0 * alpha[0] / dt, 2.0 * alpha[1] / dt, 2.0 * alpha[2] / dt];
        let tj = [[1.0, 0.0, -1.0], [0.0, 1.0, -1.0]];
        let mjdt: [[f64; 2]; 2] = std::array::from_fn(|i| std::array::from_fn(|j| m[i][j] + dt * dt / 4.0 * (0..3).map(|k| tj[i][k] * g[k] * tj[j][k]).sum::<f64>()));
        for i in 0..2 {
            for j in 0..2 {
                let got: f64 = (0..2).map(|k| mjdt[i][k] * t[2 * k + j]).sum();
                assert!((got - m[i][j]).abs() < 1e-9 * m[i][j].abs().max(1.0), "{i} {j} {got}");
            }
            for j in 0..3 {
                let got: f64 = (0..2).map(|k| mjdt[i][k] * t[4 + 3 * k + j]).sum();
                assert!((got + dt / 2.0 * tj[i][j]).abs() < 1e-15, "{i} {j} {got}");
            }
        }
        let mut c = vec![0.0; CROSS_BLOCK];
        c[CROSS_MASSES..CROSS_MASSES + 7].copy_from_slice(&[120.0, 90.0, 30.0, 40.0, 10.0, 0.0, 25.0]);
        c[CROSS_DT] = dt;
        for (pa, pb) in [(0.0, 0.0), (1.0, 0.0), (0.0, 1.0), (1.0, 1.0), (0.5, 0.25)] {
            c[CROSS_OPENING] = pa;
            c[CROSS_OPENING + 1] = pb;
            cross(&mut c, alpha);
            let (da, db) = ((40.0 + pa * (10.0 - 40.0)) / 4.0, (pb * 25.0) / 4.0);
            let m = [[120.0 + da, 120.0 - da, 0.0], [120.0 - da, 30.0 + 120.0 + 90.0 + da + db, db - 90.0], [0.0, db - 90.0, 90.0 + db]];
            let x = [0.3, -1.1, 0.7];
            let energy: f64 = (0..3).map(|i| (0..3).map(|j| x[i] * m[i][j] * x[j]).sum::<f64>()).sum();
            let by_flows = 120.0 * (x[0] + x[1]).powi(2) + 90.0 * (x[1] - x[2]).powi(2) + 30.0 * x[1] * x[1] + da * (x[0] - x[1]).powi(2) + db * (x[1] + x[2]).powi(2);
            assert!((energy - by_flows).abs() < 1e-9);
            let tc = [[1.0, 0.0, -1.0, 0.0], [0.0, 0.0, -1.0, 1.0], [0.0, 1.0, 0.0, -1.0]];
            let ga: Vec<f64> = alpha.iter().map(|a| 2.0 * a / dt).collect();
            let mjdt: [[f64; 3]; 3] = std::array::from_fn(|i| std::array::from_fn(|j| m[i][j] + dt * dt / 4.0 * (0..4).map(|k| tc[i][k] * ga[k] * tc[j][k]).sum::<f64>()));
            for i in 0..3 {
                for j in 0..3 {
                    let got: f64 = (0..3).map(|k| mjdt[i][k] * c[3 * k + j]).sum();
                    assert!((got - m[i][j]).abs() < 1e-9 * m[i][j].abs().max(1.0), "{pa} {pb}: {i} {j} {got}");
                }
            }
        }
    }
}
