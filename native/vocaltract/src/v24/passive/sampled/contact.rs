/*! Unilateral contact between supraglottal folds. Test all
slit volumes after a trial step of the air and the true folds. When
one or more would be negative, solve for constant outward pressures
on that step, in dPa. Each pressure vanishes at an open slit and
each loaded slit ends at zero volume, to roundoff. */
use super::*;
use crate::v24::masses::{Exchanged, Masses, EXCHANGE_MOST_ROUNDS, EXCHANGE_NEWTON_STEP};

type Pair = [f64; PAIR];

/** Solve the two-contact linear problem. Columns give changes
in both slit volumes per unit pressure at one margin. Test free,
single-contact and double-contact solutions in that order. */
fn pressures(at_zero: Pair, columns: [Pair; PAIR]) -> Option<Pair> {
    let [[a, c], [b, d]] = columns;
    let [x, y] = at_zero;
    if x >= 0. && y >= 0. { return Some([0.; PAIR]) }
    for j in 0..PAIR {
        let k = 1 - j;
        let p = -at_zero[j] / columns[j][j];
        if p.is_finite() && p >= 0. && at_zero[k] + columns[j][k] * p >= 0. {
            let mut active = [0.; PAIR];
            active[j] = p;
            return Some(active)
        }
    }
    let det = a * d - b * c;
    let p = [(b * y - d * x) / det, (c * x - a * y) / det];
    p.iter().all(|v| v.is_finite() && *v >= 0.).then_some(p)
}

/** Two slits give four possible contacts. At a loaded margin
solve for zero volume. At an open margin solve for zero pressure
and check that the other reactions leave it open. The columns
include transmission through the duct and true folds. */
fn reactions<const N: usize>(at_zero: [f64; N], columns: [[f64; N]; N]) -> Option<[f64; N]> {
    if N == PAIR {
        let pair = pressures([at_zero[0], at_zero[1]], std::array::from_fn(|j| [columns[j][0], columns[j][1]]))?;
        return Some(std::array::from_fn(|i| pair[i]))
    }
    for mask in 0..1_usize << N {
        let active = |i: usize| mask & (1 << i) != 0;
        let rows = std::array::from_fn(|i| std::array::from_fn(|j| {
            if active(i) { columns[j][i] } else if i == j { 1. } else { 0. }
        }));
        let rhs = std::array::from_fn(|i| if active(i) { -at_zero[i] } else { 0. });
        let p = crate::v24::masses::solve_small::<N>(rows, rhs, true);
        if (0..N).all(|i| p[i].is_finite() && p[i] >= 0. &&
            (active(i) || at_zero[i] + (0..N).map(|j| columns[j][i] * p[j]).sum::<f64>() >= 0.)) {
            return Some(p);
        }
    }
    None
}

/** Newton iteration on the final volumes. The pressure scale is
that for a free wall to sweep its own space in one step from rest.
Probe the coupled step, including the change to the true glottis.
Aim one rounding tolerance above zero to avoid negative areas. */
fn resolve<T, const N: usize>(initial: (T, [f64; N]), scale: [f64; N], tolerance: [f64; N], mut trial: impl FnMut([f64; N]) -> (T, [f64; N])) -> (T, [f64; N], bool) {
    let (mut state, mut gap) = initial;
    let mut p = [0.; N];
    for _ in 0..EXCHANGE_MOST_ROUNDS as usize {
        if (0..N).all(|i| gap[i] >= 0. && (p[i] == 0. || gap[i] <= TWO * tolerance[i])) {
            return (state, p, true)
        }
        let columns: [[f64; N]; N] = std::array::from_fn(|j| {
            let mut q = p;
            q[j] += (p[j] + scale[j]) * EXCHANGE_NEWTON_STEP;
            let (_, shifted) = trial(q);
            std::array::from_fn(|i| (shifted[i] - gap[i]) / (q[j] - p[j]))
        });
        let at_zero = std::array::from_fn(|i| (0..N).fold(gap[i] - tolerance[i], |x, j| x - columns[j][i] * p[j]));
        let Some(next) = reactions(at_zero, columns) else { break };
        if next == p { break }
        p = next;
        (state, gap) = trial(p);
    }
    (trial(p).0, p, false)
}

impl Sampling {
    /** The same glottal passage, sunk volumes and centred flow as
    end_sampled. The upper root determines all slit walls. */
    fn upper_root(&self, model: &PassiveModel, moved: &Exchanged) -> Complex {
        let g = &moved.geometry;
        let [a, b] = g.areas.map(|x| x.max(MIN_AREA_CM2));
        let mass = AMBIENT_DENSITY_CGS * (g.lengths[0] / a + g.lengths[1] / b);
        let met = self.nodes.expect("sampled airway");
        let meeting = met.meet(1. / mass, 0., model.pi[model.glottis_edge], moved.sunk, [0.; TRIPLE]);
        self.at_root(met, 1, -meeting.flow(moved.edge.centred), moved.sunk[1])
    }
}

impl PassiveModel {
    /** Both a prescribed glottis and vibrating folds meet the same
    unilateral constraint. A retry returns the full new solution at
    the glottis and, for the wall prediction, the upper root pressure. */
    pub(super) fn contact_step<T>(&mut self, step: &mut Sampling, first: T, root: Complex,
        retry: impl FnMut(&Sampling, &PassiveModel, Nodes) -> (T, Complex)) -> T {
        match self.slits.len() {
            1 => self.contact_at::<T, PAIR>(step, first, root, retry),
            PAIR => self.contact_at::<T, QUADRUPLE>(step, first, root, retry),
            _ => unreachable!("one or two active slits"),
        }
    }

    fn contact_at<T, const N: usize>(&mut self, step: &mut Sampling, first: T, root: Complex,
        mut retry: impl FnMut(&Sampling, &PassiveModel, Nodes) -> (T, Complex)) -> T {
        let gap = step.tree.slit_volumes::<N>(self, root);
        if gap.iter().all(|&g| g >= 0.) { return first }
        let margins: [_; N] = std::array::from_fn(|i| self.slits[i / PAIR].margins[i % PAIR]);
        let volume = margins.map(|s| s.length(self) * self.laid_a[s.element] + self.q[s.spring].abs() + s.compressed.abs());
        let tolerance = volume.map(|a| EIGHT * f64::EPSILON * a);
        let scale = std::array::from_fn(|j| {
            let m = margins[j];
            let bulk = TWO * self.mu[m.edge] * volume[j] / step.h.powi(2);
            match self.slits[j / PAIR].normal(self, m) {
                Some(c) => bulk.min(volume[j] * (c.stiffness + c.damping / step.h)),
                None => bulk,
            }
        });
        let (solution, pressure, met) = resolve((first, gap), scale, tolerance, |pressure| {
            let nodes = step.air_nodes(self, &pressure);
            step.nodes = Some(nodes);
            let (solved, upper) = retry(step, self, nodes);
            (solved, step.tree.slit_volumes(self, upper))
        });
        for (slit, p) in self.slits.iter_mut().zip(pressure.chunks_exact(PAIR)) {
            slit.stop.pressure.copy_from_slice(p);
            if !met { slit.stop.report.unresolved += 1; }
        }
        solution
    }

    /** Advance just one history. The measured law and calibration
    tables stay with the voice. A contact iteration restarts only
    the moving tissue, including its stress and pitch history. */
    pub(crate) fn fold_step(&mut self, m: &mut Masses, air: &GlottisAir, run: impl Fn(&mut Masses, &GlottisAir) -> Exchanged) -> Exchanged {
        if self.slits.is_empty() { return run(m, air) }
        let (law, map) = (m.measured.take(), m.map.take());
        let seed = m.clone();
        (m.measured, m.map) = (law, map);
        let first = run(m, air);
        let mut step = self.sampling.take().expect("supraglottal motion needs the sampled solver");
        let root = step.upper_root(self, &first);
        let solution = self.contact_step(&mut step, first, root, |step, model, nodes| {
            let changed = GlottisAir { now: nodes.free.map(|p| step.read.mean(p)), nodes: Some(nodes), ..*air };
            let mut restart = seed.clone();
            restart.measured = m.measured.take();
            restart.map = m.map.take();
            *m = restart;
            let moved = run(m, &changed);
            let upper = step.upper_root(model, &moved);
            (moved, upper)
        });
        self.sampling = Some(step);
        solution
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn one_or_both_ventricular_margins_can_stop_and_release() {
        for wanted in [[0., 0.], [0., 750.], [480., 0.], [480., 750.]] {
            let gap = |p: Pair| {
                let [a, b] = [p[0] - wanted[0], p[1] - wanted[1]];
                let mut g = [0.8 * a - 0.3 * b, 0.4 * b - 0.2 * a];
                for i in 0..PAIR {
                    if wanted[i] == 0. { g[i] += 30.; }
                    g[i] *= 1e-9;
                }
                (g, g)
            };
            let (g, p, met) = resolve(gap([0.; PAIR]), [1000.; PAIR], [1e-18; PAIR], gap);
            println!("contact target {wanted:?} dPa solved {p:?} in volumes {g:?} cm³");
            assert!(met);
            for j in 0..PAIR {
                assert!(g[j] >= 0. && (p[j] - wanted[j]).abs() < 1e-7 && p[j] * g[j] < 1e-14);
            }
        }
    }
}
