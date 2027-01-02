/*! Observation and passive modal ports. Propagation does not add another
radiation impedance to a model that already radiates. */
use super::{positive, Ledger};
use crate::arithmetic::{FOUR, HALF, PAIR, TWO};
use std::f64::consts::PI;

/** Causal linear fractional delay. Reserve the second endpoint even at zero delay. */
#[derive(Clone, Debug)]
pub struct Delay {
    samples: Vec<f64>,
    cursor: usize,
    fraction: f64,
}

impl Delay {
    pub fn new(frames: f64) -> Option<Self> {
        if !frames.is_finite() || frames < 0. {
            return None;
        }
        let n = (frames as usize).checked_add(PAIR)?;
        let mut samples = Vec::new();
        samples.try_reserve_exact(n).ok()?;
        samples.resize(n, 0.);
        Some(Self {
            samples,
            cursor: 0,
            fraction: frames.fract(),
        })
    }
    pub fn sample(&mut self, x: f64) -> f64 {
        let n = self.samples.len();
        self.samples[self.cursor] = if x.is_finite() { x } else { 0. };
        self.cursor = (self.cursor + 1) % n;
        let recent = self.samples[(self.cursor + 1) % n];
        (1. - self.fraction) * recent + self.fraction * self.samples[self.cursor]
    }
    pub fn reset(&mut self) {
        self.samples.fill(0.);
        self.cursor = 0;
    }
}

pub struct Radiation {
    paths: Vec<(Delay, f64, f64)>,
}

impl Radiation {
    /**
    Compact source in free space. Pressure in Pa for a volume
    acceleration in m³/s² evaluated at emission time. */
    pub fn monopole(density: f64, distance: f64, acceleration: f64) -> Option<f64> {
        if !positive(density) || !positive(distance) || !acceleration.is_finite() {
            return None;
        }
        let p = density * acceleration / (FOUR * PI * distance);
        p.is_finite().then_some(p)
    }

    /** Coherent delayed monopoles in free space. Distances in m, density in
    kg/m³ and speed in m/s. Avoid near-field and scattering-dominated sites. */
    pub fn new(rate: f64, density: f64, speed: f64, distances: &[f64]) -> Option<Self> {
        if ![rate, density, speed].into_iter().all(positive) {
            return None;
        }
        let mut paths = Vec::new();
        for &r in distances {
            if !positive(r) {
                return None;
            }
            paths.push((
                Delay::new(rate * r / speed)?,
                Self::monopole(density, r, rate)?,
                0.,
            ));
        }
        Some(Self { paths })
    }
    pub fn pressure(&mut self, flows: &[f64]) -> Option<f64> {
        if flows.len() != self.paths.len() || flows.iter().any(|x| !x.is_finite()) {
            return None;
        }
        Some(
            self.paths
                .iter_mut()
                .zip(flows)
                .map(|((delay, gain, last), &u)| {
                    let flow = delay.sample(u);
                    *gain * (flow - std::mem::replace(last, flow))
                })
                .sum(),
        )
    }
}

#[derive(Clone, Copy, Debug)]
pub struct Mode<const N: usize> {
    pub mass: f64,
    pub damping: f64,
    pub stiffness: f64,
    pub shape: [f64; N],
}

/** Congruent modal projection. Each retained mode couples to *all* ports
with identical injection and sensing rows. Retaining a subset preserves
nonnegative work, but accuracy still needs a transfer comparison. */
#[derive(Clone)]
pub struct Modal<const N: usize> {
    dt: f64,
    modes: Vec<(Mode<N>, f64, f64)>,
}

pub struct Motion<const N: usize> {
    pub velocity: [f64; N],
    pub acceleration: [f64; N],
    pub work: Ledger,
}

impl<const N: usize> Modal<N> {
    pub fn new(rate: f64, modes: &[Mode<N>]) -> Option<Self> {
        if !positive(rate)
            || modes.is_empty()
            || modes.iter().any(|m| {
                !positive(m.mass)
                    || ![m.damping, m.stiffness]
                        .iter()
                        .all(|x| x.is_finite() && *x >= 0.)
                    || m.shape.iter().any(|x| !x.is_finite())
            })
        {
            return None;
        }
        Some(Self {
            dt: rate.recip(),
            modes: modes.iter().map(|&m| (m, 0., 0.)).collect(),
        })
    }
    pub fn step(&mut self, force: [f64; N]) -> Option<Motion<N>> {
        if force.iter().any(|x| !x.is_finite()) {
            return None;
        }
        let h = self.dt;
        let mut out = Motion {
            velocity: [0.; N],
            acceleration: [0.; N],
            work: Ledger::default(),
        };
        for (m, x, v) in &mut self.modes {
            let f = m.shape.iter().zip(force).map(|(s, f)| s * f).sum::<f64>();
            let inertia = TWO * m.mass / h;
            let speed = (f + inertia * *v - m.stiffness * *x)
                / (inertia + m.damping + HALF * h * m.stiffness);
            let a = TWO * (speed - *v) / h;
            for (j, s) in m.shape.iter().enumerate() {
                out.velocity[j] += s * speed;
                out.acceleration[j] += s * a;
            }
            out.work.change += h * speed * (m.mass * a + m.stiffness * (*x + HALF * h * speed));
            out.work.losses += h * m.damping * speed * speed;
            *x += h * speed;
            *v = TWO * speed - *v;
        }
        out.work.delivered = -h
            * out
                .velocity
                .iter()
                .zip(force)
                .map(|(v, f)| v * f)
                .sum::<f64>();
        Some(out)
    }
}

/** Forward skin impedance at a subglottal section. The tube has already
propagated pressure to this site. Mass includes the contact sensor. This
one-way observation does not feed tissue motion back into the airway. */
pub struct Contact {
    area: f64,
    skin: Modal<1>,
}
impl Contact {
    pub fn new(rate: f64, area: f64, mass: f64, damping: f64, stiffness: f64) -> Option<Self> {
        if !positive(area) {
            return None;
        }
        Some(Self {
            area,
            skin: Modal::new(
                rate,
                &[Mode {
                    mass,
                    damping,
                    stiffness,
                    shape: [1.],
                }],
            )?,
        })
    }
    pub fn acceleration(&mut self, pressure: f64) -> Option<f64> {
        Some(self.skin.step([pressure * self.area])?.acceleration[0])
    }
}

/** A collocated force stencil for staggered velocities and diagonal masses.
Weights are shape samples for a force or signed areas for a pressure.
Use after the free velocity update. The power port uses the mean velocity
across this impulse. The host scheme still owns its fields and CFL bound. */
pub struct Stencil<const N: usize> {
    cells: [usize; N],
    weights: [f64; N],
    increment: [f64; N],
    mobility: f64,
}

impl<const N: usize> Stencil<N> {
    pub fn new(rate: f64, mass: &[f64], cells: [usize; N], weights: [f64; N]) -> Option<Self> {
        if !positive(rate) {
            return None;
        }
        let mut increment = [0.; N];
        let mut mobility = 0.;
        for (i, &cell) in cells.iter().enumerate() {
            let m = *mass.get(cell)?;
            if !positive(m) || cells[..i].contains(&cell) || !weights[i].is_finite() {
                return None;
            }
            increment[i] = weights[i] / m / rate;
            mobility += HALF * weights[i] * increment[i];
        }
        positive(mobility).then_some(Self {
            cells,
            weights,
            increment,
            mobility,
        })
    }

    pub fn read(&self, velocities: &[f64]) -> Option<f64> {
        let mut flow = 0.;
        for (i, &cell) in self.cells.iter().enumerate() {
            flow += self.weights[i] * velocities.get(cell)?;
        }
        flow.is_finite().then_some(flow)
    }

    pub fn exchange(&self, velocities: &mut [f64], drive: super::Drive) -> Option<super::Port> {
        let port = drive.solve(self.read(velocities)?, self.mobility);
        let next: [f64; N] =
            std::array::from_fn(|i| velocities[self.cells[i]] + self.increment[i] * port.effort);
        if !port.power().is_finite() || next.iter().any(|v| !v.is_finite()) {
            return None;
        }
        for (i, &cell) in self.cells.iter().enumerate() {
            velocities[cell] = next[i];
        }
        Some(port)
    }
}
