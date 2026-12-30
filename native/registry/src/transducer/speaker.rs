/*! Midpoint electrodynamic diaphragm with two simultaneous acoustic loads.
The nonlinear suspension is an optional conservative travel stop. Its divided
difference is exact even at zero velocity. The motor is reciprocal and linear. */
use super::{positive, Ledger, Port};
use crate::arithmetic::{HALF, TWO};

/** Newton's steps tried beyond the halvings that find a diaphragm's speed against its stop. */
const NEWTON_STEPS: u32 = 6;

#[derive(Clone, Copy, Debug)]
pub struct Motor {
    pub ohms: f64,
    pub henry: f64,
    pub newtons_per_amp: f64,
    pub kg: f64,
    pub damping: f64,
    pub stiffness: f64,
    pub area: f64,
    pub rear_compliance: Option<f64>,
}

/** Optional travel stop in metres. Thermal budget is excess heat in J,
cooling time in s. Current and force limits apply to the coil at both endpoints. */
#[derive(Clone, Copy, Debug)]
pub struct Limits {
    pub volts: f64,
    pub amps: f64,
    pub newtons: f64,
    pub travel: Option<f64>,
    pub heat: f64,
    pub cooling: f64,
}

/** Affine acoustic effort at midpoint, free Pa plus resistance times flow
into that load. A sealed rear compliance is internal and needs no external load. */
#[derive(Clone, Copy, Debug, Default)]
pub struct Load {
    pub free: f64,
    pub resistance: f64,
}

#[derive(Clone, Copy, Debug, Default)]
pub struct Reading {
    pub electrical: Port,
    pub front: Port,
    pub rear: Port,
    pub work: Ledger,
    pub limited: bool,
}

#[derive(Clone, Debug)]
pub struct Speaker {
    motor: Motor,
    limits: Limits,
    dt: f64,
    cooling: f64,
    x: f64,
    v: f64,
    i: f64,
    heat: f64,
    tank: Option<f64>,
    pub audit: super::Audit,
}

impl Speaker {
    pub fn new(rate: f64, motor: Motor, limits: Limits, tank: Option<f64>) -> Option<Self> {
        let m = motor;
        if ![
            rate,
            m.ohms,
            m.henry,
            m.newtons_per_amp,
            m.kg,
            m.stiffness,
            m.area,
            limits.volts,
            limits.amps,
            limits.newtons,
            limits.heat,
            limits.cooling,
        ]
        .into_iter()
        .all(positive)
            || !m.damping.is_finite()
            || m.damping < 0.
            || m.rear_compliance.is_some_and(|c| !positive(c))
            || limits.travel.is_some_and(|x| !positive(x))
            || tank.is_some_and(|e| !e.is_finite() || e < 0.)
        {
            return None;
        }
        Some(Self {
            motor,
            limits,
            dt: rate.recip(),
            cooling: (-rate.recip() / limits.cooling).exp(),
            x: 0.,
            v: 0.,
            i: 0.,
            heat: 0.,
            tank,
            audit: Default::default(),
        })
    }
    pub fn excursion(&self) -> f64 {
        self.x
    }
    pub fn velocity(&self) -> f64 {
        self.v
    }
    pub fn current(&self) -> f64 {
        self.i
    }
    pub fn heat(&self) -> f64 {
        self.heat
    }
    pub fn tank(&self) -> Option<f64> {
        self.tank
    }
    pub fn recharge(&mut self, joules: f64) -> bool {
        if let Some(e) = &mut self.tank {
            if joules >= 0. && (*e + joules).is_finite() {
                *e += joules;
                return true;
            }
        }
        false
    }
    fn back_spring(&self) -> f64 {
        self.motor
            .rear_compliance
            .map_or(0., |c| self.motor.area * self.motor.area / c)
    }
    fn gap(&self, x: f64) -> f64 {
        self.limits
            .travel
            .map_or(1., |stop| 1. - (x / stop) * (x / stop))
    }
    pub fn energy(&self) -> f64 {
        let m = self.motor;
        HALF * (m.henry * self.i * self.i
            + m.kg * self.v * self.v
            + (m.stiffness / self.gap(self.x) + self.back_spring()) * self.x * self.x)
    }

    /** Eliminate current at the trial midpoint velocity. A current limiter is a
    series voltage drop opposing current. Its work is dissipated outside the coil.
    Budget the actual supply work without regeneration. On numerical failure the
    previous state is retained and a fault is counted. If a trial exceeds
    available power P, solve z i² - b i = P on the branch in the command
    direction. The bracket search includes the linear solution to resolve
    tiny motion. Require half the working precision in the work balance,
    including cancellation between nearly equal stored energies. */
    pub fn step(&mut self, request: f64, front: Load, rear: Load) -> Option<Reading> {
        self.integrate::<true>(request, front, rear)
    }

    /** Newton trials solve the same conservative equation. Keep a sign
    bracket throughout, with the full bisection budget in reserve for a
    kink in the current limiter or an ill-conditioned end stop. */
    fn integrate<const NEWTON: bool>(
        &mut self,
        request: f64,
        front: Load,
        rear: Load,
    ) -> Option<Reading> {
        let (m, l, h) = (self.motor, self.limits, self.dt);
        if !request.is_finite()
            || [front, rear]
                .iter()
                .any(|p| !p.free.is_finite() || !p.resistance.is_finite() || p.resistance < 0.)
            || (m.rear_compliance.is_some() && (rear.free != 0. || rear.resistance != 0.))
        {
            return self.fault();
        }
        let peak = l.amps.min(l.newtons / m.newtons_per_amp);
        let watts = self.tank.map_or(f64::INFINITY, |e| e / h);
        let command = if watts == 0. {
            0.
        } else {
            request.clamp(-l.volts, l.volts)
        };
        let cooled = self.heat * self.cooling;
        let thermal = ((l.heat - cooled).max(0.) / (h * m.ohms)).sqrt();
        let low = (HALF * (self.i - peak)).max(-thermal);
        let high = (HALF * (self.i + peak)).min(thermal);
        let coil = TWO * m.henry / h;
        let inertia = TWO * m.kg / h;
        let impedance = coil + m.ohms;
        let bl = m.newtons_per_amp;
        let current = |b: f64, z: f64| {
            let unconstrained = ((command + b) / z).clamp(low, high);
            if unconstrained * command <= watts {
                return (
                    unconstrained,
                    if unconstrained == low || unconstrained == high {
                        0.
                    } else {
                        z.recip()
                    },
                );
            }
            let bias = command.signum() * b;
            let root = bias.hypot(TWO * (z * watts).sqrt());
            let amp = if bias >= 0. {
                HALF * (bias + root) / z
            } else {
                TWO * watts / (root - bias)
            };
            let limited = (command.signum() * amp).clamp(low, high);
            (
                limited,
                if limited == low || limited == high {
                    0.
                } else {
                    amp / root
                },
            )
        };
        let resistance =
            inertia + m.damping + m.area * m.area * (front.resistance + rear.resistance);
        let force = inertia * self.v - m.area * (front.free - rear.free);
        let back = self.back_spring();
        let k = m.stiffness + back;
        let mechanical = resistance + HALF * h * k;
        let free = (force - k * self.x) / mechanical;
        let (mut i, _) = current(coil * self.i - bl * free, impedance + bl * bl / mechanical);
        let mut v = free + bl * i / mechanical;
        if let Some(stop) = l.travel {
            let (mut a, mut b) = ((-stop - self.x) / h, (stop - self.x) / h);
            let mut best = (f64::INFINITY, v, i);
            let trials = if NEWTON { NEWTON_STEPS } else { 0 };
            let gap0 = self.gap(self.x);
            if !(a < v && v < b) {
                v = HALF * (a + b);
            }
            for attempt in 0..=f64::MANTISSA_DIGITS + trials {
                let x = self.x + h * v;
                let gap1 = self.gap(x);
                let gap = gap0 * gap1;
                let mid = self.x + HALF * h * v;
                let slope;
                (i, slope) = current(coil * self.i - bl * v, impedance);
                let error =
                    (resistance * v - force - bl * i + back * mid) * gap + m.stiffness * mid;
                if !error.is_finite() {
                    return self.fault();
                }
                if error.abs() < best.0 {
                    best = (error.abs(), v, i);
                }
                if error == 0. || v == a || v == b {
                    break;
                }
                if error > 0. {
                    b = v;
                } else {
                    a = v;
                }
                if attempt < trials && gap > 0. {
                    let spring = HALF * h + mid * (TWO * h * (x / stop) / (stop * gap1));
                    let derivative = (resistance + HALF * h * back + bl * bl * slope) * gap
                        + m.stiffness * spring;
                    if positive(derivative) {
                        let next = v - error / derivative;
                        if next == v {
                            break;
                        }
                        if a < next && next < b {
                            v = next;
                            continue;
                        }
                    }
                }
                v = HALF * (a + b);
            }
            (_, v, i) = best;
        }
        let supply = if i * command > watts {
            watts / i
        } else {
            command
        };
        let emf = supply + coil * self.i;
        let u = m.area * v;
        let front = Port {
            effort: front.free + front.resistance * u,
            flow: u,
        };
        let rear = Port {
            effort: rear.free - rear.resistance * u,
            flow: -u,
        };
        let electrical = Port {
            effort: supply,
            flow: i,
        };
        let drop = emf - bl * v - impedance * i;
        let heat = h * m.ohms * i * i;
        let mut work = Ledger {
            actuator: h * electrical.power(),
            delivered: h * (front.power() + rear.power()),
            losses: heat + h * (m.damping * v * v + (drop * i).max(0.)),
            ..Ledger::default()
        };
        let mut next = self.clone();
        next.i = TWO * i - self.i;
        next.v = TWO * v - self.v;
        next.x += h * v;
        next.heat = cooled + heat;
        if let Some(e) = &mut next.tank {
            *e = (*e - work.actuator.max(0.)).max(0.);
        }
        let (before, after) = (self.energy(), next.energy());
        work.change = after - before;
        let scale = before + after + work.scale();
        if next.gap(next.x) <= 0.
            || !scale.is_finite()
            || !next.heat.is_finite()
            || work.residual().abs() > f64::EPSILON.sqrt() * scale
        {
            return self.fault();
        }
        next.audit.record(work);
        *self = next;
        Some(Reading {
            electrical,
            front,
            rear,
            work,
            limited: supply != request || i == low || i == high,
        })
    }

    fn fault(&mut self) -> Option<Reading> {
        self.audit.faults = self.audit.faults.saturating_add(1);
        None
    }
}

/** Lifetime energy totals in joules. Returned electrical work heats the
amplifier's brake. Resetting at speed discards any remaining stored energy. */
#[derive(Clone, Copy, Debug, Default)]
pub struct Supply {
    pub charged: f64,
    pub drawn: f64,
    pub braking: f64,
    pub discarded: f64,
}

/** An active DSP loop has a separate finite electrical supply. Gain in V/Pa.
The caller supplies the last committed microphone reading, so one frame is
already causal. Additional delay belongs to the electronics alone. */
#[derive(Clone)]
pub struct PoweredLoop {
    speaker: Speaker,
    gain: super::Gain,
    delay: super::Delay,
    capacity: f64,
    recharge: f64,
    external: f64,
    supply: Supply,
    last: Reading,
    tripped: bool,
    invalid_inputs: u64,
}

impl PoweredLoop {
    pub fn new(
        rate: f64,
        motor: Motor,
        limits: Limits,
        joules: f64,
        watts: f64,
        delay: usize,
        gain: f64,
    ) -> Option<Self> {
        if !positive(joules)
            || !watts.is_finite()
            || watts < 0.
            || !gain.is_finite()
            || !positive(motor.damping)
            || limits.travel.is_none()
            || delay == 0
        {
            return None;
        }
        Some(Self {
            speaker: Speaker::new(rate, motor, limits, Some(joules))?,
            gain: super::Gain::new(gain),
            delay: super::Delay::new((delay - 1) as f64)?,
            capacity: joules,
            recharge: watts / rate,
            external: 0.,
            supply: Supply::default(),
            last: Reading::default(),
            tripped: false,
            invalid_inputs: 0,
        })
    }
    pub fn voltage(&mut self, volts: f64) {
        self.external = if volts.is_finite() {
            volts
        } else {
            self.invalid_inputs = self.invalid_inputs.saturating_add(1);
            0.
        };
    }
    pub fn gain(&mut self, gain: f64, frames: usize) -> bool {
        self.gain.ramp(gain, frames)
    }
    pub fn state(&self) -> &Speaker {
        &self.speaker
    }
    pub fn supply(&self) -> Supply {
        self.supply
    }
    pub fn last(&self) -> Reading {
        self.last
    }
    pub fn tripped(&self) -> bool {
        self.tripped
    }
    pub fn invalid_inputs(&self) -> u64 {
        self.invalid_inputs
    }
    pub fn step_seconds(&self) -> f64 {
        self.speaker.dt
    }
    pub fn flow(&self) -> f64 {
        self.speaker.v * self.speaker.motor.area
    }

    /** A destructive transport reset removes stored mechanical and electrical
    energy. It cannot recharge the supply or cool the coil for free. */
    pub fn reset(&mut self) {
        self.delay.reset();
        self.supply.discarded += self.speaker.energy();
        self.speaker.x = 0.;
        self.speaker.i = 0.;
        self.speaker.v = 0.;
        self.external = 0.;
        self.last = Reading::default();
        self.tripped = false;
    }

    /** Debit positive electrical work only. On a failed solve disconnect and
    retain diagnostics for the host. No iteration count depends on the gain. */
    pub fn step(&mut self, previous_pa: f64, load: Load) -> Option<Reading> {
        if self.tripped {
            return None;
        }
        if !previous_pa.is_finite() {
            self.tripped = true;
            return None;
        }
        let sample = self.delay.sample(previous_pa);
        let volts = self.external + self.gain.advance() * sample;
        let remaining = self.speaker.tank().unwrap();
        let charge = self.recharge.min((self.capacity - remaining).max(0.));
        if !self.speaker.recharge(charge) {
            self.tripped = true;
            return None;
        }
        self.supply.charged += self.speaker.tank().unwrap() - remaining;
        let Some(reading) = self.speaker.step(volts, load, Load::default()) else {
            self.tripped = true;
            return None;
        };
        self.supply.drawn += reading.work.actuator.max(0.);
        self.supply.braking += (-reading.work.actuator).max(0.);
        self.last = reading;
        Some(reading)
    }
}

#[cfg(test)]
mod tests;
