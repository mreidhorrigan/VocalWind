/*! Power ports in SI. Positive flow enters the instrument. Only the audio interface
converts normalized samples to commands or applies observation gain. */
use crate::arithmetic::{HALF, PAIR, TRIPLE, TWO};

mod field;
mod graph;
mod skin;
mod speaker;
pub use field::*;
pub use graph::*;
pub use skin::*;
pub use speaker::*;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Observable {
    Pressure,
    VolumeFlow,
    Incident,
    Reflected,
    Force,
    Velocity,
    Displacement,
    Acceleration,
    Voltage,
    Current,
    Audio,
}

/** Coordinates are local metres, with None for a lumped port. An oriented
distributed site uses a normal and its area in square metres. */
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Site {
    pub name: &'static str,
    pub revision: u32,
    pub position: Option<[f64; TRIPLE]>,
    pub normal: Option<[f64; TRIPLE]>,
    pub area: Option<f64>,
    pub observable: Observable,
}

impl Site {
    pub const fn lumped(name: &'static str, observable: Observable) -> Self {
        Self {
            name,
            observable,
            revision: 1,
            position: None,
            normal: None,
            area: None,
        }
    }
}

#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Port {
    pub effort: f64,
    pub flow: f64,
}

impl Port {
    pub fn power(self) -> f64 {
        self.effort * self.flow
    }

    /** Pressure waves at a uniform tube section. */
    pub fn waves(self, impedance: f64) -> Option<[f64; PAIR]> {
        positive(impedance).then(|| {
            [
                HALF * (self.effort + impedance * self.flow),
                HALF * (self.effort - impedance * self.flow),
            ]
        })
    }
}

fn positive(x: f64) -> bool {
    x.is_finite() && x > 0.0
}

/** Thevenin source. Command in Pa or N, resistance in Pa s/m³ or N s/m.
Zero command retains the resistance. None at a backend removes the device. */
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Drive {
    command: f64,
    resistance: f64,
}

impl Drive {
    pub fn new(command: f64, resistance: f64) -> Option<Self> {
        (command.is_finite()
            && positive(resistance)
            && positive(resistance.recip())
            && (command / resistance * command).is_finite())
        .then_some(Self {
            command,
            resistance,
        })
    }
    pub fn command(self) -> f64 {
        self.command
    }
    pub fn resistance(self) -> f64 {
        self.resistance
    }

    /** Parallel reduction with an affine pressure relation p = p0 + z U.
    The caller still commits the sum of the natural and actuator flows. */
    pub fn parallel(self, p0: f64, z: f64) -> (f64, f64) {
        let share = z / (self.resistance + z);
        (
            p0 + share * (self.command - p0),
            z * (self.resistance / (self.resistance + z)),
        )
    }

    pub fn at(self, effort: f64) -> Port {
        Port {
            effort,
            flow: (self.command - effort) / self.resistance,
        }
    }

    /** Load flow = free + mobility * effort. */
    pub fn solve(self, free: f64, mobility: f64) -> Port {
        let effort = if self.resistance > 1. {
            (self.command / self.resistance - free) / (self.resistance.recip() + mobility)
        } else {
            (self.command - self.resistance * free) / (1. + self.resistance * mobility)
        };
        Port {
            effort,
            flow: free + mobility * effort,
        }
    }

    pub fn work(self, port: Port, dt: f64) -> Ledger {
        Ledger {
            actuator: dt * self.command * port.flow,
            losses: dt * self.resistance * port.flow * port.flow,
            delivered: dt * port.power(),
            ..Ledger::default()
        }
    }
}

/** Per-step work in joules. Delivered is work leaving the audited subsystem
through its coupling port. Cancel it when combining both sides. */
#[derive(Clone, Copy, Default, Debug)]
pub struct Ledger {
    pub change: f64,
    pub lungs: f64,
    pub actuator: f64,
    pub geometry: f64,
    pub losses: f64,
    pub radiation: f64,
    pub delivered: f64,
}
impl Ledger {
    pub fn residual(self) -> f64 {
        self.change - self.lungs - self.actuator - self.geometry
            + self.losses
            + self.radiation
            + self.delivered
    }
    pub fn scale(self) -> f64 {
        self.change.abs()
            + self.lungs.abs()
            + self.actuator.abs()
            + self.geometry.abs()
            + self.losses.abs()
            + self.radiation.abs()
            + self.delivered.abs()
    }
}

#[derive(Clone, Copy, Default, Debug)]
pub struct Audit {
    pub residual: f64,
    pub largest: f64,
    pub throughput: f64,
    pub faults: u64,
}
impl Audit {
    pub fn record(&mut self, step: Ledger) {
        let error = step.residual();
        if !error.is_finite() || !step.scale().is_finite() {
            self.faults = self.faults.saturating_add(1);
            return;
        }
        self.residual += error;
        self.largest = self.largest.max(error.abs());
        self.throughput += step.scale();
    }
}

/** Power-normalized waves (sqrt W). Incoming and outgoing squared are
directly comparable across dissimilar tubes. */
#[derive(Clone, Copy, Debug)]
pub struct Branch {
    root_y: f64,
    pub incoming: f64,
    pub outgoing: f64,
}
impl Branch {
    pub fn new(impedance: f64) -> Option<Self> {
        positive(impedance).then(|| Self {
            root_y: impedance.sqrt().recip(),
            incoming: 0.,
            outgoing: 0.,
        })
    }
    pub fn incident(&mut self, pa: f64) {
        self.incoming = pa * self.root_y;
    }
    pub fn port(&self) -> Port {
        Port {
            effort: (self.incoming + self.outgoing) / self.root_y,
            flow: (self.outgoing - self.incoming) * self.root_y,
        }
    }
}

/** No propagation delay at the junction. Returns the source port into the tubes. */
pub fn scatter(lines: &mut [Branch], source: Option<Drive>) -> Option<Port> {
    let (mut q, mut y) = (0., 0.);
    for line in lines.iter() {
        q += TWO * line.root_y * line.incoming;
        y += line.root_y * line.root_y;
    }
    if !positive(y) || !q.is_finite() {
        return None;
    }
    let port = source.map_or(
        Port {
            effort: q / y,
            flow: 0.,
        },
        |d| d.solve(-q, y),
    );
    if !port.effort.is_finite() || !port.flow.is_finite() {
        return None;
    }
    for line in lines {
        line.outgoing = port.effort * line.root_y - line.incoming;
    }
    Some(port)
}

#[cfg(test)]
mod tests;
