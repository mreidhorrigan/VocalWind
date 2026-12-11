/*
    VocalTractLab's classical two-mass model (TwoMassModel.cpp, in its backend at the commit
    scripts/build-vocaltractlab.mjs pins; K. Ishizaka & J. L. Flanagan 1972, "Synthesis of voiced sounds from a two-mass
    model of the vocal cords", Bell System Technical Journal 51(6), 1233-1268, doi:10.1002/j.1538-7305.1972.tb02651.x):
    each fold a lower and an upper mass on springs with a cubic part, joined by a spring, their edges parallel, so that
    the glottis is a slit that opens and closes along its whole length at once. The triangular glottis (masses.rs) is
    this model with the folds meeting at the front; here it stands as that one's witness -- the same folds, what the
    triangle adds left out -- and as the second glottis the air moves (research/VOCALWIND_DEEPER_MODELS.md, 5; the
    owner, 20 November 2026: "including the addition of the remaining VTL features"). Where it differs from the
    triangular one beyond the triangle: its springs' cubic parts; the spring between the masses going as the tension
    squared; a mass whose slit is closed pushed by the pressure of the side still open to it, and damped the more all
    at once; a damping factor among its controls; a chink whose width is the upper rest displacement's. Each expression
    in the C++'s order. Its numbers: acoustics/tract.json `twoMass`. */
use super::constants::PI;
use super::masses::{CycleReader, Cycles, FLUTTER_HZ, PERCENT};

include!(concat!(env!("OUT_DIR"), "/tract-v24-two-mass.rs"));

pub const FREQUENCY: usize = 0;
pub const PRESSURE: usize = 1;
pub const REST_DISP_1: usize = 2;
pub const REST_DISP_2: usize = 3;
pub const ARY_AREA: usize = 4;
pub const DAMPING_FACTOR: usize = 5;
pub const NUM_CONTROL_PARAMS: usize = 6;

pub const REST_LENGTH: usize = 0;
pub const REST_THICKNESS_1: usize = 1;
pub const REST_THICKNESS_2: usize = 2;
pub const MASS_1: usize = 3;
pub const MASS_2: usize = 4;
pub const DAMPING_RATIO_1: usize = 5;
pub const DAMPING_RATIO_2: usize = 6;
pub const SPRING_K_1: usize = 7;
pub const SPRING_K_2: usize = 8;
pub const SPRING_ETA_1: usize = 9;
pub const SPRING_ETA_2: usize = 10;
pub const CONTACT_SPRING_K_1: usize = 11;
pub const CONTACT_SPRING_K_2: usize = 12;
pub const CONTACT_SPRING_ETA_1: usize = 13;
pub const CONTACT_SPRING_ETA_2: usize = 14;
pub const COUPLING_SPRING_K: usize = 15;
pub const CRITICAL_WIDTH: usize = 16;
pub const NATURAL_F0: usize = 17;
pub const F0_DIV_Q: usize = 18;
pub const CHINK_LENGTH: usize = 19;
pub const NUM_STATIC_PARAMS: usize = 20;

/// The model's own static parameters, as TwoMassModel.cpp gives them (cm, g, dyn/cm, 1/cm2, Hz).
pub const OWN_STATICS: [f64; NUM_STATIC_PARAMS] = [
    TWO_MASS_CORD_LENGTH_CM,
    TWO_MASS_LOWER_THICKNESS_CM,
    TWO_MASS_UPPER_THICKNESS_CM,
    TWO_MASS_LOWER_MASS_G,
    TWO_MASS_UPPER_MASS_G,
    TWO_MASS_LOWER_DAMPING_RATIO,
    TWO_MASS_UPPER_DAMPING_RATIO,
    TWO_MASS_LOWER_SPRING_K,
    TWO_MASS_UPPER_SPRING_K,
    TWO_MASS_LOWER_SPRING_ETA,
    TWO_MASS_UPPER_SPRING_ETA,
    TWO_MASS_LOWER_CONTACT_SPRING_K,
    TWO_MASS_UPPER_CONTACT_SPRING_K,
    TWO_MASS_LOWER_CONTACT_SPRING_ETA,
    TWO_MASS_UPPER_CONTACT_SPRING_ETA,
    TWO_MASS_COUPLING_SPRING_K,
    TWO_MASS_CRITICAL_WIDTH_CM,
    TWO_MASS_NATURAL_F0_HZ,
    TWO_MASS_F0_DIV_Q_HZ,
    TWO_MASS_CHINK_LENGTH_CM,
];
/**
    Where its controls rest: the pitch, the lung pressure, the lower and upper rest displacements, the extra arytenoid
    area and the damping factor. */
pub const NEUTRAL_CONTROLS: [f64; NUM_CONTROL_PARAMS] = [
    TWO_MASS_NEUTRAL_F0_HZ,
    TWO_MASS_NEUTRAL_PRESSURE_DPA,
    TWO_MASS_NEUTRAL_LOWER_REST_CM,
    TWO_MASS_NEUTRAL_UPPER_REST_CM,
    TWO_MASS_NEUTRAL_ARY_AREA_CM2,
    TWO_MASS_NEUTRAL_DAMPING_FACTOR,
];

/// A glottis's two folds (its width twice an edge's distance from the midline), and an edge's half of a width.
const SIDES: f64 = 2.0;
const HALF: f64 = 0.5;

/**
    What calcGeometry derives: each mass's displacement from its rest and from the midline (cm), the cords' length and
    the two masses' thickness (cm), the two sections' areas with the chink's (cm2), the chink's width (cm) and the
    tension. */
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Derived {
    pub relative: [f64; 2],
    pub absolute: [f64; 2],
    pub cord_length: f64,
    pub thickness: [f64; 2],
    pub areas: [f64; 2],
    pub chink_width: f64,
    pub tension: f64,
}

/**
    `before`: Each mass's displacement from its rest (cm; lower, upper): the last step's, and this one's.

    `steps`: The steps taken: its time is their count times the step, as the C++ has it (`pos`).

    `reader`: Its own cycles, read as they go, as the triangular glottis's are (masses.rs CycleReader): reading changes
    nothing. */
#[derive(Clone, Debug)]
pub struct TwoMass {
    pub statics: [f64; NUM_STATIC_PARAMS],
    pub control: [f64; NUM_CONTROL_PARAMS],
    before: [f64; 2],
    now: [f64; 2],
    steps: u64,
    pub reader: CycleReader,
}

impl Default for TwoMass {
    fn default() -> Self {
        TwoMass { statics: OWN_STATICS, control: NEUTRAL_CONTROLS, before: [0.0; 2], now: [0.0; 2], steps: 0, reader: CycleReader::default() }
    }
}

impl TwoMass {
    pub fn reset_motion(&mut self) {
        self.before = [0.0; 2];
        self.now = [0.0; 2];
        self.steps = 0;
        self.reader = CycleReader::default();
    }

    /// The cycles read since last taken, cleared.
    pub fn take_cycles(&mut self) -> Cycles {
        self.reader.take()
    }

    /// Each mass's displacement from its rest now (cm; lower, upper).
    pub fn displacement(&self) -> [f64; 2] {
        self.now
    }

    /// The tension Q at a pitch (getTensionParameter).
    pub fn tension(&self, f0: f64) -> f64 {
        let mut f0_div_q = self.statics[F0_DIV_Q];
        if f0_div_q < TWO_MASS_LEAST_F0_DIV_Q_HZ {
            f0_div_q = TWO_MASS_LEAST_F0_DIV_Q_HZ;
        }
        let q = 1.0 + (f0 - self.statics[NATURAL_F0]) / f0_div_q;
        if q < TWO_MASS_LEAST_Q {
            TWO_MASS_LEAST_Q
        } else {
            q
        }
    }

    /// The cords' length and the two masses' thickness at a tension (getLengthAndThickness).
    pub fn length_and_thickness(&self, q: f64) -> (f64, [f64; 2]) {
        let factor = q.sqrt();
        (self.statics[REST_LENGTH] * factor, [self.statics[REST_THICKNESS_1] / factor, self.statics[REST_THICKNESS_2] / factor])
    }

    /// One step (incTime): `pressure_dpa` under the glottis, at its lower edge, at its upper edge and above it.
    /*
        (The width at which the folds are taken to touch, and each edge's half of it.)

        (the damping factor squared, as Sondhi and Schroeter's)

        (The pressures on the masses: each slit's own while both are open; a closed lower slit under the subglottal
        pressure; an upper mass whose slit is closed under the lower slit's; both closed, each under its own side's.)

        (The springs' cubic parts, on the displacements now; a contact spring only where its mass is past touching.)

        (The C++'s products as it writes them, left to right: kc*T*T is (kc T) T, T*T*(...) is (T T)(...).) */
    pub fn step(&mut self, dt: f64, pressure_dpa: &[f64; 4]) {
        let s = &self.statics;
        let mut f0 = self.control[FREQUENCY];
        let t = self.steps as f64 * dt;
        f0 += TWO_MASS_FLUTTER_PERCENT * (f0 / PERCENT) * ((2.0 * PI * FLUTTER_HZ[0] * t).sin() + (2.0 * PI * FLUTTER_HZ[1] * t).sin() + (2.0 * PI * FLUTTER_HZ[2] * t).sin());
        let q = self.tension(f0);
        let [subglottal, lower_edge, upper_edge, supraglottal] = *pressure_dpa;
        let critical_width = s[CRITICAL_WIDTH];
        let critical_x = HALF * critical_width;
        let rel = self.now;
        let rest = [self.control[REST_DISP_1], self.control[REST_DISP_2]];
        let abs = [rest[0] + rel[0], rest[1] + rel[1]];
        let min_rel = [critical_x - rest[0], critical_x - rest[1]];
        let prev = self.before;
        let (cord_length, thickness) = self.length_and_thickness(q);
        let mass = [s[MASS_1] / q, s[MASS_2] / q];
        let spring = [s[SPRING_K_1] * q, s[SPRING_K_2] * q];
        let spring_eta = [s[SPRING_ETA_1], s[SPRING_ETA_2]];
        let mut contact_spring = [s[CONTACT_SPRING_K_1] * q, s[CONTACT_SPRING_K_2] * q];
        let mut contact_eta = [s[CONTACT_SPRING_ETA_1], s[CONTACT_SPRING_ETA_2]];
        let kc = s[COUPLING_SPRING_K] * q * q;
        let damping_factor = self.control[DAMPING_FACTOR];
        let mut damping_ratio = [s[DAMPING_RATIO_1], s[DAMPING_RATIO_2]];
        for i in 0..2 {
            if abs[i] <= critical_x {
                damping_ratio[i] += TWO_MASS_CLOSED_DAMPING;
            }
        }
        let r = [
            2.0 * damping_ratio[0] * (mass[0] * spring[0]).sqrt() * damping_factor * damping_factor,
            2.0 * damping_ratio[1] * (mass[1] * spring[1]).sqrt() * damping_factor * damping_factor,
        ];
        let open = [abs[0] > critical_width, abs[1] > critical_width];
        let force = match open {
            [true, true] => [lower_edge * cord_length * thickness[0], upper_edge * cord_length * thickness[1]],
            [false, true] => [subglottal * cord_length * thickness[0], upper_edge * cord_length * thickness[1]],
            [true, false] => [lower_edge * cord_length * thickness[0], lower_edge * cord_length * thickness[1]],
            [false, false] => [subglottal * cord_length * thickness[0], supraglottal * cord_length * thickness[1]],
        };
        let mut nonlinear = [0.0; 2];
        for i in 0..2 {
            if rel[i] > min_rel[i] {
                contact_spring[i] = 0.0;
                contact_eta[i] = 0.0;
            }
            let delta = rel[i] - min_rel[i];
            nonlinear[i] = spring[i] * spring_eta[i] * rel[i] * rel[i] * rel[i] + contact_spring[i] * contact_eta[i] * delta * delta * delta;
        }
        let a = mass[0] + r[0] * dt + dt * dt * (spring[0] + contact_spring[0]) + kc * dt * dt;
        let b = -kc * dt * dt;
        let c = -kc * dt * dt;
        let d = mass[1] + r[1] * dt + dt * dt * (spring[1] + contact_spring[1]) + kc * dt * dt;
        let e = force[0] * dt * dt + 2.0 * mass[0] * rel[0] - mass[0] * prev[0] + r[0] * dt * rel[0] + dt * dt * contact_spring[0] * min_rel[0] - nonlinear[0] * dt * dt;
        let f = force[1] * dt * dt + 2.0 * mass[1] * rel[1] - mass[1] * prev[1] + r[1] * dt * rel[1] + dt * dt * contact_spring[1] * min_rel[1] - nonlinear[1] * dt * dt;
        let mut det = a * d - b * c;
        if det.abs() < TWO_MASS_EPSILON {
            det = TWO_MASS_EPSILON;
        }
        self.before = rel;
        self.now = [(e * d - b * f) / det, (a * f - e * c) / det];
        self.steps += 1;
        self.reader.step(self.now[0], self.before[0], self.steps as f64 * dt, dt, f0);
    }

    /// The glottis as the masses stand (calcGeometry): its tension the pitch asked's, without the flutter.
    // (The chink between the arytenoids: as wide as the upper edges rest apart, with the extra area asked.)
    pub fn geometry(&self) -> Derived {
        let s = &self.statics;
        let rest = [self.control[REST_DISP_1], self.control[REST_DISP_2]];
        let relative = self.now;
        let mut absolute = [rest[0] + relative[0], rest[1] + relative[1]];
        for x in absolute.iter_mut() {
            if *x < 0.0 {
                *x = 0.0;
            }
        }
        let mut passive_chink_width = SIDES * self.control[REST_DISP_2];
        if passive_chink_width < 0.0 {
            passive_chink_width = 0.0;
        }
        let mut chink_area = passive_chink_width * s[CHINK_LENGTH] + self.control[ARY_AREA];
        if chink_area < 0.0 {
            chink_area = 0.0;
        }
        let tension = self.tension(self.control[FREQUENCY]);
        let (cord_length, thickness) = self.length_and_thickness(tension);
        let areas = [SIDES * cord_length * absolute[0] + chink_area, SIDES * cord_length * absolute[1] + chink_area];
        let mut chink_length = s[CHINK_LENGTH];
        if chink_length < TWO_MASS_LEAST_CHINK_LENGTH_CM {
            chink_length = TWO_MASS_LEAST_CHINK_LENGTH_CM;
        }
        Derived { relative, absolute, cord_length, thickness, areas, chink_width: chink_area / chink_length, tension }
    }

    /// The glottis's two tube sections (getTubeData): their lengths (each mass's thickness, cm) and areas (cm2).
    pub fn tube_data(&self) -> ([f64; 2], [f64; 2]) {
        let d = self.geometry();
        (d.thickness, d.areas)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /**
        At its natural pitch its tension is one and its folds their rest length; at rest its glottis is the two slits
        its rest displacements give, with the chink's; a mass swung in past the midline closes its slit to the chink. */
    #[test]
    fn the_slits_follow_the_masses() {
        let mut m = TwoMass::default();
        m.control[FREQUENCY] = OWN_STATICS[NATURAL_F0];
        let d = m.geometry();
        assert!((d.tension - 1.0).abs() < 1e-12 && (d.cord_length - OWN_STATICS[REST_LENGTH]).abs() < 1e-12);
        let chink = 2.0 * 0.01 * OWN_STATICS[CHINK_LENGTH];
        assert!((d.areas[0] - (2.0 * 1.3 * 0.01 + chink)).abs() < 1e-12, "{:?}", d.areas);
        m.now = [-0.02, 0.0];
        let d = m.geometry();
        assert!((d.areas[0] - chink).abs() < 1e-12 && d.absolute[0] == 0.0);
    }

    /// Left alone from a displacement, with no pressure on them, the masses swing about their rest and die away.
    #[test]
    fn the_masses_ring_down() {
        let mut m = TwoMass::default();
        m.control[FREQUENCY] = OWN_STATICS[NATURAL_F0];
        m.control[REST_DISP_1] = 0.1;
        m.control[REST_DISP_2] = 0.1;
        m.now = [0.02, 0.02];
        m.before = [0.02, 0.02];
        let dt = 1.0 / 48000.0;
        let mut crossings = 0;
        let mut last = m.now[0];
        let mut largest_late = 0.0f64;
        for n in 0..48000 {
            m.step(dt, &[0.0; 4]);
            if last > 0.0 && m.now[0] <= 0.0 {
                crossings += 1;
            }
            last = m.now[0];
            if n > 24000 {
                largest_late = largest_late.max(m.now[0].abs());
            }
        }
        assert!(crossings > 20, "the lower mass swung through its rest {crossings} times in a second");
        assert!(largest_late < 1e-4, "and has died away after half a second ({largest_late} cm)");
    }
}
