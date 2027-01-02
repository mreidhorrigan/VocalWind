/*! Incremental chest-wall mechanics at the tracheal boundary.
See VOCALWIND_TECHNIQUES.md for coordinates and parameter sources. */
use super::*;
use musebots_registry::units::{CM_PER_M, DPA_PER_CM_H2O, LITRES_PER_CUBIC_METRE};

const CM3_PER_L: f64 = CM_PER_M * CM_PER_M * CM_PER_M / LITRES_PER_CUBIC_METRE;
const CGS: f64 = DPA_PER_CM_H2O / CM3_PER_L;
const ABDOMEN: f64 = ABDOMEN_COMPLIANCE / (RIB_COMPLIANCE + ABDOMEN_COMPLIANCE);
const RIB: f64 = 1. - ABDOMEN;
const STIFFNESS: f64 = CGS * (1. / ABDOMEN_COMPLIANCE + 1. / RIB_COMPLIANCE);
const RESISTANCE: [f64; TRIPLE] = [RIB_RESISTANCE * CGS, ABDOMEN_RESISTANCE * CGS, DIAPHRAGM_RESISTANCE * CGS];
const COMMON: [f64; TRIPLE] = [RIB, ABDOMEN, ABDOMEN + DIAPHRAGM_INSERTION * RIB];
const SHIFT: [f64; TRIPLE] = [-1., 1., 1. - DIAPHRAGM_INSERTION];

#[cfg(feature = "espeak")]
impl Respiration {
    /** Positive inspiratory effort gives this outward rib pressure
    and inward diaphragm drive. Their moment along SHIFT cancels,
    leaving a net inward command of one, with both flows still free. */
    pub(crate) const INSPIRATION: [f64; TRIPLE] = [DIAPHRAGM_INSERTION - 1., 0., 1.];
}

const fn resistance(a: [f64; TRIPLE], b: [f64; TRIPLE]) -> f64 {
    let mut r = 0.;
    let mut i = 0;
    while i < TRIPLE {
        r += RESISTANCE[i] * a[i] * b[i];
        i += 1;
    }
    r
}

const COMMON_R: f64 = resistance(COMMON, COMMON);
const CROSS_R: f64 = resistance(COMMON, SHIFT);
const SHIFT_R: f64 = resistance(SHIFT, SHIFT);

/** One degree of freedom in addition to total volume. At a fixed
lung volume a positive shift expands the abdomen and contracts the
rib cage. Its elastic work is in addition to the relaxed pressure
curve, so the existing whole-system compliance is preserved. */
#[derive(Clone, Copy, Debug, Default)]
pub(super) struct Thorax {
    pub shift: f64,
    pub effort: [f64; TRIPLE],
    pub work: [f64; TRIPLE],
    heat: [f64; TRIPLE],
    low: [f64; PAIR],
    high: [f64; PAIR],
    pub opposed_s: f64,
}

impl Thorax {
    pub fn at(volume: f64, shift: f64) -> Thorax {
        let low = [RIB * volume - shift, ABDOMEN * volume + shift];
        Thorax { shift, low, high: low, ..Thorax::default() }
    }

    pub fn energy(&self) -> f64 { HALF * STIFFNESS * self.shift * self.shift }

    /** Positive diaphragm effort is inspiratory. Convert it to the
    same outward pressure convention as the other two muscles. */
    pub fn ask(&mut self, [rib, abdomen, diaphragm]: [f64; TRIPLE]) {
        let limit = LUNGS_GREATEST_KPA * DPA_PER_KPA;
        self.effort = [rib, abdomen, -diaphragm].map(|p| if p.is_finite() { p.clamp(-limit, limit) } else { 0. });
    }

    /** A further outward-driving pressure of the ribs and the abdomen alike (dPa), which moves no volume from one to the
    other: their moments along SHIFT cancel, and COMMON takes the whole of it. */
    pub fn make_up(&mut self, dpa: f64) {
        self.effort[0] += dpa;
        self.effort[1] += dpa;
    }

    fn pressure(&self, lever: [f64; TRIPLE]) -> f64 {
        self.effort.iter().zip(lever).map(|(p, a)| p * a).sum()
    }

    fn free(&self) -> f64 { self.pressure(SHIFT) + self.shift * STIFFNESS }

    pub fn command(&self) -> f64 { self.pressure(COMMON) }

    pub fn blocked(&self) -> f64 { self.command() - CROSS_R * self.free() / SHIFT_R }

    fn admittance(over: Complex) -> Complex {
        (Complex::new(SHIFT_R, 0.) + over * STIFFNESS).recip()
    }

    /** Eliminate the internal flow at the same two stages as the
    airway. 'over' is the inverse pole of that step. */
    pub fn series(&self, over: Complex) -> (Complex, Complex) {
        let carried = Self::admittance(over) * CROSS_R;
        (over * (Complex::new(self.command(), 0.) - carried * self.free()),
         Complex::new(COMMON_R, 0.) - carried * CROSS_R)
    }

    /** Recover both wall flows and diaphragm motion, using the
    transpose of the pressure map. Heat uses both stages. */
    pub fn move_by(&mut self, h: f64, read: Reading, over: Complex, flow: Complex, volume: f64) -> (f64, f64) {
        let differential = (over * self.free() - flow * CROSS_R) * Self::admittance(over);
        let (mut work, mut heat) = (0., 0.);
        let surfaces: [Complex; TRIPLE] = std::array::from_fn(|i| flow * COMMON[i] + differential * SHIFT[i]);
        for (i, u) in surfaces.into_iter().enumerate() {
            let input = h * self.effort[i] * read.mean(u);
            let dissipated = h * RESISTANCE[i] * read.square(u);
            self.work[i] += input;
            self.heat[i] += dissipated;
            work += input;
            heat += dissipated;
        }
        if read.mean(surfaces[0]) * read.mean(surfaces[1]) < 0. {
            self.opposed_s += h;
        }
        self.shift -= h * read.mean(differential);
        for (i, v) in self.volumes(volume).into_iter().enumerate() {
            self.low[i] = self.low[i].min(v);
            self.high[i] = self.high[i].max(v);
        }
        (work, heat)
    }

    pub fn volumes(&self, x: f64) -> [f64; PAIR] {
        [RIB * x - self.shift, ABDOMEN * x + self.shift]
    }

    pub fn report(&self, x: f64) -> String {
        format!("thorax rib/abdomen cm3 above rest {:.3?} min {:.3?} max {:.3?} opposite {:.5} s shift {:.4} cm3\nthorax rib/abdomen/diaphragm erg effort {:.4?} resistance {:.4?} elastic shift {:.4e}",
            self.volumes(x), self.low, self.high, self.opposed_s, self.shift, self.work, self.heat, self.energy())
    }
}
