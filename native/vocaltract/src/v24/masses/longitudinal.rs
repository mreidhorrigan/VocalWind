/*! Transient longitudinal stresses of the vocal fold cover. The two
internal stretches are material coordinates. Only changes of actual
strain and motion of the measured section can load them. */
use super::{MeasuredLaw, A_THIRD, BOTH_FOLDS, DYN_CM2_PER_KPA, HALF, PI};
use crate::v24::constants::{
    COVER_RATE_FRACTION, COVER_STRETCH_DELTA,
    COVER_ZSC_F73, COVER_ZSC_F80, COVER_ZSC_F82A, COVER_ZSC_F82B, COVER_ZSC_F83,
    COVER_ZSC_M33, COVER_ZSC_M51, COVER_ZSC_M65, COVER_ZSC_M66, COVER_ZSC_M99,
};
use musebots_registry::arithmetic::{PAIR, THREE, TRIPLE, TWO};

#[derive(Debug, Clone, Copy)]
struct Network {
    mu: f64,
    rate: f64,
    power: f64,
}

impl Network {
    /** Strain energy in kPa and its first two derivatives with
    respect to elastic log stretch. Factor the energy about unit
    stretch to retain its small positive value near rest. */
    fn at(self, alpha: f64, elastic: f64) -> [f64; TRIPLE] {
        let u = (HALF * alpha * elastic).exp_m1();
        let t = 1. + u;
        let c = TWO * self.mu / alpha / t;
        [c / alpha * u * u * (t + TWO), c * u * (t * t + t + 1.), self.mu * (TWO * t * t + 1. / t)]
    }

    /** Eq. 12 of Zhang, Siegmund and Chan in log stretch. Near
    reference length the mobility can change rapidly. Subdivide
    in strain, taking a midpoint step short compared with both
    the local stress scale and the regularised mobility width.
    Never cross equilibrium in either loading direction. */
    fn relax(self, alpha: f64, log: f64, mut elastic: f64, fast: bool, mut dt: f64) -> f64 {
        let speed = |e: f64, stress: f64| {
            let rate = if fast { mobility(log - e) } else { 1. };
            TWO * A_THIRD * self.rate * rate * stress.abs().powf(self.power)
        };
        while dt > 0. && elastic != 0. {
            let [_, stress, slope] = self.at(alpha, elastic);
            let from = speed(elastic, stress);
            if from == 0. { break }
            let scale = stress.abs() / (self.power * slope);
            let limit = if fast { scale.min(COVER_STRETCH_DELTA.sqrt()) } else { scale };
            let step = dt.min(COVER_RATE_FRACTION * limit.min(elastic.abs()) / from);
            let middle = elastic - HALF * step * from.copysign(elastic);
            let change = step * speed(middle, self.at(alpha, middle)[1]);
            let next = elastic - change.min(elastic.abs()).copysign(elastic);
            if next == elastic { break }
            elastic = next;
            dt -= step;
        }
        elastic
    }
}

#[derive(Debug, Clone, Copy)]
struct Material {
    alpha: f64,
    networks: [Network; PAIR],
}

#[derive(Debug, Clone, Copy)]
pub(super) struct Stretch {
    material: Material,
    length2: f64,
    bow: f64,
    erg_per_kpa: f64,
    plastic: [f64; PAIR],
}

impl Stretch {
    /** RMS length ratio of fibres with a half-sine displacement of
    amplitude x. The slope of the sine is measured against rest length.
    Each layer has its own reference stretch at this same length. */
    fn length2(self, x: f64) -> f64 {
        self.length2 + self.bow * x * x
    }

    fn values(self, x: f64) -> [[f64; TRIPLE]; PAIR] {
        let log = HALF * self.length2(x).ln();
        std::array::from_fn(|i| self.material.networks[i].at(self.material.alpha, log - self.plastic[i]))
    }

    /** Stored energy of a single fold (erg) and its derivative along
    the medial displacement (dyn). */
    pub(super) fn held(self, x: f64) -> [f64; PAIR] {
        let [a, b] = self.values(x);
        let derivative = self.bow * x / self.length2(x);
        [self.erg_per_kpa * (a[0] + b[0]), self.erg_per_kpa * (a[1] + b[1]) * derivative]
    }
}

/** Rate modifier of the fast branch at inelastic log stretch p.
The slow branch has stretch exponent zero. */
fn mobility(p: f64) -> f64 {
    let t = p.exp();
    let delta = (t - 1.).powi(PAIR as i32) * (t + TWO) / (THREE * t);
    (COVER_STRETCH_DELTA + delta / ((1. + delta).sqrt() + 1.)).recip()
}

/** The inelastic stretches survive successive phrases on the same
voice. Reports accumulate over the duration actually simulated. */
#[derive(Debug, Clone)]
pub struct CoverMemory {
    name: &'static str,
    material: Material,
    plastic: Option<[f64; PAIR]>,
    loss: [f64; PAIR],
    energy: f64,
    peak: f64,
    range: [f64; PAIR],
    time: f64,
}

impl CoverMemory {
    fn specimen(name: &str) -> Result<(&'static str, f64, Material), String> {
        let (name, [steady, fast, slow, alpha, z, m, rate, power]) = match name {
            "M33" => ("M33", COVER_ZSC_M33),
            "M51" => ("M51", COVER_ZSC_M51),
            "M65" => ("M65", COVER_ZSC_M65),
            "M66" => ("M66", COVER_ZSC_M66),
            "M99" => ("M99", COVER_ZSC_M99),
            "F73" => ("F73", COVER_ZSC_F73),
            "F80" => ("F80", COVER_ZSC_F80),
            "F82A" => ("F82A", COVER_ZSC_F82A),
            "F82B" => ("F82B", COVER_ZSC_F82B),
            "F83" => ("F83", COVER_ZSC_F83),
            _ => return Err("cover-memory expects one cover specimen (M33 M51 M65 M66 M99 F73 F80 F82A F82B F83)".into()),
        };
        let networks = [Network { mu: fast, rate: z, power: m }, Network { mu: slow, rate, power }];
        Ok((name, steady, Material { alpha, networks }))
    }

    pub fn read(name: &str) -> Result<Self, String> {
        let (name, _, material) = Self::specimen(name)?;
        Ok(Self { name, material, plastic: None, loss: [0.; PAIR], energy: 0., peak: 0., range: [0.; PAIR], time: 0. })
    }

    pub(crate) fn continue_from(&mut self, other: &Self) {
        if self.name == other.name { *self = other.clone(); }
    }

    /** A fresh specimen is equilibrated at the first resting posture.
    Neither the elastic state nor the rate changes during a trial of
    the simultaneous air and tissue step. */
    pub(super) fn stretch(&mut self, law: &MeasuredLaw, strain: f64) -> Stretch {
        let length = 1. + strain;
        let bow = HALF * (PI / law.rest_length).powi(PAIR as i32);
        let erg_per_kpa = DYN_CM2_PER_KPA * law.cover_section * law.rest_length;
        let plastic = *self.plastic.get_or_insert_with(|| [length.ln(); PAIR]);
        Stretch { material: self.material, length2: length * length, bow, erg_per_kpa, plastic }
    }

    /** Relax once at fixed final geometry. Subtract the loss for both
    folds from their stored energy and charge it once to dissipation.
    A step below the resolution of the state leaves it unchanged. */
    pub(super) fn advance(&mut self, mut span: Stretch, x: f64, dt: f64) -> f64 {
        let log = HALF * span.length2(x).ln();
        let factor = BOTH_FOLDS * span.erg_per_kpa;
        let before = span.values(x);
        let mut released = 0.;
        let mut stored = 0.;
        for (i, network) in self.material.networks.iter().enumerate() {
            let p = span.plastic[i];
            let elastic = network.relax(self.material.alpha, log, log - p, i == 0, dt);
            let next = (log - elastic).clamp(p.min(log), p.max(log));
            let energy = network.at(self.material.alpha, log - next)[0];
            let loss = factor * (before[i][0] - energy);
            if loss > 0. {
                span.plastic[i] = next;
                self.loss[i] += loss;
                released += loss;
                stored += factor * energy;
            } else {
                stored += factor * before[i][0];
            }
        }
        self.plastic = Some(span.plastic);
        let stress = before[0][1] + before[1][1];
        self.range = [self.range[0].min(stress), self.range[1].max(stress)];
        self.energy = stored;
        self.peak = self.peak.max(stored + released);
        self.time += dt;
        released
    }

    pub fn report(&self) -> String {
        let strains = self.plastic.unwrap_or_default().map(f64::exp_m1);
        format!("cover {} over {:.4} s, inelastic strain B C {:.7?}, overstress range {:.5?} kPa, stored {:.6e} peak {:.6e} erg, loss B C {:.6e} {:.6e} erg",
            self.name, self.time, strains, self.range, self.energy, self.peak, self.loss[0], self.loss[1])
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /** An instantaneous 20% stretch held to 90% relaxation. The
    separately integrated branches have very different time scales. */
    fn to_tenth(material: Material, i: usize, dt: f64) -> f64 {
        let log = 1.2f64.ln();
        let network = material.networks[i];
        let initial = network.at(material.alpha, log)[1];
        let mut p = 0.;
        for n in 1..=1_000_000 {
            let old = log - p;
            let next = network.relax(material.alpha, log, old, i == 0, dt);
            assert!(next >= 0. && next <= old);
            if network.at(material.alpha, next)[1] <= 0.1 * initial { return dt * n as f64 }
            p = log - next;
        }
        panic!("relaxation did not reach a tenth");
    }

    /** An independent integration in elastic stretch of dt/dλ
    for the held slow network. Use the printed stress powers
    directly, without the advancing solver's log coordinates. */
    fn slow_time(net: Network, alpha: f64, start: f64) -> f64 {
        let stress = |x: f64| (2. * net.mu / alpha) * (x.powf(alpha) - x.powf(-0.5 * alpha));
        let tenth = 0.1 * stress(start) / start;
        let (mut lo, mut hi) = (1., start);
        for _ in 0..60 {
            let x = 0.5 * (lo + hi);
            if stress(x) / x < tenth { lo = x; } else { hi = x; }
        }
        let width = (start - hi) / 4096.;
        (0..4096).map(|i| {
            let x = hi + (i as f64 + 0.5) * width;
            1.5 * width / (x * net.rate * stress(x).powf(net.power))
        }).sum()
    }

    /** Eq. 13 nominal stresses for the authors' uniaxial test only.
    Load at 0.4/s. Keep the ramp to 1.4 separate from the hold at 1.2. */
    fn pull_cover(name: &str) -> [f64; 4] {
        let (_, steady, Material { alpha, networks }) = CoverMemory::specimen(name).unwrap();
        let at_rest = Network { mu: steady, rate: 0., power: 1. };
        let nominal = |n: Network, e: f64| n.at(alpha, e)[1] / e.exp();
        let mut p = [0.; 2];
        let mut results = [0.; 4];
        for step in 1..=40000 {
            let log = (1. + 0.4 * step as f64 / 40000.).ln();
            let mut total = nominal(at_rest, log);
            for (i, net) in networks.iter().enumerate() {
                let e = net.relax(alpha, log, log - p[i], i == 0, 1. / 40000.);
                p[i] = log - e;
                let stress = nominal(*net, e);
                total += stress;
                if step == 20000 {
                    let dt = if i == 0 { 0.00002 } else { 0.04 };
                    let mut held = e;
                    let mut before = stress;
                    for n in 0..1_000_000 {
                        held = net.relax(alpha, log, held, i == 0, dt);
                        let after = nominal(*net, held);
                        if after <= 0.1 * stress {
                            let within = (before - 0.1 * stress) / (before - after);
                            results[2 + i] = dt * (n as f64 + within);
                            if i == 1 {
                                let integrated = slow_time(*net, alpha, e.exp());
                                assert!((integrated - results[3]).abs() < 1e-5 * integrated, "{name} {integrated} {}", results[3]);
                            }
                            break
                        }
                        before = after;
                    }
                }
            }
            if step == 20000 { results[0] = total; }
            if step == 40000 { results[1] = total; }
        }
        results[2] *= 1000.;
        results
    }

    #[test]
    fn uniaxial_cover_averages_after_a_ramp() {
        for (names, reference) in [
            (["M33", "M51", "M65", "M66", "M99"], [8.32, 60.92, 122.9, 248.2]),
            (["F73", "F80", "F82A", "F82B", "F83"], [3.97, 34.92, 35.4, 1452.]),
        ] {
            let values = names.map(|name| {
                let x = pull_cover(name);
                eprintln!("cover ramp {name} stress kPa, kPa, time ms, s {x:.4?}");
                assert!(x[0] > 0. && x[1] > x[0] && x[2] > 0. && x[3] > 0.);
                x
            });
            let mean: [f64; 4] = std::array::from_fn(|i| values.iter().map(|x| x[i]).sum::<f64>() / values.len() as f64);
            let deviation: [f64; 4] = std::array::from_fn(|i| {
                let sum = values.iter().map(|x| (x[i] - mean[i]).powi(2)).sum::<f64>();
                (sum / (values.len() - 1) as f64).sqrt()
            });
            eprintln!("cover ramp mean {mean:.5?} SD {deviation:.5?} published {reference:?}");
            for i in [0, 1] { assert!((mean[i] - reference[i]).abs() < 0.02); }
            assert!((mean[2] / reference[2] - 1.).abs() < 0.05);
        }
    }

    #[test]
    fn longitudinal_relaxation_spends_only_stored_work() {
        assert!(CoverMemory::read("other").is_err());
        for (name, size) in [("F82A", super::super::LAW_WOMANS_REST_LENGTH_CM / super::super::LAW_REST_LENGTH_CM), ("M65", 1.)] {
            let law = MeasuredLaw::for_size(size).with_the_cover_as_measured();
            let mut tissue = CoverMemory::read(name).unwrap();
            let start = tissue.stretch(&law, 0.);
            assert_eq!(start.held(0.), [0., 0.]);
            let mut x = 0.;
            let mut work = 0.;
            for (strain, bow) in [(0.2, 0.), (0.2, 0.03), (0.2, -0.04), (0.12, 0.03), (0., 0.)] {
                let span = tissue.stretch(&law, strain);
                let held = |x| span.held(x)[0];
                let slope = (held(bow + 1e-6) - held(bow - 1e-6)) / 2e-6;
                assert!((slope - span.held(bow)[1]).abs() < 1e-5 * slope.abs().max(1.));
                work += 2. * held(x) - tissue.energy;
                work += 2. * (held(bow) - held(x));
                x = bow;
                for _ in 0..100 {
                    let frozen = tissue.stretch(&law, strain);
                    let before = 2. * frozen.held(x)[0];
                    let heat = tissue.advance(frozen, x, 0.00002);
                    assert!(heat >= 0. && (tissue.energy + heat - before).abs() <= 1e-10 * before.max(1.));
                }
                assert!((work - tissue.loss.iter().sum::<f64>() - tissue.energy).abs() <= 1e-9 * work.abs().max(1.));
            }
            let mut onward = CoverMemory::read(name).unwrap();
            onward.continue_from(&tissue);
            assert_eq!(tissue.plastic, onward.plastic);
            assert!(onward.loss.iter().all(|q| *q > 0.));
            let mut times = [0.; 2];
            for (i, dt) in [0.00002, 0.04].into_iter().enumerate() {
                let coarse = to_tenth(tissue.material, i, dt);
                times[i] = to_tenth(tissue.material, i, dt * 0.5);
                assert!((coarse - times[i]).abs() < 0.01 * times[i] + dt, "{name} network {i} coarse {coarse}, fine {}", times[i]);
            }
            eprintln!("{} time to 10 percent stress {times:.6?} s", tissue.report());
            assert!(times[0] < times[1]);
        }
    }
}
