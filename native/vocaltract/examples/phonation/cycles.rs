//! Compare alternate glottal pulses on the same clock as each moving constriction.
use super::{HALF, PAIR};
use musebots_registry::units::MS_PER_SECOND;
use musebots_vocaltract::v24::passive::{Breath, EdgeMotion, SlitLoad};

pub struct Interval<'a> {
    pub breath: &'a [Breath],
    pub rows: &'a [[f64; PAIR]],
    pub contact: &'a [[bool; PAIR]],
    pub edges: Option<&'a [EdgeMotion]>,
    pub loads: Option<&'a [[SlitLoad; PAIR]]>,
    pub rate: f64,
}

#[derive(Default)]
struct Pulses {
    min: [f64; PAIR],
    max: [f64; PAIR],
    volume: [f64; PAIR],
}

impl Pulses {
    /** Sum the volume on the sample grid. Split the first and last
    integration steps between the adjacent cycles. The glottal flow
    is sampled at the ends of the steps, the upper slit flow is the
    step mean. Leave reverse flow signed. */
    fn add(&mut self, side: usize, m: &[f64], end: bool, flow: impl Fn(usize) -> f64) {
        let (mut min, mut max) = (f64::INFINITY, f64::NEG_INFINITY);
        for j in m[0] as usize..m[1].ceil() as usize {
            let a = (m[0] - j as f64).max(0.);
            let b = (m[1] - j as f64).min(1.);
            let y = flow(j + 1);
            let x = if end { flow(j) } else { y };
            let left = x + a * (y - x);
            let right = x + b * (y - x);
            min = min.min(left).min(right);
            max = max.max(left).max(right);
            self.volume[side] += HALF * (left + right) * (b - a);
        }
        self.min[side] += min;
        self.max[side] += max;
    }

    fn report(&self, name: &str, where_at: &str, pairs: f64, rate: f64) {
        let [min, max] = [self.min, self.max].map(|x| x.map(|s| s / pairs));
        let volume = self.volume.map(|v| v / (rate * pairs));
        println!("{name} {where_at} flow min {min:.2?} max {max:.2?} cm³/s volume {volume:.5?} cm³");
    }
}

/** Compare both walls at the same fraction of successive true-fold
cycles. Report RMS difference divided by pooled AC RMS, retaining
each cycle's actual excursion about the mean for the whole interval.
Zero is exact repetition. A small value at every multiple of a lag
does not by itself identify the shortest period. */
fn repeat_error(name: &str, marks: &[f64], rows: &[[f64; PAIR]]) {
    use musebots_registry::arithmetic::FIVE;
    let mut centre = [0.; PAIR];
    for k in 0..PAIR {
        centre[k] = rows.iter().map(|r| r[k]).sum::<f64>() / rows.len() as f64;
    }
    for lag in 1..=(FIVE as usize).min(marks.len().saturating_sub(PAIR)) {
        let (mut difference, mut energy) = ([0.; PAIR], [0.; PAIR]);
        for (a, b) in marks.windows(PAIR).zip(marks[lag..].windows(PAIR)) {
            for j in a[0].ceil() as usize..a[1].ceil() as usize {
                let t = b[0] + (j as f64 - a[0]) * (b[1] - b[0]) / (a[1] - a[0]);
                let i = (t as usize).min(rows.len() - PAIR);
                for k in 0..PAIR {
                    let x = rows[j][k] - centre[k];
                    let y = rows[i][k] - centre[k] + (t - i as f64) * (rows[i + 1][k] - rows[i][k]);
                    difference[k] += (x - y) * (x - y);
                    energy[k] += HALF * (x * x + y * y);
                }
            }
        }
        let rms: [f64; PAIR] = std::array::from_fn(|k| (difference[k] / energy[k]).sqrt());
        if rms.iter().all(|r| r.is_finite()) {
            println!("{name} repeat at cycle lag {lag} over {} comparisons, relative RMS {rms:.5?}", marks.len() - lag - 1);
        }
    }
}

impl Interval<'_> {
    /** Mark upward crossings of mean true-fold aperture by linear
    interpolation. Also time cycles from the first closed sample
    of the membranous passage if that event exists. No threshold on
    area or contact length can stand in for a complete front seal. */
    pub fn adjacent(&self, name: &str, minimum_pairs: usize) {
        let n = self.breath.len();
        assert_eq!(n, self.rows.len());
        assert_eq!(n, self.contact.len());
        if let Some(r) = self.loads { assert_eq!(n, r.len()); }
        if n < PAIR { return }
        let mean = self.breath.iter().map(|b| b.gap).sum::<f64>() / n as f64;
        let marks: Vec<_> = self.breath.windows(PAIR).enumerate().filter_map(|(i, w)| {
            let (x, y) = (w[0].gap, w[1].gap);
            (x < mean && y >= mean).then(|| i as f64 + (mean - x) / (y - x))
        }).collect();
        if marks.len().saturating_sub(1) / PAIR >= minimum_pairs {
            repeat_error(name, &marks, self.rows);
            self.compare(name, &marks);
        }
        if let Some(edges) = self.edges {
            assert_eq!(n, edges.len());
            let closures: Vec<_> = edges.windows(PAIR).enumerate()
                .filter_map(|(i, e)| (!e[0].closed && e[1].closed).then_some((i + 1) as f64)).collect();
            if closures.len().saturating_sub(1) / PAIR >= minimum_pairs {
                self.compare(&format!("{name}/closure"), &closures);
            }
        }
    }

    /** A/B alternate from the first full cycle of this window.
    The contact test uses the positive reaction on either margin.
    Overlap requires both constrictions closed on the same step. */
    fn compare(&self, name: &str, marks: &[f64]) {
        let pairs = (marks.len() - 1) / PAIR;
        let (mut duration, mut scatter) = ([0.; PAIR], [0.; PAIR]);
        let (mut slit_min, mut glottal_min, mut glottal_max) = ([0.; PAIR], [0.; PAIR], [0.; PAIR]);
        let (mut touches, mut closed, mut together) = ([0; PAIR], [0; PAIR], [0; PAIR]);
        let (mut gap_sum, mut hits) = ([0.; PAIR], [0; PAIR]);
        let (mut true_flow, mut upper) = (Pulses::default(), Pulses::default());
        for (j, m) in marks.windows(PAIR).take(PAIR * pairs).enumerate() {
            let side = j % PAIR;
            let ms = (m[1] - m[0]) * MS_PER_SECOND / self.rate;
            let delta = ms - duration[side];
            duration[side] += delta / (1 + j / PAIR) as f64;
            scatter[side] += delta * (ms - duration[side]);
            let w = m[0].ceil() as usize..m[1].ceil() as usize;
            let hit = |i: usize| self.contact[i][0] || self.contact[i][1];
            if w.clone().any(hit) { touches[side] += 1; }
            if let Some(e) = self.edges {
                if w.clone().any(|i| e[i].closed) { closed[side] += 1; }
                if w.clone().any(|i| hit(i) && e[i].closed) { together[side] += 1; }
            }
            for i in w.clone().filter(|&i| hit(i)) {
                gap_sum[side] += self.breath[i].gap;
                hits[side] += 1;
            }
            slit_min[side] += self.rows[w.clone()].iter().map(|r| r[0].min(r[1])).fold(f64::INFINITY, f64::min);
            glottal_min[side] += self.breath[w.clone()].iter().map(|b| b.gap).fold(f64::INFINITY, f64::min);
            glottal_max[side] += self.breath[w].iter().map(|b| b.gap).fold(0., f64::max);
            true_flow.add(side, m, true, |i| self.breath[i].flow);
            if let Some(loads) = self.loads {
                upper.add(side, m, false, |i| loads[i][1].flow_cm3_s);
            }
        }
        let sd = scatter.map(|s| (s.max(0.) / pairs as f64).sqrt());
        let [slit, least, glottal] = [slit_min, glottal_min, glottal_max].map(|x| x.map(|v| v / pairs as f64));
        println!("{name} {pairs} pairs A/B periods {duration:.4?} ± {sd:.4?} ms, true max {glottal:.6?}, {name} min {slit:.6?} cm², cycles with contact {touches:?}");
        if self.edges.is_some() {
            let at_contact = [0, 1].map(|k| if hits[k] > 0 { format!("{:.6}", gap_sum[k] / hits[k] as f64) } else { "none".to_owned() });
            println!("{name} front seals {closed:?}, concurrent {together:?}, true min {least:.6?} cm², mean true area at contact [{}] cm²", at_contact.join(", "));
        }
        true_flow.report(name, "glottis", pairs as f64, self.rate);
        if self.loads.is_some() { upper.report(name, "upper", pairs as f64, self.rate); }
    }
}

/** The second displacement follows the first by a quarter of a period.
Split the ramp t−1 and its step means at 2.5. Both preserve the total
volume over [0, 4] even though the first integrals differ. */
#[test]
fn phase_and_volume_on_the_same_clock() {
    use super::{component, lag_degrees};
    use std::f64::consts::TAU;
    let phase = |i: usize| TAU * i as f64 / 16.;
    let lower = (0..=64).map(|i| phase(i).cos()).collect::<Vec<_>>();
    let upper = (0..=64).map(|i| 2. * phase(i).sin()).collect::<Vec<_>>();
    let a = component(&lower, 16., 1.);
    let b = component(&upper, 16., 1.);
    assert!((a[0].hypot(a[1]) - 1.).abs() < 1e-12);
    assert!((b[0].hypot(b[1]) - 2.).abs() < 1e-12);
    assert!((lag_degrees(a, b) - 90.).abs() < 1e-10);
    assert!((lag_degrees(b, a) + 90.).abs() < 1e-10);
    let (mut glottis, mut upper) = (Pulses::default(), Pulses::default());
    for (side, m) in [0., 2.5, 4.].windows(2).enumerate() {
        glottis.add(side, m, true, |j| j as f64 - 1.);
        upper.add(side, m, false, |j| j as f64 - 1.5);
    }
    assert_eq!(glottis.volume, [0.625, 3.375]);
    assert_eq!(upper.volume, [0.75, 3.25]);
    assert_eq!(glottis.min, [-1., 1.5]);
    assert_eq!(upper.max, [1.5, 2.5]);
}
