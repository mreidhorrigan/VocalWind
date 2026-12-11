/*
    VocalTractLab 2.4's glottal pulse by Liljencrants and Fant's model (LfPulse.cpp; G. Fant, J. Liljencrants & Q. Lin
    1985, "A four-parameter model of glottal flow", STL-QPSR 26(4), 1-13): one period of the glottal flow, or of its
    derivative, from its amplitude, its open quotient, its speed quotient and its tilt. It is the vocabulary singers'
    measured flow is published in, so that the engine's own glottal flow can be read in the papers' terms, and the plain
    source a path's test needs (research/VOCALWIND_DEEPER_MODELS.md, 5; the owner, 20 November 2026: "including the
    addition of the remaining VTL features"). Each expression in the C++'s order, its two values of pi and its guards
    with it. Its numbers: acoustics/tract.json `lfPulse`. */
use super::constants::PI;

include!(concat!(env!("OUT_DIR"), "/tract-v24-lf-pulse.rs"));

/**
    `f0`: Hz: kept as the C++ keeps it; a period is made whatever it is.

    `amp`: The pulse's peak flow (cm3/s).

    `oq`: The open quotient, 0 to 1; the speed quotient, 1 to 2 and over; the tilt, 0 to 0.2. */
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct LfPulse {
    pub f0: f64,
    pub amp: f64,
    pub oq: f64,
    pub sq: f64,
    pub tl: f64,
}

impl Default for LfPulse {
    fn default() -> Self {
        LfPulse { f0: LF_F0_HZ, amp: LF_AMPLITUDE_CM3_S, oq: LF_OPEN_QUOTIENT, sq: LF_SPEED_QUOTIENT, tl: LF_TILT }
    }
}

impl LfPulse {
    /// One period in `n` samples (getPulse): the glottal flow (cm3/s), or its derivative over the period's own time.
    // (the period is one: the scaling comes later, as the C++ says)
    pub fn pulse(&self, n: usize, derivative: bool) -> Vec<f64> {
        let t0 = 1.0;
        let te = self.oq;
        let tp = (te * self.sq) / (1.0 + self.sq);
        let mut ta = self.tl;
        if ta < LF_LEAST_TILT {
            ta = LF_LEAST_TILT;
        }
        if ta > t0 - te {
            ta = t0 - te;
        }
        let epsilon = epsilon(ta, te);
        let alpha = alpha(tp, te, ta, epsilon);
        let b = amplitude(self.amp, tp, alpha);
        let w = LF_PULSE_PI / tp;
        let mut x = vec![0.0; n];
        if derivative {
            let c1 = (b * (alpha * te).exp() * (w * te).sin()) / (epsilon * ta);
            let c2 = (-epsilon * (t0 - te)).exp();
            for (i, v) in x.iter_mut().enumerate() {
                let t = i as f64 / n as f64;
                *v = if t <= te { b * (alpha * t).exp() * (w * t).sin() } else { c1 * ((-epsilon * (t - te)).exp() - c2) };
            }
        } else {
            let u1_te = (b * ((alpha * te).exp() * (alpha * (w * te).sin() - w * (w * te).cos()) + w)) / (w * w + alpha * alpha);
            let pre_factor = (b * (alpha * te).exp() * (w * te).sin() * (epsilon * te).exp()) / (epsilon * ta);
            let f2_te = pre_factor * (-(-epsilon * te).exp() / epsilon - te * (-epsilon * t0).exp());
            for (i, v) in x.iter_mut().enumerate() {
                let t = i as f64 / n as f64;
                *v = if t <= te {
                    (b * ((alpha * t).exp() * (alpha * (w * t).sin() - w * (w * t).cos()) + w)) / (w * w + alpha * alpha)
                } else {
                    u1_te + pre_factor * (-(-epsilon * t).exp() / epsilon - t * (-epsilon * t0).exp()) - f2_te
                }
            };
        }
        x
    }
}

/**
    The exponent of the pulse's return (getEpsilon), by Newton's iteration from one over the return's time constant.
    The C++ never counts its steps, and so ends only where its function is near nothing; the port gives up at
    LF_MOST_EPSILON_STEPS, which no pulse the C++ returns takes. */
fn epsilon(ta: f64, te: f64) -> f64 {
    let mut ta = ta;
    let mut c = 1.0 - te;
    if c < LF_EPSILON_LEAST_CLOSED {
        c = LF_EPSILON_LEAST_CLOSED;
    }
    if ta < LF_EPSILON_LEAST_TILT {
        ta = LF_EPSILON_LEAST_TILT;
    }
    if ta > c - LF_EPSILON_MARGIN {
        ta = c - LF_EPSILON_MARGIN;
    }
    let mut epsilon = 1.0 / ta;
    for _ in 0..LF_MOST_EPSILON_STEPS {
        let h = 1.0 - (-epsilon * c).exp() - epsilon * ta;
        let h2 = c * (-epsilon * c).exp() - ta;
        epsilon -= h / h2;
        if !(h.abs() > LF_TOLERANCE) {
            return epsilon;
        }
    }
    panic!("the Liljencrants-Fant pulse's return: its exponent not found for a return phase of {ta} and an open quotient of {te}");
}

/**
    The exponent of the pulse's rise (getAlpha): the least whole number at which its function turns negative, then the
    rule of false position between it and nothing. */
fn alpha(tp: f64, te: f64, ta: f64, epsilon: f64) -> f64 {
    let w = PI / tp;
    let w2 = w * w;
    let (sin, cos) = ((w * te).sin(), (w * te).cos());
    let x = (sin * (epsilon * te).exp() * (-(-epsilon).exp() / epsilon - (-epsilon).exp())) / (epsilon * ta);
    let y = (sin * (epsilon * te).exp() * (-(-epsilon * te).exp() / epsilon - te * (-epsilon).exp())) / (epsilon * ta);
    let h = |a: f64| w / (w2 + a * a) + (a * te).exp() * ((a * sin - w * cos) / (w2 + a * a) + x - y);
    let mut a = [0.0f64; 2];
    let mut h1;
    let mut steps = 0;
    loop {
        steps += 1;
        a[1] += 1.0;
        h1 = h(a[1]);
        if !(steps < LF_ALPHA_STEPS && h1 >= 0.0) {
            break;
        }
    }
    if h1 >= 0.0 {
        return 0.0;
    }
    steps = 0;
    loop {
        let (h0, h1) = (h(a[0]), h(a[1]));
        let new_alpha = a[0] - (h0 * (a[1] - a[0])) / (h1 - h0);
        let new_h = h(new_alpha);
        if new_h < 0.0 {
            a[1] = new_alpha;
        } else {
            a[0] = new_alpha;
        }
        steps += 1;
        if !(steps < LF_ALPHA_STEPS && new_h.abs() > LF_TOLERANCE) {
            return new_alpha;
        }
    }
}

/// The amplitude of the derivative's first part for a flow's amplitude (getB).
fn amplitude(amp: f64, tp: f64, alpha: f64) -> f64 {
    let w = LF_PULSE_PI / tp;
    let help = ((alpha * tp).exp() * (alpha * (w * tp).sin() - w * (w * tp).cos()) + w) / (w * w + alpha * alpha);
    amp / help
}

#[cfg(test)]
mod tests {
    use super::*;

    /**
        The flow begins at nothing, peaks at its amplitude where the speed quotient puts the peak, and is back near
        nothing at the period's end; its derivative's steepest fall is at the open quotient. */
    #[test]
    fn a_pulse_has_its_shape() {
        let p = LfPulse::default();
        let n = 4800;
        let flow = p.pulse(n, false);
        assert_eq!(flow[0], 0.0);
        let (at, peak) = flow.iter().enumerate().fold((0, f64::MIN), |a, (i, v)| if *v > a.1 { (i, *v) } else { a });
        assert!((peak - p.amp).abs() < 0.01 * p.amp, "its peak {peak} cm3/s");
        let tp = p.oq * p.sq / (1.0 + p.sq);
        assert!((at as f64 / n as f64 - tp).abs() < 0.002, "its peak at {} of the period, not {tp}", at as f64 / n as f64);
        assert!(flow[n - 1].abs() < 0.02 * p.amp, "its end {} cm3/s", flow[n - 1]);
        let slope = p.pulse(n, true);
        let steepest = slope.iter().enumerate().fold((0, f64::MAX), |a, (i, v)| if *v < a.1 { (i, *v) } else { a }).0;
        assert!((steepest as f64 / n as f64 - p.oq).abs() < 0.002, "its steepest fall at {} of the period", steepest as f64 / n as f64);
    }
}
