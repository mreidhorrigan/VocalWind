/*! Gauss-Legendre quadrature on the unit interval. Both physical models use Newton
iteration on the three-term recurrence. The cavity calibration mirrors each root
with its last Newton slope. Reed integration refines both sides independently
and normalizes symmetric pairs as in leggauss. */
use crate::arithmetic::{HALF, PAIR, QUARTER};
use std::f64::consts::PI;

#[derive(Clone, Copy)]
pub enum Symmetry {
    Mirror,
    Average,
}

fn polynomial(n: usize, z: f64) -> (f64, f64) {
    let (mut previous, mut p) = (1., z);
    for k in PAIR..=n {
        let next = ((PAIR * k - 1) as f64 * z * p - (k - 1) as f64 * previous) / k as f64;
        previous = p;
        p = next;
    }
    let derivative = if n == 1 { 1. } else { n as f64 * (z * p - previous) / (z * z - 1.) };
    (p, derivative)
}

pub fn gauss_legendre(n: usize, steps: usize, tolerance: f64, symmetry: Symmetry) -> (Vec<f64>, Vec<f64>) {
    let (mut x, mut w) = (vec![0.; n], vec![0.; n]);
    let average = matches!(symmetry, Symmetry::Average);
    let count = if average { n } else { n.div_ceil(PAIR) };
    for i in 0..count {
        let mut z = (PI * (i as f64 + (1. - QUARTER)) / (n as f64 + HALF)).cos();
        let mut slope = 0.;
        for _ in 0..steps {
            let (p, derivative) = polynomial(n, z);
            slope = derivative;
            let step = p / slope;
            let old = z;
            z -= step;
            let done = if average { step.abs() <= tolerance * z.abs().max(1.) } else { (z - old).abs() < tolerance };
            if done {
                break;
            }
        }
        if average {
            slope = polynomial(n, z).1
        }
        let reciprocal = 1. / ((1. - z * z) * slope * slope);
        x[i] = z;
        w[i] = reciprocal;
        if !average {
            x[n - 1 - i] = -z;
            w[n - 1 - i] = reciprocal;
        }
    }
    if average {
        for i in 0..n.div_ceil(PAIR) {
            let j = n - 1 - i;
            let node = (x[i] - x[j]) * HALF;
            let weight = w[i] + w[j];
            x[i] = node;
            x[j] = -node;
            w[i] = weight;
            w[j] = weight;
        }
        let total: f64 = w.iter().sum();
        for v in &mut w {
            *v /= total;
        }
    }
    for v in &mut x {
        *v = (1. - *v) * HALF;
    }
    (x, w)
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn integrate_through_twice_the_order_minus_one() {
        for order in 1..=36 {
            for form in [Symmetry::Mirror, Symmetry::Average] {
                let (x, w) = gauss_legendre(order, 100, 1e-15, form);
                assert!(x.windows(2).all(|v| v[0] < v[1]));
                assert!(w.iter().all(|v| *v > 0.));
                for degree in 0..2 * order {
                    let value: f64 = x.iter().zip(&w).map(|(x, w)| w * x.powi(degree as i32)).sum();
                    assert!((value - 1. / (degree + 1) as f64).abs() < 1e-13);
                }
            }
        }
    }
}
