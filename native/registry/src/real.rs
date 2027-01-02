/*! What a formula computes on: ordinary doubles in an engine, numbers that carry their derivatives in a fit, and names
where the browser's copy of it is printed (view/browser/formulas.rs). */
use crate::arithmetic::{ONE, PAIR, THREE};
use std::f64::consts::{LN_2, LN_10};
use std::ops::{Add, Div, Mul, Neg, Sub};

pub trait Real:
    Copy
    + Add<Output = Self>
    + Sub<Output = Self>
    + Mul<Output = Self>
    + Div<Output = Self>
    + Neg<Output = Self>
    + Add<f64, Output = Self>
    + Sub<f64, Output = Self>
    + Mul<f64, Output = Self>
    + Div<f64, Output = Self>
{
    // A constant: no derivative.
    fn cst(x: f64) -> Self;
    // Its value, for the choices the computation makes (a branch, a comparison, a series' end).
    fn value(self) -> f64;
    fn sqrt(self) -> Self;
    fn exp(self) -> Self;
    fn ln(self) -> Self;
    fn ln_1p(self) -> Self;
    fn sin(self) -> Self;
    fn cos(self) -> Self;
    fn sinh(self) -> Self;
    fn cosh(self) -> Self;
    fn recip(self) -> Self {
        Self::cst(1.0) / self
    }
    fn log2(self) -> Self {
        self.ln() / LN_2
    }
    fn log10(self) -> Self {
        self.ln() / LN_10
    }
    fn powf(self, power: Self) -> Self {
        (self.ln() * power).exp()
    }
    fn cbrt(self) -> Self {
        self.powf(Self::cst(ONE / THREE))
    }
    /** A whole power over nought, by the products a compiled one takes. */
    fn powi(self, power: i32) -> Self {
        let half = power / PAIR as i32;
        match power % PAIR as i32 {
            _ if half == 0 => self,
            0 => (self * self).powi(half),
            _ => (self * self).powi(half) * self,
        }
    }
    fn max(self, other: Self) -> Self {
        if self.value() < other.value() { other } else { self }
    }
}

impl Real for f64 {
    #[inline]
    fn cst(x: f64) -> f64 {
        x
    }
    #[inline]
    fn value(self) -> f64 {
        self
    }
    #[inline]
    fn sqrt(self) -> f64 {
        f64::sqrt(self)
    }
    #[inline]
    fn exp(self) -> f64 {
        f64::exp(self)
    }
    #[inline]
    fn ln(self) -> f64 {
        f64::ln(self)
    }
    #[inline]
    fn ln_1p(self) -> f64 {
        f64::ln_1p(self)
    }
    #[inline]
    fn log2(self) -> f64 {
        f64::log2(self)
    }
    #[inline]
    fn log10(self) -> f64 {
        f64::log10(self)
    }
    #[inline]
    fn powf(self, power: f64) -> f64 {
        f64::powf(self, power)
    }
    #[inline]
    fn cbrt(self) -> f64 {
        f64::cbrt(self)
    }
    #[inline]
    fn powi(self, power: i32) -> f64 {
        f64::powi(self, power)
    }
    #[inline]
    fn max(self, other: f64) -> f64 {
        f64::max(self, other)
    }
    #[inline]
    fn sin(self) -> f64 {
        f64::sin(self)
    }
    #[inline]
    fn cos(self) -> f64 {
        f64::cos(self)
    }
    #[inline]
    fn sinh(self) -> f64 {
        f64::sinh(self)
    }
    #[inline]
    fn cosh(self) -> f64 {
        f64::cosh(self)
    }
}
