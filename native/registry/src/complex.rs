//! Rectangular binary64 arithmetic shared by the voice and string solvers.
use crate::arithmetic::TWO;
use std::f64::consts::PI;
use std::ops::{Add, AddAssign, Div, Mul, Neg, Sub, SubAssign};

/** The two rounding choices belong to the original algorithms. HYPOT
selects scaled magnitude. INVERT selects multiplication by the reciprocal
before summing instead of division after summing. */
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Complex<const HYPOT: bool, const INVERT: bool> {
    pub re: f64,
    pub im: f64,
}

impl<const H: bool, const R: bool> Complex<H, R> {
    pub const ZERO: Self = Self { re: 0.0, im: 0.0 };
    pub const ONE: Self = Self { re: 1.0, im: 0.0 };
    pub const I: Self = Self { re: 0.0, im: 1.0 };

    pub const fn new(re: f64, im: f64) -> Self {
        Self { re, im }
    }

    pub fn norm_sqr(self) -> f64 {
        self.re * self.re + self.im * self.im
    }

    pub fn abs(self) -> f64 {
        if H {
            self.re.hypot(self.im)
        } else {
            self.norm_sqr().sqrt()
        }
    }

    pub fn scale(self, k: f64) -> Self {
        self * k
    }

    pub fn turn(theta: f64) -> Self {
        Self { re: theta.cos(), im: theta.sin() }
    }

    pub fn real(re: f64) -> Self {
        Self { re, im: 0.0 }
    }

    pub fn cis(t: f64) -> Self {
        let (s, c) = t.sin_cos();
        Self { re: c, im: s }
    }

    pub fn conj(self) -> Self {
        Self { re: self.re, im: -self.im }
    }

    pub fn times_i(self) -> Self {
        Self { re: -self.im, im: self.re }
    }

    pub fn is_finite(self) -> bool {
        self.re.is_finite() && self.im.is_finite()
    }

    pub fn tone(hz: f64) -> Self {
        Self::new(0.0, TWO * PI * hz)
    }

    pub fn resonance(hz: f64, width_hz: f64) -> Self {
        Self::new(-PI * width_hz, TWO * PI * hz)
    }

    pub fn frequency_and_bandwidth(self) -> (f64, f64) {
        (self.im / (TWO * PI), -self.re / PI)
    }

    pub fn recip(self) -> Self {
        let d = self.norm_sqr();
        Self::new(self.re / d, -self.im / d)
    }

    pub fn exp(self) -> Self {
        let m = self.re.exp();
        Self::new(m * self.im.cos(), m * self.im.sin())
    }

    pub fn sqrt(self) -> Self {
        let m = self.abs();
        Self::new(((m + self.re) / TWO).sqrt(), ((m - self.re) / TWO).sqrt().copysign(self.im))
    }

    pub fn sinh(self) -> Self {
        Self::new(self.re.sinh() * self.im.cos(), self.re.cosh() * self.im.sin())
    }

    pub fn cosh(self) -> Self {
        Self::new(self.re.cosh() * self.im.cos(), self.re.sinh() * self.im.sin())
    }

    pub fn tanh(self) -> Self {
        let (a, b) = (self.re + self.re, self.im + self.im);
        let d = a.cosh() + b.cos();
        Self::new(a.sinh() / d, b.sin() / d)
    }
}

impl<const H: bool, const R: bool> Add for Complex<H, R> {
    type Output = Self;
    #[inline]
    fn add(self, o: Self) -> Self {
        Self { re: self.re + o.re, im: self.im + o.im }
    }
}
impl<const H: bool, const R: bool> Sub for Complex<H, R> {
    type Output = Self;
    #[inline]
    fn sub(self, o: Self) -> Self {
        Self { re: self.re - o.re, im: self.im - o.im }
    }
}
impl<const H: bool, const R: bool> Mul for Complex<H, R> {
    type Output = Self;
    #[inline]
    fn mul(self, o: Self) -> Self {
        Self { re: self.re * o.re - self.im * o.im, im: self.re * o.im + self.im * o.re }
    }
}
impl<const H: bool, const R: bool> Mul<f64> for Complex<H, R> {
    type Output = Self;
    #[inline]
    fn mul(self, s: f64) -> Self {
        Self { re: self.re * s, im: self.im * s }
    }
}
impl<const H: bool, const R: bool> Div<f64> for Complex<H, R> {
    type Output = Self;
    #[inline]
    fn div(self, s: f64) -> Self {
        Self { re: self.re / s, im: self.im / s }
    }
}
impl<const H: bool, const R: bool> Div for Complex<H, R> {
    type Output = Self;
    #[inline]
    fn div(self, o: Self) -> Self {
        if R {
            return self * o.recip();
        }
        let d = o.norm_sqr();
        Self { re: (self.re * o.re + self.im * o.im) / d, im: (self.im * o.re - self.re * o.im) / d }
    }
}
impl<const H: bool, const R: bool> Neg for Complex<H, R> {
    type Output = Self;
    #[inline]
    fn neg(self) -> Self {
        Self { re: -self.re, im: -self.im }
    }
}
impl<const H: bool, const R: bool> AddAssign for Complex<H, R> {
    #[inline]
    fn add_assign(&mut self, o: Self) {
        self.re += o.re;
        self.im += o.im;
    }
}
impl<const H: bool, const R: bool> SubAssign for Complex<H, R> {
    #[inline]
    fn sub_assign(&mut self, o: Self) {
        self.re -= o.re;
        self.im -= o.im;
    }
}

/// Identical complex inputs with the two historic orders of scalar arithmetic.
#[test]
fn solvers_retain_their_rounding() {
    use std::f64::consts::{E, FRAC_1_SQRT_2, SQRT_2};
    fn check<const H: bool, const R: bool>(a: f64, b: f64, c: f64, d: f64) {
        let x = Complex::<H, R>::new(a, b);
        let y = Complex::<H, R>::new(c, d);
        let pair = |z: Complex<H, R>| (z.re.to_bits(), z.im.to_bits());
        let bits = |r: f64, i: f64| (r.to_bits(), i.to_bits());
        let norm = if H { a.hypot(b) } else { (a * a + b * b).sqrt() };
        assert_eq!(x.abs().to_bits(), norm.to_bits());
        assert_eq!(pair(x + y), bits(a + c, b + d));
        assert_eq!(pair(x - y), bits(a - c, b - d));
        assert_eq!(pair(x * y), bits(a * c - b * d, a * d + b * c));
        let divisor = c * c + d * d;
        let expected = if R {
            let (u, v) = (c / divisor, -d / divisor);
            bits(a * u - b * v, a * v + b * u)
        } else {
            bits((a * c + b * d) / divisor, (b * c - a * d) / divisor)
        };
        assert_eq!(pair(x / y), expected);
    }
    for a in [0., -0., PI, -E, f64::EPSILON, SQRT_2] {
        for b in [-FRAC_1_SQRT_2, PI, 1., -1.] {
            for (c, d) in [(PI, E), (-E, SQRT_2), (0., -1.), (SQRT_2, -0.)] {
                check::<true, false>(a, b, c, d);
                check::<true, true>(a, b, c, d);
                check::<false, false>(a, b, c, d);
            }
        }
    }
}
