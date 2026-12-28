/// What a step a sample long is worked out with: complex numbers and pairs by the machine's fused operation, and 2.4's flow law of several passages at once.
use super::*;
use musebots_registry::arithmetic::PAIR;

/// Two values side by side: a mean flow's and half a difference's, or a value's by a real and an imaginary part.
pub(super) type Two = [f64; PAIR];

/// a b + c: by the machine's one instruction where it has one; where it has none that one is a routine, many times slower than the two.
#[inline(always)]
pub(crate) fn fused(a: f64, b: f64, c: f64) -> f64 {
    if cfg!(any(target_arch = "aarch64", target_feature = "fma")) {
        a.mul_add(b, c)
    } else {
        a * b + c
    }
}

/// a b + c, of complex numbers.
#[inline(always)]
pub(super) fn times_plus(a: Complex, b: Complex, c: Complex) -> Complex {
    Complex::new(fused(-a.im, b.im, fused(a.re, b.re, c.re)), fused(a.im, b.re, fused(a.re, b.im, c.im)))
}

/// a b, of complex numbers.
#[inline(always)]
pub(super) fn times(a: Complex, b: Complex) -> Complex {
    Complex::new(fused(-a.im, b.im, a.re * b.re), fused(a.im, b.re, a.re * b.im))
}

/// a x + c, x real.
#[inline(always)]
pub(super) fn scaled_plus(a: Two, x: f64, c: Two) -> Two {
    [fused(a[0], x, c[0]), fused(a[1], x, c[1])]
}

/// The fifth root's power, and what Newton's round moves by.
const FIFTH: f64 = 0.2;
/// The bits of a float's one over its fifth root, but for a fifth of its own: set so that the guess is nowhere over 3.2 % off.
const FIFTH_ROOT_BITS: f64 = ((1.0 + FIFTH) * 1023.0 - 0.059) * (1u64 << 52) as f64;
/// Newton's rounds from that guess to a float's last place, each leaving three times its error's square.
const FIFTH_ROOT_ROUNDS: usize = 4;
const _: () = assert!(DC_EXPONENT == 2.6 && AC_EXPONENT == 1.0, "2.4's flow law's power is taken by a fifth root");

/// `viscous_per_length` of several areas side by side, to a float's last places: (1/a)^2.6 is (1/a)^3 times the square of one over its fifth root.
#[inline(always)]
pub(crate) fn viscous_side_by_side<const N: usize>(areas: &[f64; N]) -> [f64; N] {
    let (x, unsteady) = (areas.map(|a| REF_AREA_CM2 / a), AC_R0 * AC_FREQUENCY_HZ.sqrt());
    let mut root = x.map(|x| f64::from_bits((FIFTH_ROOT_BITS - FIFTH * x.to_bits() as f64) as u64));
    for _ in 0..FIFTH_ROOT_ROUNDS {
        root = std::array::from_fn(|k| {
            let (r, square) = (root[k], root[k] * root[k]);
            r * fused(-FIFTH * (x[k] * r), square * square, 1.0 + FIFTH)
        });
    }
    std::array::from_fn(|k| (DC_R0 * (x[k] * x[k]) * x[k] * (root[k] * root[k])).max(unsteady * x[k]))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// From a passage all but shut to the widest: the law of several at once is the law of each.
    #[test]
    fn the_flow_law_of_several_at_once_is_each_ones() {
        const LEAST: f64 = 1e-4;
        const WIDEST: f64 = 30.0;
        const TRIED: usize = 4000;
        let mut worst = 0.0f64;
        for i in 0..TRIED {
            let areas: [f64; 4] = std::array::from_fn(|k| LEAST * (WIDEST / LEAST).powf((i as f64 + k as f64 / 4.0) / TRIED as f64));
            for (a, side) in areas.iter().zip(viscous_side_by_side(&areas)) {
                worst = worst.max((side / viscous_per_length(*a) - 1.0).abs());
            }
        }
        assert!(worst < 1e-14, "{worst:.1e} off");
    }
}
