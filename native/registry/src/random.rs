// Shared deterministic draws. The splitmix64 every engine takes (G. L. Steele, D. Lea & C. H. Flood 2014, "Fast splittable pseudorandom number
// generators", OOPSLA '14, doi:10.1145/2660193.2660195; S. Vigna's 64-bit form): the winds engine's noise seeded by it
// (native/openwind src/controls.rs Normal), the strings' balance port's uniform stream drawn from it (native/
// strings-balance src/step.rs Uniform). Its constants are the algorithm's: the 64-bit golden ratio it steps by (2^64
// over the golden ratio, the 32-bit one's registry/physics/constants.json golden-ratio-32 widened) and its two mixing
// multipliers.

use crate::arithmetic::{QUADRUPLE, TWO};
use crate::computing::{
    MULBERRY_ODD, MULBERRY_SHIFTS, SPLITMIX_FIRST, SPLITMIX_SECOND, SPLITMIX_SHIFTS, XORSHIFT32_SHIFTS, XORSHIFT64_SHIFTS,
    XOSHIRO256_SHIFTS,
};
pub use crate::computing::{MULBERRY_STEP, SPLITMIX_STEP as GOLDEN_GAMMA};

/// A 32-bit draw divided by its state count lies in [0, 1).
pub const WORD_SPAN: f64 = u32::MAX as f64 + 1.0;

#[inline]
pub fn splitmix64(state: &mut u64) -> u64 {
    let [a, b, c] = SPLITMIX_SHIFTS;
    *state = state.wrapping_add(GOLDEN_GAMMA);
    let mut z = *state;
    z = (z ^ (z >> a)).wrapping_mul(SPLITMIX_FIRST);
    z = (z ^ (z >> b)).wrapping_mul(SPLITMIX_SECOND);
    z ^ (z >> c)
}

/** Marsaglia's generator with the shift tuple for the state width. */
macro_rules! xorshift {
    ($name:ident, $word:ty, $shifts:ident) => {
        #[inline]
        pub fn $name(state: &mut $word) -> $word {
            let [a, b, c] = $shifts;
            let mut x = *state;
            x ^= x << a;
            x ^= x >> b;
            x ^= x << c;
            *state = x;
            x
        }
    };
}
xorshift!(xorshift32, u32, XORSHIFT32_SHIFTS);
xorshift!(xorshift64, u64, XORSHIFT64_SHIFTS);

const MANTISSA_SPAN: f64 = (1u64 << f64::MANTISSA_DIGITS) as f64;

/** The high bits of a 64-bit draw, uniformly in [0,1). */
#[inline]
pub fn unit64(word: u64) -> f64 {
    (word >> (u64::BITS - f64::MANTISSA_DIGITS)) as f64 / MANTISSA_SPAN
}

/** The midpoint of a bin in (0, 1). Reserve one significant bit for the half-bin offset. */
#[inline]
pub fn open_unit64(word: u64) -> f64 {
    const BITS: u32 = f64::MANTISSA_DIGITS - 1;
    ((word >> (u64::BITS - BITS)) as f64 + crate::arithmetic::HALF) / ((1u64 << BITS) as f64)
}

/** Box and Muller. The caller chooses the positive first draw and whether to keep the second deviate. */
#[inline]
pub fn normal_pair<N: crate::real::Real>(u: N, v: N) -> (N, N) {
    let radius = (u.ln() * -TWO).sqrt();
    let angle = v * std::f64::consts::TAU;
    (radius * angle.cos(), radius * angle.sin())
}

#[inline]
pub fn signed64(state: &mut u64) -> f64 {
    unit64(xorshift64(state)) * TWO - 1.0
}

/** Blackman and Vigna's xoshiro256++ with its splitmix64 initialization. */
#[derive(Clone, Copy)]
pub struct Xoshiro256PlusPlus([u64; QUADRUPLE]);

impl Xoshiro256PlusPlus {
    pub fn new(mut seed: u64) -> Self {
        Self(std::array::from_fn(|_| splitmix64(&mut seed)))
    }

    #[inline]
    pub fn draw(&mut self) -> u64 {
        let [out, shift, turn] = XOSHIRO256_SHIFTS;
        let [a, b, c, d] = &mut self.0;
        let result = a.wrapping_add(*d).rotate_left(out).wrapping_add(*a);
        let t = *b << shift;
        *c ^= *a;
        *d ^= *b;
        *b ^= *c;
        *a ^= *d;
        *c ^= t;
        *d = d.rotate_left(turn);
        result
    }

    /** Uniform on (0,1], so a logarithm remains finite. */
    #[inline]
    pub fn positive(&mut self) -> f64 {
        unit64(self.draw()) + 1.0 / MANTISSA_SPAN
    }
}

/// Ettinger's counter and mix as in public/shared/mulberry32.js.
#[inline]
pub fn mulberry32(state: &mut u32) -> f64 {
    let [a, b, c] = MULBERRY_SHIFTS;
    *state = state.wrapping_add(MULBERRY_STEP);
    let mut t = *state;
    t = (t ^ (t >> a)).wrapping_mul(t | 1);
    t ^= t.wrapping_add((t ^ (t >> b)).wrapping_mul(t | MULBERRY_ODD));
    f64::from(t ^ (t >> c)) / WORD_SPAN
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn browser_streams_match_each_word() {
        let (mut noise, mut stream) = (1, 0);
        for (shift, draw) in [(270369, 1144304738), (67634689, 1416247), (2647435461, 958946056), (307599695, 627933444)] {
            assert_eq!(xorshift32(&mut noise), shift);
            assert_eq!(mulberry32(&mut stream) * WORD_SPAN, f64::from(draw));
        }
    }

    #[test]
    fn wind_and_noise_streams_keep_their_reference_words() {
        let mut x = 1;
        let mut stream = Xoshiro256PlusPlus::new(0);
        for (shift, draw) in [
            (0x0000_0000_4082_2041, 0x5317_5d61_490b_23df),
            (0x1000_4106_0c01_1441, 0x61da_6f3d_c380_d507),
            (0x9b1e_842f_6e86_2629, 0x5c0f_df91_ec9a_7bfc),
            (0xf554_f503_555d_8025, 0x02ee_bf8c_3bbe_5e1a),
            (0x860c_1fb0_9059_9265, 0x7eca_04eb_af4a_5eea),
            (0xf6b0_5302_e553_1801, 0x0543_c377_57f0_8d9a),
        ] {
            assert_eq!(xorshift64(&mut x), shift);
            assert_eq!(stream.draw(), draw);
        }
    }

    // (Vigna's reference stream from seed 0: its first outputs as his splitmix64.c gives them.)
    #[test]
    fn the_reference_stream() {
        let mut state = 0u64;
        assert_eq!(splitmix64(&mut state), 0xe220_a839_7b1d_cdaf);
        assert_eq!(splitmix64(&mut state), 0x6e78_9e6a_a1b9_65f4);
    }
}
