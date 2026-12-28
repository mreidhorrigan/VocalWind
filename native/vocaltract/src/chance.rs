/*
    White noise by the clock: a value goes by whose it is (its stream) and by the step it is asked for, and by nothing drawn
    before it. So a jet that begins a step sooner, or a mouth held a millimetre higher, is heard under the noise it was heard
    under before, and two sayings differ by what was changed in them and by nothing else. Drawn one after another from one
    generator, as until 25 December 2026, every jet's later noise was another as soon as any of them began a step sooner.
      The words are SplitMix64's (Steele, Lea & Flood 2014, doi:10.1145/2660193.2660195), whose n-th is had without those before it;
    a pair of normal values is taken from one by Marsaglia and Bray's polar method (1964, doi:10.1137/1006063), on its two halves. */

/// SplitMix64's step from a word to the next, and its mixing's shifts and factors.
use musebots_registry::arithmetic::TWO;

const GOLDEN: u64 = 0x9e37_79b9_7f4a_7c15;
const MIXED_BY: [(u32, u64); 2] = [(30, 0xbf58_476d_1ce4_e5b9), (27, 0x94d0_49bb_1331_11eb)];
const LAST_SHIFT: u32 = 31;
/// The words a step has for a pair, of which it takes 1.27 in the mean: the polar method lets one in 4.66 go.
const WORDS_A_STEP: u64 = 16;

/// Whose noise it is: another number, another draw of the same.
#[derive(Clone, Copy, Debug)]
pub struct Chance {
    seed: u64,
}

impl Chance {
    pub const fn new(seed: u64) -> Chance {
        Chance { seed }
    }

    fn word(at: u64) -> u64 {
        let z = MIXED_BY.iter().fold(at, |z, &(shift, by)| (z ^ (z >> shift)).wrapping_mul(by));
        z ^ (z >> LAST_SHIFT)
    }

    /// Two standard normal values, stream `stream`'s at step `step`.
    pub fn pair(self, stream: usize, step: u32) -> (f64, f64) {
        const HALF: f64 = (1u64 << 31) as f64;
        let of = Chance::word(self.seed.wrapping_add(GOLDEN.wrapping_mul(1 + stream as u64)));
        let mut at = of.wrapping_add(GOLDEN.wrapping_mul(WORDS_A_STEP * step as u64));
        loop {
            at = at.wrapping_add(GOLDEN);
            let word = Chance::word(at);
            let (u, v) = (word as u32 as i32 as f64 / HALF, (word >> u32::BITS) as u32 as i32 as f64 / HALF);
            let s = u * u + v * v;
            if s < 1.0 && s > 0.0 {
                let by = (-TWO * s.ln() / s).sqrt();
                return (u * by, v * by);
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /**
        A stream's values are normal -- their mean, their spread and their fourth moment a normal's, within four times what as
        many draws leave to chance --, neither a value's neighbour's, nor its pair's, nor another stream's or another seed's;
        and one is what it is whatever was drawn before it. */
    #[test]
    fn a_streams_noise_is_white_and_goes_by_its_step_alone() {
        const DRAWN: usize = 200_000;
        const FOURTH: f64 = 3.0;
        let chance = Chance::new(10);
        let drawn = |chance: Chance, stream: usize| -> Vec<(f64, f64)> { (0..DRAWN).map(|n| chance.pair(stream, n as u32)).collect() };
        let own = drawn(chance, 1);
        let mean = |f: &dyn Fn(usize) -> f64| (0..DRAWN).map(f).sum::<f64>() / DRAWN as f64;
        let within = 4.0 / (DRAWN as f64).sqrt();
        assert!(mean(&|n| own[n].0).abs() < within, "its mean {:.4}", mean(&|n| own[n].0));
        assert!((mean(&|n| own[n].0.powi(2)) - 1.0).abs() < 2f64.sqrt() * within, "its power {:.4}", mean(&|n| own[n].0.powi(2)));
        assert!((mean(&|n| own[n].0.powi(4)) - FOURTH).abs() < 96f64.sqrt() * within, "its fourth moment {:.4}", mean(&|n| own[n].0.powi(4)));
        for (what, other) in [("another stream's", drawn(chance, 2)), ("another seed's", drawn(Chance::new(11), 1))] {
            let shared = mean(&|n| own[n].0 * other[n].0);
            assert!(shared.abs() < within, "{what} {shared:.4} of it");
        }
        for (what, shared) in [("its neighbour", mean(&|n| own[n].0 * own[(n + 1) % DRAWN].0)), ("its pair", mean(&|n| own[n].0 * own[n].1))] {
            assert!(shared.abs() < within, "{what} {shared:.4} of it");
        }
        assert_eq!(chance.pair(1, 777), own[777]);
    }
}
