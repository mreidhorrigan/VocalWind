/*!
    How the tract goes between shapes that do not count alike (gestural.rs; research/VOCALWIND_LANGUAGES.md, "English").

    A score's parameters approach every target at one pace, and people's resonances go from every sound to the next at
    one pace (resonances.rs `Moves`); but a tract's resonances do not follow its parameters evenly. The second falls to a
    [w]'s only as its lips come to their last, so that a tract half way there from an open vowel still sounds a quarter of
    the way; the closer held of two sounds is always the later heard and the sooner lost. So each shape has a weight
    (VocalTract::weights, found on the body's own resonances: weights.rs), and the tract stands at the mean of its
    targets, each weighed by that and by how far its approach has come:

    ```text
    P(t) = sum(w g(t) P) / sum(w g(t)),
    ```

    both sums the approach every parameter takes, of targets w P and of targets w. Between shapes that weigh alike it is
    that approach itself: a consonant is laid at its vowel's weight, so that it closes and opens as it is measured to. */
use crate::gestural::Target;
use crate::v24::gestural::{param_curve_from, param_state, Taken, APPROACH_ORDER};
use musebots_registry::arithmetic::PAIR;

/// The binomials of Leibniz's rule up to a state's last derivative, a row an order.
const LEIBNIZ: [[f64; APPROACH_ORDER]; APPROACH_ORDER] = [[1.0, 0.0, 0.0, 0.0, 0.0], [1.0, 1.0, 0.0, 0.0, 0.0], [1.0, 2.0, 1.0, 0.0, 0.0], [1.0, 3.0, 3.0, 1.0, 0.0], [1.0, 4.0, 6.0, 4.0, 1.0]];

/// The two sums' targets: none where every target counts alike.
fn sums(targets: &[Target], weights: &[f64]) -> Option<[Vec<Target>; PAIR]> {
    let alike = weights.windows(PAIR).all(|w| w[0] == w[1]);
    let of = |value: fn(f64, f64) -> f64| targets.iter().zip(weights).map(|(t, w)| Target { value: value(t.value, *w), ..*t }).collect();
    (!alike).then(|| [of(|value, weight| value * weight), of(|_, weight| weight)])
}

/// Where the two sums are taken up, the parameter taken up at `from`: it as it is, at the weight of the target that moment falls in.
fn taken_up(from: Option<Taken>, targets: &[Target], weights: &[f64]) -> [Option<Taken>; PAIR] {
    let Some(taken) = from else { return [None, None] };
    let ends = targets.iter().scan(0.0, |end, t| {
        *end += t.duration;
        Some(*end)
    });
    let weight = ends.zip(weights).find(|(end, _)| taken.at_s <= *end).or(weights.last().map(|w| (0.0, w))).map_or(1.0, |(_, w)| *w);
    let still = std::array::from_fn(|k| if k == 0 { weight } else { 0.0 });
    [Some(Taken { state: taken.state.map(|x| x * weight), ..taken }), Some(Taken { state: still, ..taken })]
}

/// A parameter's curve through its targets (gestural.rs `param_curve_from`), each counting by its weight.
pub(crate) fn curve(targets: &mut [Target], weights: &[f64], out: &mut [f64], final_index: usize, from: Option<Taken>) {
    let Some([mut value, mut weight]) = sums(targets, weights) else { return param_curve_from(targets, out, final_index, from) };
    let [value_from, weight_from] = taken_up(from, targets, weights);
    let mut weighed = vec![1.0; out.len()];
    param_curve_from(&mut value, out, final_index, value_from);
    param_curve_from(&mut weight, &mut weighed, final_index, weight_from);
    let first = from.map_or(0, |taken| (taken.at_s * crate::v24::gestural::CURVE_SAMPLING_RATE as f64).floor().max(0.0) as usize);
    out.iter_mut().zip(&weighed).take(final_index + 1).skip(first).for_each(|(x, w)| *x /= w);
}

/// Its state at `t_s` on that way (gestural.rs `param_state`): the two sums' quotient and its derivatives, by Leibniz's rule.
pub(crate) fn state(targets: &mut [Target], weights: &[f64], from: Option<Taken>, t_s: f64) -> Option<Taken> {
    let Some([mut value, mut weight]) = sums(targets, weights) else { return param_state(targets, from, t_s) };
    let [value_from, weight_from] = taken_up(from, targets, weights);
    let (value, weight) = (param_state(&mut value, value_from, t_s)?, param_state(&mut weight, weight_from, t_s)?);
    let mut state = [0.0; APPROACH_ORDER];
    for n in 0..APPROACH_ORDER {
        let known: f64 = (0..n).map(|j| LEIBNIZ[n][j] * state[j] * weight.state[n - j]).sum();
        state[n] = (value.state[n] - known) / weight.state[0];
    }
    Some(Taken { state, ..value })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::v24::gestural::CURVE_SAMPLING_RATE;

    const TAU_S: f64 = 0.018;

    fn targets() -> Vec<Target> {
        [1.0, -2.0, 0.5].map(|value| Target { duration: 0.2, value, tau_s: TAU_S, ..Target::default() }).to_vec()
    }

    fn read(weights: &[f64], from: Option<Taken>) -> Vec<f64> {
        let mut out = vec![0.0; (0.6 * CURVE_SAMPLING_RATE as f64) as usize + 1];
        let last = out.len() - 1;
        curve(&mut targets(), weights, &mut out, last, from);
        out
    }

    /** Targets that weigh alike are approached as ever; one that weighs three times its neighbours is three quarters of
        the way there when an even one would be half, is left as late, and no way leaves what lies between two targets. */
    #[test]
    fn a_heavier_target_is_reached_sooner_and_left_later() {
        let mut plain = vec![0.0; read(&[1.0; 3], None).len()];
        let last = plain.len() - 1;
        param_curve_from(&mut targets(), &mut plain, last, None);
        assert_eq!(read(&[1.0; 3], None), plain);
        assert_eq!(read(&[2.0; 3], None), plain);
        let heavier = read(&[1.0, 3.0, 1.0], None);
        let half = (0..plain.len()).find(|&i| plain[i] <= -0.5).unwrap();
        let share = (1.0 - plain[half]) / 3.0;
        assert!((heavier[half] - (1.0 - 3.0 * (3.0 * share / (1.0 + 2.0 * share)))).abs() < 1e-9, "{} at {half}", heavier[half]);
        assert!(heavier.iter().zip(&plain).all(|(h, p)| h <= &(p + 1e-12) && *h >= -2.0 - 1e-12));
    }

    /** Taken up on its way, a weighed parameter goes on from the value and the slope read there, to the target it was
        going to. */
    #[test]
    fn a_weighed_way_is_taken_up_where_it_was_left() {
        const AT: usize = 108;
        let weights = [1.0, 3.0, 0.6];
        let whole = read(&weights, None);
        let left = state(&mut targets(), &weights, None, AT as f64 / CURVE_SAMPLING_RATE as f64).unwrap();
        assert!((left.state[0] - whole[AT]).abs() < 1e-9, "{} against {}", left.state[0], whole[AT]);
        let slope = 0.5 * (whole[AT + 1] - whole[AT - 1]) * CURVE_SAMPLING_RATE as f64;
        assert!((left.state[1] - slope).abs() < 2e-2 * slope.abs(), "{} against {slope}", left.state[1]);
        let on = read(&weights, Some(left));
        assert!((on[AT] - whole[AT]).abs() < 1e-9 && (on[AT + 1] - whole[AT + 1]).abs() < 1e-2, "{} against {}", on[AT + 1], whole[AT + 1]);
        assert!((on.last().unwrap() - whole.last().unwrap()).abs() < 1e-2);
    }
}
