/*!
    A flute's embouchure hole part covered by its player's lower lip: the hole a circle, the lip's edge a chord across it.
    What the lip leaves open is a circular segment, as wide as from its edge to the hole's far edge, where the jet
    meets the flute; so a lip that moves along the hole opens or covers it and lengthens or shortens its jet at once. */
use crate::arithmetic::{HALF, TWO};
use std::f64::consts::{PI, TAU};

/** The share of the hole's area left open at a `width` left open, a share of the hole's own. */
pub fn open(width: f64) -> f64 {
    let angle = TWO * (1.0 - TWO * width.clamp(0.0, 1.0)).acos();
    (angle - angle.sin()) / TAU
}

/** The width left open, a share of the hole's own, that leaves a `share` of its area: `open` undone. Over half the hole by
    the part covered, so that the segment's angle is under pi, where Newton's steps come down to it from pi without
    passing it, and end once rounding stops them. */
pub fn width(share: f64) -> f64 {
    let share = share.clamp(0.0, 1.0);
    if share > HALF {
        return 1.0 - width(1.0 - share);
    }
    let mut angle = PI;
    while angle > 0.0 {
        let next = angle - (angle - angle.sin() - TAU * share) / (1.0 - angle.cos());
        if next >= angle {
            break;
        }
        angle = next.max(0.0);
    }
    (1.0 - (angle / TWO).cos()) / TWO
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_lip_half_across_leaves_half_and_a_width_undoes_its_share() {
        assert_eq!([open(0.0), open(1.0)], [0.0, 1.0]);
        assert!((open(0.5) - 0.5).abs() < 1e-15);
        for k in 0..=100 {
            let wide = f64::from(k) / 100.0;
            assert!((width(open(wide)) - wide).abs() < 1e-7, "{wide}: {}", width(open(wide)));
            assert!((open(width(wide)) - wide).abs() < 1e-12, "{wide}: {}", open(width(wide)));
        }
    }
}
