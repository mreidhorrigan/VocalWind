/*!
The piecewise-linear profile used in a built wind and its drawing.
The station may be a joint. A turn must accommodate the larger of
the radii meeting at a joint, including at the very end of its arc. */
use crate::arithmetic::PAIR;

/**
    Both makers' [station, radius] arrays and the view's tuples use
    the wider side of a step and the end values beyond the profile. */
pub fn radius_at<P: Copy + Into<(f64, f64)>>(points: &[P], x: f64) -> f64 {
    let mut found: Option<f64> = None;
    for w in points.windows(PAIR) {
        let ((x0, r0), (x1, r1)) = (w[0].into(), w[1].into());
        if x0 <= x && x <= x1 {
            let r = if x1 > x0 {
                r0 + (r1 - r0) * (x - x0) / (x1 - x0)
            } else {
                r0.max(r1)
            };
            found = Some(found.map_or(r, |f| f.max(r)));
        }
    }
    found.unwrap_or_else(|| {
        if x < points[0].into().0 {
            points[0].into().1
        } else {
            points[points.len() - 1].into().1
        }
    })
}

pub fn widest<P: Copy + Into<(f64, f64)>>(points: &[P], from: f64, to: f64) -> f64 {
    points
        .iter()
        .copied()
        .map(Into::into)
        .filter(|p: &(f64, f64)| p.0 > from && p.0 < to)
        .map(|p| p.1)
        .fold(radius_at(points, from).max(radius_at(points, to)), f64::max)
}

/**
Smallest planar radius R at least `minimum` with r(x) ≤ κR everywhere
from s to s + |θ|R. On each straight taper the required radius at the
moving end is linear in R. Its intersection with R is exact on that
piece. If the end would pass a joint, keep the maximum so far and
continue. The caller checks available length and clearance to holes. */
pub fn bend_radius<P: Copy + Into<(f64, f64)>>(
    points: &[P],
    s: f64,
    angle: f64,
    kappa: f64,
    minimum: f64,
) -> f64 {
    let theta = angle.abs();
    let mut r = minimum.max(radius_at(points, s) / kappa);
    if theta == 0. {
        return r;
    }
    for w in points.windows(PAIR) {
        let ((x0, r0), (x1, r1)) = (w[0].into(), w[1].into());
        if x1 <= s {
            continue;
        }
        let end = s + theta * r;
        if end < x0 {
            return r;
        }
        if end < x1 && x0 < x1 {
            let required = (r0 + (r1 - r0) * (end - x0) / (x1 - x0)) / kappa;
            if required <= r {
                return r;
            }
            let limit = (x1 - s) / theta;
            let clearance = limit - r1 / kappa;
            if clearance > 0. {
                let deficit = required - r;
                r = (r + (limit - r) * (deficit / (deficit + clearance))).next_up();
                if s + theta * r < x1 {
                    return r;
                }
            }
        }
        r = r.max(r1 / kappa);
    }
    r
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::f64::consts::PI;

    #[test]
    fn a_bend_follows_the_end_of_its_own_arc() {
        let bore = [[0., 0.01], [2., 0.03]];
        let k = 0.4;
        let want = 0.01 / (k - 0.01 * PI);
        for angle in [PI, -PI] {
            let r = bend_radius(&bore, 0., angle, k, 0.);
            assert!((r - want).abs() < 1e-14);
            assert!(widest(&bore, 0., r * PI) <= k * r + f64::EPSILON);
            assert_eq!(bend_radius(&bore, 0., angle, k, 0.04), 0.04);
        }
    }

    #[test]
    fn widening_beyond_a_step_can_reach_a_second_step() {
        let profile = [
            (0., 0.01),
            (0.08, 0.01),
            (0.08, 0.02),
            (0.14, 0.02),
            (0.14, 0.03),
            (0.35, 0.025),
        ];
        let r = bend_radius(&profile, 0., PI, 0.4, 0.);
        assert_eq!(r, 0.01 / 0.4);
        assert_eq!(bend_radius(&profile, 0., PI, 0.4, 0.08 / PI), 0.03 / 0.4);
        assert_eq!(bend_radius(&profile, 0.08, PI, 0.4, 0.), 0.03 / 0.4);
        assert_eq!(bend_radius(&profile, 0.14, PI, 0.4, 0.), 0.03 / 0.4);
    }

    #[test]
    fn steep_and_nonmonotonic_segments_still_bound_the_whole_turn() {
        let profile = [
            (0., 0.012),
            (0.02, 0.01),
            (0.05, 0.03),
            (0.06, 0.022),
            (0.40, 0.053),
            (1., 0.052),
        ];
        for start in (0..90).map(|n| n as f64 / 100.) {
            for angle in [0., 0.1, 0.75, PI] {
                let r = bend_radius(&profile, start, angle, 0.38, 0.);
                let required = widest(&profile, start, start + angle * r) / 0.38;
                assert!(
                    (r - required).abs() < 1e-14,
                    "{start} {angle} {r} {required}"
                );
            }
        }
    }
}
