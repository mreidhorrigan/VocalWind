/*!
    What one open end of a wind hears of another through the air outside it, said once for every model that computes on a
    bore (the maker's connectors, as the engine plays them: native/openwind-maker; the impedance core: native/impedance).

    An end is a small source: at a distance d another hears rho / (4 pi d) of its flow's acceleration, d / c later. Two
    holes stand beside the instrument's own tube, and its wall bounds the air between them: while they are near against
    the length of the sound they hear more of one another, at once -- nearly twice as much where the wall is flat to
    them, and no more than in open air a few of the tube's radii apart. That share more (`near`) is fitted to the field
    of a small source on a rigid round tube, which the test below computes (registry `outside-near-share`).

    An end is told of by its inertance's flow, which goes after the flow through its resistance by b r / (a c), a and b
    its radiation's Padé coefficients and r its radius (`lead`). So a pair's way is shorter by the two ends' leads, and
    the two lose together what two small sources in open air do.

    Left out: a flute's embouchure, whose player's face stands beside it; holes round the tube from one another, all taken
    in one line; the pads over open holes; and that a bell's mouth is no small source to a hole beside it. */
use crate::air::Air;
use crate::arithmetic::PAIR;
use crate::own::OUTSIDE_NEAR_SHARE;
use crate::real::Real;

mod mouths;
pub use mouths::{pairs, Mouth};

/** A sphere's solid angle, over which a small source's sound spreads. */
const SPHERE: f64 = 4.0 * std::f64::consts::PI;
/** The power of the distance in the near share's last term, and what its derivative brings down. */
const FAR_POWER: i32 = 3;

/** What an end hears of another: the way between them (s), and the pressure (Pa) it hears for a unit of the other's flow's
    acceleration (m^3/s^2), once it has come that way (`far`) and at once (`near`). */
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Heard<T = f64> {
    pub way: T,
    pub far: T,
    pub near: T,
}

/** What two ends `apart` (m) hear of one another in `air`, their leads together `leads` (m), beside a tube whose axis their
    mouths stand `beside` (m) from; none, a tube's own end one of the two. */
pub fn heard(apart: f64, leads: f64, beside: Option<f64>, air: &Air) -> Heard {
    exchange(apart, leads, beside, air.rho, air.c)
}

fn exchange<T: Real>(apart: T, leads: T, beside: Option<T>, rho: f64, c: f64) -> Heard<T> {
    let far = T::cst(rho) / (apart * SPHERE);
    let share = beside.map_or(T::cst(0.0), |axis| {
        let x = apart / axis;
        let (by, slope) = near(x.value());
        (x - x.value()) * slope + by
    });
    Heard { way: (apart - leads) / c, far, near: far * share }
}

/** How far (m) an end of radius `radius` and Padé coefficients `[a, b]` tells of its flow before its inertance's moves. */
pub fn lead<T: Real>(radius: T, [a, b]: [T; PAIR]) -> T {
    radius * b / a
}

/** How much more than in open air is heard of a small source `x` of a rigid round tube's radii along it, as a share of open
    air's, and its derivative in `x`. */
pub fn near(x: f64) -> (f64, f64) {
    let [by, far] = OUTSIDE_NEAR_SHARE;
    let share = (1.0 + by * x + far * x.powi(FAR_POWER)).recip();
    (share, -share * share * (by + f64::from(FAR_POWER) * far * x.powi(FAR_POWER - 1)))
}

#[cfg(test)]
mod tests {
    use super::{heard, lead, near};
    use std::f64::consts::PI;

    /**
        A small source's pressure `z` along a rigid round tube of radius 1 from it, over open air's: the sum over the
        turns m round the tube of 2 / pi e_m times the integral over the lengths t along it of cos(t z) K_m(t) /
        (-t K_m'(t)), its Bessel functions by their ratios' recurrence, K_{m+1} / K_m = 2 m / t + K_{m-1} / K_m, from
        K_1 / K_0 by their integrals. The source and the place it is heard are each a small spot, so that both sums end. */
    fn share(z: f64) -> f64 {
        let spot = 0.05 * z;
        let (most, turns) = (6.0 / spot, (7.0 / spot) as usize);
        let bessel = |order: f64, t: f64| -> f64 {
            let step = 0.02;
            let reach = (1.0 + 40.0 / t).acosh();
            let n = (reach / step).ceil() as usize;
            (0..=n).map(|k| k as f64 * reach / n as f64).map(|u| (-t * (u.cosh() - 1.0)).exp() * (order * u).cosh()).enumerate().map(|(k, v)| if k == 0 || k == n { v / 2.0 } else { v }).sum()
        };
        let integrand = |t: f64| -> f64 {
            let (mut ratio, mut sum) = (bessel(1.0, t) / bessel(0.0, t), 0.0);
            let mut before = ratio.recip();
            for m in 0..=turns {
                let order = m as f64;
                if m > 0 {
                    before = ratio.recip();
                    ratio = 2.0 * order / t + before;
                } else {
                    before = before.recip();
                }
                let each = 2.0 / (t * (before + ratio)) * (-(order * spot).powi(2) / 2.0).exp();
                sum += if m == 0 { each } else { 2.0 * each };
            }
            sum * (t * z).cos() * (-(t * spot).powi(2) / 2.0).exp()
        };
        let n = 6000;
        let field: f64 = (0..n).map(|k| integrand((k as f64 + 0.5) * most / n as f64)).sum::<f64>() * most / n as f64;
        field / (2.0 * PI * PI) * 4.0 * PI * z
    }

    /** The share more that is registered, against the field computed: within 0.02 of open air's from half a radius to ten. */
    #[test]
    fn the_near_share_is_a_small_sources_on_a_rigid_tube() {
        for x in [0.5, 0.8, 1.0, 1.3, 1.6, 2.0, 2.5, 3.0, 4.0, 6.0, 10.0] {
            let (ours, field) = (1.0 + near(x).0, share(x));
            println!("{x}: {ours:.4} registered, {field:.4} computed");
            assert!((ours - field).abs() < 0.02 * field, "{x}: {ours} registered, {field} computed");
        }
    }

    #[test]
    fn its_slope_its_way_and_what_is_heard() {
        let step = 1e-6;
        for x in [0.3, 1.0, 4.0] {
            assert!((near(x).1 - (near(x + step).0 - near(x - step).0) / (2.0 * step)).abs() < 1e-8, "{x}");
        }
        let air = crate::air::air(20.0, 0.5, 4e-4);
        let leads = 2.0 * lead(0.004, [1.0 / 0.6133, 0.25 / (0.6133 * 0.6133)]);
        assert!((leads - 2.0 * 0.004 * 0.25 / 0.6133).abs() < 1e-15);
        let (beside, open) = (heard(0.02, leads, Some(0.013), &air), heard(0.02, leads, None, &air));
        assert!((open.way * air.c - (0.02 - leads)).abs() < 1e-12 && open.near == 0.0);
        assert!((open.far - air.rho / (4.0 * PI * 0.02)).abs() < 1e-12);
        assert!(beside.far == open.far && (beside.near / beside.far - near(0.02 / 0.013).0).abs() < 1e-12);
    }
}
