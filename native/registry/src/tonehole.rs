/*!
    A tone hole's lengths beyond its chimney, a side tube of radius b and height t on a bore of radius a, d = b / a
    (Lefebvre & Scavone 2012). Its series length t_a for its chimney's height, -b d^2 / (c0 coth(c1 t / b) + c2 + c3 d +
    c4 d^2) (registry `tjoint-series-length-closed`; Dubos et al. 1999, confirmed by their finite elements for a closed
    hole, and its tall limit their eq. 19): written -b d^2 tanh / (c0 + (c2 + c3 d + c4 d^2) tanh), whole at t = 0; an
    open hole's their finite elements' fit, b d^2 (c0 + c1 tanh(c2 t / b)) (`tjoint-series-length-open`, eq. 33), where
    that theory overstates it; a hole partly open, the two in its share open. Its
    matching volume as a length its chimney is lengthened by, t_m = b d (1 + c1 d^3) / c0 (`tjoint-matching-volume`;
    Nederveen et al. 1998). Each with its derivatives, so that the impedance core carries them. */
use crate::own::{TJOINT_MATCHING_VOLUME, TJOINT_SERIES_CLOSED, TJOINT_SERIES_OPEN, TJOINT_SHUNT_POLYNOMIAL};

/// What a series length is a function of (a, b, t), and a matching volume's (a, b).
const SERIES_IN: usize = 3;
const MATCHING_IN: usize = 2;
/**
    The powers of a series length's scale b^3 / a^2 (b d^2): its bore's radius's and its hole's, which its derivatives
    bring down. */
const SERIES_BORE_POWER: f64 = 2.0;
const SERIES_HOLE_POWER: f64 = 3.0;
/// The power of d in a shut hole's last term, c4 d^2, which its derivative brings down.
const CLOSED_D_POWER: f64 = 2.0;
/// The powers of a matching volume's b^2 / a and its (b / a)^3: its hole's radius's in the first, d's in the second.
const MATCHING_HOLE_POWER: f64 = 2.0;
const MATCHING_D_POWER: i32 = 3;

/**
    The series length t_a (m, negative) of a hole of radius `b` and chimney `t` on a bore of radius `a`, `opening` of it
    open (0 shut, 1 open), and its derivatives in (a, b, t). */
pub fn series(a: f64, b: f64, t: f64, opening: f64) -> (f64, [f64; SERIES_IN]) {
    let ((c, dc), (o, d_o)) = (closed(a, b, t), open(a, b, t));
    (c + opening * (o - c), std::array::from_fn(|k| dc[k] + opening * (d_o[k] - dc[k])))
}

/// An open hole's series length and its derivatives in (a, b, t).
fn open(a: f64, b: f64, t: f64) -> (f64, [f64; SERIES_IN]) {
    let [c0, c1, c2] = TJOINT_SERIES_OPEN;
    let n = b * b * b / (a * a);
    let x = c2 * t / b;
    let u = x.tanh();
    let f = c0 + c1 * u;
    let df = c1 * (1.0 - u * u);
    (n * f, [-SERIES_BORE_POWER * n / a * f, SERIES_HOLE_POWER * n / b * f - n * df * x / b, n * df * c2 / b])
}

/// A shut hole's series length and its derivatives in (a, b, t).
fn closed(a: f64, b: f64, t: f64) -> (f64, [f64; SERIES_IN]) {
    let [c0, c1, c2, c3, c4] = TJOINT_SERIES_CLOSED;
    let d = b / a;
    let x = c1 * t / b;
    let u = x.tanh();
    let du = 1.0 - u * u;
    let p = c2 + c3 * d + c4 * d * d;
    let dp = c3 + CLOSED_D_POWER * c4 * d;
    let n = b * b * b / (a * a);
    let e = c0 + p * u;
    let value = -n * u / e;
    let part = |dn: f64, dd: f64, dx: f64| {
        let du = du * dx;
        let de = dp * dd * u + p * du;
        -(dn * u + n * du) / e + n * u * de / (e * e)
    };
    (value, [part(-SERIES_BORE_POWER * n / a, -d / a, 0.0), part(SERIES_HOLE_POWER * n / b, 1.0 / a, -x / b), part(0.0, 0.0, c1 / b)])
}

/**
    The length t_i (m) an open hole of radius `b` carries within a bore of radius `a`, its T-joint's shunt mass: b by a
    polynomial in d = b / a (`tjoint-shunt-length-polynomial`; Dubos et al. 1999). */
pub fn shunt(a: f64, b: f64) -> f64 {
    let d = b / a;
    b * TJOINT_SHUNT_POLYNOMIAL.iter().rev().fold(0.0, |sum, c| sum * d + c)
}

/// The matching volume's length t_m (m) of a hole of radius `b` on a bore of radius `a`, and its derivatives in (a, b).
pub fn matching(a: f64, b: f64) -> (f64, [f64; MATCHING_IN]) {
    let [c0, c1] = TJOINT_MATCHING_VOLUME;
    let g = b * b / a;
    let h = (b / a).powi(MATCHING_D_POWER);
    let value = g * (1.0 + c1 * h) / c0;
    let d_power = f64::from(MATCHING_D_POWER);
    (value, [(-g / a * (1.0 + c1 * h) - d_power * g * c1 * h / a) / c0, (MATCHING_HOLE_POWER * g / b * (1.0 + c1 * h) + d_power * g * c1 * h / b) / c0])
}

#[cfg(test)]
mod tests {
    use super::{matching, series};

    /**
        Each against central differences at an alto saxophone's hole (a 12 mm bore, a 9 mm hole, a 2 mm chimney), shut,
        open and half open; shut, at a tall chimney its limit, -(0.37 - 0.087 d) b d^2 within a percent, and none at no
        chimney; open, at no chimney -0.35 b d^2; the matching volume Lefebvre and Scavone's eq. 8 as written. */
    #[test]
    fn its_lengths_and_their_derivatives() {
        let (a, b, t) = (0.012, 0.009, 0.002);
        let h = 1e-7;
        for o in [0.0, 0.5, 1.0] {
            let (_, ds) = series(a, b, t, o);
            let numeric = [
                (series(a + h, b, t, o).0 - series(a - h, b, t, o).0) / (2.0 * h),
                (series(a, b + h, t, o).0 - series(a, b - h, t, o).0) / (2.0 * h),
                (series(a, b, t + h, o).0 - series(a, b, t - h, o).0) / (2.0 * h),
            ];
            for (x, y) in ds.iter().zip(numeric) {
                assert!((x - y).abs() <= 1e-6 * y.abs().max(1e-3), "{o}: {x} {y}");
            }
        }
        let (_, dm) = matching(a, b);
        let numeric = [(matching(a + h, b).0 - matching(a - h, b).0) / (2.0 * h), (matching(a, b + h).0 - matching(a, b - h).0) / (2.0 * h)];
        for (x, y) in dm.iter().zip(numeric) {
            assert!((x - y).abs() <= 1e-6 * y.abs(), "{x} {y}");
        }
        let d: f64 = b / a;
        let tall = -(0.37 - 0.087 * d) * b * d * d;
        assert!((series(a, b, 10.0 * b, 0.0).0 / tall - 1.0).abs() < 0.01, "{} {tall}", series(a, b, 10.0 * b, 0.0).0);
        assert_eq!(series(a, b, 0.0, 0.0).0, 0.0);
        assert!((series(a, b, 0.0, 1.0).0 + 0.35 * b * d * d).abs() < 1e-15);
        assert!((matching(a, b).0 - b * d * (1.0 + 0.207 * d.powi(3)) / 8.0).abs() < 1e-15);
    }
}
