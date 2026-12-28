/*!
    A flaring mouth's radiation as a pulsating spherical cap's (Hélie & Rodet 2003): the sphere inscribed in the cone
    tangent to its wall at its mouth, of half-angle theta0, its cap over the mouth pulsating, the rest of it still. Its
    first-order high-pass model, Z = (rho c / S0) (i nu / nu_c) / (1 + i nu / nu_c), nu = r0 f / c, nu_c = 1 / P(theta0)
    (registry `cap-radiation-cutoff`, fitted by them over `cap-radiation-span`), is the engine's own Padé form at its
    mouth's radius r -- Y = (alpha + j k r beta) / (Zc j k r), Zc = rho c / (pi r^2) -- with r0 = r / sin theta0 and S0 =
    2 pi r0^2 (1 - cos theta0): alpha = 4 pi nu_c tan(theta0 / 2), beta = 2 / (1 + cos theta0). A mouth opening at less
    than its span, or narrowing, has none: its plane radiation. Measured brass bells are nearer this than a plane
    piston's (Eveno et al. 2012). */
use crate::own::{CAP_RADIATION_CUTOFF, CAP_RADIATION_SPAN};

/// The Padé form's coefficients, [alpha, beta].
const PADE_TERMS: usize = 2;
/**
    A sphere's solid angle, 4 pi, in alpha = 4 pi nu_c tan(theta0 / 2); the cone's half-angle halved again in it; beta's
    2 / (1 + cos theta0). */
const SPHERE: f64 = 4.0 * std::f64::consts::PI;
const HALVED: f64 = 2.0;
const BETA_SCALE: f64 = 2.0;

/// The cap's Padé coefficients [alpha, beta] at a mouth whose wall's slope (dr/dx) is `slope`; none outside its span.
pub fn cap(slope: f64) -> Option<[f64; PADE_TERMS]> {
    let theta = within(slope)?;
    let nu = 1.0 / cutoff(theta).0;
    Some([SPHERE * nu * (theta / HALVED).tan(), BETA_SCALE / (1.0 + theta.cos())])
}

/// Their derivatives in `slope`, where cap gives them.
pub fn cap_slope(slope: f64) -> Option<[f64; PADE_TERMS]> {
    let theta = within(slope)?;
    let (p, dp) = cutoff(theta);
    let (nu, dnu) = (1.0 / p, -dp / (p * p));
    let half = (theta / HALVED).tan();
    let dalpha = SPHERE * (dnu * half + nu * (1.0 + half * half) / HALVED);
    let dbeta = BETA_SCALE * theta.sin() / (1.0 + theta.cos()).powi(2);
    let dtheta = 1.0 / (1.0 + slope * slope);
    Some([dalpha * dtheta, dbeta * dtheta])
}

// Its tangent cone's half-angle (rad), where within the span its cut-off is fitted over.
fn within(slope: f64) -> Option<f64> {
    let theta = slope.atan();
    let [least, most] = CAP_RADIATION_SPAN;
    (theta >= least.to_radians() && theta <= most.to_radians()).then_some(theta)
}

// The cut-off's polynomial P at `theta` (rad) and its derivative.
fn cutoff(theta: f64) -> (f64, f64) {
    CAP_RADIATION_CUTOFF.iter().fold((0.0, 0.0), |(p, dp), &c| (p * theta + c, dp * theta + p))
}

#[cfg(test)]
mod tests {
    use super::{cap, cap_slope};

    /**
        Hélie & Rodet's model at the alto saxophone's mouth (its last cone 0.0408 to 0.0615 m over 0.016 m, 52 degrees)
        as their own form gives it -- (rho c / S0)(i nu / nu_c) / (1 + i nu / nu_c) against the Padé form at its
        mouth's radius, at several frequencies -- its derivative against central differences, and none for a mouth
        opening at under 10 degrees. */
    #[test]
    fn its_model_and_its_derivative() {
        let (r, slope) = (0.0615, (0.0615 - 0.0408) / 0.016);
        let [alpha, beta] = cap(slope).unwrap();
        let theta = f64::atan(slope);
        let (r0, s0) = (r / theta.sin(), 2.0 * std::f64::consts::PI * (r / theta.sin()).powi(2) * (1.0 - theta.cos()));
        let p: f64 = [-0.4343, 2.321, -5.251, 7.182, 0.002914].iter().fold(0.0, |a, c| a * theta + c);
        for kr in [0.05, 0.3, 1.0, 3.0] {
            let nu = kr * r0 / (2.0 * std::f64::consts::PI * r);
            let x = nu * p;
            let theirs = (1.0 / s0) * x / (1.0 + x * x) * x;
            let theirs_im = (1.0 / s0) * x / (1.0 + x * x);
            let zc = 1.0 / (std::f64::consts::PI * r * r);
            let den = alpha * alpha + kr * kr * beta * beta;
            let (ours, ours_im) = (zc * kr * kr * beta / den, zc * kr * alpha / den);
            assert!((ours - theirs).abs() < 1e-9 * theirs.abs().max(1.0) && (ours_im - theirs_im).abs() < 1e-9 * theirs_im.abs().max(1.0), "kr {kr}");
        }
        let step = 1e-6;
        let [da, db] = cap_slope(slope).unwrap();
        let ([au, bu], [ad, bd]) = (cap(slope + step).unwrap(), cap(slope - step).unwrap());
        assert!((da - (au - ad) / (2.0 * step)).abs() < 1e-6 * da.abs() && (db - (bu - bd) / (2.0 * step)).abs() < 1e-6 * db.abs());
        assert!(cap(0.1).is_none() && cap(-0.5).is_none());
    }
}
