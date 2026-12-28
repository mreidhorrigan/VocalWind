/*!
    A flaring bore's transverse flow, said once for every model that computes on a bore (the maker's pipes, as the
    engine plays them: native/openwind-maker src/pipe.rs; the impedance core's cones: native/impedance src/body.rs): in a
    pipe that widens the air moves across the bore as well as along it, and that motion's kinetic energy adds to its
    inertance, the bore's flow's mass per length multiplied by `heavier` of its slope dr/dx. Its law the registry's
    `flare-mass-law` (registry/physics/constants.json: Nederveen & Dalmont 2008's fit, as Nederveen 2011 eq. 2 gives
    it). */
use crate::own::FLARE_MASS_LAW;

/// The factor on the flow's mass per length at a bore's slope `slope` (dr/dx): (1 + (c0 |slope|)^c1)^(1/c1).
pub fn heavier(slope: f64) -> f64 {
    let [coefficient, exponent] = FLARE_MASS_LAW;
    (1.0 + (coefficient * slope.abs()).powf(exponent)).powf(exponent.recip())
}

/// Its derivative in the slope: heavier^(1 - c1) (c0 |slope|)^c1 / slope, nothing at no slope.
pub fn heavier_slope(slope: f64) -> f64 {
    let [coefficient, exponent] = FLARE_MASS_LAW;
    if slope == 0.0 {
        return 0.0;
    }
    heavier(slope).powf(1.0 - exponent) * (coefficient * slope.abs()).powf(exponent) / slope
}

#[cfg(test)]
mod tests {
    use super::{heavier, heavier_slope};

    /** Nothing at no slope; the alto saxophone's last cone's, worked by hand; its derivative its central difference. */
    #[test]
    fn its_law_and_its_derivative() {
        assert_eq!(heavier(0.0), 1.0);
        assert!((heavier((0.0615 - 0.0408) / 0.016) - 1.5906).abs() < 1e-4);
        let h = 1e-7;
        for s in [-1.3, -0.2, 0.05, 0.4, 2.0] {
            let difference = (heavier(s + h) - heavier(s - h)) / (2.0 * h);
            assert!((heavier_slope(s) - difference).abs() < 1e-6, "at {s}: {} against {difference}", heavier_slope(s));
        }
    }
}
