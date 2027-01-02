/*
    A reed's laws about where its notes begin and which register holds them (registry/physics/equations.json:
    `reed-response-real` and `-imaginary`, `reed-threshold-breath`, `reed-flow-slope`, `-curvature` and `-cubic`,
    `register-alone-pressure`, `register-hold`), the one implementation every engine takes. Their sources and what each
    is are that file's; nothing here is a choice. */

/*
    (The laws' own coefficients, as their formulas have them: the threshold's 1 + 2 Re D, the slope's 3 gamma - 1 over
    2 sqrt gamma, the curvature's 8 and the cubic's 16; a harmonic alone, 3 C P^2, what it leaves the register below,
    6 C P^2, and what feeds that one from it, 2 B P.) */
use crate::arithmetic::{EIGHT, FOUR, ONE, SIX, SIXTEEN, THREE, TWO, ZERO};
use crate::real::Real;

/** Fundamental pressure divided by peak flow for q = mean + peak cos(t)
and a loss k q |q|, with a different k on each half of the flow axis.
Integrate by parts against cos(t). The integral of the slope is weighted
by sin²(t). Only the smaller, reversing interval needs an arc cosine.
At zero peak this is the derivative at the mean. */
pub fn quadratic_resistance(mean: f64, peak: f64, forward: f64, reverse: f64) -> f64 {
    let dc = mean.abs();
    let dominant = if mean >= 0. { forward } else { reverse };
    let linear = TWO * dc * dominant;
    if peak <= dc || forward + reverse == 0. {
        return linear;
    }
    let c = dc / peak;
    let s = ((1. - c) * (1. + c)).sqrt();
    let area = (TWO / THREE * s * s * s - c * (c.acos() - s * c)).max(0.);
    linear + TWO / std::f64::consts::PI * (forward + reverse) * peak * area
}

#[test]
fn biased_loss_matches_fourier_projection_in_both_directions() {
    let (a, b) = (1.7, 0.52);
    let samples = 32768;
    for m in [-3., -2., -1.7, -0.02, 0., 0.5, 2., 2.8] {
        let projection = (0..samples).map(|i| {
            let c = (std::f64::consts::TAU * i as f64 / samples as f64).cos();
            let q = m + 2. * c;
            let k = if q >= 0. { a } else { b };
            k * q * q.abs() * c
        }).sum::<f64>() / samples as f64;
        assert!((quadratic_resistance(m, 2., a, b) - projection).abs() < 1e-10);
    }
    assert_eq!(quadratic_resistance(-2., 0., a, b), 4. * b);
}

/** Static acoustic compliance in m³/Pa. The same effective area
converts pressure to force and displacement to volume. The modal
stiffness is mass times squared angular frequency. See the reed
volume measurements in render/synthesis/reed-literature.json. */
pub fn compliance(section: f64, mass: f64, pulsation: f64) -> f64 {
    (section / pulsation).powi(2) / mass
}

/** Equivalent air volume (m³) divided by the adiabatic bulk modulus,
in m³/Pa. Use the gas at the measurement plane. The UNSW reference
volumes are in render/synthesis/reed-literature.json, source 13. */
pub fn air_compliance(volume: f64, density: f64, sound_speed: f64) -> f64 {
    volume / (density * sound_speed.powi(2))
}

/** Coefficients of pressure = M y'' + R y' + K y before facing
contact. The reed row holds angular frequency and Q. R is a
specific mechanical resistance in Pa s/m, as in Muñoz Arancón
et al. (2016), Tables V and VI in reed-literature.json. */
pub fn specific_resistance(stiffness: f64, pulsation: f64, quality: f64) -> f64 {
    stiffness / (pulsation * quality)
}

/** The clamped cubic through the tip and one measured displacement. */
pub fn blade_coefficient(sample: f64, relative: f64, length: f64) -> Option<f64> {
    if !(length.is_finite() && sample > 0. && sample < length) {
        return None;
    }
    let t = sample / length;
    let coefficient = (relative / (1. - t).powi(2) - 1.) / t;
    (-1.0..=TWO).contains(&coefficient).then_some(coefficient)
}

/** First bending mode at a fraction of the facing from the tip. It is
monotone, with zero value and slope at the table. For a uniform beam
loaded at the tip, integrating the bending moment gives coefficient 1/2. */
pub fn clamped_blade(coefficient: f64, u: f64) -> Option<f64> {
    ((0.0..=1.0).contains(&u) && (-1.0..=TWO).contains(&coefficient))
        .then(|| (1. - u).powi(2) * (1. + coefficient * u))
}

/** The measured blade's motion, for both flow and point contact. */
pub fn blade_motion(sample: f64, relative: f64, length: f64, at: f64) -> Option<f64> {
    clamped_blade(blade_coefficient(sample, relative, length)?, at / length)
}

/** A point force acts through one mode factor by virtual work.
The extra resistance of a local dashpot acts through two, since
its dissipated power is proportional to local velocity squared.
Leave the free reed's loss in place. Both forces use the same
effective reference area. No conversion to load cell newtons. */
pub fn projected_lip(offset: f64, preload: f64, leverage: f64, loss: f64, floor: f64) -> Option<(f64, f64)> {
    if !(preload >= 0. && offset >= -preload && leverage > 0. && floor > 0. && loss >= floor) {
        return None;
    }
    let force = (preload + offset) * leverage - preload;
    let resistance = floor + (loss - floor) * leverage.powi(2);
    (force.is_finite() && resistance.is_finite()).then_some((force, resistance))
}

/** A pressure law at one displacement plane. The spring already
includes the loaded lip. As the reed closes past the onset gap, add
the contact pressure of the facing. Muñoz Arancón (2017), Eq. 2.3.
Stiffness in Pa/m, contact in Pa/m^exponent, onset in metres. */
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct LoadedFacing {
    pub stiffness: f64,
    pub contact: f64,
    pub onset: f64,
    pub exponent: f64,
}

impl LoadedFacing {
    /** Re-express the same pressure law at the tip. For displacement
    x at the tip a displacement probe reads ratio*x. The aperture,
    onset, spring and resistance have to change coordinates together. */
    pub fn at_tip(self, ratio:f64, gap:f64, resistance:f64) -> Option<(Self,f64,f64)> {
        if !(ratio > 0. && ratio <= 1. && resistance > 0. && resistance.is_finite()) { return None; }
        let tip=Self {
            stiffness: self.stiffness * ratio,
            contact: self.contact * ratio.powf(self.exponent),
            onset: self.onset / ratio,
            exponent:self.exponent,
        };
        tip.normalized(gap / ratio)?;
        Some((tip,gap / ratio, resistance * ratio))
    }

    /** The same pressure law on a reed of spring `stiffness` (Pa/m), held open at `gap` under this one: its
    displacements scaled so that it moves as that spring moves, every pressure it holds kept -- its closing pressure
    at its gap, its contact's past its onset, so the pressure that shuts it. -> the law and its gap. */
    pub fn on_spring(self, stiffness: f64, gap: f64) -> Option<(Self, f64)> {
        let r = stiffness / self.stiffness;
        let law = Self {
            stiffness,
            contact: self.contact * r.powf(self.exponent),
            onset: self.onset / r,
            exponent: self.exponent,
        };
        law.normalized(gap / r)?;
        Some((law, gap / r))
    }

    /** Solve for the rest gap at a prescribed static closure pressure.
    Reject an already engaged facing or an impossible opening. */
    pub fn opening(self, closure: f64) -> Option<f64> {
        let h = (closure - self.contact * self.onset.powf(self.exponent)) / self.stiffness;
        self.normalized(h).map(|_| h)
    }

    /** Its gap (m) where it holds against a steady pressure `pressure` (Pa) from its rest gap `h`: its spring and,
    past its onset, its contact, as this law has them, found by halving between shut and rest until the halves meet.
    None where that pressure shuts it or it does not open at `h`. */
    pub fn gap(self, h: f64, pressure: f64) -> Option<f64> {
        self.normalized(h)?;
        let held = |x: f64| self.stiffness * (h - x) + self.contact * (self.onset - x).max(0.).powf(self.exponent);
        if !(pressure >= 0. && pressure < held(0.)) {
            return None;
        }
        let (mut shut, mut open) = (0., h);
        loop {
            let x = f64::midpoint(shut, open);
            if x <= shut || x >= open {
                return Some(x);
            }
            if held(x) > pressure { shut = x } else { open = x }
        }
    }

    /** Its stiffness against a small move about the gap `x` (Pa/m): its spring and its contact's slope there. */
    pub fn stiffness_at(self, x: f64) -> f64 {
        self.stiffness + self.exponent * self.contact * (self.onset - x).max(0.).powf(self.exponent - 1.)
    }

    /** Rest gap as the unit of displacement and K H as the unit of
    pressure. Return the contact onset and coefficient for LipLay. */
    pub fn normalized(self, h: f64) -> Option<(f64, f64)> {
        if ![h, self.stiffness, self.onset, self.exponent].iter().all(|x| *x > 0. && x.is_finite())
            || self.onset > h || self.exponent < 1. || self.contact < 0. {
            return None;
        }
        let k = scaled_stiffness(self.contact, h, self.exponent, self.stiffness);
        k.is_finite().then_some((self.onset / h, k))
    }
}

#[test]
fn tip_conversion_preserves_the_whole_pressure_law() {
    let reference=LoadedFacing{stiffness:20.,onset:0.2,contact:17.,exponent:2.4};
    let ratio=0.7;
    let (tip,gap,r)=reference.at_tip(ratio,0.5,2.).unwrap();
    let pressure=|f:LoadedFacing,h:f64,x:f64,v:f64,r:f64| f.stiffness*(h-x)+f.contact*(f.onset-x).max(0.).powf(f.exponent)+v*r;
    let (stiffer,held)=reference.on_spring(reference.stiffness/ratio,gap*ratio).unwrap();
    for x in [0.,0.1,0.2,0.4] {
        let p=pressure(reference,0.5,x,0.3,2.);
        assert!((p-pressure(tip,gap,x/ratio,0.3/ratio,r)).abs()<1e-12);
        assert!((p-pressure(stiffer,held,x*ratio,0.3,2.)).abs()<1e-12);
    }
}

#[test]
fn a_facing_holds_its_gap_where_its_law_meets_the_pressure_and_stiffens_past_its_onset() {
    let f=LoadedFacing{stiffness:20.,onset:0.2,contact:17.,exponent:2.4};
    let h=0.5;
    let law=|x:f64| f.stiffness*(h-x)+f.contact*(f.onset-x).max(0.).powf(f.exponent);
    for pressure in [0.,3.,6.,9.] {
        let x=f.gap(h,pressure).unwrap();
        assert!((law(x)-pressure).abs()<1e-12,"{pressure}: {x}");
    }
    assert!(f.gap(h,law(0.)).is_none());
    assert_eq!(f.stiffness_at(0.3),f.stiffness);
    let (x,d)=(0.1,1e-6);
    assert!(((law(x-d)-law(x+d))/(2.*d)-f.stiffness_at(x)).abs()<1e-6);
}

/// Effective slit height in metres, including the discharge convention of the supplied width.
pub fn opening<N: Real>(zeta: N, rho: N, closing: N, zc: N, width: N) -> N {
    zeta * (rho * closing / TWO).sqrt() / (zc * width)
}

/// The dimensionless flow scale of a single reed at rest.
pub fn zeta<N: Real>(zc: N, opening: N, width: N, rho: N, closing: N) -> N {
    zc * opening * width * (N::cst(TWO) / (rho * closing)).sqrt()
}

pub fn lip_closing<N: Real>(closing: N, opening: N, rest: N, lengthening: N) -> N {
    closing * opening / (rest * lengthening.powi(FOUR as i32))
}

/**
    A reed's own response D = 1 / (1 + j q theta - theta^2) at `hz`, its resonance at `reed_hz`, `damping` the
    inverse of its quality -> (its real part, its imaginary part). */
pub fn response<N: Real>(hz: N, reed_hz: N, damping: N) -> (N, N) {
    let theta = hz / reed_hz;
    let (re, im) = (N::cst(ONE) - theta * theta, damping * theta);
    let size = re * re + im * im;
    (re / size, -im / size)
}

/**
    The flow a reed's blades sweep as a pressure of `hz` drives them, over that pressure (m^3/(Pa s)): j w C D, their give
    `compliance` (m^3/Pa) as they answer there (`response`, whose `reed_hz` and `damping` these are) -> (in step with the
    pressure, a quarter period before it). What a bore meets beside its own flow at its reed. */
pub fn swept(hz: f64, compliance: f64, reed_hz: f64, damping: f64) -> (f64, f64) {
    let (re, im) = response(hz, reed_hz, damping);
    let still = std::f64::consts::TAU * hz * compliance;
    (-still * im, still * re)
}

/**
    The breath, over the reed's closing pressure, at which a register begins: `conductance` the real part of what its
    reed drives there over the bore's characteristic admittance, `response` the real part of the reed's own response. */
pub fn threshold_breath<N: Real>(conductance: N, zeta: N, response: N) -> N {
    let a = conductance / zeta;
    let root = (a + (a * a + ONE + response * TWO).sqrt()) / (response * TWO + ONE);
    root * root
}

/// The first coefficient of a reed's flow about its rest: what it gives a small pressure.
pub fn flow_slope<N: Real>(zeta: N, gamma: N) -> N {
    zeta * (gamma * THREE - ONE) / (gamma.sqrt() * TWO)
}

/// The second coefficient of a reed's flow about its rest.
pub fn flow_curvature<N: Real>(zeta: N, gamma: N) -> N {
    -zeta * (gamma * THREE + ONE) / (gamma * EIGHT * gamma.sqrt())
}

/// The third coefficient of a reed's flow about its rest.
pub fn flow_cubic<N: Real>(zeta: N, gamma: N) -> N {
    -zeta * (gamma + ONE) / (gamma * SIXTEEN * gamma * gamma.sqrt())
}

/**
    The size of a register's pressure where it sounds alone, over the reed's closing pressure: `taken` the real part
    of what its load takes less what its reed gives at its frequency; nothing where it does not grow. */
pub fn alone_pressure<N: Real>(taken: N, cubic: N) -> N {
    (taken / (cubic * THREE)).max(N::cst(ZERO)).sqrt()
}

/**
    By how much a register sounding alone at `pressure` holds against another (positive: it holds): `taken` and
    `shifted` the real and imaginary parts of what the load takes less what the reed gives where the other would enter
    -- at half the sounding register's frequency, for the register an octave below it, which the reed's `curvature`
    feeds from the one sounding; at the other's own frequency with no curvature, for any other. It fails to hold where
    the other grows of itself (the real part negative) or is fed more than it loses. */
pub fn hold<N: Real>(taken: N, shifted: N, curvature: N, cubic: N, pressure: N) -> N {
    let (re, fed) = (taken - cubic * SIX * pressure * pressure, curvature * TWO * pressure);
    re - (fed * fed - shifted * shifted).max(N::cst(ZERO)).sqrt()
}

/**
    By how much a register sounding alone at `pressure` holds against two others entering together, their frequencies
    summing to its own (positive: it holds): each one's (`taken`, `shifted`) as `hold`'s, at its own frequency of the
    two, with the slope of its `shifted` on frequency there (both slopes in one unit). With the two the same, `hold`. */
pub fn hold_pair(first: (f64, f64, f64), second: (f64, f64, f64), curvature: f64, cubic: f64, pressure: f64) -> f64 {
    let (lift, fed) = (-SIX * cubic * pressure * pressure, TWO * curvature * pressure);
    let ((t1, s1, d1), (t2, s2, d2)) = (first, second);
    let (r1, r2, a) = (t1 + lift, t2 + lift, d1 * d2);
    let (br, bi) = (d1 * r2 + d2 * r1, d2 * s1 - d1 * s2);
    let (cr, ci) = (r1 * r2 + s1 * s2 - fed * fed, s1 * r2 - r1 * s2);
    let (dr, di) = (br * br - bi * bi - FOUR * a * cr, TWO * br * bi - FOUR * a * ci);
    (br - ((dr.hypot(di) + dr) / 2.0).sqrt()) / (TWO * a.sqrt())
}

/**
    A tongue's force on a reed, over the reed's own closing force (physics/equations.json `reed-tongue-force`): `gap` the
    reed's opening less the tongue's place and `speed` its rate per radian of the reed's resonance, each over the reed's
    opening at rest; felt only where the reed presses on the tongue, or wherever the tongue holds it by suction (`stuck`). */
pub fn tongue_force(gap: f64, speed: f64, stiffness: f64, loss: f64, stuck: bool, exponent: f64) -> f64 {
    if gap > 0.0 || stuck { -stiffness * gap.signum() * gap.abs().powf(exponent) * (1.0 + loss * speed) } else { 0.0 }
}

/**
    A tongue's contact stiffness (N/m^exponent) over the reed's own (N/m), its opening at rest (m) the unit of length
    (physics/equations.json `tongue-stiffness-scaled`). */
pub fn tongue_stiffness<N: Real>(stiffness: N, opening: N, exponent: N, reed: N) -> N { scaled_stiffness(stiffness, opening, exponent, reed) }

fn scaled_stiffness<N: Real>(stiffness: N, opening: N, exponent: N, reed: N) -> N { stiffness * opening.powf(exponent - 1.0) / reed }

/**
    A tongue's contact damping (s/m) in the reed's units, its opening at rest the length and its pulsation the time
    (physics/equations.json `tongue-loss-scaled`). */
pub fn tongue_loss<N: Real>(loss: N, opening: N, reed: N, mass: N) -> N { loss * opening * (reed / mass).sqrt() }

/**
    Where a tongue pushed `push` (m) into a reed open `opening` (m) at rest holds its tip, over that opening
    (physics/equations.json `tongue-touch-share`). */
pub fn tongue_touch<N: Real>(push: N, opening: N) -> N { N::cst(ONE) - push / opening }

/**
    Where the surface of a tongue stands that holds a reed's tip at `held` with no pressure across the reed, both over
    its opening at rest (physics/equations.json `tongue-surface`): past that place by as much as its flesh gives before it
    bears the reed's own force there, toward the lay where it presses, away from it where its suction pulls. */
pub fn tongue_surface(held: f64, stiffness: f64, exponent: f64) -> f64 {
    let bent = 1.0 - held;
    held - bent.signum() * (bent.abs() / stiffness).powf(1.0 / exponent)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn local_work_projects_only_the_extra_loss() {
        let at = |r, loss| projected_lip(0.25, 0.75, r, loss, 2.);
        assert_eq!(at(1., 6.), Some((0.25, 6.)));
        assert_eq!(at(0.5, 6.), Some((-0.25, 3.)));
        assert_eq!(at(2., 6.), Some((1.25, 18.)));
        assert_eq!(at(2., 2.), Some((1.25, 2.)));
        assert!(at(0., 6.).is_none());
        assert!(at(1., 1.).is_none());
        assert!(projected_lip(-1., 0.75, 1., 6., 2.).is_none());
    }

    #[test]
    fn changing_the_facing_at_equal_closure_changes_the_rest_gap() {
        let plain = LoadedFacing { stiffness: 5e6, contact: 0., onset: 5e-5, exponent: 2. };
        let loaded = LoadedFacing { contact: 4e11, ..plain };
        let h = loaded.opening(5000.).unwrap();
        assert!(h < plain.opening(5000.).unwrap());
        let (onset, stiffness) = loaded.normalized(h).unwrap();
        assert!((h * loaded.stiffness * (1. + stiffness * onset.powf(loaded.exponent)) - 5000.).abs() < 1e-9);
        assert!(loaded.opening(1100.).is_none());
        assert!(loaded.normalized(0.).is_none());
        assert!(loaded.opening(f64::NAN).is_none());
    }

    #[test]
    fn a_reed_sweeps_as_still_air_far_under_its_ring_and_in_step_with_the_pressure_at_it() {
        let (compliance, ring, damping) = (2e-12, 1800., 0.25);
        let still = |hz: f64| std::f64::consts::TAU * hz * compliance;
        let (step, lead) = swept(1., compliance, ring, damping);
        assert!((lead / still(1.) - 1.).abs() < 1e-6 && step.abs() < 1e-3 * lead);
        let (step, lead) = swept(ring, compliance, ring, damping);
        assert!((step * damping / still(ring) - 1.).abs() < 1e-12 && lead.abs() < 1e-12 * step);
    }

    #[test]
    fn pressure_resistance_matches_mass_times_decay_rate() {
        let (mass_per_area, rate, omega) = (0.16, 8000., 5600_f64);
        let spring = mass_per_area * omega.powi(2);
        let actual = specific_resistance(spring, omega, omega / rate);
        assert!((actual / (mass_per_area * rate) - 1.).abs() <= 2. * f64::EPSILON);
    }

    /*
        (The flow's coefficients are its own derivatives: u = zeta (1 - gamma + p) sqrt(gamma - p) differenced about
        p = 0 gives A, 2 B and 6 C.) */
    #[test]
    fn the_coefficients_are_the_flows_own_slopes() {
        let (zeta, gamma, h) = (0.7, 0.45, 1e-3);
        let u = |p: f64| zeta * (1.0 - gamma + p) * (gamma - p).sqrt();
        let first = (u(h) - u(-h)) / (2.0 * h);
        let second = (u(h) - 2.0 * u(0.0) + u(-h)) / (h * h);
        let third = (u(2.0 * h) - 2.0 * u(h) + 2.0 * u(-h) - u(-2.0 * h)) / (2.0 * h * h * h);
        assert!((first - flow_slope(zeta, gamma)).abs() < 1e-5, "{first}");
        assert!((second / 2.0 - flow_curvature(zeta, gamma)).abs() < 1e-5, "{second}");
        assert!((third / 6.0 - flow_cubic(zeta, gamma)).abs() < 1e-4, "{third}");
    }

    /*
        (The threshold is where the slope equals what the load takes: a reed without dynamics on a load of conductance
        g begins at the breath whose slope is g.) */
    #[test]
    fn a_register_begins_where_its_reeds_slope_is_its_loads() {
        for (zeta, g) in [(0.3, 0.0), (0.3, 0.05), (1.3, 0.2), (0.5, 0.5)] {
            let gamma = threshold_breath(g, zeta, 1.0);
            assert!((flow_slope(zeta, gamma) - g).abs() < 1e-12, "{zeta} {g}: {gamma}");
        }
    }

    /*
        (An upper register alone holds against a register below that takes far more than the reed gives, and loses to one
        that takes less than its own share of the period doubling.)

        (And against one that grows of itself, fed or not.)

        (Two entering together, the same register twice: `hold`'s own test; and a pair fed more than the two lose
        together enters where neither would alone.) */
    #[test]
    fn an_upper_register_holds_against_a_weak_lower_one() {
        let (zeta, gamma) = (0.6, 0.45);
        let (a, b, c) = (flow_slope(zeta, gamma), flow_curvature(zeta, gamma), flow_cubic(zeta, gamma));
        let p = alone_pressure(0.05 - a, c);
        assert!(p > 0.0);
        assert!(hold(2.0 - a, 0.0, b, c, p) > 0.0);
        assert!(hold(0.06 - a, 0.0, b, c, p) < 0.0);
        assert!(hold(-0.5, 0.0, 0.0, c, 0.1) < 0.0 && hold(-0.5, 0.0, b, c, 0.1) < 0.0);
        for (taken, shifted) in [(2.0 - a, 0.0), (0.06 - a, 0.0), (0.3, 0.2)] {
            assert!((hold_pair((taken, shifted, 1.0), (taken, shifted, 1.0), b, c, p) - hold(taken, shifted, b, c, p)).abs() < 1e-12);
        }
        assert!(hold(0.2, 0.0, 0.0, c, 0.0) > 0.0 && hold(0.05, 0.0, 0.0, c, 0.0) > 0.0);
        assert!(hold_pair((0.2, 0.0, 1.0), (0.05, 0.0, 4.0), -0.5, 0.0, 0.2) < 0.0);
    }
}
