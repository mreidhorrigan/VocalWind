/*! Contact work in the measured section. The optional constitutive experiment
retains a fraction of the transverse contact modulus as work accumulates. */
use super::super::{face::{Face, Slopes, Stood}, wedge::HEIGHTS};
use super::{BOTH_FOLDS, LAW_DEPTH_STRAIN, LAW_LIGAMENT_SHARE, MeasuredLaw};
use crate::constants::DPA_PER_KPA;

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Softening {
    half_erg_cm3: f64,
    floor: f64,
}

impl Softening {
    /** Exploratory constitutive parameters supplied by the caller. Dose is
    viscous contact dissipation divided by both covers' participating volume.
    There is no inferred human injury threshold. */
    pub fn read(text: &str) -> Result<Self, String> {
        let err = "contact-softening=HALF_DOSE_ERG_CM3:RESIDUAL_STIFFNESS_FRACTION";
        let Some((work, fraction)) = text.split_once(':') else { return Err(err.into()) };
        let half_erg_cm3 = work.parse::<f64>().map_err(|_| err)?;
        let floor = fraction.parse::<f64>().map_err(|_| err)?;
        if !(half_erg_cm3 > 0. && half_erg_cm3.is_finite() && floor > 0. && floor <= 1.) {
            return Err(err.into())
        }
        Ok(Self { half_erg_cm3, floor })
    }

    fn fraction(self, dose: f64) -> f64 {
        self.floor + (1. - self.floor) * (-dose / self.half_erg_cm3).exp2()
    }
}

/** One material history. The dose survives the return to a motionless
state. A new specimen starts with an independent history. */
#[derive(Clone, Debug, Default)]
pub struct Exposure {
    pub material: Option<Softening>,
    pub dose_erg_cm3: f64,
    pub seconds: f64,
    pub area_s_cm2: f64,
    pub force_impulse_dyn_s: f64,
    pub elastic_peak_dpa: f64,
    pub closing_peak_cm_s: f64,
    pub viscous_contact_erg: f64,
    pub softening_erg: f64,
}

impl Exposure {
    pub fn retained(&self) -> f64 {
        self.material.map_or(1., |m| m.fraction(self.dose_erg_cm3))
    }

    pub fn report(&self) -> String {
        format!("contact over {:.4} s, area integral {:.6} cm² s, elastic impulse {:.6} dyn s, elastic peak {:.4} kPa, peak closing speed {:.3} cm/s, viscous loss {:.6e} erg, dose {:.6e} erg/cm³, retained {:.8}, released {:.6e} erg",
            self.seconds, self.area_s_cm2, self.force_impulse_dyn_s, self.elastic_peak_dpa / DPA_PER_KPA, self.closing_peak_cm_s, self.viscous_contact_erg, self.dose_erg_cm3, self.retained(), self.softening_erg)
    }

    /** Slit coordinates are half-widths. The smallest at each height is
    at the front when the posterior rest opening is positive and otherwise
    extends across the face. The whole movement covers two time steps,
    doubled again for the two approaching sides. Count the contact surface
    once and the dissipating tissue volume on both sides. */
    pub(super) fn step(&mut self, dt: f64, cover_cm: f64, face: &Face, x: &[f64; HEIGHTS], whole: &[f64; HEIGHTS], slopes: &Slopes, stood: &Stood, viscous: f64) -> f64 {
        self.seconds += dt;
        self.area_s_cm2 += dt * stood.closed.iter().sum::<f64>();
        self.force_impulse_dyn_s -= dt * slopes.contact.iter().sum::<f64>();
        for k in 0..HEIGHTS {
            let pressed = -(x[k] + face.behind[k] + face.rest[k].min(0.0));
            if pressed > 0. {
                self.elastic_peak_dpa = self.elastic_peak_dpa.max(pressed * face.pressed);
                self.closing_peak_cm_s = self.closing_peak_cm_s.max(-whole[k] / dt);
            }
        }
        let volume = BOTH_FOLDS * face.cord * (face.heights[HEIGHTS - 1] - face.heights[0]) * cover_cm;
        self.absorb(viscous, volume, BOTH_FOLDS * stood.contact)
    }

    /** Work already dissipated by the contact dashpot changes the state.
    At fixed displacement the smaller spring can only lose potential
    energy. Return that loss once so the next step starts from this
    softer spring, without a second change of the muscles' work. */
    fn absorb(&mut self, lost: f64, volume: f64, stored: f64) -> f64 {
        if lost <= 0. { return 0. }
        let was = self.retained();
        self.viscous_contact_erg += lost;
        self.dose_erg_cm3 += lost / volume;
        let released = stored * (1. - self.retained() / was);
        self.softening_erg += released;
        released
    }
}

impl MeasuredLaw {
    pub(super) fn contact_depth(&self, strain: f64) -> f64 {
        (self.mucosa_depth + LAW_LIGAMENT_SHARE * self.ligament_depth) / (1.0 + LAW_DEPTH_STRAIN * strain)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn contact_work_can_only_release_stored_energy() {
        let material = Some(Softening::read("10:0.5").unwrap());
        let mut once = Exposure { material, ..Exposure::default() };
        let mut twice = once.clone();
        assert_eq!(once.absorb(0., 2., 8.), 0.);
        assert_eq!(once.retained(), 1.);
        assert_eq!(once.absorb(20., 2., 8.), 2.);
        let first = twice.absorb(10., 2., 8.);
        let second = twice.absorb(10., 2., 8. - first);
        assert!(first > 0. && second > 0.);
        assert!((first + second - once.softening_erg).abs() < 1e-12);
        assert_eq!(once.retained(), twice.retained());
        assert_eq!(once.retained(), 0.75);
        let mut unchanged = Exposure::default();
        assert_eq!(unchanged.absorb(20., 2., 8.), 0.);
        assert_eq!(unchanged.dose_erg_cm3, once.dose_erg_cm3);
        assert_eq!(unchanged.retained(), 1.);
        for bad in ["0:0.5", "NaN:0.5", "inf:0.5", "10:-1", "10:0", "10:1.01"] {
            assert!(Softening::read(bad).is_err());
        }
    }
}
