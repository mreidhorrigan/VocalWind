//! Whispered speech. A gesture asks for a posterior aperture, never a noise signal.
use crate::{
    blend::Voices,
    parting::Returns,
    rules::rules24,
    v24::{
        constants::{AMBIENT_DENSITY_CGS, WHISPER_FLOW_CM3_S, WHISPER_PRESSURE_CM_H2O},
        gestural::Curves,
        glottis::{Glottis2025, CHINK_AREA, LOWER_END_X, REST_LENGTH, UPPER_END_X},
    },
};
use musebots_registry::{arithmetic::{PAIR, TRIPLE, TWO}, units::DPA_PER_CM_H2O};

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Gesture {
    pub pressure: f64,
    pub lower_cm: f64,
    pub upper_cm: f64,
    pub aperture_cm2: f64,
}

fn interpolate(data: &[f64], group: usize, level: f64, adduction: f64) -> f64 {
    let along = |x: f64, row: &dyn Fn(usize) -> f64| {
        let side = if x < 0.0 { 0 } else { TRIPLE - 1 };
        row(1) + x.abs() * (row(side) - row(1))
    };
    along(adduction, &|a| along(level, &|l| data[(a * TRIPLE + l) * PAIR + group]))
}

/** Interpolate the predicted medians by the speaker's reference tissue groups.
The actor supplies prosody. Tract length, musical range and commanded F0 do not
classify the speaker. */
pub fn reference(voices: &Voices, weights: &[(String, f64)], level: f64, adduction: f64) -> Result<[f64; PAIR], String> {
    let mut sum = [0.0; PAIR];
    let mut total = 0.0;
    for (id, w) in weights.iter().filter(|(_, w)| *w > 0.0) {
        let group = match voices.speakers.get(id).map(|s| s.walls.as_str()) {
            Some("women") => 0,
            Some("men") => 1,
            _ => return Err(format!("no measured whisper group for {id}")),
        };
        sum[0] += w * interpolate(&WHISPER_PRESSURE_CM_H2O, group, level, adduction) * DPA_PER_CM_H2O;
        sum[1] += w * interpolate(&WHISPER_FLOW_CM3_S, group, level, adduction);
        total += w;
    }
    if total <= 0.0 { return Err("a whisper needs a body".into()) }
    Ok(sum.map(|x| x / total))
}

impl Gesture {
    /** The resting aperture from the inviscid orifice law, cm². Actual pressure and flow
    result from the coupled solver with all losses present. The cartilaginous triangle
    stands behind adducted vocal processes. As the processes abduct, the membranous
    triangle takes more of the opening, up to the gap that stopped this body's voicing
    with an open mouth or the width which already supplies the full aperture. */
    pub fn of(reference: [f64; PAIR], glottis: &Glottis2025, returns: &Returns, effort: f64, front: f64) -> Result<Self, String> {
        let [p, flow] = reference;
        let pressure = p / rules24().lungs.pressure_dpa;
        let area = flow * (AMBIENT_DENSITY_CGS / (TWO * p)).sqrt();
        let shut = glottis.shape("stop").ok_or("no glottal closure for whisper")?;
        let modal = glottis.shape("modal").ok_or("no modal rest for whisper")?;
        let room = area / glottis.statics[REST_LENGTH].x;
        let width = returns.at(pressure * effort).silent_cm.min((room - modal[UPPER_END_X].min(modal[LOWER_END_X])).max(0.0));
        let end = |k: usize| (1.0 - front) * shut[k] + front * (modal[k] + width);
        Ok(Self { pressure, lower_cm: end(LOWER_END_X), upper_cm: end(UPPER_END_X), aperture_cm2: area })
    }

    /** Take account of abduction already requested by a consonant. The
    narrower margin of the membranous triangle passes part of the intended
    flow. Keep the remaining area behind the vocal processes. The oral stop
    can still release into a larger glottis. Glottal stops follow this step. */
    pub fn lay(self, curves: &mut Curves, modal: &[f64], glottis: &Glottis2025, share: f64) {
        let Some(own) = glottis.shape("modal") else { return };
        let length = glottis.statics[REST_LENGTH].x;
        for (i, &w) in modal.iter().take(curves.glottis[CHINK_AREA].len()).enumerate() {
            let blend = share * w.clamp(0., 1.);
            let target = |k: usize, end: f64| end + curves.glottis[k][i] - own[k];
            let front = target(LOWER_END_X, self.lower_cm).min(target(UPPER_END_X, self.upper_cm));
            let chink = self.posterior(front, length);
            for (k, value) in [(LOWER_END_X, self.lower_cm), (UPPER_END_X, self.upper_cm), (CHINK_AREA, chink)] {
                curves.glottis[k][i] += blend * (value - own[k]);
            }
        }
    }

    fn posterior(self, front: f64, length: f64) -> f64 {
        (self.aperture_cm2 - front.max(0.0) * length).max(0.0)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn whisper_coordinates_share_one_opening() {
        let a = Gesture { pressure: 1., lower_cm: 0., upper_cm: 0., aperture_cm2: 0.2 };
        assert_eq!(a.posterior(-0.1, 2.), 0.2);
        assert_eq!(a.posterior(0.05, 2.), 0.1);
        assert_eq!(a.posterior(0.16, 2.), 0.0);
        let f = |g, l, a| interpolate(&WHISPER_FLOW_CM3_S, g, l, a);
        assert_eq!(f(0, 0., 0.), 583.);
        assert_eq!(f(1, 1., 1.), 728.);
        assert_eq!(f(0, -1., -1.), 630.);
        assert_eq!(f(0, -0.5, 0.), 0.5 * (f(0, -1., 0.) + f(0, 0., 0.)));
        assert!(crate::manner::Manner::asked(&["manner=whisper:1,whisper_adduction:2".to_owned()]).is_err());
    }
}
