//! The lung and chest wall behind the trachea. See VOCALWIND_TECHNIQUES.md.
use super::*;
use super::{frequency::Complex, sampled::Reading};
mod thorax;
use thorax::Thorax;
use crate::fold_law;
use serde::Deserialize;
use musebots_registry::units::DPA_PER_KPA;

#[derive(Clone, Copy, Debug, Deserialize)]
#[serde(default, deny_unknown_fields)]
struct Body {
    residual_cm3: f64,
    rest_cm3: f64,
    total_cm3: f64,
    compliance_cm3_per_dpa: f64,
    resistance_dpa_s_per_cm3: f64,
    above_rest_cm3: f64,
    thorax: bool,
    #[serde(skip)]
    shift: f64,
}

impl Default for Body {
    fn default() -> Self {
        Self {
            residual_cm3: RESIDUAL_VOLUME_CM3,
            rest_cm3: FUNCTIONAL_RESIDUAL_CAPACITY_CM3,
            total_cm3: TOTAL_LUNG_CAPACITY_CM3,
            compliance_cm3_per_dpa: RESPIRATORY_COMPLIANCE_CGS,
            resistance_dpa_s_per_cm3: LOWER_AIRWAY_RESISTANCE_CGS,
            above_rest_cm3: 0., thorax: false, shift: 0.,
        }
    }
}

#[derive(Clone, Copy, Debug)]
struct Recoil {
    dpa: f64,
    stiffness: f64,
    erg: f64,
}

impl Body {
    /** Invert Zhang's relaxation curve. Integrating pressure from
    functional residual capacity gives recoverable work in erg. */
    fn at(self, above: f64) -> Recoil {
        let (a, b, d) = self.span();
        let (low, high) = (a + above, b - above);
        let (x, y) = ((above / a).ln_1p(), (-above / b).ln_1p());
        Recoil {
            dpa: d * (x - y),
            stiffness: d * (low.recip() + high.recip()),
            erg: d * (low * x + high * y),
        }
    }

    fn span(self) -> (f64, f64, f64) {
        let (a, b) = (self.rest_cm3 - self.residual_cm3, self.total_cm3 - self.rest_cm3);
        (a, b, (a / (a + b)) * b / self.compliance_cm3_per_dpa)
    }

    fn inside(self, above: f64) -> bool {
        above > self.residual_cm3 - self.rest_cm3 && above < self.total_cm3 - self.rest_cm3
    }
}

/** Pressure acts on the flow at the bottom of the trachea, including
the inertia of the column. A loss or storage change here is separate
from the work delivered to the airway.

`voiced_from_dpa`: the least lung pressure that sounds the folds at their voice's own speaking pitch (the phonation threshold). */
#[derive(Clone, Debug)]
pub struct Respiration {
    body: Body,
    recoil: Recoil,
    thorax: Option<Thorax>,
    voiced_from_dpa: f64,
    begun: bool,
    pub above_rest_cm3: f64,
    pub expired_cm3: f64,
    pub inspired_cm3: f64,
    pub initial_erg: f64,
    pub muscle_erg: f64,
    pub tracheal_erg: f64,
    pub resistance_erg: f64,
    pub integration_loss_erg: f64,
    pub peak_error_erg: f64,
    pub low_cm3: f64,
    pub high_cm3: f64,
    pub pressure_dpa: f64,
    pub reversals: usize,
}

impl Respiration {
    fn new(body: Body) -> Result<Self, String> {
        let x = body.above_rest_cm3;
        if !(body.residual_cm3 >= 0. && body.inside(x) && body.inside(0.) &&
             body.compliance_cm3_per_dpa > 0. && body.resistance_dpa_s_per_cm3 > 0.) {
            return Err("respiration needs positive compliance and resistance, with resting and initial volumes strictly inside the lung capacities".into())
        }
        let recoil = body.at(x);
        if !(recoil.dpa.abs() <= LUNGS_GREATEST_KPA * DPA_PER_KPA &&
             recoil.stiffness.is_normal() && recoil.erg.is_finite()) {
            return Err("respiration starts beyond the pressure or storage range".into())
        }
        let thorax = body.thorax.then(|| Thorax::at(x, body.shift));
        let voiced_from_dpa = fold_law::threshold_kpa()?.iter().sum::<f64>() * DPA_PER_KPA;
        Ok(Self { body, recoil, thorax, voiced_from_dpa, begun: false, above_rest_cm3: x, expired_cm3: 0., inspired_cm3: 0.,
            initial_erg: recoil.erg + thorax.map_or(0., |c| c.energy()), muscle_erg: 0., tracheal_erg: 0., resistance_erg: 0.,
            integration_loss_erg: 0., peak_error_erg: 0., low_cm3: x, high_cm3: x, pressure_dpa: 0., reversals: 0 })
    }

    /// Total displacement above rest and redistribution to the abdomen.
    pub(crate) fn posture(&self) -> (f64, f64) {
        (self.above_rest_cm3, self.thorax.map_or(0., |c| c.shift))
    }

    pub fn partitioned(&self) -> bool { self.thorax.is_some() }

    /** Command used for posture and pitch calibration. A source with
    its own impedance still has to develop its pressure against
    the moving air. */
    pub fn command(frame: impl Fn(usize) -> Option<f64>) -> f64 {
        use crate::v24::glottis::{NUM_CONTROL_PARAMS, PRESSURE};
        let p = frame(PRESSURE).unwrap_or_default();
        if frame(NUM_CONTROL_PARAMS).is_none() { return p }
        let mut chest = Thorax::default();
        chest.ask(std::array::from_fn(|j| frame(NUM_CONTROL_PARAMS + j).unwrap_or_default()));
        p + chest.command()
    }

    /// Seconds with opposing mean rib and abdominal motions.
    pub fn opposed_s(&self) -> f64 { self.thorax.map_or(0., |c| c.opposed_s) }

    /// Signed muscle work in erg from the rib cage, abdomen and diaphragm.
    pub fn chest_work(&self) -> Option<[f64; TRIPLE]> { self.thorax.map(|c| c.work) }

    fn stored(&self) -> f64 {
        self.recoil.erg + self.thorax.map_or(0., |c| c.energy())
    }

    pub(super) fn port(&self, effort: f64, dt: f64, over: Complex) -> (Complex, Complex) {
        let (p, r, k) = self.load(effort, dt);
        let impedance = Complex::new(r, 0.) + over * k;
        if let Some(chest) = self.thorax {
            let (drive, load) = chest.series(over);
            let y = (impedance + load).recip();
            (y, y * (over * p + drive))
        } else {
            let y = impedance.recip();
            (y, y * over * p)
        }
    }

    pub fn residual(&self) -> f64 {
        self.stored() - self.initial_erg + self.tracheal_erg + self.resistance_erg + self.integration_loss_erg - self.muscle_erg
    }

    pub fn report(&self) -> String {
        let mut text = format!("respiration cm3 above rest {:.3} to {:.3} min {:.3} max {:.3} expired {:.3} inspired {:.3}, recoil {:.2} dPa reversals {}\nrespiration erg stored {:.6e} to {:.6e} effort {:.6e} trachea {:.6e} resistance {:.6e} integration {:.5e} residual {:.4e} peak step {:.4e}",
            self.body.above_rest_cm3, self.above_rest_cm3, self.low_cm3, self.high_cm3, self.expired_cm3, self.inspired_cm3, self.recoil.dpa, self.reversals,
            self.initial_erg, self.stored(), self.muscle_erg, self.tracheal_erg, self.resistance_erg, self.integration_loss_erg, self.residual(), self.peak_error_erg);
        if let Some(chest) = self.thorax {
            text.push('\n');
            text.push_str(&chest.report(self.above_rest_cm3));
        }
        text
    }

    /** Follow the direction of respiratory effort plus recoil, leaving
    individual acoustic cycles free to reverse the actual flow. */
    pub(super) fn turn(&mut self, effort: f64, inward: bool) -> Option<bool> {
        let drive = effort + self.recoil.dpa + self.thorax.map_or(0., |c| c.blocked());
        let into = drive < 0.;
        if drive == 0. || inward == into { return None }
        self.reversals += 1;
        Some(into)
    }

    /** Drive, series resistance and elastance for one two-stage solve.
    Twice the local slope bounds the nonlinear elastic work on either
    side. In the last step of available volume a dissipative stop bounds
    the flow, also when a user holds a maximal pressure indefinitely. */
    pub(super) fn load(&self, effort: f64, dt: f64) -> (f64, f64, f64) {
        let (a, b, _) = self.body.span();
        let reserve = (a + self.above_rest_cm3).min(b - self.above_rest_cm3);
        let reserve_load = self.thorax.map_or(0., |c| c.blocked().abs());
        let guard = dt * (TWO * LUNGS_GREATEST_KPA * DPA_PER_KPA + self.recoil.dpa.abs() + reserve_load) / reserve;
        let r = self.body.resistance_dpa_s_per_cm3.max(guard);
        (effort + self.recoil.dpa, r, TWO * self.recoil.stiffness)
    }

    /** cm³/s, its mean square and the actual pressure work on the
    trachea from both stages. If one reserve changes by a fraction u,
    its contribution to excess work is proportional to u - ln(1+u),
    nonnegative throughout. Retain this as numerical dissipation. */
    pub(super) fn advance(&mut self, h: f64, effort: f64, read: Reading, over: Complex, current: Complex, pressure: Complex) -> f64 {
        let (flow, square) = (read.mean(current), read.square(current));
        let delivered = h * read.power(pressure, current);
        let previous = self.stored();
        let (_, r, _) = self.load(effort, h);
        let change = -h * flow;
        let at = self.above_rest_cm3;
        let now = at + change;
        assert!(self.body.inside(now), "lung motion left the pressure-volume curve");
        let (a, b, d) = self.body.span();
        let excess = |v: f64, dv: f64| {
            let u = dv / v;
            (v + dv) * (u - u.ln_1p())
        };
        let loss = d * (excess(a + at, change) + excess(b - at, -change));
        let (wall_work, friction) = self.thorax.as_mut().map_or((0., 0.), |c| c.move_by(h, read, over, current, now));
        let (work, heat) = (-effort * change + wall_work, h * r * square + friction);
        let next = self.body.at(now);
        self.recoil = next;
        let error = self.stored() - previous + delivered + heat + loss - work;
        self.above_rest_cm3 = now;
        self.low_cm3 = self.low_cm3.min(now);
        self.high_cm3 = self.high_cm3.max(now);
        self.expired_cm3 += (-change).max(0.);
        self.inspired_cm3 += change.max(0.);
        self.muscle_erg += work;
        self.tracheal_erg += delivered;
        self.resistance_erg += heat;
        self.integration_loss_erg += loss;
        self.peak_error_erg = self.peak_error_erg.max(error.abs());
        self.pressure_dpa = read.mean(pressure);
        delivered
    }
}

impl PassiveModel {
    pub(crate) fn respiratory_system(&mut self, text: &str) -> Result<(), String> {
        if !self.is_sampled() { return Err("respiration requires the sampled VocalWind solver".into()) }
        let body = if text == "reference" { Body::default() } else if text == "thorax" {
            let body = Body::default();
            Body { thorax: true, above_rest_cm3: SPEECH_BEGUN_ABOVE_REST * (body.total_cm3 - body.residual_cm3), ..body }
        } else {
            serde_json::from_str(text).map_err(|e| format!("respiration: {e}"))?
        };
        self.respiration = Some(Box::new(Respiration::new(body)?));
        Ok(())
    }

    pub fn respiration(&self) -> Option<&Respiration> { self.respiration.as_deref() }

    pub(super) fn rest_respiration(&mut self) {
        if let Some(lung) = &mut self.respiration {
            **lung = Respiration::new(lung.body).expect("existing respiratory configuration");
        }
    }

    /** The chest's muscles asked for `pressures` beside a net `effort`: what they are asked in all, the pressure the folds'
    pitch map is read at. Only the coupled respiratory port drives the airway. The pressure asked is what the lungs are to
    have: a speaker's muscles make up for the recoil, checking it over the resting volume and pressing against it under,
    so that the pressure stands as the lungs empty (Draper, Ladefoged & Whitteridge 1959), and in a laugh is kept far
    under the resting volume (Filippelli et al. 2001, doi:10.1152/jappl.2001.90.4.1441). They let go of it with the voice, under the
    least pressure that sounds the folds, and the chest springs back by itself. Until the voice first sounds they hold the breath it was begun on. */
    pub(crate) fn chest_effort(&mut self, effort: f64, pressures: [f64; TRIPLE]) -> f64 {
        let Some(lung) = self.respiration.as_mut() else { return 0. };
        let Some(chest) = lung.thorax.as_mut() else { return 0. };
        chest.ask(pressures);
        let asked = chest.command();
        let voiced = ((effort + asked) / lung.voiced_from_dpa).clamp(0., 1.);
        lung.begun |= voiced == 1.;
        chest.make_up(-if lung.begun { voiced } else { 1. } * lung.recoil.dpa);
        asked
    }

    pub(crate) fn continue_breath(&mut self, (above_rest_cm3, shift): (f64, f64)) {
        if let Some(lung) = &mut self.respiration {
            let body = Body { above_rest_cm3, shift, ..lung.body };
            **lung = Respiration { begun: true, ..Respiration::new(body).expect("continuation of a valid breath") };
        }
    }
}
