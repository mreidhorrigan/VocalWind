/*! Two compliant sections per supraglottal slit. Use the existing wall
coordinates and their power ports. The movement they already account for
enters the contraction and expansion terms without a second volume source. */
use super::*;
use crate::technique::{FoldModel, InletCover, VentricularLayer, VentricularModel};
use crate::v24::masses::LAW_TISSUE_DENSITY;

#[derive(Clone, Copy, Debug)]
pub(super) struct Margin {
    pub element: usize,
    pub node: usize,
    pub spring: usize,
    pub edge: usize,
    pub area: f64,
    pub compressed: f64,
    pub stiffness_ratio: f64,
}

impl Margin {
    pub(super) fn length(&self, model: &PassiveModel) -> f64 {
        GL_W[1] * model.laid_j[self.element]
    }

    pub(super) fn volume(&self, model: &PassiveModel, spring: f64) -> f64 {
        self.length(model) * model.laid_a[self.element] + spring + self.compressed
    }
}

/** Symmetric slit contact in the two slices. Work (erg)
is the work of changing the resting geometry at a loaded contact.
Loss is the work removed on impact. Keep any unbalanced work of
the pressure against the final gap separate. */
#[derive(Clone, Debug, Default)]
pub struct VentricularContact {
    pub steps: [u64; PAIR],
    pub peak_dpa: [f64; PAIR],
    pub impulse_dpa_s: [f64; PAIR],
    pub work: f64,
    pub loss: f64,
    pub worst: f64,
    pub unresolved: u64,
}

/** Compare the simulated shear with the small-strain measurements.
The coefficient pair is the shear modulus in dyn/cm² and viscosity
in dyn s/cm². The depth is inferred from moving mass and density. */
#[derive(Clone, Debug, Default)]
pub struct VentricularShear {
    pub reference_hz: f64,
    pub fraction: f64,
    pub depth_cm: f64,
    pub modulus: f64,
    pub viscosity: f64,
    pub loss: f64,
    pub peak: f64,
    pub beyond_s: f64,
    pub limit: Option<f64>,
    pub largest_strain: f64,
    pub softening_erg: f64,
    pub duration_s: f64,
}

impl VentricularShear {
    fn material(site: FoldSite, request: Option<VentricularLayer>, mass: f64) -> Self {
        let Some(VentricularLayer { hz: reference_hz, fraction, limit }) = request else { return Self::default() };
        let (g, b, eta, d) = match site {
            FoldSite::Ventricular => (VENTRICULAR_MUCOSA_G, VENTRICULAR_MUCOSA_G_POWER, VENTRICULAR_MUCOSA_ETA, VENTRICULAR_MUCOSA_ETA_POWER),
            FoldSite::Aryepiglottic => (ARYEPIGLOTTIC_MUCOSA_G, ARYEPIGLOTTIC_MUCOSA_G_POWER, ARYEPIGLOTTIC_MUCOSA_ETA, ARYEPIGLOTTIC_MUCOSA_ETA_POWER),
        };
        Self {
            reference_hz, fraction, limit,
            depth_cm: fraction * mass / LAW_TISSUE_DENSITY,
            modulus: g * reference_hz.powf(b),
            viscosity: eta * reference_hz.powf(d),
            ..Self::default()
        }
    }

    /** On each new peak γ the next tangent modulus is reduced
    so that at γ the elastic stress cannot exceed G₀ times the
    requested limit. Unloading never restores the lost energy. */
    pub fn retained(&self) -> f64 {
        match self.limit {
            Some(y) if self.largest_strain > y => y / self.largest_strain,
            _ => 1.,
        }
    }

    fn clear(&mut self) {
        self.loss = 0.;
        self.softening_erg = 0.;
        self.peak = 0.;
        self.beyond_s = 0.;
        self.duration_s = 0.;
    }
}

/** Normal deformation relative to each moving margin. Positive
volumes push both surfaces apart. Stress and viscosity are for
uniaxial deformation in dyn/cm² and dyn s/cm². The two collision
losses here count only viscous work during a positive reaction. */
#[derive(Clone, Debug, Default)]
pub struct SlitCover {
    pub thickness_cm: f64,
    pub modulus: f64,
    pub viscosity: f64,
    pub strain_max: [f64; PAIR],
    pub strain_min: [f64; PAIR],
    pub heat: [f64; PAIR],
    pub in_contact: [f64; PAIR],
}

impl SlitCover {
    fn new(spec: InletCover, shear: &VentricularShear) -> Self {
        use crate::v24::masses::MODULUS_OVER_SHEAR;
        let [modulus, viscosity] = spec.normal_cgs.unwrap_or_else(|| {
            [shear.modulus, shear.viscosity].map(|x| MODULUS_OVER_SHEAR * x)
        });
        Self { thickness_cm: spec.thickness_cm, modulus, viscosity, ..Self::default() }
    }

    fn clear(&mut self) {
        *self = Self { thickness_cm: self.thickness_cm, modulus: self.modulus, viscosity: self.viscosity, ..Self::default() };
    }
}

/** For volume y swept by relative motion, the normal strain is
y/V and pressure is K y + D dy/dt. The deformation stores K y²/2.
The air sees the sum of bulk and relative motion. */
#[derive(Clone, Copy, Debug)]
pub(super) struct Normal {
    pub volume: f64,
    pub stiffness: f64,
    pub damping: f64,
}

impl Normal {
    pub(super) fn admittance(self, s: frequency::Complex) -> frequency::Complex {
        s / (s * self.damping + frequency::Complex::new(self.stiffness, 0.))
    }
}

#[derive(Clone, Debug, Default)]
pub(super) struct Stop {
    pub pressure: [f64; PAIR],
    pub initial: [f64; PAIR],
    pub previous: Option<[f64; PAIR]>,
    pub report: VentricularContact,
}

/** Mean quantities through one moving section during one time step.
Positive flow and axial drops point from the lungs to the mouth. */
#[derive(Clone, Copy, Debug)]
pub struct SlitLoad {
    pub flow_cm3_s: f64,
    pub drop_dpa: f64,
    pub steady_dpa: f64,
    pub on_tissue_dpa: f64,
    pub inward_dpa: f64,
    pub local_hz: f64,
}

#[derive(Clone, Debug)]
pub(super) struct Slit {
    pub site: FoldSite,
    pub stop: Stop,
    pub margins: [Margin; PAIR],
    pub depth: f64,
    pub hz: f64,
    spring_work: [f64; PAIR],
    per_area: [f64; TRIPLE],
    length_cm: f64,
    link: f64,
    viscous_link: f64,
    mucosa_link: f64,
    response: VentricularShear,
    pub cover: Option<SlitCover>,
    joins: Vec<usize>,
    trace: Vec<[f64; PAIR]>,
    touching: Vec<[bool; PAIR]>,
    pub loads: Vec<[SlitLoad; PAIR]>,
}

/** Displacement difference x = r₀ q₀ + r₁ q₁, q a displaced
volume. A linear shear spring stores K x²/2 and applies pressures
−rᵢ K x. The pressure times volume flow at the two surfaces therefore
removes exactly the power stored by the spring. */
#[derive(Clone, Copy, Debug)]
pub(super) struct Shear {
    pub r: [f64; PAIR],
    pub stiffness: f64,
    pub damping: f64,
    pub distance: f64,
    pub displacement: f64,
}

impl Slit {
    /** Both faces displace air. Scale the area by the fraction of
    tissue engaged. The axial shear link remains between the bulk
    coordinates, so it cannot also drive the relative motion. */
    pub(super) fn normal(&self, model: &PassiveModel, m: Margin) -> Option<Normal> {
        let c = self.cover.as_ref()?;
        let volume = TWO * self.length_cm * m.length(model) * self.depth * c.thickness_cm;
        Some(Normal { volume, stiffness: c.modulus / volume, damping: c.viscosity / volume })
    }

    /** A thin slit of effective width A/L has axial resistance
    12 η d L²/A³. Each of the two quadrature flows covers half
    the axial length d. */
    pub(super) fn parallel_plates(&self, j: f64, area: f64) -> f64 {
        VENTRICULAR_POISEUILLE * AIR_VISCOSITY_CGS * j * self.length_cm.powi(2)
            / area.max(MIN_AREA_CM2).powi(TRIPLE as i32)
    }

    /** Steady drag of one flow. The rest of the wall keeps the
    laid coefficient. In the moving part compare the two steady
    laws at the SAME deformed opening, including when the wall
    yields outward. Do not alter any history in the diffusive
    branches. The combination is nonnegative even on a retry. */
    pub(super) fn resistance(&self, model: &PassiveModel, element: usize, area: f64, laid: f64) -> f64 {
        let a = area.max(MIN_AREA_CM2);
        let j = model.laid_j[element];
        let duct = if a == model.laid_a[element] {
            model.r[FLOWS * element]
        } else if model.viscous_layer {
            let wall = model.lined[element][2];
            let (unit, _) = model.viscous_scale(a, wall, model.fitted_law, model.surfaces);
            j * unit * DIFFUSIVE_A0
        } else {
            j * viscous_per_length(a)
        };
        let active = duct.max(self.parallel_plates(j, a));
        (1. - self.depth) * laid + self.depth * active
    }

    /** Both folds deform between consecutive section midpoints.
    The link parameter is stiffness times axial distance.
    Use the actual axial distance and the same exposed length weights
    as in the two uncoupled mass and area calculations. */
    pub(super) fn shear(&self, model: &PassiveModel) -> Shear {
        let j = self.margins.map(|m| model.laid_j[m.element]);
        let width = TWO * self.length_cm;
        let r = [1. / (width * GL_W[1] * j[0]), -1. / (width * GL_W[1] * j[1])];
        let distance = j[0] + j[1];
        let stiffness = self.depth * (self.link + self.mucosa_link * self.response.retained()) / distance;
        let damping = self.depth * self.viscous_link / distance;
        let displacement = self.margins.iter().zip(r).map(|(m, k)| k * model.q[m.spring]).sum();
        Shear { r, stiffness, damping, distance, displacement }
    }

    /** The middle wall's basis covers GL_W[1] times the half-length
    of the element. Two medial surfaces of the slit move. Convert the
    wall's area convention to their actual vibrating surface.
    The two participating materials see the same displacement.
    Only the background spring receives the surrounding tissue's
    compliance factor. Express this parallel combination as one
    factor for the usual change-of-tension work calculation.
    A local spring command changes the active stiffness directly,
    leaving this background deformation rule as it was. */
    pub(super) fn tissue(&self, model: &PassiveModel, n: usize, surface: f64, gives: f64) -> Option<([f64; TRIPLE], f64)> {
        let m = self.margins.iter().find(|m| m.node == n)?;
        let area = TWO * self.length_cm * GL_W[1] * model.laid_j[m.element];
        let (mass, loss, spring) = model.wall_per_area(n);
        let background = [mass, loss, spring].map(|k| (1. - self.depth) * k);
        let active = self.per_area.map(|k| self.depth * k * surface / area);
        let mut mixed = std::array::from_fn(|i| background[i] + active[i]);
        let effective = mixed[2] / (background[2] / gives + active[2]);
        if m.stiffness_ratio != 1. {
            mixed[2] = effective * (background[2] / gives + active[2] * m.stiffness_ratio);
        }
        Some((mixed, effective))
    }
}

impl PassiveModel {
    /** Set each active restoring stiffness at unchanged mass,
    damping, shear, rest gap and displaced volume. The same change
    of stored energy is included in geometry work by begin_sampled.
    Split it out here at the OLD area and displacement, before any
    simultaneous change of shape. Revisit just this margin when the
    tube coefficients themselves have not changed. */
    pub(crate) fn inlet_springs(&mut self, logs: &[f64]) {
        for v in &mut self.slits {
            let at = v.site as usize * PAIR;
            for (m, &log) in v.margins.iter_mut().zip(&logs[at..at + PAIR]) {
                let ratio = if log == 0. { 1. } else { log.exp() };
                if ratio == m.stiffness_ratio { continue }
                if self.started {
                    let area = TWO * v.length_cm * GL_W[1] * self.laid_j[m.element];
                    let delta = v.depth * v.per_area[2] * (ratio - m.stiffness_ratio) / area;
                    let work = HALF * delta * self.q[m.spring].powi(2);
                    v.spring_work[0] += work.max(0.);
                    v.spring_work[1] += work.min(0.);
                }
                m.stiffness_ratio = ratio;
                if !self.dirty[m.node] {
                    self.dirty[m.node] = true;
                    self.touched.push(m.node);
                }
            }
        }
    }

    /** Work supplied and returned in erg by changing the bulk
    stiffness. Already part of the total geometry work. */
    pub fn slit_spring_work(&self, site: FoldSite) -> Option<[f64; PAIR]> {
        self.slit(site).map(|v| v.spring_work)
    }

    pub(crate) fn supports_slit(&self, site: FoldSite) -> bool {
        self.is_sampled() && (site.first()..site.first() + PAIR).all(|s| {
            let e = self.first_element[s];
            e != NONE && e == self.last_element[s] && self.wall_edge[self.elements[e].nodes[1]] != NONE
        })
    }

    fn slit(&self, site: FoldSite) -> Option<&Slit> {
        self.slits.iter().find(|s| s.site == site)
    }

    /** Two one-mode laws per section. Convert Sakakibara et al.'s
    single-side lumped values to a mass per surface area and a
    shear stiffness times distance. Preserve both the measured
    section lengths here and the intended unloaded frequency.
    The link joins both sides of the symmetric airway.
    For the inlet lip use the prescribed effective tissue depth and
    the aryepiglottic shear law alone between the two margins. */
    pub(crate) fn lay_slit(&mut self, hz: f64, depth: f64, model: FoldModel, shear: Option<VentricularLayer>, cover: Option<InletCover>) {
        let omega = TWO * PI * hz;
        let (mass, damping, link) = match model {
            FoldModel::Aryepiglottic { thickness, damping } => (LAW_TISSUE_DENSITY * thickness, damping, 0.),
            FoldModel::Ventricular(VentricularModel::TitzeMaxfield) => (
                LAW_TISSUE_DENSITY * VENTRICULAR_DEPTH_CM * VENTRICULAR_REFERENCE_HZ / hz,
                VENTRICULAR_DAMPING_RATIO,
                TWO * VENTRICULAR_LENGTH_CM * VENTRICULAR_SHEAR_DYN_CM2 * VENTRICULAR_DEPTH_CM,
            ),
            FoldModel::Ventricular(VentricularModel::Icmc2002) => {
                let q = omega * (ICMC_VENTRICULAR_MASS_G / ICMC_VENTRICULAR_SPRING_DYN_CM).sqrt();
                let area = ICMC_VENTRICULAR_LENGTH_CM * ICMC_VENTRICULAR_THICKNESS_CM;
                let link = TWO * ICMC_VENTRICULAR_LINK_DYN_CM * q.sqrt() * ICMC_VENTRICULAR_THICKNESS_CM;
                (ICMC_VENTRICULAR_MASS_G / (q * area), ICMC_VENTRICULAR_DAMPING_RATIO, link)
            }
        };
        let per_area = [mass, TWO * damping * mass * omega, mass * omega * omega];
        let site = model.site();
        let response = VentricularShear::material(site, shear, mass);
        let cover = cover.map(|c| SlitCover::new(c, &response));
        let area = TWO * model.length_cm() * response.depth_cm;
        let link = (1. - response.fraction) * link;
        let mucosa_link = area * response.modulus;
        let viscous_link = area * response.viscosity;
        let margins = std::array::from_fn(|i| {
            let element = self.first_element[site.first() + i];
            let node = self.elements[element].nodes[1];
            let edge = self.wall_edge[node];
            let spring = self.edges[edge - self.fe_edges].to;
            Margin { element, node, spring, edge, area: 0., compressed: 0., stiffness_ratio: 1. }
        });
        let here = site.first()..site.first() + PAIR;
        let joins = self.joins.iter().enumerate().filter_map(|(i, j)| {
            (here.contains(&j.up.section) || here.contains(&j.down.section)).then_some(i)
        }).collect();
        let slit = Slit { site, stop: Stop::default(), hz, spring_work: [0.; PAIR], depth, margins, per_area, length_cm: model.length_cm(), link, viscous_link, mucosa_link, response, cover, joins, trace: Vec::new(), touching: Vec::new(), loads: Vec::new() };
        match self.slits.binary_search_by_key(&site, |s| s.site) {
            Ok(i) => self.slits[i] = slit,
            Err(i) => self.slits.insert(i, slit),
        }
        self.walls_anew();
    }

    /// The two local full areas in cm² at each step, before the numerical flow floor, and the natural frequency in Hz.
    pub fn slit_openings(&self, site: FoldSite) -> Option<(f64, &[[f64; PAIR]])> {
        self.slit(site).map(|v| (v.hz, v.trace.as_slice()))
    }

    pub fn ventricular_openings(&self) -> Option<(f64, &[[f64; PAIR]])> {
        self.slit_openings(FoldSite::Ventricular)
    }

    /// Pressures in both sections when profiling the breath.
    pub fn slit_loads(&self, site: FoldSite) -> Option<&[[SlitLoad; PAIR]]> {
        self.slit(site).filter(|s| !s.loads.is_empty()).map(|s| s.loads.as_slice())
    }

    /// Contact requires a positive reaction pressure, even when the residual opening rounds up.
    pub fn slit_touches(&self, site: FoldSite) -> Option<&[[bool; PAIR]]> {
        self.slit(site).map(|v| v.touching.as_slice())
    }

    pub fn ventricular_touches(&self) -> Option<&[[bool; PAIR]]> {
        self.slit_touches(FoldSite::Ventricular)
    }

    /** Unloaded local and shear-coupled frequencies in the last
    assembled posture. Diagonalise M^(−1/2) K M^(−1/2), without
    acoustic loading or viscous damping. Return the product over
    the larger eigenvalue for the lower one, avoiding cancellation. */
    pub fn slit_modes(&self, site: FoldSite) -> Option<[[f64; PAIR]; PAIR]> {
        let v = self.slit(site)?;
        let mass = v.margins.map(|m| self.mu[m.edge]);
        let compliance = v.margins.map(|m| self.mp[m.spring]);
        if mass.iter().chain(&compliance).any(|&x| x <= 0.) { return None }
        let raw = [0, 1].map(|i| 1. / (mass[i] * compliance[i]));
        let link = v.shear(self);
        let added = [0, 1].map(|i| link.stiffness * link.r[i].powi(2) / mass[i]);
        let [a, b] = [0, 1].map(|i| raw[i] + added[i]);
        let upper = HALF * (a + b) + (HALF * (a - b)).hypot((added[0] * added[1]).sqrt());
        let product = raw[0] * raw[1] + raw[0] * added[1] + raw[1] * added[0];
        let hz = |u: f64| u.sqrt() / (TWO * PI);
        Some([raw.map(hz), [product / upper, upper].map(hz)])
    }

    pub fn ventricular_modes(&self) -> Option<[[f64; PAIR]; PAIR]> {
        self.slit_modes(FoldSite::Ventricular)
    }

    pub(super) fn rest_slits(&mut self) {
        for v in &mut self.slits {
            v.trace.clear();
            v.touching.clear();
            v.loads.clear();
            v.stop = Stop::default();
            v.response.clear();
            v.spring_work = [0.; PAIR];
            if let Some(c) = &mut v.cover { c.clear(); }
            for m in &mut v.margins { m.compressed = 0.; }
        }
    }

    pub(crate) fn continue_shear(&mut self, site: FoldSite, strain: f64) {
        let s = self.slits.iter_mut().find(|s| s.site == site).expect("active slit");
        if s.response.limit.is_some() { s.response.largest_strain = strain; }
    }

    pub fn slit_shear(&self, site: FoldSite) -> Option<&VentricularShear> {
        self.slit(site).map(|v| &v.response)
    }

    pub fn slit_cover(&self, site: FoldSite) -> Option<&SlitCover> {
        self.slit(site)?.cover.as_ref()
    }

    pub fn ventricular_shear(&self) -> Option<&VentricularShear> {
        self.slit_shear(FoldSite::Ventricular)
    }

    pub fn slit_contact(&self, site: FoldSite) -> Option<&VentricularContact> {
        self.slit(site).map(|v| &v.stop.report)
    }

    pub fn ventricular_contact(&self) -> Option<&VentricularContact> {
        self.slit_contact(FoldSite::Ventricular)
    }

    /** The full slit volumes are g0 at the previous solution, b
    after changing the resting geometry and g1 after the new wall
    step. The contact pressure does work p (g1 − b). Account for
    p (g0 − b) as wall work and p g0 as collision loss. The remaining
    p g1 must vanish. Nothing pays for a numerical overshoot. */
    pub(super) fn finish_slit(&mut self, index: usize, shear_loss: f64) -> (f64, f64) {
        let v = &self.slits[index];
        let volumes = v.margins.map(|m| m.volume(self, self.q[m.spring]));
        let lengths = v.margins.map(|m| m.length(self));
        let shear = v.shear(self);
        let strain = (shear.displacement / shear.distance).abs();
        let v = &mut self.slits[index];
        let before = v.response.retained();
        v.response.peak = v.response.peak.max(strain);
        v.response.largest_strain = v.response.largest_strain.max(strain);
        let removed = v.depth * v.mucosa_link * (before - v.response.retained()) / shear.distance;
        let softening = HALF * removed * shear.displacement.powi(2);
        v.response.softening_erg += softening;
        v.response.duration_s += self.time_step;
        if strain > VENTRICULAR_MUCOSA_LINEAR { v.response.beyond_s += self.time_step; }
        v.response.loss += shear_loss;
        let stop = &mut v.stop;
        let was = stop.previous.replace(volumes).unwrap_or(stop.initial);
        let (mut work, mut loss) = (0., 0.);
        let report = &mut stop.report;
        for (j, p) in stop.pressure.iter().copied().enumerate() {
            if p == 0. { continue }
            report.steps[j] += 1;
            report.impulse_dpa_s[j] += self.time_step * p;
            report.peak_dpa[j] = report.peak_dpa[j].max(p);
            report.worst = report.worst.max((p * volumes[j]).abs());
            loss += p * was[j].max(0.);
            work += p * (was[j] - stop.initial[j]);
        }
        report.work += work;
        report.loss += loss;
        if matches!(self.trace.0, Some(Sink::Breath(_))) {
            v.touching.push(stop.pressure.map(|p| p > 0.));
            v.trace.push(std::array::from_fn(|i| volumes[i] / lengths[i]));
        }
        (work, loss + shear_loss + softening)
    }

    /** Wall content is displaced volume. Recover the change in cross
    section with the very same length weight as for the pressure work.
    Update the expansion losses for the following step, even at a still
    posture. At a common join the two sides can belong to different
    moving pairs. Use both areas in one widening. */
    pub(super) fn slit_flow(&mut self, k: &TubeCoefficients) {
        let mut slits = std::mem::take(&mut self.slits);
        for slit in &mut slits {
            slit.stop.pressure = [0.; PAIR];
            for (i, m) in slit.margins.iter_mut().enumerate() {
                slit.stop.initial[i] = m.volume(self, self.q[m.spring]);
                m.area = self.laid_a[m.element] + (self.q[m.spring] + m.compressed) / m.length(self);
            }
        }
        for (i, v) in slits.iter().enumerate() {
            for &j in &v.joins {
                if i > 0 && slits[i - 1].joins.contains(&j) { continue }
                let sides = [self.joins[j].up.section, self.joins[j].down.section];
                let areas = sides.map(|s| slits.iter().find_map(|pair| {
                    pair.margins.get(s.wrapping_sub(pair.site.first()))
                }).map_or(k.area[s], |m| m.area).max(MIN_AREA_CM2));
                self.lay_widening(k, j, areas);
            }
        }
        self.slits = slits;
    }
}
