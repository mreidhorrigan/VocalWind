/*! VocalWind's fitted viscous loss law. Areas used to compute the
scale are in cm². Branches may be laid in any coherent system of units
by supplying the corresponding length and resistance per length. */
use super::{
    AC_EXPONENT, AC_FREQUENCY_HZ, AC_R0, AMBIENT_DENSITY_CGS, DC_EXPONENT, DC_R0, DIFFUSIVE_A,
    DIFFUSIVE_B, DIFFUSIVE_N, REF_AREA_CM2,
};
use crate::airflow::viscous_floor;
use std::f64::consts::PI;

// 2.4's section resistance per unit length (TdsModel's section_coefficients: the larger of its DC and AC laws)
pub(crate) fn viscous_per_length(a: f64) -> f64 {
    let dc = viscous_floor(a, REF_AREA_CM2, DC_R0, DC_EXPONENT);
    let ac = AC_R0
        * if AC_EXPONENT == 1.0 {
            REF_AREA_CM2 / a
        } else {
            (REF_AREA_CM2 / a).powf(AC_EXPONENT)
        }
        * AC_FREQUENCY_HZ.sqrt();
    dc.max(ac)
}

/**
An element's viscous branches as laid, both its flow nodes' (an element's two halves are of the same length, area
and laws, so that every term of the one is the other's, number for number: kept once, research/VOCAL_TRACT_REALTIME
_PLAN.md, "The offline singer in real time"): each branch's resistance and inertance, what the centred step takes of
them -- r kappa (kappa = (l/dt) / (l/dt + r/2)), l/dt - r/2, l/dt + r/2 -- and the sum of r kappa, kept while the
element stands; and where the branches step on their flows (PassiveModel::branch_flow), the step's weights over
l/dt + r/2, laid once. */
#[derive(Clone, Copy, Debug)]
pub(crate) struct Branches {
    pub(crate) r: [f64; DIFFUSIVE_N],
    pub(crate) l: [f64; DIFFUSIVE_N],
    pub(crate) rk: [f64; DIFFUSIVE_N],
    pub(crate) low: [f64; DIFFUSIVE_N],
    pub(crate) high: [f64; DIFFUSIVE_N],
    pub(crate) low_over_high: [f64; DIFFUSIVE_N],
    pub(crate) r_over_high: [f64; DIFFUSIVE_N],
    pub(crate) psi: f64,
}

impl Branches {
    /// None yet laid: their inertances 1, as the energy and the flows held divide and multiply by them.
    pub(crate) const UNLAID: Branches = Branches {
        r: [0.0; DIFFUSIVE_N],
        l: [1.0; DIFFUSIVE_N],
        rk: [0.0; DIFFUSIVE_N],
        low: [0.0; DIFFUSIVE_N],
        high: [0.0; DIFFUSIVE_N],
        low_over_high: [0.0; DIFFUSIVE_N],
        r_over_high: [0.0; DIFFUSIVE_N],
        psi: 0.0,
    };

    /**
    OpenWInD's branches on an element of half-length `j` on a section of area `a`, the law's unit and scale `unit`,
    `tau` (the surfaces' factor taken in) and the surfaces' factor, at the step `dt`: per unit length Poiseuille's pi
    mu a_i / (b_i S^2) and rho a_i / S, or the fitted law's U a_i / b_i and U a_i tau (`fitted_law`). Laid in place,
    each branch's terms apart, then their sum in their order: the arithmetic laid branch by branch before, the
    compiler free to take two branches at once. Where they step on their flows (`flow`), their step's weights too. */
    #[allow(clippy::too_many_arguments)]
    #[inline(always)]
    pub(crate) fn lay(
        &mut self,
        a: f64,
        j: f64,
        unit: f64,
        tau: f64,
        fitted_law: bool,
        surfaces: f64,
        dt: f64,
        flow: bool,
    ) {
        let rho = AMBIENT_DENSITY_CGS;
        if fitted_law {
            for i in 0..DIFFUSIVE_N {
                self.l[i] = j * unit * DIFFUSIVE_A[i] * tau;
            }
        } else {
            for i in 0..DIFFUSIVE_N {
                self.l[i] = j * rho * DIFFUSIVE_A[i] / a * surfaces;
            }
        }
        for i in 0..DIFFUSIVE_N {
            self.r[i] = j * unit * DIFFUSIVE_A[i] / DIFFUSIVE_B[i];
        }
        for i in 0..DIFFUSIVE_N {
            let (r, l) = (self.r[i], self.l[i]);
            let kappa = (l / dt) / (l / dt + 0.5 * r);
            self.rk[i] = r * kappa;
            self.low[i] = l / dt - 0.5 * r;
            self.high[i] = l / dt + 0.5 * r;
        }
        let mut psi = 0.0;
        for i in 0..DIFFUSIVE_N {
            psi += self.rk[i];
        }
        self.psi = psi;
        if flow {
            for i in 0..DIFFUSIVE_N {
                self.low_over_high[i] = self.low[i] / self.high[i];
                self.r_over_high[i] = self.r[i] / self.high[i];
            }
        }
    }
}

/**
What an edge's viscous branches add to its drive from the flows they hold, where they step on their flows
(PassiveModel::branch_flow): sum_i r_i kappa_i v_i. */
#[inline(always)]
pub(crate) fn branches_drive_flow(rk: &[f64; DIFFUSIVE_N], flow: &[f64; DIFFUSIVE_N]) -> f64 {
    let mut drive = 0.0;
    for i in 0..DIFFUSIVE_N {
        drive += rk[i] * flow[i];
    }
    drive
}

/**
An edge's viscous branches stepped on their flows from its centred flow `um` (PassiveModel::branch_flow): v_1 =
(l/dt - r/2) / (l/dt + r/2) v_0 + r / (l/dt + r/2) um, each weight laid once; their losses as `branches_step`'s. */
#[inline(always)]
pub(crate) fn branches_step_flow<const LOSS: bool>(
    um: f64,
    r: &[f64; DIFFUSIVE_N],
    low_over_high: &[f64; DIFFUSIVE_N],
    r_over_high: &[f64; DIFFUSIVE_N],
    flow: &mut [f64; DIFFUSIVE_N],
) -> f64 {
    let mut loss = 0.0;
    for i in 0..DIFFUSIVE_N {
        let v0 = flow[i];
        let v1 = low_over_high[i] * v0 + r_over_high[i] * um;
        if LOSS {
            let d = um - 0.5 * (v0 + v1);
            loss += r[i] * d * d;
        }
        flow[i] = v1;
    }
    loss
}

/**
The fitted law's longest scale (`fitted_law`), s: the representation's reach at 20 kHz -- it follows Zwikker and
Kosten's term within 1% to a scaled frequency of 1e6, 7% at 3e6 (research/vocal-tract-passive-core/losses.py). */
pub(crate) const FITTED_TAU_MOST: f64 = 1.0e6 / (2.0 * PI * 20000.0);

/**
The fitted law's size U and scale tau on a section of area `a` (`fitted_law`): its loss per unit length U r(j w tau),
r OpenWInD's representation -- U a_0 2.4's DC law, 2 U sqrt(tau) the AC law's K, K sqrt(j w) its resistance
R_ac (A_ref / A) sqrt(f). tau at most FITTED_TAU_MOST: in a section wider than some 3 cm^2 the resistance below a
hertz then over the DC law's, unheard. */
pub(crate) fn fitted_scale(a: f64) -> (f64, f64) {
    let dc = viscous_floor(a, REF_AREA_CM2, DC_R0, DC_EXPONENT);
    let k = AC_R0
        * if AC_EXPONENT == 1.0 {
            REF_AREA_CM2 / a
        } else {
            (REF_AREA_CM2 / a).powf(AC_EXPONENT)
        }
        / PI.sqrt();
    let tau = (4.0 * k / dc).powi(2).min(FITTED_TAU_MOST);
    (k / (2.0 * tau.sqrt()), tau)
}
