/*! The passive air column's local laws, shared by the VocalWind and
reed engines. One coherent system of units per call, CGS or SI.
No free pressure source at a contraction. */

#[inline(always)]
pub fn expansion(narrow: f64, wide: f64) -> f64 {
    1.0 / (narrow * narrow) - 1.0 / (wide * wide)
}

#[inline(always)]
pub fn lost_term(from: f64, to: f64, recovered: f64) -> f64 {
    debug_assert!((0.0..=1.0).contains(&recovered));
    if to > from {
        (1.0 - recovered) * expansion(from, to)
    } else {
        0.0
    }
}

/** A newly issued jet recovers nothing. Reattachment cannot return
more than the current flow carries, even when the flow slows down. */
#[inline(always)]
pub fn recovered_share(fraction: f64, c: f64, lagged: f64, flow: f64) -> f64 {
    let carried = c * flow * flow;
    if lagged <= 0.0 {
        0.0
    } else if lagged >= fraction * carried {
        fraction
    } else {
        lagged / carried
    }
}

/** Approach the signed recovery target at the speed of the jet.
Zero length is the instantaneous option. */
#[inline(always)]
pub fn reattach(
    lag: &mut f64,
    dt: f64,
    length: f64,
    narrow: f64,
    widens: bool,
    fraction_c: f64,
    flow: f64,
) {
    let target = if widens && flow > 0.0 {
        -fraction_c * flow * flow
    } else if !widens && flow < 0.0 {
        fraction_c * flow * flow
    } else {
        0.0
    };
    let reach = if length > 0.0 {
        let held = if fraction_c > 0.0 {
            (lag.abs() / fraction_c).sqrt()
        } else {
            0.0
        };
        1.0 - (-dt * (flow.abs().max(held) / narrow) / length).exp()
    } else {
        1.0
    };
    *lag += reach * (target - *lag);
}

/** Centred flow through a passive edge. Solve
2 b u + c |u| u = drive without subtracting nearly equal numbers.
The sign of this step's drive selects the loss on reversal. */
#[inline(always)]
pub fn centred(drive: f64, b: f64, positive: f64, negative: f64) -> f64 {
    let c = if drive >= 0.0 { positive } else { negative };
    drive / (b + (b * b + c * drive.abs()).sqrt())
}

#[inline(always)]
pub fn viscous_floor(area: f64, reference: f64, resistance: f64, exponent: f64) -> f64 {
    resistance * (reference / area).powf(exponent)
}

/** Energy still in the eddies when the next step starts. */
pub(crate) fn jet_kept(held: f64, flow: f64, narrow: f64, length: f64, rho: f64, dt: f64) -> f64 {
    if length <= 0.0 {
        return 0.0;
    }
    let (speed, own) = (flow.abs() / narrow, 2.0 * held / (rho * narrow * length));
    let rate = if own > speed * speed {
        own.sqrt()
    } else {
        speed
    } / length;
    held / (1.0 + dt * rate)
}

/**
A jet's turbulence striking an element (`jets_terms`, `jets_strike`): the one exchange between a jet's
turbulence and the air, on one core and on several, wherever the element is solved. Its push on the element's mean
flow m is 2 gamma K (1 + gamma m dt), K the energy it draws on there as the step begins (its share of what its
stores hold) -- in the mean's equation, a resistance gamma^2 K dt beside the element's own and a drive 2 gamma K
against it (`terms`) -- and what the flow takes of that push the turbulence gives: it goes to K ((1 + a)^2 + a^2),
a = gamma m dt (`after`), the push's work exactly, and never under half of K, whatever gamma. */
#[derive(Clone, Copy, Default, Debug)]
pub(crate) struct Strike {
    pub(crate) gamma: f64,
    pub(crate) held: f64,
}

impl Strike {
    /// Its resistance and its drive on the element's mean flow, over a step `dt`.
    #[inline(always)]
    pub(crate) fn terms(self, dt: f64) -> (f64, f64) {
        (
            self.gamma * self.gamma * self.held * dt,
            2.0 * self.gamma * self.held,
        )
    }

    /// The energy it holds once the flow has taken `mean` over the step.
    #[inline(always)]
    pub(crate) fn after(self, mean: f64, dt: f64) -> f64 {
        let a = self.gamma * mean * dt;
        self.held * ((1.0 + a) * (1.0 + a) + a * a)
    }
}

impl Strike {
    /** Cap exchange by the available energy and the jet's own scale. */
    pub(crate) fn new(sample: f64, area: f64, heights: f64, reference: f64, held: f64) -> Self {
        let floor = 0.5 * sample.abs() * area * heights * (area / std::f64::consts::PI).sqrt();
        let most = reference.max(floor).max(held);
        let gamma = if most > 0.0 { 0.5 * sample / most } else { 0.0 };
        Self { gamma, held }
    }
}
