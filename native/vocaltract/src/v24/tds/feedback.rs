/*! One extra right-hand side gives the exact instantaneous driving-point
impedance of the branched tube. Noise, wall history, geometry, Bernoulli
terms and natural sources are prepared only once. Pressure and volume flow
are both evaluated at midpoint for work. */
use super::{TdsModel, CM3_PER_M3, DPA_PER_PA, HALF, N, NUM_SECTIONS, THETA};
use musebots_registry::transducer::{Load, PoweredLoop};

#[derive(Clone)]
pub(super) struct Feedback {
    mic: usize,
    site: usize,
    controller: PoweredLoop,
}

impl TdsModel {
    /** Configure off the render thread at rest. Mic and speaker can be
    coincident or on different sections, including opposite sides of a closure. */
    pub fn attach_feedback(
        &mut self,
        mic: usize,
        site: usize,
        controller: PoweredLoop,
    ) -> Result<(), &'static str> {
        if site >= NUM_SECTIONS
            || mic >= NUM_SECTIONS
            || self.time_step != controller.step_seconds()
            || self.implant.is_some()
            || self.feedback.is_some()
            || controller.tripped()
            || THETA != HALF
            || self.position != 0
            || controller.state().energy() != 0.
        {
            return Err("expected a resting, rate-matched, unoccupied tract port");
        }
        self.feedback = Some(Feedback {
            mic,
            site,
            controller,
        });
        Ok(())
    }

    pub fn feedback(&self) -> Option<&PoweredLoop> {
        self.feedback.as_ref().map(|f| &f.controller)
    }
    pub fn feedback_mut(&mut self) -> Option<&mut PoweredLoop> {
        self.feedback.as_mut().map(|f| &mut f.controller)
    }

    /** Free currents are already solved. A unit source adds e to the
    section's pressure intercept, with opposite signs on its in/out rows.
    Combine both current solutions before committing any tube state. */
    pub(super) fn couple(&mut self) {
        let Some(f) = self.feedback.as_ref() else {
            return;
        };
        if f.controller.tripped() {
            return;
        }
        let site = f.site;
        let mic = self.ts[f.mic].pressure / DPA_PER_PA;
        let old_flow = f.controller.flow();
        let section = &self.ts[site];
        let (incoming, outgoing, e) = (section.current_in, section.current_out, section.e);
        let net = |flows: &[f64]| {
            let at = |i: i32| if i < 0 { 0. } else { flows[i as usize] };
            at(incoming) - at(outgoing[0]) - at(outgoing[1])
        };
        let free = section.d + e * net(&self.flow);
        let previous = section.pressure;
        let mut rhs = [0.; N];
        let mut base = [0.; N];
        rhs.copy_from_slice(&self.system.rhs);
        base.copy_from_slice(&self.flow);
        self.system.rhs.fill(0.);
        if incoming >= 0 {
            self.system.rhs[incoming as usize] = e;
        }
        for j in outgoing {
            if j >= 0 {
                self.system.rhs[j as usize] = -e;
            }
        }
        self.solve_cholesky();
        let resistance = e * (1. + net(&self.flow)) * CM3_PER_M3 / DPA_PER_PA;
        let load = Load {
            free: HALF * ((previous + free) / DPA_PER_PA - resistance * old_flow),
            resistance,
        };
        let controller = &mut self.feedback.as_mut().unwrap().controller;
        if controller.step(mic, load).is_none() {
            self.system.rhs.copy_from_slice(&rhs);
            self.flow.copy_from_slice(&base);
            return;
        }
        let flow = controller.flow() * CM3_PER_M3;
        self.ts[site].d += e * flow;
        for i in 0..N {
            self.system.rhs[i] = rhs[i] + self.system.rhs[i] * flow;
            self.flow[i] = base[i] + self.flow[i] * flow;
        }
    }
}
