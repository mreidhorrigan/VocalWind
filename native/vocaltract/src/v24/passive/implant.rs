/*! A split power port for VocalWind's sampled tree. At the current
geometry the selected node stores q²/(2 C), with q in cm³ and C in cm³/dPa.
Advancing q by h U gives the exact work h (q + h U/2) U / C. Solve that
midpoint pressure and the motor simultaneously. The natural Gauss step
retains the other stores, losses and moving-wall work in its own account.
This first-order splitting applies only to the sampled, single-time state. */
use super::{tube, PassiveModel, HALF, NONE, NUM_SECTIONS};
use crate::v24::tds::{CM3_PER_M3, DPA_PER_PA};
use musebots_registry::transducer::{Load, PoweredLoop};

const ERG_PER_JOULE: f64 = DPA_PER_PA * CM3_PER_M3;

#[derive(Clone)]
pub(super) struct Implant {
    mic: usize,
    node: usize,
    previous_pa: f64,
    controller: PoweredLoop,
}

impl PassiveModel {
    /** Resolve the central element of a duct section at rest. The actual
    actuator acts at its midpoint node. The microphone reads a section mean
    after each commit, including the glottal and cavity sites. */
    pub fn attach_feedback(
        &mut self,
        mic: usize,
        site: usize,
        controller: PoweredLoop,
    ) -> Result<(), &'static str> {
        if !self.is_sampled()
            || self.started
            || self.implant.is_some()
            || self.time_step != controller.step_seconds()
            || controller.state().energy() != 0.
            || controller.tripped()
            || mic >= NUM_SECTIONS
            || site >= tube::FIRST_SINUS_SECTION
            || self.first_element[site] == NONE
            || self.last_element[site] == NONE
        {
            return Err("expected a free duct site on a resting, rate-matched sampled tract");
        }
        let element = usize::midpoint(self.first_element[site], self.last_element[site]);
        let node = self.elements[element].nodes[1];
        self.implant = Some(Box::new(Implant {
            mic,
            node,
            previous_pa: 0.,
            controller,
        }));
        Ok(())
    }

    pub fn feedback(&self) -> Option<&PoweredLoop> {
        self.implant.as_ref().map(|i| &i.controller)
    }

    pub fn feedback_mut(&mut self) -> Option<&mut PoweredLoop> {
        self.implant.as_mut().map(|i| &mut i.controller)
    }

    pub(super) fn reset_implant(&mut self) {
        if let Some(i) = &mut self.implant {
            if self.sampling.is_none() || self.time_step != i.controller.step_seconds() {
                self.implant = None;
            } else {
                i.controller.reset();
                i.previous_pa = 0.;
            }
        }
    }

    /** Acoustic work into the tree, in the account's erg. A failed solve
    leaves all of the tree's stores as the natural step left them. */
    pub(super) fn step_implant(&mut self) -> f64 {
        let Some(mut device) = self.implant.take() else {
            return 0.;
        };
        let n = device.node;
        let volume = self.time_step * CM3_PER_M3;
        let scale = self.mp[n] * DPA_PER_PA;
        let load = Load {
            free: self.q[n] / scale,
            resistance: HALF * volume / scale,
        };
        let mut work = 0.;
        if let Some(reading) = device.controller.step(device.previous_pa, load) {
            self.q[n] += volume * reading.front.flow;
            device.previous_pa = self.section_pressure(device.mic) / DPA_PER_PA;
            work = reading.work.delivered * ERG_PER_JOULE;
        }
        self.implant = Some(device);
        work
    }
}
