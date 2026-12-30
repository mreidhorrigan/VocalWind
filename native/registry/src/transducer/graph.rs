/*! Compile outside the callback. Each frame, take drives (including delayed sends),
step the instruments, then observe the new raw SI values. A swap exchanges two
prepared graphs without dropping either on the audio thread. */
use super::{positive, Drive, Site};
use crate::arithmetic::HALF;
use std::f64::consts::TAU;

#[derive(Clone, Copy, Debug)]
pub struct Tap {
    pub site: Site,
    pub weight: f64,
}

pub struct ProbeSpec<'a> {
    pub taps: &'a [Tap],
    pub gain: f64,
    pub mix: f64,
    pub high_pass_hz: Option<f64>,
    pub low_pass_hz: Option<f64>,
}

#[derive(Clone, Copy, Debug)]
pub struct ActuatorSpec {
    pub site: Site,
    pub resistance: f64,
    pub limit: f64,
    pub gain: f64,
}

impl ActuatorSpec {
    pub fn valid(self) -> bool {
        use super::Observable::*;
        matches!(self.site.observable, Pressure | Force)
            && positive(self.limit)
            && Drive::new(self.limit, self.resistance).is_some()
            && self.gain.is_finite()
    }

    /** The limit bounds the command. A moving load can return power. */
    pub fn drive(self, audio: f64) -> Option<Drive> {
        if !self.valid() {
            return None;
        }
        let sample = if audio.is_finite() { audio } else { 0. };
        Some(self.command(sample))
    }

    /** Validation at the largest possible command covers the entire
    clamped range. The graph owns immutable copies of the devices. */
    fn command(self, sample: f64) -> Drive {
        Drive {
            command: (sample * self.gain).clamp(-self.limit, self.limit),
            resistance: self.resistance,
        }
    }
}

#[derive(Clone, Copy, Debug)]
pub struct Send {
    pub probe: usize,
    pub actuator: usize,
    pub delay: usize,
    pub gain: f64,
}

#[derive(Clone, Copy)]
pub struct Gain {
    value: f64,
    target: f64,
    left: usize,
}

impl Gain {
    pub fn new(value: f64) -> Self {
        Self {
            value,
            target: value,
            left: 0,
        }
    }
    pub fn ramp(&mut self, target: f64, frames: usize) -> bool {
        if !target.is_finite() {
            return false;
        }
        self.target = target;
        self.left = frames;
        if frames == 0 {
            self.value = target;
        }
        true
    }
    pub fn advance(&mut self) -> f64 {
        if self.left > 0 {
            let n = self.left as f64;
            if self.left == 1 {
                self.value = self.target;
            } else if self.target.is_sign_negative() != self.value.is_sign_negative() {
                self.value = (self.value - self.value / n) + self.target / n;
            } else {
                self.value += (self.target - self.value) / n;
            }
            self.left -= 1;
        }
        self.value
    }
}

struct Route {
    from: usize,
    to: usize,
    gain: Gain,
    history: Vec<f64>,
    cursor: usize,
}

struct Probe {
    taps: Vec<(usize, f64)>,
    gain: Gain,
    mix: Gain,
    high: f64,
    low: f64,
    dc: f64,
    smooth: f64,
}

pub struct Graph {
    sites: usize,
    probes: Vec<Probe>,
    devices: Vec<ActuatorSpec>,
    routes: Vec<Route>,
    inputs: Vec<f64>,
    drives: Vec<Drive>,
    raw: Vec<f64>,
    audio: Vec<f64>,
    faults: u64,
}

fn clean(value: f64, faults: &mut u64) -> f64 {
    if value.is_finite() {
        value
    } else {
        *faults = faults.saturating_add(1);
        0.
    }
}

impl Graph {
    pub fn compile(
        rate: f64,
        sites: &[Site],
        specs: &[ProbeSpec<'_>],
        devices: &[ActuatorSpec],
        sends: &[Send],
    ) -> Result<Self, &'static str> {
        if !positive(rate) {
            return Err("invalid sample rate");
        }
        for (i, site) in sites.iter().enumerate() {
            if site.name.is_empty()
                || sites[..i]
                    .iter()
                    .any(|s| s.name == site.name && s.observable == site.observable)
                || site.area.is_some_and(|a| !positive(a))
                || site
                    .position
                    .into_iter()
                    .chain(site.normal)
                    .flatten()
                    .any(|x| !x.is_finite())
            {
                return Err("invalid or duplicate site");
            }
        }
        let coefficient = |hz: Option<f64>, default| match hz {
            None => Ok(default),
            Some(f) if positive(f) && f < rate * HALF => Ok(-(-TAU * f / rate).exp_m1()),
            _ => Err("invalid filter cutoff"),
        };
        let mut probes = Vec::new();
        for spec in specs {
            let first = spec.taps.first().ok_or("empty probe")?;
            if !spec.gain.is_finite() || !spec.mix.is_finite() {
                return Err("invalid gain");
            }
            let mut taps = Vec::new();
            for tap in spec.taps {
                if !tap.weight.is_finite() || tap.site.observable != first.site.observable {
                    return Err("incompatible taps");
                }
                let index = sites
                    .iter()
                    .position(|s| *s == tap.site)
                    .ok_or("unknown or stale site")?;
                taps.push((index, tap.weight));
            }
            probes.push(Probe {
                taps,
                gain: Gain::new(spec.gain),
                mix: Gain::new(spec.mix),
                high: coefficient(spec.high_pass_hz, 0.)?,
                low: coefficient(spec.low_pass_hz, 1.)?,
                dc: 0.,
                smooth: 0.,
            });
        }
        let mut drives = Vec::new();
        for (i, device) in devices.iter().enumerate() {
            if devices[..i].iter().any(|d| d.site == device.site) {
                return Err("duplicate actuator");
            }
            drives.push(device.drive(0.).ok_or("invalid actuator")?);
        }
        let mut routes = Vec::new();
        for send in sends {
            if send.delay == 0
                || send.probe >= probes.len()
                || send.actuator >= devices.len()
                || !send.gain.is_finite()
            {
                return Err("invalid send or zero-delay DSP feedback");
            }
            let mut history = Vec::new();
            history
                .try_reserve_exact(send.delay)
                .map_err(|_| "delay too large")?;
            history.resize(send.delay, 0.);
            routes.push(Route {
                from: send.probe,
                to: send.actuator,
                gain: Gain::new(send.gain),
                history,
                cursor: 0,
            });
        }
        Ok(Self {
            sites: sites.len(),
            probes,
            devices: devices.to_vec(),
            routes,
            inputs: vec![0.; devices.len()],
            drives,
            raw: vec![0.; specs.len()],
            audio: vec![0.; specs.len()],
            faults: 0,
        })
    }

    pub fn send_gain(&mut self, send: usize, gain: f64, frames: usize) -> bool {
        self.routes
            .get_mut(send)
            .is_some_and(|s| s.gain.ramp(gain, frames))
    }
    pub fn probe_gain(&mut self, bus: usize, gain: f64, frames: usize) -> bool {
        self.probes
            .get_mut(bus)
            .is_some_and(|p| p.gain.ramp(gain, frames))
    }
    pub fn mix_gain(&mut self, bus: usize, gain: f64, frames: usize) -> bool {
        self.probes
            .get_mut(bus)
            .is_some_and(|p| p.mix.ramp(gain, frames))
    }
    pub fn raw(&self) -> &[f64] {
        &self.raw
    }
    pub fn buses(&self) -> &[f64] {
        &self.audio
    }
    pub fn faults(&self) -> u64 {
        self.faults
    }

    /** One host channel per device. Unconnected inputs are silent. */
    pub fn drive(&mut self, host: &[f64]) -> &[Drive] {
        for (i, x) in self.inputs.iter_mut().enumerate() {
            *x = clean(host.get(i).copied().unwrap_or_default(), &mut self.faults);
        }
        for s in &mut self.routes {
            self.inputs[s.to] += s.history[s.cursor] * s.gain.advance();
        }
        for ((dst, device), &x) in self.drives.iter_mut().zip(&self.devices).zip(&self.inputs) {
            *dst = device.command(clean(x, &mut self.faults));
        }
        &self.drives
    }

    /** Values in registry order, including any DC. Returns the observation mix. */
    pub fn observe(&mut self, values: &[f64]) -> Result<f64, &'static str> {
        if values.len() != self.sites {
            return Err("wrong site count");
        }
        let mut mix = 0.;
        for (i, p) in self.probes.iter_mut().enumerate() {
            let raw = clean(
                match p.taps.as_slice() {
                    &[(j, w)] => w * values[j],
                    taps => taps.iter().map(|&(j, w)| w * values[j]).sum(),
                },
                &mut self.faults,
            );
            self.raw[i] = raw;
            p.dc = clean(p.dc + p.high * (raw - p.dc), &mut self.faults);
            let sample = raw - p.dc;
            p.smooth = if p.low == 1. {
                sample
            } else {
                clean(p.smooth + p.low * (sample - p.smooth), &mut self.faults)
            };
            self.audio[i] = clean(p.smooth * p.gain.advance(), &mut self.faults);
            mix += p.mix.advance() * self.audio[i];
        }
        for s in &mut self.routes {
            s.history[s.cursor] = self.audio[s.from];
            s.cursor += 1;
            if s.cursor == s.history.len() {
                s.cursor = 0;
            }
        }
        Ok(clean(mix, &mut self.faults))
    }

    /** Retain the automation settings and diagnostic count. Clear DSP history only. */
    pub fn reset(&mut self) {
        for p in &mut self.probes {
            p.dc = 0.;
            p.smooth = 0.;
        }
        for s in &mut self.routes {
            s.history.fill(0.);
            s.cursor = 0;
        }
        self.audio.fill(0.);
        self.raw.fill(0.);
    }
}
