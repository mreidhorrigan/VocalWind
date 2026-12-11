/*
    The vowel on Liljencrants and Fant's pulse (VowelLf.cpp, with the TimeFunction.cpp it reads its courses from, in the
    backend at the commit scripts/build-vocaltractlab.mjs pins, and the same in VocalTractLab3D's): a tube held still,
    its glottis closed, played by a flow source at the pharynx's first section that is one pulse a period, each pulse's
    pitch and amplitude read off two courses of time as it begins -- the pitch from 0.83 of the one asked up to 1.01 of
    it and down to 0.99, the amplitude rising from nothing in 40 ms and falling to nothing over the last 200. It is the
    plain source a tube is heard through, the folds and the breath's noise left out (research/VOCALTRACTLAB_PORT_LEDGER.md,
    row 3; research/VOCALWIND_DEEPER_MODELS.md, 3.4 and 5). The backend's pulse multiplies each sample of its flow by
    one and a noise 50 dB down drawn from the machine's own randomness; 2.4's pulse, the one ported (lf_pulse.rs), has
    none, and the vowel here plays it. The C++ reads the sampling rate from its constants (44,100 Hz in the backend);
    here it is the vowel's own, so that it plays 2.3's tube at its rate and 2.4's at 48 kHz. Each expression in the
    C++'s order. Its numbers: acoustics/tract.json `vowelLf`. */
use super::lf_pulse::LfPulse;

include!(concat!(env!("OUT_DIR"), "/tract-v24-vowel-lf.rs"));

/// A time and its value (TimeFunction::Node).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Node {
    pub time: f64,
    pub value: f64,
}

/// A course of time drawn straight between its nodes and held beyond its ends (TimeFunction).
#[derive(Clone, Debug, Default)]
pub struct TimeFunction {
    nodes: Vec<Node>,
}

impl TimeFunction {
    /// The nodes given, kept only if their times never go back (setNodes): otherwise none is kept.
    pub fn set_nodes(&mut self, nodes: &[Node]) -> bool {
        self.nodes = nodes.to_vec();
        let ok = self.nodes.windows(2).all(|w| w[1].time >= w[0].time);
        if !ok {
            self.nodes.clear();
            eprintln!("ERROR: Invalid node list for time function!");
        }
        ok
    }

    pub fn nodes(&self) -> &[Node] {
        &self.nodes
    }

    /**
        The value at `t` (getValue): the nearest end's outside the nodes, otherwise drawn straight between the two that
        hold it, found by halving. */
    pub fn value(&self, t: f64) -> f64 {
        let n = self.nodes.len();
        if n == 0 {
            return 0.0;
        }
        if n < 2 {
            return self.nodes[0].value;
        }
        if t < self.nodes[0].time {
            return self.nodes[0].value;
        }
        if t >= self.nodes[n - 1].time {
            return self.nodes[n - 1].value;
        }
        let mut left = 0;
        let mut right = n - 1;
        while right - left > 1 {
            let center = left + (right - left) / 2;
            if self.nodes[center].time < t {
                left = center;
            } else {
                right = center;
            }
        }
        let mut deno = self.nodes[right].time - self.nodes[left].time;
        if deno < TIME_FUNCTION_LEAST_SPAN_S {
            deno = TIME_FUNCTION_LEAST_SPAN_S;
        }
        let a = (t - self.nodes[left].time) / deno;
        self.nodes[left].value + a * (self.nodes[right].value - self.nodes[left].value)
    }
}

/**
    A tube the vowel can close the glottis of, and the section its flow enters: 2.3's (`setGlottisArea`) and 2.4's
    (`resetGlottisSections`, the same call renamed), each closing it to two sections 0.3 cm long of no area. */
pub trait VowelTube: Clone {
    const FIRST_PHARYNX_SECTION: i32;
    fn close_glottis(&mut self);
}

impl VowelTube for crate::tube::Tube {
    const FIRST_PHARYNX_SECTION: i32 = crate::tube::FIRST_PHARYNX_SECTION as i32;
    fn close_glottis(&mut self) {
        self.set_glottis_area(0.0);
    }
}

impl VowelTube for super::tube::Tube {
    const FIRST_PHARYNX_SECTION: i32 = super::tube::FIRST_PHARYNX_SECTION as i32;
    fn close_glottis(&mut self) {
        self.reset_glottis_sections(0.0);
    }
}

/**
    The vowel (VowelLf, a TubeSequence): its tube, its pulse and its two courses, where it is and where its pulse began.

    `lf_pulse`: The pulse as last made: its pitch and amplitude those of its period's start. */
#[derive(Clone, Debug)]
pub struct VowelLf<T: VowelTube> {
    tube: T,
    pub lf_pulse: LfPulse,
    rate_hz: i32,
    duration_samples: i32,
    amp_time_function: TimeFunction,
    f0_time_function: TimeFunction,
    pulse_form: Vec<f64>,
    pulse_start_pos: i32,
    pos: i32,
}

impl<T: VowelTube> VowelLf<T> {
    /// The vowel as the C++'s constructor makes it, on the tube given: the pulse's own settings, 0.6 s long.
    pub fn new(tube: T, rate_hz: i32) -> Self {
        let lf_pulse = LfPulse::default();
        let duration = (VOWEL_LF_DURATION_S * rate_hz as f64) as i32;
        Self::with(tube, &lf_pulse, duration, rate_hz)
    }

    /// The vowel on the tube, the pulse and the duration given (in samples at `rate_hz`).
    pub fn with(tube: T, lf_pulse: &LfPulse, duration_samples: i32, rate_hz: i32) -> Self {
        let mut v = VowelLf {
            tube: tube.clone(),
            lf_pulse: *lf_pulse,
            rate_hz,
            duration_samples,
            amp_time_function: TimeFunction::default(),
            f0_time_function: TimeFunction::default(),
            pulse_form: Vec::new(),
            pulse_start_pos: 0,
            pos: 0,
        };
        v.setup(&tube, lf_pulse, duration_samples);
        v
    }

    /**
        The tube taken and its glottis closed, the pulse taken, the duration (at least 0.4 s), the two courses laid
        from the pitch and the amplitude asked, and the vowel begun again (setup). */
    pub fn setup(&mut self, tube: &T, lf_pulse: &LfPulse, duration_samples: i32) {
        self.tube = tube.clone();
        self.tube.close_glottis();
        self.lf_pulse = *lf_pulse;
        self.duration_samples = duration_samples;
        if (self.duration_samples as f64) < VOWEL_LF_LEAST_DURATION_S * self.rate_hz as f64 {
            self.duration_samples = (VOWEL_LF_LEAST_DURATION_S * self.rate_hz as f64) as i32;
        }
        let duration_s = self.duration_samples as f64 / self.rate_hz as f64;
        let amplitude = [
            Node { time: 0.0, value: 0.0 },
            Node { time: VOWEL_LF_RISE_S, value: lf_pulse.amp },
            Node { time: duration_s - VOWEL_LF_FALL_S, value: lf_pulse.amp },
            Node { time: duration_s, value: 0.0 },
        ];
        self.amp_time_function.set_nodes(&amplitude);
        let f0 = [
            Node { time: 0.0, value: VOWEL_LF_PITCH_START * lf_pulse.f0 },
            Node { time: VOWEL_LF_PITCH_PEAK_AT * duration_s, value: VOWEL_LF_PITCH_PEAK * lf_pulse.f0 },
            Node { time: duration_s, value: VOWEL_LF_PITCH_END * lf_pulse.f0 },
        ];
        self.f0_time_function.set_nodes(&f0);
        self.reset_sequence();
    }

    /// The tube, its glottis closed (getTube).
    pub fn tube(&self) -> &T {
        &self.tube
    }

    /// The flow source (getFlowSource): this sample of the pulse, at the pharynx's first section.
    pub fn flow_source(&self) -> (f64, i32) {
        (self.pulse_value(self.pos - self.pulse_start_pos), T::FIRST_PHARYNX_SECTION)
    }

    /// The pressure source (getPressureSource): none.
    pub fn pressure_source(&self) -> (f64, i32) {
        (0.0, -1)
    }

    /// Back to the start, its first pulse made (resetSequence).
    pub fn reset_sequence(&mut self) {
        self.pos = 0;
        let t_s = 0.0;
        self.next_pulse(t_s);
        self.pulse_start_pos = 0;
    }

    /**
        A sample on, and a new pulse where the last has ended (incPos; the pressures about the glottis it is given are
        not read). */
    pub fn inc_pos(&mut self, _pressure_dpa: &[f64; 4]) {
        self.pos += 1;
        if self.pos >= self.pulse_start_pos + self.pulse_form.len() as i32 {
            self.pulse_start_pos = self.pos;
            let t_s = self.pos as f64 / self.rate_hz as f64;
            self.next_pulse(t_s);
        }
    }

    pub fn duration_pt(&self) -> i32 {
        self.duration_samples
    }

    pub fn pos_pt(&self) -> i32 {
        self.pos
    }

    /**
        The pulse whose period begins at `t_s`: its pitch and amplitude read off the courses, its length the samples of
        that pitch's period, cut down to a whole number. */
    fn next_pulse(&mut self, t_s: f64) {
        self.lf_pulse.f0 = self.f0_time_function.value(t_s);
        self.lf_pulse.amp = self.amp_time_function.value(t_s);
        let num_samples = (self.rate_hz as f64 / self.lf_pulse.f0) as i32;
        self.pulse_form = self.lf_pulse.pulse(num_samples as usize, false);
    }

    /// A sample of the pulse (Signal::getValue): its index taken round the pulse's length, nothing from an empty one.
    fn pulse_value(&self, index: i32) -> f64 {
        let n = self.pulse_form.len() as i32;
        if n > 0 {
            self.pulse_form[index.rem_euclid(n) as usize]
        } else {
            0.0
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_time_function_is_drawn_straight_and_held_beyond_its_ends() {
        let mut f = TimeFunction::default();
        assert!(f.set_nodes(&[Node { time: -1.0, value: -1.0 }, Node { time: 1.0, value: 1.0 }, Node { time: 2.0, value: -2.0 }]));
        assert_eq!(f.value(-5.0), -1.0);
        assert_eq!(f.value(0.0), 0.0);
        assert_eq!(f.value(1.5), -0.5);
        assert_eq!(f.value(9.0), -2.0);
        assert!(!f.set_nodes(&[Node { time: 1.0, value: 0.0 }, Node { time: 0.0, value: 0.0 }]));
        assert_eq!(f.value(0.5), 0.0);
    }
}
