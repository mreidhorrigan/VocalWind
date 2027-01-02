/*
    VocalTractLab 2.4's synthesizer (Synthesizer.cpp: addChunk, addSample), as synth.rs is 2.3's: a chunk's tube and
    glottis parameters interpolated each sample from the last chunk's; each sample the glottis's geometry laid into the
    tube's two glottal sections, the tube taken by the acoustics (its areas slowed near closure from the second sample on),
    the glottis advanced by the pressures about it, a step simulated, and the flow radiated -- the mouth's, the nostrils'
    and the skin's together -- filtered by the radiation characteristic (2.4's head and torso by default, or a piston in a
    sphere, or 2.3's difference), low-passed at 12 kHz (an eighth-order Chebyshev), and scaled into the signal.
    Stepped at a multiple of 48 kHz (set_oversampling; docs/VOCAL_TRACT.md, "What the high band holds"): the glottis, the
    tube and the acoustics take that many steps a sample, the tube and glottis interpolated at each, and the flow they
    radiate is brought back to 48 kHz through a linear-phase low-pass (a Kaiser-windowed sinc: flat to 20 kHz, 100 dB
    down from 24 kHz, where it would fold) before the radiation filter; the 12 kHz low-pass, 2.4's mask over its aliasing,
    is then left off. At 1, 2.4 as it is, sample for sample. */
use super::constants::*;
use musebots_registry::arithmetic::{PAIR, QUADRUPLE, TRIPLE};
use super::flesh::{self, Flesh};
use super::glottis::{Glottis2025, FREQUENCY, NUM_CONTROL_PARAMS, PRESSURE, REGISTER};
use super::masses::MIDDLE_OF_A_STEP;
use super::passive::parallel::{Crew, MAIN_COST, MAIN_COST_WITH_TUBE};
use super::passive::{PassiveModel, Trace, TraceStep};
use super::pipeline::Records;
use super::tds::{Radiation, TdsModel, TubeCoefficients};
use super::tract::{TractTube, VocalTract};
use super::tube::{Tube, FIRST_PHARYNX_SECTION, FIRST_TRACHEA_SECTION, LAST_TRACHEA_SECTION, LOWER_GLOTTIS_SECTION, MIN_AREA_CM2, NUM_PHARYNX_MOUTH_SECTIONS, UPPER_GLOTTIS_SECTION};
use crate::iir::IirFilter;
use crate::parting::breathing;
use crate::tally::{self, Bracket, Piece};

pub use super::gestural::NUM_CHUNK_SAMPLES;
const TDS_BUFFER_LENGTH: usize = 32768;
const TDS_BUFFER_MASK: i32 = 32767;
const FINE_BUFFER_LENGTH: usize = 4096;
const FINE_BUFFER_MASK: usize = FINE_BUFFER_LENGTH - 1;

/**
    The decimator's taps a step a sample, and the most steps a sample its buffer of the fine flow holds them for (53:
    2.5 MHz). Beyond what the physics asks (five), more are for a check alone: a note stepped at 960 kHz or 1.92 MHz
    beside itself as sung, to see whether anything in it is folded (research/VOCALWIND_BREATH.md, "Not folding"). */
const DECIMATOR_TAPS_A_STEP: usize = 77;
pub const MOST_OVERSAMPLING: usize = (FINE_BUFFER_LENGTH - 1) / DECIMATOR_TAPS_A_STEP;

/**
    The low-pass that brings n x 48 kHz back to 48 kHz: a sinc cut at 22 kHz, Kaiser-windowed (beta 10.06, 100 dB) over
    77 n + 1 taps -- its transition from 20 to 24 kHz -- its gain at DC 1. */
fn decimator(n: usize) -> Vec<f64> {
    let len = DECIMATOR_TAPS_A_STEP * n + 1;
    let fc = 22000.0 / (AUDIO_SAMPLING_RATE_HZ as f64 * n as f64);
    let beta = 10.06;
    let i0 = |x: f64| -> f64 {
        let (mut sum, mut term, mut k) = (1.0, 1.0, 1.0);
        while term > 1e-17 * sum {
            term *= (x / (2.0 * k)) * (x / (2.0 * k));
            sum += term;
            k += 1.0;
        }
        sum
    };
    let m = (len - 1) as f64 / 2.0;
    let mut h: Vec<f64> = (0..len)
        .map(|i| {
            let x = i as f64 - m;
            let sinc = if x == 0.0 { 2.0 * fc } else { (2.0 * PI * fc * x).sin() / (PI * x) };
            let r = x / m;
            sinc * i0(beta * (1.0 - r * r).max(0.0).sqrt()) / i0(beta)
        })
        .collect();
    let sum: f64 = h.iter().sum();
    h.iter_mut().for_each(|x| *x /= sum);
    h
}

/**
    A frame's glottal controls into `into`: 2.4's own frames carry its nine, our register beyond them none -- the folds
    in chest, as 2.4's are -- so that a 2.4 frame plays as 2.4 plays it. */
pub fn take_glottis(into: &mut [f64; NUM_CONTROL_PARAMS], frame: &[f64]) {
    let n = frame.len().min(NUM_CONTROL_PARAMS);
    debug_assert!(n >= REGISTER, "a glottal frame of {n} controls, fewer than 2.4's");
    into[..n].copy_from_slice(&frame[..n]);
    into[n..].fill(0.0);
}

/** Three chest efforts, then a pair of coefficients per intrinsic
muscle and for edge thickness. Calibration takes place in the solver, where pitch feedback
is available, so carry each expression as a weight and an offset. */
const EDGE: usize = TRIPLE + QUADRUPLE * PAIR;
const STIFFNESS: usize = EDGE + PAIR;
/// Four log stiffness ratios share the smooth effort interpolation.
pub const STIFFNESS_AT: usize = NUM_CONTROL_PARAMS + STIFFNESS;
pub(crate) const EFFORTS: usize = STIFFNESS + QUADRUPLE;
/// Start of lower width, upper width and adduction in a moving ventricular slit.
pub const INLET_AT: usize = NUM_CONTROL_PARAMS + EFFORTS;

fn efforts(frame: &[f64]) -> [f64; EFFORTS] {
    let mut values = [0.; EFFORTS];
    if let Some(extra) = frame.get(NUM_CONTROL_PARAMS..) {
        let n = extra.len().min(EFFORTS);
        values[..n].copy_from_slice(&extra[..n]);
    }
    values
}

/// What a step takes from the frames alone: its tube's coefficients, and its glottis's parameters interpolated.
#[derive(Clone, Debug, Default)]
pub struct StepRecord {
    pub tube: TubeCoefficients,
    pub glottis: [f64; NUM_CONTROL_PARAMS],
    pub efforts: [f64; EFFORTS],
}

impl StepRecord {
    /// The next step's taken over this one: its tube where it brings one, else this one's as it stands.
    fn keep(&mut self, next: &StepRecord) {
        if next.tube.stands > 0 {
            self.tube.clone_from(&next.tube);
        }
        self.tube.stands = next.tube.stands;
        self.glottis = next.glottis;
        self.efforts = next.efforts;
    }
}

/**
    A step's part that depends on the frames alone (addChunk's interpolation and setTube): between the last frame and
    the new one, the tube interpolated, its sections' positions laid, its areas slowed near closure from the second step
    on, its coefficients made (TdsModel::tube_coefficients, on a model of its own that holds the areas' last values and
    the sections' kept coefficients), and the glottis's parameters interpolated -- on the acoustics' thread, or ahead on
    another (src/v24/pipeline.rs). Its glottis's two sections are the acoustics' own.

    `smooth`: The frames joined smoothly (the passive core's, `Synthesizer::use_vocalfork`): the tube and the glottis's
    controls on the cubic spline through four frames (Tube::spline) -- the two before the last kept here -- a
    frame behind where straight lines play them (`lag_steps`), and 2.4's slowing of the areas near a closure
    left out: the spline reaches an area's least and leaves it with no speed, where a rate's limit, met again as
    the area catches its frames up, has a corner the air a wall displaces would sound. Off, 2.4's straight lines
    and its limit, for its own network.

    `most`, `every`: The steps from one tube to the next, a frame's first step always one of them, as each frame's passages
    ask (`standing`), and the most they may be: one, but where a step is a sample long (LAID_MOST;
    `Synthesizer::set_oversampling`). The glottis's controls are every step's own.

    `shapes_every`: One of its frames in so many has its shape laid (live.rs GeometryPool::every).

    `flesh`, `next`: The walls as they come to what the frames ask of them (v24::flesh), and the frame now stepped to as they
    have come to it, its glottis's controls with it (`frame`). Each of its pharynx's and its mouth's sections holds its
    whole's change by its cutting planes' own motion (v24::tube::planes_part, of a frame's tube and the tube of the frame
    before it), summed along the frames; the stepped tube's goes on the frames' own spline, so that between two steps its
    change is the planes' share of the whole's (research/VOCALWIND_DEEPER_MODELS.md, 7, *The planes move and the tissue
    stands*). Where the frames are joined smoothly alone: on straight lines, 2.4's own network's, whose limit slows the areas
    it is told, every change is taken for the walls', as 2.4 takes it, the walls are laid where they are asked to be, and the
    stepped tube's stays nothing. */
#[derive(Clone)]
pub struct Stepper {
    pub(crate) inlets: [Option<crate::technique::Inlet>; PAIR],
    pub tds: TdsModel,
    prev_tube: Tube,
    tube: Tube,
    prev_glottis: [f64; NUM_CONTROL_PARAMS],
    prev_efforts: [f64; EFFORTS],
    before_efforts: [[f64; EFFORTS]; PAIR],
    next_efforts: [f64; EFFORTS],
    started: bool,
    steps: u64,
    pub smooth: bool,
    pub shapes_every: u64,
    most: usize,
    every: usize,
    before: [Tube; 2],
    before_glottis: [[f64; NUM_CONTROL_PARAMS]; 2],
    frame_steps: usize,
    flesh: Flesh,
    next: Tube,
    next_glottis: [f64; NUM_CONTROL_PARAMS],
}

impl Stepper {
    pub fn new(tds: &TdsModel) -> Stepper {
        Stepper { inlets: [None; PAIR], prev_efforts: [0.; EFFORTS], before_efforts: [[0.; EFFORTS]; PAIR], next_efforts: [0.; EFFORTS], tds: tds.clone(), prev_tube: Tube::new(), tube: Tube::new(), prev_glottis: [0.0; NUM_CONTROL_PARAMS], started: false, steps: 0, smooth: false, shapes_every: 1, most: 1, every: 1, before: [Tube::new(), Tube::new()], before_glottis: [[0.0; NUM_CONTROL_PARAMS]; 2], frame_steps: 0, flesh: Flesh::at(&Tube::new(), &[0.0; NUM_CONTROL_PARAMS]), next: Tube::new(), next_glottis: [0.0; NUM_CONTROL_PARAMS] }
    }

    /// As made (its tube's state and the steps counted from nothing), stepped at `rate_hz`.
    pub fn reset(&mut self, rate_hz: f64) {
        self.tds.set_rate(rate_hz);
        self.started = false;
        self.steps = 0;
    }

    /// The first frame, where the next begins from; false (and nothing kept) after it.
    /*
        (the first frame has none before it: no plane of it has moved)

        (joined smoothly, the first frame stands for those before it) */
    pub fn start(&mut self, tube: &Tube, glottis: &[f64]) -> bool {
        if self.started {
            return false;
        }
        self.prev_tube = tube.clone();
        for inlet in self.inlets.iter().flatten() { inlet.at(glottis).lay(&mut self.prev_tube); }
        self.prev_tube.section.iter_mut().for_each(|s| s.anew_cm2 = 0.0);
        self.tds.forget_sent();
        take_glottis(&mut self.prev_glottis, glottis);
        self.prev_efforts = efforts(glottis);
        if self.smooth {
            self.before = [self.prev_tube.clone(), self.prev_tube.clone()];
            self.before_glottis = [self.prev_glottis; 2];
            self.before_efforts = [self.prev_efforts; PAIR];
            self.flesh = Flesh::at(&self.prev_tube, &self.prev_glottis);
        }
        self.started = true;
        true
    }

    /**
        The frame now stepped to: `tube` and `glottis`, `count` steps after the last, as they are asked -- or, joined smoothly,
        as the walls have come to what is asked of them (v24::flesh), their planes' own motion summed since the start. */
    fn frame(&mut self, tube: &Tube, glottis: &[f64], count: usize) {
        take_glottis(&mut self.next_glottis, glottis);
        self.next_efforts = efforts(glottis);
        let mut narrowed;
        let tube = if self.inlets.iter().any(Option::is_some) {
            narrowed = tube.clone();
            for inlet in self.inlets.iter().flatten() { inlet.at(glottis).lay(&mut narrowed); }
            &narrowed
        } else { tube };
        if self.smooth {
            (self.next, self.next_glottis) = self.flesh.on(tube, &self.next_glottis, count as f64 / self.tds.rate_hz, self.tds.options.flesh_per_s);
        } else {
            self.next = tube.clone();
        }
    }

    /**
        How far behind its frames it plays them, in steps: a frame where they are joined smoothly, none on straight
        lines (as the last frame taken was stepped; `frame` steps where none has been). */
    pub fn lag_steps(&self, frame: usize) -> usize {
        if !self.smooth {
            0
        } else if self.frame_steps > 0 {
            self.frame_steps
        } else {
            frame
        }
    }

    /// How long after they are asked the walls are where they are asked to be, of a steady motion (s; v24::flesh).
    pub fn follows_s(&self) -> f64 {
        if self.smooth { flesh::follows_s(self.tds.options.flesh_per_s) } else { 0.0 }
    }

    /// Step `index` of `count` between the last frame and `new_tube`, `new_glottis`, into `record`.
    /*
        (the planes' own motion summed along the frames on the same spline, `anew`: the sum at the second of
        the four frames, and each other's difference from it by its weight -- the first's the second's own
        back, the third's its own, the fourth's the third's and its own; each frame's the planes' part of
        its change from the frame before it, `planes_part`)

        (a tube is made as it is at the last of the steps it stands for, so that what it changes from the one before it
        is those steps' own; one that stands from an earlier step is not made again: `every`)

        (The positions laid as the glottis's sections are set each step: those of the trachea and glottis, which
        follow the glottis's lengths, are not read past here.) */
    pub fn step(&mut self, index: usize, count: usize, new_tube: &Tube, new_glottis: &[f64], record: &mut StepRecord) {
        let ratio = index as f64 / count as f64;
        let ratio1 = 1.0 - ratio;
        if index == 0 {
            self.frame(new_tube, new_glottis, count);
            self.every = self.standing(count);
        }
        let next = self.next_glottis;
        record.tube.stands = if index % self.every == 0 { self.every.min(count - index) } else { 0 };
        if self.smooth {
            self.frame_steps = count;
            let weights = crate::v24::tube::spline_weights(ratio);
            for k in 0..NUM_CONTROL_PARAMS {
                record.glottis[k] = crate::v24::tube::splined(&weights, [self.before_glottis[0][k], self.before_glottis[1][k], self.prev_glottis[k], next[k]]);
            }
            record.efforts = std::array::from_fn(|k| crate::v24::tube::splined(&weights,
                [self.before_efforts[0][k], self.before_efforts[1][k], self.prev_efforts[k], self.next_efforts[k]]));
            if record.tube.stands == 0 {
                return;
            }
            let ratio = (index + record.tube.stands - 1) as f64 / count as f64;
            let weights = crate::v24::tube::spline_weights(ratio);
            let frames = [&self.before[0], &self.before[1], &self.prev_tube, &self.next];
            self.tube.spline(frames, ratio);
            for s in FIRST_PHARYNX_SECTION..FIRST_PHARYNX_SECTION + NUM_PHARYNX_MOUTH_SECTIONS {
                self.tube.section[s].anew_cm2 = crate::v24::tube::splined(&weights, frames.map(|tube| tube.section[s].anew_cm2));
            }
        } else {
            self.tube.interpolate(&self.prev_tube, &self.next, ratio, self.tds.options.still_sections);
            for k in 0..NUM_CONTROL_PARAMS {
                record.glottis[k] = ratio1 * self.prev_glottis[k] + ratio * next[k];
            }
            record.efforts = std::array::from_fn(|k| ratio1 * self.prev_efforts[k] + ratio * self.next_efforts[k]);
        }
        self.tube.calc_positions();
        self.tds.set_tube(&self.tube, self.steps != 0 && !self.smooth);
        self.tds.tube_coefficients(&mut record.tube);
        self.steps += 1;
    }

    /**
        The steps a tube may stand for on the way to the frame now stepped to, `count` steps long: as many as change no section's
        passage, nor the air a contact cuts off beside it, by more than LAID_SHARE of the passage, and no more than
        `most`. On the frames' spline a passage is never less than the least of its four, and never changes faster than
        from one of them to the next. */
    fn standing(&self, count: usize) -> usize {
        if self.most == 1 {
            return 1;
        }
        let frames = [&self.before[0], &self.before[1], &self.prev_tube, &self.next];
        let fastest = (0..self.next.section.len()).fold(0.0f64, |fastest, s| {
            let areas = frames.map(|tube| tube.section[s].area_cm2.max(MIN_AREA_CM2));
            let beside = frames.map(|tube| tube.section[s].cut_off_cm2.max(0.0));
            let least = areas.iter().fold(f64::INFINITY, |least, &area| least.min(area));
            (1..frames.len()).fold(fastest, |fastest, f| fastest.max(((areas[f] - areas[f - 1]).abs() + (beside[f] - beside[f - 1]).abs()) / least))
        });
        ((LAID_SHARE * count as f64 / fastest) as usize).clamp(1, self.most)
    }

    /// The frame done: the next begins from it.
    pub fn finish(&mut self) {
        if self.smooth {
            self.before.swap(0, 1);
            std::mem::swap(&mut self.before[1], &mut self.prev_tube);
            self.before_glottis = [self.before_glottis[1], self.prev_glottis];
            self.before_efforts = [self.before_efforts[1], self.prev_efforts];
        }
        std::mem::swap(&mut self.prev_tube, &mut self.next);
        self.prev_glottis = self.next_glottis;
        self.prev_efforts = self.next_efforts;
    }
}

/**
    `passive`: VocalFork 3.0's acoustics (src/v24/passive.rs), where set: each step taken there in place of 2.4's network, the
    same glottis, tube, noise and radiation filter about it.

    `stepper`: The frames' part of each step, made here (add_tube) or taken from records made elsewhere (add_records).

    `oversampling`: Steps a sample (1: 2.4's 48 kHz).

    `decimator`: The low-pass the flow is brought back to 48 kHz through (none at 1), and the flow at the stepped rate.

    `out_index`: The output samples made, the radiation's buffers' index.

    `lowpass`: The 12 kHz low-pass VocalTractLab ends with (on, as 2.4 has it): off, the simulation's whole band is heard --
    above about 11 kHz, where Birkholz found its lumped elements "start to generate very noisy spectra".

    `crew`: VocalFork's step over several cores (PassiveModel::cores), made at a run's first step and let go at reset; and
    a call's steps' totals as it gives them back, some steps late. */
pub struct Synthesizer {
    pub glottis: Glottis2025,
    pub tds: TdsModel,
    pub passive: Option<Box<PassiveModel>>,
    pub(super) tds_trace: Option<Box<Trace>>,
    pub stepper: Stepper,
    record: Box<StepRecord>,
    output_flow: Vec<f64>,
    output_pressure: Vec<f64>,
    output_pressure_filter: IirFilter,
    oversampling: usize,
    decimator: Vec<f64>,
    fine_flow: Vec<f64>,
    fine_index: usize,
    out_index: i32,
    pub lowpass: bool,
    crew: Option<Crew>,
    totals: Vec<f64>,
}

/**
    The pitches a voice has (Hz): its glottis's pitch control's range, and where the passive core plays it (`passive`:
    Synthesizer::use_vocalfork) no ceiling: whatever pitch it is given. What a reader may ask of it
    (f0_targets::range). */
pub fn pitches(glottis: &Glottis2025, passive: bool) -> (f64, f64) {
    let pitch = &glottis.control[FREQUENCY];
    (pitch.min, if passive { f64::INFINITY } else { pitch.max })
}

impl Synthesizer {
    /*
        (its network's noise mended where its glottis is -- one word mends VocalTractLab's bugs, each program's
        `mended=1`: a constriction's noise is then its jet's own, tds::Options::jet_sources) */
    pub fn new(glottis: Glottis2025, mut tds: TdsModel) -> Synthesizer {
        tds.options.jet_sources |= glottis.mended;
        let mut output_pressure_filter = IirFilter::default();
        output_pressure_filter.create_chebyshev(SYNTHETIC_SPEECH_BANDWIDTH_HZ / AUDIO_SAMPLING_RATE_HZ as f64, false, 8);
        assert_eq!(glottis.control.len(), NUM_CONTROL_PARAMS);
        let stepper = Stepper::new(&tds);
        let mut s = Synthesizer {
            glottis,
            tds,
            passive: None,
            tds_trace: None,
            stepper,
            record: Box::default(),
            output_flow: vec![0.0; TDS_BUFFER_LENGTH],
            output_pressure: vec![0.0; TDS_BUFFER_LENGTH],
            output_pressure_filter,
            oversampling: 1,
            decimator: Vec::new(),
            fine_flow: vec![0.0; FINE_BUFFER_LENGTH],
            fine_index: 0,
            out_index: 0,
            lowpass: true,
            crew: None,
            totals: Vec::new(),
        };
        s.reset();
        s
    }

    pub fn reset(&mut self) {
        self.crew = None;
        self.glottis.reset_motion();
        self.tds.reset_motion();
        if let Some(p) = self.passive.as_mut() {
            p.noise.options = self.tds.options;
            p.reset_motion();
        }
        self.stepper.tds.options = self.tds.options;
        self.stepper.reset(self.tds.rate_hz);
        self.output_pressure_filter.reset_buffers(0.0);
        self.output_flow.iter_mut().for_each(|x| *x = 0.0);
        self.output_pressure.iter_mut().for_each(|x| *x = 0.0);
        self.fine_flow.iter_mut().for_each(|x| *x = 0.0);
        self.fine_index = 0;
        self.out_index = 0;
    }

    /**
        VocalFork 3.0 from here on (reset): its acoustics in place of 2.4's network, and its glottis's jitter the
        cycle-to-cycle variation it is (Glottis2025::jitter_band_limited), not white phase noise. Its glottis takes
        whatever lung pressure it is given (15 November 2026, lift the speaker files’ 16,000 dPa limit for
        VocalWind): 2.4's range, a slider's of its program, held every note asked louder at 16,000 dPa,
        where a singer's loud high notes are measured at twice that (public/shared/vocal/sung-pressure.js). 2.4's own
        glottis keeps it. And whatever pitch it is given: 2.4's range, 40 to 600 Hz, sang every note above D5 at 600 Hz,
        where trained women's ranges reach 1,320 Hz on the mean (Sulter, Schutte & Miller 1995, voices/
        measured-singing.json); above it the folds' length and thickness go on by 2.4's law (the length as the square root
        of f0 over the rest f0) past what it was made for (research/RESEARCH_BACKLOG.md, "The folds above 600 Hz").
        The reader asks of it no pitch it has not (`pitches`; f0_targets::range). */
    /*
        (The synthesizer's options the model's from here on -- its own as the model was built from them, with the
        switches the model took: reset gives the model's noise the synthesizer's options, and until 16 November 2026
        undid every noise=0 asked of vtl-sing, vtl-say and vtl-stream, their noise on whatever was asked.)

        (its frames joined smoothly: the air a wall displaces goes as the wall's speed -- Stepper::smooth)

        (its folds free to open as far as people's do to breathe, where 2.4's controls stop at three fifths of it: run into
        that stop, or let go from it, they changed speed threefold in a step, and the air over them was struck: a tick at the
        end of every phrase and the beginning of the next) */
    pub fn use_vocalfork(&mut self, model: PassiveModel) {
        self.tds.options = model.noise.options;
        self.passive = Some(Box::new(model));
        self.stepper.smooth = true;
        self.glottis.jitter_band_limited = true;
        self.glottis.control[PRESSURE].max = f64::INFINITY;
        self.glottis.control[FREQUENCY].max = pitches(&self.glottis, true).1;
        for (c, wide) in breathing(&self.glottis).into_iter().flatten() {
            let control = &mut self.glottis.control[c];
            control.max = control.max.max(wide);
        }
        self.reset();
    }

    /**
        `n` steps a sample from here on (reset): the acoustics and the glottis at n x 48 kHz, the flow brought back to
        48 kHz, the 12 kHz low-pass off where n > 1 or a step a sample long is the network's own (step=sample), else on,
        as 2.4 has it; and there the tract laid every few steps (LAID_MOST), one of its frames' shapes in so many
        (SHAPES_EVERY, or as asked). */
    pub fn set_oversampling(&mut self, n: usize) {
        let n = n.max(1);
        let rate = AUDIO_SAMPLING_RATE_HZ as f64 * n as f64;
        self.oversampling = n;
        self.tds.set_rate(rate);
        if let Some(p) = self.passive.as_mut() {
            p.set_rate(rate);
        }
        self.glottis.rate_hz = rate;
        self.decimator = if n == 1 { Vec::new() } else { decimator(n) };
        let sampled = self.passive.as_ref().is_some_and(|p| p.is_sampled());
        (self.stepper.most, self.stepper.shapes_every) = if sampled { (LAID_MOST, SHAPES_EVERY as u64) } else { (1, 1) };
        if let Some(every) = self.tds.options.shapes_every {
            self.stepper.shapes_every = every;
        }
        if let Some(most) = self.tds.options.laid_most.filter(|_| sampled) {
            self.stepper.most = most;
        }
        self.lowpass = n == 1 && !sampled;
        self.reset();
    }

    pub fn oversampling(&self) -> usize {
        self.oversampling
    }

    /// The cores VocalFork's step has gone over since the run began: its crew's parts (Crew::parts), 1 where it has none.
    pub fn cores(&self) -> usize {
        self.crew.as_ref().map_or(1, |c| c.parts().len())
    }

    /**
        Of its crew's workers' parts' stages since the run began, those the main thread stepped, its workers late
        (Crew::helped), and theirs all; none where it has no crew. */
    pub fn helped(&self) -> (u64, u64) {
        self.crew.as_ref().map_or((0, 0), |c| c.helped())
    }

    /**
        A section's pressure (dPa) in the acoustics it steps: VocalFork's where set (use_vocalfork), else 2.4's network
        -- which VocalFork's leave unstepped, at rest. Stepped over several cores, the sections of its main thread's part
        (the glottis's among them) are as it stepped them, the others' as they were when its crew was made. */
    pub fn section_pressure(&self, i: usize) -> f64 {
        match &self.passive {
            Some(p) => p.section_pressure(i),
            None => self.tds.section_pressure(i),
        }
    }

    /**
        How far behind what is asked of it the engine is, in its own steps: the frame its frames are played behind where they are
        joined smoothly (Stepper::lag_steps), and what its walls follow what is asked of them by (Stepper::follows_s). */
    pub fn behind_steps(&self) -> f64 {
        self.stepper.lag_steps(NUM_CHUNK_SAMPLES * self.oversampling) as f64 + self.stepper.follows_s() * AUDIO_SAMPLING_RATE_HZ as f64 * self.oversampling as f64
    }

    /// How far behind what is asked of it its sound is, in samples at 48 kHz: its own steps (`behind_steps`), and what the bringing back to that rate adds.
    pub fn latency_samples(&self) -> f64 {
        let brought_back = self.decimator.len().saturating_sub(1) as f64 / 2.0;
        (self.behind_steps() + brought_back) / self.oversampling as f64
    }

    /// A chunk from the tract's parameters: its geometry made and laid into a tube (Synthesizer::addChunk).
    /*
        (for the passive core, made after the frame its tract stands on, its planes' own motion told from its
        walls' -- the first frame's, which has none before it, is left out where the stepping starts:
        Stepper::start; 2.4's own network, which takes every change for the walls', has it laid alone) */
    pub fn add_tract(&mut self, tract: &mut VocalTract, tract_params: &[f64], new_glottis: &[f64], out: &mut [f64]) {
        if self.stepper.smooth {
            tract.calculate_after(&tract.surface_pose(), tract_params);
        } else {
            tract.calculate(tract_params);
        }
        self.add_geometry(&tract.tube(), new_glottis, out);
    }

    pub fn add_geometry(&mut self, geometry: &TractTube, new_glottis: &[f64], out: &mut [f64]) {
        let mut t = Tube::new();
        t.set_from_tract(geometry);
        self.add_tube(new_glottis, &t, out);
    }

    /// A chunk of `out.len()` samples toward the new tube and glottis; the first call only sets where it starts.
    /*
        (each piece counted on a sampled step, where built to count: src/tally.rs)

        (the step's record and the next's, a step ahead: Crew::wants) */
    pub fn add_tube(&mut self, new_glottis: &[f64], new_tube: &Tube, out: &mut [f64]) {
        self.stepper.tds.options = self.tds.options;
        if self.stepper.start(new_tube, new_glottis) {
            return;
        }
        let num = out.len();
        if num < 1 {
            return;
        }
        let over = self.oversampling;
        if self.crewed(MAIN_COST_WITH_TUBE) {
            let (crew, p) = (self.crew.as_mut().unwrap(), self.passive.as_mut().unwrap());
            crew.begin(num * over);
            let mut made = 0;
            for _ in 0..num * over {
                tally::at(crew.next());
                let counted = Bracket::begin();
                while crew.wants() {
                    self.stepper.step(made, num * over, new_tube, new_glottis, crew.record());
                    crew.post();
                    made += 1;
                }
                counted.end(Piece::Front, 0);
                let counted = Bracket::begin();
                Self::glottis_from(&mut self.glottis, p, crew.current());
                counted.end(Piece::GlottisFrom, 0);
                crew.step(p);
                let counted = Bracket::begin();
                Self::glottis_after(&mut self.glottis, p);
                counted.end(Piece::GlottisAfter, 0);
            }
            crew.finish(p, &mut self.totals);
            self.sound(out);
            self.stepper.finish();
            return;
        }
        for i in 0..num {
            let mut total = 0.0;
            for j in 0..over {
                let input = tally::input();
                self.stepper.step(i * over + j, num * over, new_tube, new_glottis, &mut self.record);
                input.end(Piece::Front, 0);
                total = match self.passive.as_mut() {
                    Some(p) => Self::step_passive(&mut self.glottis, p, &self.record),
                    None => Self::step(&mut self.glottis, &mut self.tds, &self.record, self.tds_trace.as_deref_mut()),
                };
                self.fine(total);
            }
            out[i] = self.radiate(self.decimate(total));
        }
        self.stepper.finish();
    }

    /**
        A chunk of `out.len()` samples from records made elsewhere, in order (each step's, its frames' part made by a
        Stepper as add_tube makes it: src/v24/pipeline.rs): the same samples, to the bit. */
    /*
        (each piece counted on a sampled step, where built to count: src/tally.rs)

        (the step's record and the next's, a step ahead: Crew::wants)

        (a tube that stands for more than its own step is kept: the records after it come without it) */
    pub fn add_records(&mut self, out: &mut [f64], records: &mut impl Records) {
        let over = self.oversampling;
        if !out.is_empty() && self.crewed(MAIN_COST) {
            let (crew, p) = (self.crew.as_mut().unwrap(), self.passive.as_mut().unwrap());
            crew.begin(out.len() * over);
            for _ in 0..out.len() * over {
                tally::at(crew.next());
                while crew.wants() {
                    let counted = Bracket::begin();
                    let next = records.next();
                    counted.end(Piece::Front, 0);
                    let counted = Bracket::begin();
                    crew.record().clone_from(next);
                    crew.post();
                    counted.end(Piece::Record, 0);
                }
                let counted = Bracket::begin();
                Self::glottis_from(&mut self.glottis, p, crew.current());
                counted.end(Piece::GlottisFrom, 0);
                crew.step(p);
                let counted = Bracket::begin();
                Self::glottis_after(&mut self.glottis, p);
                counted.end(Piece::GlottisAfter, 0);
            }
            crew.finish(p, &mut self.totals);
            self.sound(out);
            return;
        }
        for x in out.iter_mut() {
            let mut total = 0.0;
            for _ in 0..over {
                let input = tally::input();
                let mut record = records.next();
                if record.tube.stands != 1 {
                    self.record.keep(record);
                    record = &self.record;
                }
                input.end(Piece::Record, 0);
                total = match self.passive.as_mut() {
                    Some(p) => Self::step_passive(&mut self.glottis, p, record),
                    None => Self::step(&mut self.glottis, &mut self.tds, record, self.tds_trace.as_deref_mut()),
                };
                self.fine(total);
            }
            *x = self.radiate(self.decimate(total));
        }
    }

    /// One step of the glottis and the acoustics from its record: the flow they radiate (mouth, nostrils and skin).
    fn step(glottis: &mut Glottis2025, tds: &mut TdsModel, record: &StepRecord, trace: Option<&mut Trace>) -> f64 {
        for (k, p) in glottis.control.iter_mut().enumerate() {
            p.x = record.glottis[k];
        }
        glottis.calc_geometry();
        let (length, area) = glottis.tube_data();
        tds.set_glottis_sections(&length, &area);
        tds.set_folds_length(glottis.derived.length);
        tds.set_flow_source(0.0, -1);
        tds.set_pressure_source(glottis.control[PRESSURE].x, FIRST_TRACHEA_SECTION as i32);
        let pressure = [
            tds.section_pressure(LAST_TRACHEA_SECTION),
            tds.section_pressure(LOWER_GLOTTIS_SECTION),
            tds.section_pressure(UPPER_GLOTTIS_SECTION),
            tds.section_pressure(FIRST_PHARYNX_SECTION),
        ];
        glottis.inc_time(tds.time_step, &pressure);
        let out = tds.proceed_time_step_with(&record.tube).total;
        if let Some(log) = trace {
            log.write_step(&record.tube, TraceStep {
                areas: area,
                flow: tds.section_flow_out(UPPER_GLOTTIS_SECTION),
                out,
                jet: tds.breath_now(),
                contact: glottis.derived.contact_cm2,
                turbulence: 0.,
                pressures: [tds.section_pressure(LAST_TRACHEA_SECTION), tds.section_pressure(FIRST_PHARYNX_SECTION)],
            });
        }
        out
    }

    /**
        Whether VocalFork's step goes over several cores this call (its model's `cores`), its crew made where it has
        none -- from a model at rest (a run that began on one core keeps to it until reset), and neither with the thermal
        half of the boundary layer nor with the energy's account, nor while its steps are traced, nor with folds stepped
        as one body with the air, whose step the crew does not yet carry. `main_cost`: the main thread's own work a step beside
        its part of the network (parallel::MAIN_COST, MAIN_COST_WITH_TUBE). */
    fn crewed(&mut self, main_cost: f64) -> bool {
        let Some(p) = self.passive.as_ref() else {
            return false;
        };
        if self.crew.is_none() {
            if p.cores < 2 || p.is_sampled() || p.thermal_live() || p.account.is_some() || p.trace.is_on() || p.probe.is_some() || p.has_stepped() || self.glottis.masses.as_ref().is_some_and(|m| m.exact) {
                return false;
            }
            let cores = p.cores.min(std::thread::available_parallelism().map_or(1, |n| n.get()));
            if cores < 2 {
                return false;
            }
            self.crew = Some(Crew::new(p, cores, main_cost));
        }
        true
    }

    /**
        A call's samples from its steps' totals as the crew gave them back (`totals`): as add_tube and add_records make
        them a step at a time. */
    fn sound(&mut self, out: &mut [f64]) {
        let totals = std::mem::take(&mut self.totals);
        let over = self.oversampling;
        for (i, x) in out.iter_mut().enumerate() {
            for j in 0..over {
                self.fine(totals[i * over + j]);
            }
            *x = self.radiate(self.decimate(totals[i * over + over - 1]));
        }
        self.totals = totals;
    }

    /**
        One step of the glottis and VocalFork 3.0's acoustics, as `step` takes one of 2.4's. Folds stepped as one body
        with the air (Masses::exact) take theirs within the air's: the tract laid and the air's state given them
        (PassiveModel::begin_exchange), their places after it found and their glottis laid at the middle of their move
        (Glottis2025::step_exchange), then the air's step taken on it with the air they displaced (end_exchange). */
    // (each piece counted on a sampled step, where built to count: src/tally.rs)
    fn step_passive(glottis: &mut Glottis2025, passive: &mut PassiveModel, record: &StepRecord) -> f64 {
        if record.tube.stands > 0 {
            passive.inlet_springs(&record.efforts[STIFFNESS..]);
        }
        if glottis.masses.as_ref().is_some_and(|m| m.exact) {
            for (k, p) in glottis.control.iter_mut().enumerate() {
                p.x = record.glottis[k];
            }
            passive.set_pressure_source(glottis.control[PRESSURE].x, FIRST_TRACHEA_SECTION as i32);
            let effort = &record.efforts;
            glottis.control[PRESSURE].x += passive.chest_effort(glottis.control[PRESSURE].x, std::array::from_fn(|k| effort[k]));
            let muscles = glottis.masses.as_mut().unwrap();
            muscles.edge = [effort[EDGE], effort[EDGE + 1]];
            muscles.activation = effort[TRIPLE..EDGE].iter().any(|&x| x != 0.).then(|| {
                std::array::from_fn(|k| [effort[TRIPLE + PAIR * k], effort[TRIPLE + PAIR * k + 1]])
            });
            let air = passive.begin_exchange(&record.tube);
            let counted = Bracket::begin();
            let moved = glottis.step_against(passive.time_step, &air, passive.section_pressure(FIRST_PHARYNX_SECTION), Some(passive));
            counted.end(Piece::Folds, 0);
            let (length, area) = glottis.tube_data();
            passive.set_glottis_sections(&length, &area);
            passive.set_glottis_openings(&moved.geometry.openings, moved.geometry.least);
            passive.trace.note_openings(&moved.geometry);
            passive.trace.note_posture(glottis.masses.as_ref().unwrap(), &moved.geometry);
            let rear = glottis.masses.as_ref().unwrap().posterior_jet_cm;
            passive.set_folds_length(moved.geometry.jet_span(rear));
            passive.set_folds_contact(glottis.derived.contact_cm2);
            if let Some(a) = passive.account.as_mut() {
                a.initial_folds += moved.initial;
            }
            let books = [moved.energy, moved.lost, moved.muscles[0], moved.muscles[1], moved.given, moved.residual, moved.beyond, moved.escaped];
            return passive.end_exchange(&record.tube, moved.sunk, moved.edge, books).total;
        }
        let counted = Bracket::begin();
        Self::glottis_from(glottis, passive, record);
        counted.end(Piece::GlottisFrom, 0);
        let total = passive.proceed_time_step_with(&record.tube).total;
        let counted = Bracket::begin();
        Self::glottis_after(glottis, passive);
        counted.end(Piece::GlottisAfter, 0);
        total
    }

    /**
        The glottis's step before VocalFork's acoustics take theirs: its sections and the lungs' pressure set in them,
        the glottis advanced by the pressures about it (the laid glottis the pharynx's first section's, the only one of
        the four it uses; the folds' masses all four, the two within the glottis by its edge's own terms:
        PassiveModel::glottis_pressures). */
    // (Masses stepped centred take their step after the acoustics', glottis_after: laid at the step's middle.)
    fn glottis_from(glottis: &mut Glottis2025, passive: &mut PassiveModel, record: &StepRecord) {
        for (k, p) in glottis.control.iter_mut().enumerate() {
            p.x = record.glottis[k];
        }
        glottis.calc_geometry();
        let (length, area) = glottis.tube_data();
        passive.set_glottis_sections(&length, &area);
        passive.set_folds_length(glottis.derived.length);
        passive.set_folds_contact(glottis.derived.contact_cm2);
        passive.set_pressure_source(glottis.control[PRESSURE].x, FIRST_TRACHEA_SECTION as i32);
        if glottis.masses.as_ref().is_some_and(|m| m.centred) {
            return;
        }
        let pressure = if glottis.masses.is_some() || glottis.classical.is_some() {
            passive.glottis_pressures()
        } else {
            [
                passive.section_pressure(LAST_TRACHEA_SECTION),
                passive.section_pressure(LOWER_GLOTTIS_SECTION),
                passive.section_pressure(UPPER_GLOTTIS_SECTION),
                passive.section_pressure(FIRST_PHARYNX_SECTION),
            ]
        };
        glottis.inc_time(passive.time_step, &pressure);
    }

    /**
        Masses stepped centred, after the acoustics have taken their step on the glottis laid at its middle: the
        pressures about them at that middle (PassiveModel::glottis_pressures, the edge's equation as the step solved it),
        their mean with the last step's middle's the pressures at the instant between, from which the masses take
        theirs (Masses::step_centred). Nothing for the laid glottis, nor for masses stepped as 2.4 steps them
        (glottis_from). */
    fn glottis_after(glottis: &mut Glottis2025, passive: &PassiveModel) {
        let at = match glottis.masses.as_mut() {
            Some(m) if m.centred => {
                let middle = passive.glottis_pressures();
                let before = m.pressures_before.replace(middle).unwrap_or(middle);
                std::array::from_fn(|k| before[k] + MIDDLE_OF_A_STEP * (middle[k] - before[k]))
            }
            _ => return,
        };
        glottis.inc_time(passive.time_step, &at);
    }

    /// The flow at the stepped rate kept, where it is to be brought back to 48 kHz.
    fn fine(&mut self, total: f64) {
        if self.oversampling > 1 {
            self.fine_flow[self.fine_index & FINE_BUFFER_MASK] = total;
            self.fine_index += 1;
        }
    }

    /**
        The flow at 48 kHz: the last step's, or (stepped faster) the low-pass's output at it -- and so at every n-th: its
        taps symmetric. */
    fn decimate(&self, total: f64) -> f64 {
        if self.oversampling == 1 {
            return total;
        }
        let last = self.fine_index - 1;
        self.decimator.iter().enumerate().map(|(k, h)| h * self.fine_flow[last.wrapping_sub(k) & FINE_BUFFER_MASK]).sum()
    }

    /// A sample at 48 kHz from the flow radiated: through the radiation filter, and 2.4's low-pass where it is on.
    fn radiate(&mut self, total: f64) -> f64 {
        let pos = self.out_index;
        self.out_index = self.out_index.wrapping_add(1);
        let k = (pos & TDS_BUFFER_MASK) as usize;
        self.output_flow[k] = total;
        let fir = |taps: &[f64], flow: &[f64]| -> f64 {
            let mut sum = 0.0;
            for (index, tap) in taps.iter().enumerate() {
                sum += tap * flow[(pos.wrapping_sub(index as i32) & TDS_BUFFER_MASK) as usize];
            }
            AUDIO_SAMPLING_RATE_HZ as f64 * sum
        };
        self.output_pressure[k] = match self.tds.options.radiation {
            Radiation::PistonSphere => fir(&PISTON_SPHERE_RADIATION_FILTER, &self.output_flow),
            Radiation::HeadTorso => fir(&HEAD_TORSO_RADIATION_FILTER, &self.output_flow),
            Radiation::Simple => (self.output_flow[k] - self.output_flow[((k as i32 - 1) & TDS_BUFFER_MASK) as usize]) / (1.0 / AUDIO_SAMPLING_RATE_HZ as f64),
        };
        if self.lowpass {
            self.output_pressure_filter.output_sample(self.output_pressure[k]) * crate::constants::WRITTEN
        } else {
            self.output_pressure[k] * crate::constants::WRITTEN
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /**
        The planes' own motion is summed along the frames on the frames' own spline (research/
        VOCALWIND_DEEPER_MODELS.md, 7, *The planes move and the tissue stands*). Twelve frames whose pharynx and
        mouth change -- each section's passage some other share of its own from frame to frame, up to two fifths
        either way -- are stepped as the passive core steps them, each frame's tissue told to have stood on the
        planes before it (`Section::anew_cm2` the whole of its change: all of it the planes'), then to have made
        three quarters of the change there too (a quarter of it the planes', `planes_part`). At every step each
        section's sum is that share of its passage's change since the first frame, to rounding: between any two
        steps the planes' share of a section's change is the frames'. The same frames telling no plane's motion
        step to none, to the bit; and on straight lines, 2.4's own network's, none is told whatever the frames
        say.

        The share of each change the planes are told to have made, where not all of it. */
    #[test]
    fn the_planes_motion_is_summed_on_the_frames_spline() {
        const FRAMES: usize = 12;
        const STEPS: usize = crate::stream::FRAME;
        const MOST: f64 = 0.4;
        const ROUNDING_CM2: f64 = 1e-12;
        const SHARE: f64 = 0.25;
        let sections = FIRST_PHARYNX_SECTION..FIRST_PHARYNX_SECTION + NUM_PHARYNX_MOUTH_SECTIONS;
        let (first, glottis) = (Tube::new(), [0.0; NUM_CONTROL_PARAMS]);
        let mut rng = crate::rng::Mt19937::new(1);
        let mut frames = vec![first.clone()];
        for _ in 0..FRAMES {
            let mut tube = first.clone();
            for s in sections.clone() {
                let area = first.section[s].area_cm2 * (1.0 + MOST * (2.0 * rng.canonical() - 1.0));
                tube.section[s].anew_cm2 = area - frames.last().unwrap().section[s].area_cm2;
                tube.section[s].area_cm2 = area;
                tube.section[s].volume_cm3 = area * tube.section[s].length_cm;
            }
            frames.push(tube);
        }
        for (smooth, told) in [(true, 1.0), (true, SHARE), (true, 0.0), (false, 1.0)] {
            let mut stepper = Stepper::new(&TdsModel::new());
            stepper.smooth = smooth;
            let mut record = StepRecord::default();
            let (mut furthest, mut moved) = (0.0f64, 0.0f64);
            assert!(stepper.start(&frames[0], &glottis));
            for frame in &frames[1..] {
                let mut frame = frame.clone();
                frame.section.iter_mut().for_each(|s| s.anew_cm2 *= told);
                for i in 0..STEPS {
                    stepper.step(i, STEPS, &frame, &glottis, &mut record);
                    for s in sections.clone() {
                        let (summed, changed) = (record.tube.anew[s], record.tube.area[s] - first.section[s].area_cm2);
                        if smooth && told != 0.0 {
                            furthest = furthest.max((summed - told * changed).abs());
                            moved = moved.max(changed.abs());
                        } else {
                            assert_eq!(summed, 0.0, "smooth {smooth}, told {told}: section {s}'s planes summed to {summed} cm2");
                        }
                    }
                }
                stepper.finish();
            }
            if smooth && told != 0.0 {
                eprintln!("the planes told {told} of each change: the passages moved by up to {moved:.3} cm2, their planes' sums within {furthest:.2e} cm2 of that share of them");
                assert!(moved > MOST * MOST && furthest <= ROUNDING_CM2, "the planes' sums were to be {told} of the passages' changes: {furthest:e} cm2 apart, the passages moved by {moved}");
            }
        }
    }

    /**
        A silent voice's walls send out what the tissue swept, not what the planes did (research/
        VOCALWIND_DEEPER_MODELS.md, 7, *The planes move and the tissue stands*). JD2 with no breath goes through
        every seventh of its stored postures, from each to the next in 24 frames, each frame made after the one
        before it (`VocalTract::calculate_after`) and stepped by VocalWind: as made, and with every frame's
        account of its planes struck out -- the walls given the whole of each change, as they were until 6
        December 2026. With no breath the air the walls displace is the only sound there is. All that of walls laid
        where the frames have them (`flesh=laid`): moved by their weight, as every voice's are, they leave out most of what
        the planes' leaps would make of themselves (8.7e-4 with the planes told, 9.6e-4 with the walls given the whole).

        Every which of the stored postures the way goes through; the frames from one to the next; the frames
        the last is held; and the least of a silent voice's sound that the planes' motion, given the walls, made. */
    /*
        -> the sound's root mean square and its peak

        (6 December 2026: 2.173e-3 against 2.983e-3, the peaks 1.980e-2 and 1.935e-2 -- the planes' motion, given the
        walls, had made over a quarter of a silent voice's sound; held here to a tenth) */
    #[test]
    fn a_silent_voices_walls_send_out_what_the_tissue_swept() {
        use crate::blend::{synthesis_home, voices_file, Voices};
        use crate::v24::speaker::Speaker;
        const PLANES_SHARE_OF_A_SILENT_SOUND: f64 = 0.1;
        const EVERY: usize = 7;
        const FRAMES: usize = 24;
        const HELD: usize = 8;
        const SAMPLES: usize = crate::stream::FRAME;
        let file = Voices::read(&voices_file()).unwrap().file(&synthesis_home(), "JD2").unwrap();
        if !std::path::Path::new(&file).exists() {
            eprintln!("skipped: {file} is not there");
            return;
        }
        let speaker = Speaker::read(&file).unwrap();
        let mut glottis: Vec<f64> = speaker.glottis.control.iter().map(|p| p.neutral).collect();
        glottis[PRESSURE] = 0.0;
        let mut tract = speaker.tract.clone();
        let stations: Vec<Vec<f64>> = tract.shapes.iter().step_by(EVERY).map(|(_, p)| p.to_vec()).collect();
        let mut frames = vec![stations[0].clone()];
        for pair in stations.windows(2) {
            for k in 1..=FRAMES {
                frames.push(pair[0].iter().zip(&pair[1]).map(|(a, b)| a + (b - a) * k as f64 / FRAMES as f64).collect());
            }
        }
        for _ in 0..HELD {
            frames.push(frames.last().unwrap().clone());
        }
        let tube_of = |tract: &VocalTract| {
            let mut tube = Tube::new();
            tube.set_from_tract(&tract.tube());
            tube
        };
        tract.calculate(&frames[0]);
        let mut tubes = vec![tube_of(&tract)];
        for pair in frames.windows(2) {
            tract.calculate_after(&pair[0], &pair[1]);
            tubes.push(tube_of(&tract));
        }
        let sound = |told: bool| -> (f64, f64) {
            let mut synth = Synthesizer::new(speaker.glottis.clone(), TdsModel::new());
            let (model, needed) = crate::v24::setup::vocalwind(&speaker.tract, &speaker.glottis, synth.tds.options, &["flesh=laid".to_string()]);
            synth.use_vocalfork(model);
            synth.set_oversampling(needed);
            let mut out = [0.0; SAMPLES];
            let (mut sum, mut peak) = (0.0, 0.0f64);
            for (i, tube) in tubes.iter().enumerate() {
                let mut tube = tube.clone();
                if !told {
                    tube.section.iter_mut().for_each(|s| s.anew_cm2 = 0.0);
                }
                synth.add_tube(&glottis, &tube, &mut out);
                if i > 0 {
                    assert!(out.iter().all(|x| x.is_finite()));
                    sum += out.iter().map(|x| x * x).sum::<f64>();
                    peak = out.iter().fold(peak, |m, x| m.max(x.abs()));
                }
            }
            ((sum / ((tubes.len() - 1) * SAMPLES) as f64).sqrt(), peak)
        };
        let (told, untold) = (sound(true), sound(false));
        println!("{} postures, {} frames: the walls' sound's root mean square {:.3e} and peak {:.3e} with the planes told; {:.3e} and {:.3e} with the walls given the whole", stations.len(), tubes.len() - 1, told.0, told.1, untold.0, untold.1);
        assert!(told.0 > 0.0 && told.0 < (1.0 - PLANES_SHARE_OF_A_SILENT_SOUND) * untold.0, "the walls' sound {:.3e} with the planes told, {:.3e} with the walls given the whole", told.0, untold.0);
    }
    /**
        A constriction's noise is its jet's own (tds::Options::jet_sources; docs/VOCAL_TRACT.md, "Found in
        reading"). JD2's tongue slides from its palatal fricative's place to its uvular fricative's, its glottis held
        open on a speaker's breath and making no noise of its own: the constriction's obstacle passes from section
        to section while its noise sounds. As 2.4 is, each section's source is its own, stopped at once as the
        obstacle leaves it: where the sections sounding change, the sources' sum bends -- its second difference, which
        a low-passed noise keeps small and a stop does not -- by more than it bends at any other step. With the noise
        its jet's own the sum bends there as it bends anywhere: no more than elsewhere.

        The glottis's two sections' length (cm) and area (cm2), held open as a fricative's, and the lungs'
        pressure (dPa); the steps the first shape is held -- the noise judged from half of them on, its flow
        then risen --, the slide's frames, each frame's steps, and the steps the last shape is held. */
    /*
        -> the sources' sum's greatest second difference (dPa) where the sections sounding changed -- at that
        step or the next, which the change bends too -- and at any other step, the changes counted, and the
        sum's root mean square */
    #[test]
    fn a_constrictions_noise_does_not_stop_as_its_place_steps_a_section() {
        use crate::blend::{synthesis_home, voices_file, Voices};
        use crate::v24::speaker::Speaker;
        use crate::v24::tube::NUM_SECTIONS;
        const GLOTTIS_CM: f64 = 0.3;
        const GLOTTIS_CM2: f64 = 0.3;
        const LUNGS_DPA: f64 = 8000.0;
        const HELD_FIRST: usize = 4800;
        const FRAMES: usize = 60;
        const STEPS: usize = crate::stream::FRAME;
        const HELD_LAST: usize = 2400;
        let file = Voices::read(&voices_file()).unwrap().file(&synthesis_home(), "JD2").unwrap();
        if !std::path::Path::new(&file).exists() {
            eprintln!("skipped: {file} is not there");
            return;
        }
        let speaker = Speaker::read(&file).unwrap();
        let mut tract = speaker.tract.clone();
        let (from, to) = (tract.shape("tb-palatal-fricative(i)").unwrap(), tract.shape("tb-uvular-fricative(a)").unwrap());
        let tubes: Vec<Tube> = (0..=FRAMES)
            .map(|k| {
                let posture: Vec<f64> = from.iter().zip(&to).map(|(a, b)| a + (b - a) * k as f64 / FRAMES as f64).collect();
                tract.calculate(&posture);
                let mut tube = Tube::new();
                tube.set_from_tract(&tract.tube());
                tube
            })
            .collect();
        let moved = |jets: bool| -> (f64, f64, usize, f64) {
            let mut tds = TdsModel::new();
            tds.options.jet_sources = jets;
            tds.options.aspiration_gain = 0.0;
            let mut tube = Tube::new();
            let (mut at_changes, mut elsewhere, mut changes, mut squares, mut judged) = (0.0f64, 0.0f64, 0, 0.0, 0);
            let (mut sums_before, mut sounding_before, mut changed_before) = ([0.0; 2], Vec::new(), false);
            for n in 0..HELD_FIRST + FRAMES * STEPS + HELD_LAST {
                let slid = n.saturating_sub(HELD_FIRST).min(FRAMES * STEPS);
                let frame = (slid / STEPS).min(FRAMES - 1);
                tube.interpolate(&tubes[frame], &tubes[frame + 1], (slid - frame * STEPS) as f64 / STEPS as f64, false);
                tube.set_glottis_sections(&[GLOTTIS_CM; 2], &[GLOTTIS_CM2; 2]);
                tube.calc_positions();
                tds.set_tube(&tube, n != 0);
                tds.set_flow_source(0.0, -1);
                tds.set_pressure_source(LUNGS_DPA, FIRST_TRACHEA_SECTION as i32);
                let radiated = tds.proceed_time_step();
                assert!(radiated.total.is_finite(), "step {n}");
                let sources: Vec<f64> = (0..=NUM_SECTIONS).map(|i| tds.noise_source(i).1).collect();
                let sounding: Vec<usize> = (0..=NUM_SECTIONS).filter(|&i| sources[i] != 0.0).collect();
                let sum: f64 = sources.iter().sum();
                let changed = sounding != sounding_before;
                if n > HELD_FIRST / 2 {
                    let by = (sum - sums_before[1] - (sums_before[1] - sums_before[0])).abs();
                    if changed || changed_before {
                        at_changes = at_changes.max(by);
                    } else {
                        elsewhere = elsewhere.max(by);
                    }
                    changes += changed as usize;
                    squares += sum * sum;
                    judged += 1;
                }
                (sums_before, sounding_before, changed_before) = ([sums_before[1], sum], sounding, changed);
            }
            (at_changes, elsewhere, changes, (squares / judged as f64).sqrt())
        };
        let (own, jets) = (moved(false), moved(true));
        println!("as 2.4 is: the sections sounding change at {} steps, the sources' sum bending {:.3} dPa there at the most and {:.3} at any other step, its root mean square {:.3}; the noise its jet's own: at {} steps, {:.3} and {:.3}, {:.3}", own.2, own.0, own.1, own.3, jets.2, jets.0, jets.1, jets.3);
        assert!(own.2 > 0 && jets.2 > 0, "no section's sounding changed: as 2.4 is at {} steps, the jet's own at {}", own.2, jets.2);
        assert!(own.0 > own.1, "as 2.4 is, the sources' sum bends {:.3} dPa where the sections sounding change and {:.3} elsewhere: this slide shows no source stopped", own.0, own.1);
        assert!(jets.0 <= jets.1, "the noise its jet's own: the sources' sum bends {:.3} dPa where the sections sounding change, {:.3} at the most elsewhere", jets.0, jets.1);
    }

}
