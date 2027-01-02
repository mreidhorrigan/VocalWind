/*
    The voice played live (11 November 2026, make the tract playable on the Studio page for testing):
    its controls -- a vowel, or two blended, any of the speaker's shapes or one made from its vowel space (vowel_space.rs);
    a pitch, any real MIDI number; a lung pressure; a
    glottal shape; the articulators' time constant; vibrato; sounding or not -- and each of the tract's 19 parameters and
    the glottis's own (offer continuous glottal controls alongside the
    presets): a shape sets them all, a parameter set holds until another shape
    is chosen. All approached frame by frame as VocalTractLab approaches a score's targets (`Approach`, a fifth-order
    critically damped system; 15 November 2026, implement the engine’s own smoothing of live controls before
    handoff): the tract and the glottis's shape
    at the articulators' time constant, the pressure at its rise and fall's, F0 at the larynx's measured one
    (`F0_TIME_CONSTANT_S`), the vibrato on it as set; each frame's geometry made `lookahead` frames ahead on worker threads
    (live.rs), its samples made as they are asked for. A control changed is heard from the next frame not yet asked for:
    `lookahead` frames (2.5 ms each) later. It
    begins at the speaker's neutral tract, its glottis's neutral values (its F0 and pressure among them) and VocalTractLab's
    own time constant (gestural.rs DEFAULT_TIME_CONSTANT_S), silent: nothing is written in here.
    VocalTractLab 2.4 and VocalWind share one pipeline at 48 kHz and 120 samples a frame.
    Each frame's geometry and the accompanying records are made on a
    thread of its own (src/v24/pipeline.rs), its acoustics on the thread that asks for its samples. It reads itself as it
    plays (`Reading`; 12 November 2026, report the actual percentage of real time and the core count, choose an
    artifact-free default from that measurement and let the user override it): over
    each second of its sound, how fast its samples were made by the clock on the wall as they were asked for, and each of
    its threads' share of a core. 2.4's steps a sample are its player's to choose, held; or its own (`new24_adapting`),
    from that reading, nothing measured apart: the most whose making would take no more than 70% of real time -- its cost a
    step the same at every count (research/VOCAL_TRACT_REALTIME_PLAN.md, 4) -- more at the next silence, fewer where it
    takes more than 90%, at the next silence, or at once where it has fallen behind and its sound is breaking up (to change
    them starts the tube again from rest). 2.4's 12 kHz low-pass is on at 1 alone, as 2.4 has it.
    Or VocalWind (15 November 2026, offer VocalWind on the web page): 2.4's speaker, its frames and
    geometry as 2.4's, its acoustics VocalFork 3.0's (src/v24/passive.rs: its loss law, its trachea and its cores as its
    switches ask, its steps a sample its physics'), held. A 2.4 voice, or VocalWind, also sings phrases (`sing`): each
    one's phones laid out by VocalTractLab 2.4's own rules into a gestural score (src/v24/segments.rs, as a reading's are),
    its F0 the line it is given, from its time on the voice's clock -- the seconds of sound it has given -- each frame of
    it taking the tract and glottis from the score in place of the controls, which go on from where it leaves them. */
use crate::counters::{self, Thread};
use crate::gestural::{Gesture, DEFAULT_TIME_CONSTANT_S, F0, LUNG_PRESSURE};
use crate::v24::glottis::{FREQUENCY, PRESSURE};
use crate::parting::Returns;
use crate::segments::Segment;
use crate::v24;
use crate::v24::tract::{NUM_MUSCLED, NUM_PARAMS};
use std::collections::VecDeque;
use std::sync::Arc;
use std::time::Instant;

/// Batch length of the pressure and oversampling tests.
#[cfg(test)]
pub const FRAME: usize = 110;

/**
    What the player sets.

    `vowel`: A shape of the speaker's (a vowel, or any consonant's), and a second blended into it by `blend` (0 the first).

    `tract`: A tract parameter set by itself, holding over the shapes' (None: the shapes' value).

    `pitch`: MIDI number, any real value.

    `glottis`: A glottal shape of the speaker's (modal, breathy, pressed, ...).

    `glottis_values`: A glottis parameter set by itself, holding over its shape's (F0 and pressure are `pitch` and `pressure_dpa`).

    `statics`: The glottis's static parameters -- the speaker's larynx: its folds' rest thickness, length and f0, its chink's
    length, its jitter -- each set by itself (None: the speaker's own). A person's over a conversation; the model's to
    change (13 November 2026, separate the physiological traits a speaker would usually keep throughout a
    conversation).

    `tau_s`: The articulators' and the glottis's time constant (s), and the pressure's rise and fall (s). */
#[derive(Clone, Debug)]
pub struct Controls {
    pub vowel: String,
    pub vowel2: String,
    pub blend: f64,
    pub tract: [Option<f64>; NUM_PARAMS],
    pub pitch: f64,
    pub pressure_dpa: f64,
    pub pitch_ratio: f64,
    pub pressure_ratio: f64,
    pub glottis: String,
    pub glottis_values: Vec<Option<f64>>,
    pub statics: Vec<Option<f64>>,
    pub tau_s: f64,
    pub ramp_s: f64,
    pub vibrato_hz: f64,
    pub vibrato_cents: f64,
    pub sounding: bool,
}

/**
    How far a phrase's folds stand open beyond their law, on lines of its own (19 November 2026, allow one singer
    to move continuously from full closure to a glottal gap and between clear and breathy
    phonation): what is added to the gap at the vocal processes (cm, on both edges; 2.4's own
    shapes stand 0.01 pressed, 0.04 modal and 0.07 breathy) and to the chink behind them (cm2), each a line as the lung
    pressure's (s from the phrase's `at`, straight between its points, held beyond them; none: nothing added), as far
    as the glottis is in its modal shape, so that a consonant's glottis keeps its own. Less than nothing presses the
    folds further together.
    `register`: the register along the phrase (v24::glottis::REGISTER: a share from chest, 0, to falsetto and head
    voice, 1), a line as the others, over the whole phrase (a voiceless glottis sings in none); none: 2.4's speakers'
    own, chest. */
#[derive(Clone, Debug, Default)]
pub struct Folds {
    pub gap_cm: Vec<(f64, f64)>,
    pub chink_cm2: Vec<(f64, f64)>,
    pub register: Vec<(f64, f64)>,
}

/**
    What is heard now: the pharynx's and mouth's sections (their areas, cm^2, and lengths, cm, glottis to lips), F0 and
    lung pressure. */
#[derive(Clone, Debug)]
pub struct Heard {
    pub areas: Vec<f64>,
    pub lengths: Vec<f64>,
    pub f0: f64,
    pub pressure: f64,
}

/**
    What it read of itself over a second of its sound (above).

    `pace`: Its sound's seconds made a second of the wall's clock spent making them, as they were asked for: above 1 it keeps
    up. The Mac's load is in it, and the waits on its other threads.

    `steps`: Its steps a sample then.

    `threads`: Each of its threads: the one its samples are made on first ("acoustics"), then the others by their names. */
#[derive(Clone, Debug)]
pub struct Reading {
    pub pace: f64,
    pub steps: usize,
    pub threads: Vec<Share>,
}

/**
    A thread's part of a reading.

    `core`: Its time on a core over the wall's.

    `performance`: The share of its instructions retired on the performance cores. */
#[derive(Clone, Debug)]
pub struct Share {
    pub name: String,
    pub core: f64,
    pub performance: f64,
}

/**
    A second of sound being read: its seconds made, the wall's seconds spent making them, when it began, and its threads'
    counts then. */
struct Window {
    sound: f64,
    busy: f64,
    began: Instant,
    threads: Vec<Thread>,
}

impl Window {
    fn new() -> Window {
        Window { sound: 0.0, busy: 0.0, began: Instant::now(), threads: counters::threads() }
    }
}

/**
    Its synthesizer, and what it is made again from, are held on the heap: a synthesizer is tens of kilobytes, a
    voice is handed on through each call that makes it, and held in the voice itself they took its making past the
    megabyte of stack a page's program has (6 December 2026: memory access out of bounds as the page's player
    began, where the Mac's main thread has eight). */
struct Engine {
    synth: Box<v24::synth::Synthesizer>,
    pipeline: v24::pipeline::Pipeline,
    sent: u64,
    queued: VecDeque<(f64, f64, v24::masses::VowelSung, bool)>,
    auto: Option<Box<Adapt>>,
}

/**
    2.4's steps a sample its own to choose: what it was made from, to make it again, and the count its last reading asks
    for -- at once, where it has fallen behind. */
struct Adapt {
    tract: v24::tract::VocalTract,
    glottis: v24::glottis::Glottis2025,
    solver: v24::tds::Solver,
    workers: usize,
    lookahead: usize,
    wanted: usize,
    at_once: bool,
}

/**
    The most of real time a count of steps is taken up to, as its last reading foretells it; and the most that a count
    kept may take, as read. */
const KEEPS_UP: f64 = 0.7;
const BEHIND: f64 = 0.9;

/**
    The count of steps a sample (1 to 4) a reading asks for: having taken `taken` of real time at `n`, the most that would
    take no more than KEEPS_UP; no fewer than `n` unless it took more than BEHIND. */
pub fn wanted(taken: f64, n: usize) -> usize {
    let most = (1..=4).rev().find(|&m| taken * m as f64 / n as f64 <= KEEPS_UP).unwrap_or(1);
    if taken > BEHIND {
        most.min(n.saturating_sub(1)).max(1)
    } else {
        most.max(n)
    }
}

/**
    A phrase being sung: from `start` s on the voice's clock (its score's beginning, the rules' pause before its first
    phone) for `length` s, its score's curves; what they are made from (`Making`); and, once the voice has come to it,
    the state they were taken up from (`taken`). A body begins a phrase from the posture it is in: VocalTractLab
    begins a score at rest on its first targets, and a phrase laid on a voice standing elsewhere jumped there in one
    frame -- a singer idling on an open vowel shut for a [k] in 2.5 ms, the air in the closing passage squeezed past
    the air's own stiffness (research/VOCALWIND_DEEPER_MODELS.md, 1.10, *A phrase begun from where the voice stands*).

    `first_hz`: The pitch its score begins at (Hz): what the folds are set for before it (`step_asked`).

    `following` marks a moving pitch curve given directly, with no approach to its targets.

    `vowels`: Each of its vowel tier's gestures as its folds' pitch map names it (`vowels_mapped`). */
struct Phrase {
    start: f64,
    length: f64,
    curves: v24::gestural::Curves,
    making: Making,
    taken: Option<v24::gestural::Joined>,
    first_hz: f64,
    following: bool,
    vowels: Vec<Option<usize>>,
}

/**
    What a phrase's curves are made from: its score, the tract it is read on (the speaker's shapes and a vowel's opened
    ones), its flutter where asked, its folds' lines, and how long its score runs before the phrase's own time begins
    (s: the rules' least pause and its breath's lead), on which its folds' lines are laid as its F0 and pressure are; and
    how its sounds lie on its score, and its lung pressure's line, by which the body parts and shuts its folds for them. */
struct Making {
    score: v24::gestural::GesturalScore,
    tract: v24::tract::VocalTract,
    flutter_percent: Option<f64>,
    folds: Folds,
    reach: f64,
    laid: v24::segments::Laid,
    pressure: Vec<(f64, f64)>,
}

/// What a phrase's score is made with: the speaker's tract and glottis, as the voice plays them, and what its body answers where that was read (`LiveVoice::answers`).
struct Scoring {
    tract: v24::tract::VocalTract,
    glottis: v24::glottis::Glottis2025,
    returns: Option<Returns>,
}

/**
    `made`: Shapes made for it (vowels from its speaker's vowel space), apart from the speaker's: those its vowels name.

    `scoring`: The tract and glottis used to lay phrases.

    `walls`: What its walls' muscles do in the frame it steps next: how tense they are, each then giving as its tissue does, and
    how hard its throat's and its mouth's press on its air (v24::tissue) -- nothing but for a phrase's consonants. None, VocalTractLab's one
    wall, where its body's returns are not known (`answers`).

    `passive`: VocalWind's acoustics as asked (its passive core's switches) and its steps a sample: what `first_resonance` lays
    its network with (None but for VocalWind).

    `sung` holds the phrase's start, the time in its score (s) and whether this frame follows a moving reference.

    `origin_s`: Where its engine's first sample falls on its clock (s): 0, or where its steps a sample were changed.

    `clock_s`: Its clock: the seconds of sound it has given.

    `rate`: The rate it plays at (Hz) and its frame (samples).

    `tract_now`: Where its controls have come to: the tract's parameters, the glottis's (F0 and the pressure kept apart, in their
    places unused), the lung pressure and the pitch (MIDI, its vibrato not in it).

    `asked_once`: Whether its first frame has been asked for: before it, the voice stands at the pitch asked (`step_asked`).

    `vowel_asked`: The vowel the last frame asked for sang, as its folds' pitch map reads it (`step_asked`): from its score's vowel
    tier, none where no phrase is being sung.

    `given`: The last frame's parameters as the model was given them, the tract's and the glottis's: each a number
    (`step`).

    `heard`: The frame last heard.

    `reading`: What it last read of itself, and the second it is reading.

    `sound_s`: The seconds of sound it has made; the times its model has gone unstable, and the last (s into its sound):
    VocalTractLab's own acoustics', never the passive core's, which no net stands under (`pull`).

    `sung_most_dpa`: The most lung pressure a phrase has been sung at (dPa).

    `fold_law`: The fold law its phrases' modal shape follows, where asked (design C: crate::fold_law; vtl-stream foldlaw=).

    `jitter_share`: Its folds' jitter a share of the pitch they sound, where asked: 2.4's percent a hertz (`set_jitter_share`).

    `trace`: The file its folds' control is written to frame by frame, where asked (`trace_to`): research's, never a setting. */
pub struct LiveVoice {
    shapes: Vec<(String, [f64; NUM_PARAMS])>,
    made: Vec<(String, [f64; NUM_PARAMS])>,
    glottis_shapes: Vec<(String, Vec<f64>)>,
    neutral_tract: [f64; NUM_PARAMS],
    neutral_glottis: Vec<f64>,
    speaker_statics: Vec<f64>,
    engine: Engine,
    scoring: Box<Scoring>,
    chart: Option<Box<crate::blend::Chart>>,
    walls: Option<[f64; NUM_MUSCLED]>,
    passive: Option<(Vec<String>, usize)>,
    phrases: Vec<Phrase>,
    sung: Option<(f64, f64, bool)>,
    origin_s: f64,
    pub clock_s: f64,
    lookahead: u64,
    pub rate: f64,
    pub frame: usize,
    pub controls: Controls,
    tract_now: [Approach; NUM_PARAMS],
    glottis_now: Vec<Approach>,
    pressure_now: Approach,
    pitch_now: Approach,
    asked_once: bool,
    vowel_asked: v24::masses::VowelSung,
    vibrato_phase: f64,
    given: ([f64; NUM_PARAMS], Vec<f64>),
    started: bool,
    buffer: VecDeque<f32>,
    pub heard: Option<Heard>,
    pub reading: Option<Reading>,
    window: Window,
    sound_s: f64,
    pub unstable: (u32, f64),
    sung_most_dpa: f64,
    fold_law: Option<crate::fold_law::FoldLaw>,
    jitter_share: Option<f64>,
    trace: Option<std::io::BufWriter<std::fs::File>>,
}

/**
    A model gone unstable on its way to NaN: a section's pressure beyond three times the most lung pressure it is given
    (dPa: the page's most, or more where a control or a phrase asks it), caught there, inside the model, before its
    sound; or its sound not finite. Never its sound's level: a voice at the loudest pressures VocalWind takes reaches full
    scale itself (JD2's /a/ at C#4 from some 42,000 dPa, a singer's beyond fff there), and until 15 November 2026 was taken
    for gone unstable and silenced, 205 times in its 1.2 s (examples/voice_range.rs). */
const UNSTABLE_TIMES: f64 = 3.0;
const PAGE_MOST_DPA: f64 = 20000.0;

/**
    The pressure (dPa) past which a section's is a model gone unstable, for lungs given at most `most_lungs_dpa`: the
    safety net's rule -- it stands where VocalTractLab's own acoustics are stepped, and nowhere under the passive core
    (`LiveVoice::pull`) -- and what the stability sweep counts a case as passing on any
    (examples/v24_stability_sweep.rs). */
pub fn unstable_beyond_dpa(most_lungs_dpa: f64) -> f64 {
    UNSTABLE_TIMES * PAGE_MOST_DPA.max(most_lungs_dpa)
}

/**
    Concert pitch: A4, MIDI's 69, at 440 Hz, twelve equal semitones an octave -- the registry's `a4`
    (registry/physics/constants.json, ISO 16) and MIDI's numbering, as native/registry's pitch.rs computes them (a
    crate this one does not take: VocalWind's public copy holds this one alone). */
const A4_HZ: f64 = 440.0;
const A4_MIDI: f64 = 69.0;
const SEMITONES_PER_OCTAVE: f64 = 12.0;

/// A MIDI number's frequency (Hz).
fn hz(midi: f64) -> f64 {
    A4_HZ * 2f64.powf((midi - A4_MIDI) / SEMITONES_PER_OCTAVE)
}

/// A frequency's (Hz) MIDI number: `hz`'s inverse.
fn midi_of(hz: f64) -> f64 {
    A4_MIDI + SEMITONES_PER_OCTAVE * (hz / A4_HZ).log2()
}

/**
    The larynx's time constant: a fifth-order critically damped system fitted to Mandarin's tones and English's
    intonation approaches its targets at 50.9 s^-1 (S. Prom-on, Y. Xu & B. Thipakorn 2009, JASA 125(1), 405-424,
    doi:10.1121/1.3037222, Table I; docs/VOCAL_TRACT.md, "The F0 time constant"). */
pub const F0_TIME_CONSTANT_S: f64 = 0.0196;


/*
    Where a still tube's resonances are looked for (VocalWind::first_resonance, resonances_below): its response's peaks
    on a grid from RESONANCE_GRID_FROM_HZ to RESONANCE_GRID_TO_HZ every RESONANCE_GRID_STEP_HZ, each refined from a pole
    guessed RESONANCE_GUESS_WIDTH_HZ wide (any width near a vowel's settles: the secant's start). The grid reaches past
    the subglottal system's third in a woman's body (people's 2,426 +/- 101 Hz: S. M. Lulich et al. 2012, JASA 132(4),
    2592-2602, doi:10.1121/1.4748582; 2.4's women's lies near 2,750). */
const RESONANCE_GRID_FROM_HZ: f64 = 120.0;
const RESONANCE_GRID_STEP_HZ: f64 = 10.0;
const RESONANCE_GRID_TO_HZ: f64 = 3200.0;
const RESONANCE_GUESS_WIDTH_HZ: f64 = 60.0;

// (The grid's frequencies, lowest first, where `size` peaks: over the one before, not under the one after.)
fn grid_peaks(size: impl Fn(f64) -> f64) -> Vec<f64> {
    let grid: Vec<f64> = (0..).map(|i| RESONANCE_GRID_FROM_HZ + RESONANCE_GRID_STEP_HZ * i as f64).take_while(|&f| f <= RESONANCE_GRID_TO_HZ).collect();
    let sizes: Vec<f64> = grid.iter().map(|&f| size(f)).collect();
    (1..grid.len() - 1).filter(|&i| sizes[i] > sizes[i - 1] && sizes[i] >= sizes[i + 1]).map(|i| grid[i]).collect()
}

/**
    A control approached as VocalTractLab approaches a gesture's target (v24::gestural `param_curve`): a fifth-order
    critically damped system, its value and four derivatives carried from one target into the next, the derivatives
    scaled down by the ratio of the time constants where the new is the slower. The dial's target is its control as it
    stands each frame, held over the frame: the score a hand on the dial writes, a gesture a frame.

    `f`: Its value and its first four derivatives (a second, ...). */
#[derive(Clone, Copy, Debug)]
struct Approach {
    f: [f64; 5],
    tau_s: f64,
}

impl Approach {
    fn at(value: f64) -> Approach {
        Approach { f: [value, 0.0, 0.0, 0.0, 0.0], tau_s: 0.0 }
    }

    /**
        Its value, held there: set by a phrase's score, which leaves it at rest. A value that is no number is none
        given, and it stays where it is (`LiveVoice::step`). */
    fn hold(&mut self, value: f64) {
        if value.is_finite() {
            self.f = [value, 0.0, 0.0, 0.0, 0.0];
        }
    }

    /**
        Its value `dt` s on, approaching `target` held over them with the time constant `tau_s` (none: at once). A
        target or a time that is no number is none given: it stays as it is. A time constant too short for its own
        arithmetic is none: at once. */
    fn toward(&mut self, target: f64, tau_s: f64, dt: f64) -> f64 {
        if !(target.is_finite() && tau_s.is_finite() && dt.is_finite()) {
            return self.f[0];
        }
        let now = self.approach(target, tau_s, dt);
        if !self.f.iter().all(|x| x.is_finite()) {
            self.hold(target);
            self.tau_s = 0.0;
            return target;
        }
        now
    }

    fn approach(&mut self, target: f64, tau_s: f64, dt: f64) -> f64 {
        if tau_s <= 0.0 {
            self.hold(target);
            self.tau_s = 0.0;
            return target;
        }
        if tau_s > self.tau_s {
            let ratio = self.tau_s / tau_s;
            let mut r = 1.0;
            for d in 1..5 {
                r *= ratio;
                self.f[d] *= r;
            }
        }
        self.tau_s = tau_s;
        let [f0, f1, f2, f3, f4] = self.f;
        let a = -1.0 / tau_s;
        let (a2, a3, a4) = (a * a, a * a * a, a * a * a * a);
        let c0 = f0 - target;
        let c1 = f1 - c0 * a;
        let c2 = (f2 - c0 * a2 - c1 * a * 2.0) / 2.0;
        let c3 = (f3 - c0 * a3 - c1 * a2 * 3.0 - c2 * a * 6.0) / 6.0;
        let c4 = (f4 - c0 * a4 - c1 * a3 * 4.0 - c2 * a2 * 12.0 - c3 * a * 24.0) / 24.0;
        let t = dt;
        let (t2, t3, t4) = (t * t, t * t * t, t * t * t * t);
        let e = (a * t).exp();
        self.f = [
            e * (c0 + c1 * t + c2 * t2 + c3 * t3 + c4 * t4) + target,
            e * ((c0 * a + c1) + (c1 * a + 2.0 * c2) * t + (c2 * a + 3.0 * c3) * t2 + (c3 * a + 4.0 * c4) * t3 + (c4 * a) * t4),
            e * ((c0 * a2 + 2.0 * c1 * a + 2.0 * c2) + (c1 * a2 + 4.0 * c2 * a + 6.0 * c3) * t + (c2 * a2 + 6.0 * c3 * a + 12.0 * c4) * t2 + (c3 * a2 + 8.0 * c4 * a) * t3 + (c4 * a2) * t4),
            e * ((c0 * a3 + 3.0 * c1 * a2 + 6.0 * c2 * a + 6.0 * c3) + (c1 * a3 + 6.0 * c2 * a2 + 18.0 * c3 * a + 24.0 * c4) * t + (c2 * a3 + 9.0 * c3 * a2 + 36.0 * c4 * a) * t2 + (c3 * a3 + 12.0 * c4 * a2) * t3 + (c4 * a3) * t4),
            e * ((c0 * a4 + 4.0 * c1 * a3 + 12.0 * c2 * a2 + 24.0 * c3 * a + 24.0 * c4) + (c1 * a4 + 8.0 * c2 * a3 + 36.0 * c3 * a2 + 96.0 * c4 * a) * t + (c2 * a4 + 12.0 * c3 * a3 + 72.0 * c4 * a2) * t2 + (c3 * a4 + 16.0 * c4 * a3) * t3 + (c4 * a4) * t4),
        ];
        self.f[0]
    }
}

/// How hard the lungs press at `t` on their line, a factor on the rules' pressure, as a body's returns are read (crate::parting).
fn pressed(line: &[(f64, f64)], t: f64) -> f64 {
    line_at(line, t) / crate::rules::rules24().lungs.pressure_dpa
}

/**
    A line's value at `t`: straight between its points, in order of time (a step two points at one time, the first its
    value before, the second after), held beyond them. */
fn line_at(line: &[(f64, f64)], t: f64) -> f64 {
    let (first, last) = (line[0], line[line.len() - 1]);
    if t <= first.0 {
        first.1
    } else if t >= last.0 {
        last.1
    } else {
        let k = line.partition_point(|p| p.0 <= t);
        let (a, b) = (line[k - 1], line[k]);
        if b.0 > a.0 { a.1 + (b.1 - a.1) * (t - a.0) / (b.0 - a.0) } else { b.1 }
    }
}

/**
    The rules' lung pressure tier (`rules`, 2.4's: none, and a pressure over each run of phones between pauses) with each
    run sung on `line` (s from the phrase's first phone, which is `offset` s into the score; dPa): the run cut at the
    line's points within it, each piece a gesture from the line's value after its start towards its value before its end,
    approached with the run's own time constant; the rules' none between runs kept. */
fn pressure_tier(rules: &[Gesture], line: &[(f64, f64)], offset: f64) -> Vec<Gesture> {
    const EDGE: f64 = 1e-9;
    let (mut tier, mut begin) = (Vec::new(), 0.0);
    for g in rules {
        let end = begin + g.duration_s;
        if g.d_val > 0.0 {
            let mut cuts: Vec<f64> = vec![begin, end];
            cuts.extend(line.iter().map(|p| p.0 + offset).filter(|t| *t > begin && *t < end));
            cuts.sort_by(|a, b| a.partial_cmp(b).unwrap());
            cuts.dedup_by(|a, b| (*a - *b).abs() < 1e-9);
            for w in cuts.windows(2) {
                let (a, b) = (w[0], w[1]);
                let (pa, pb) = (line_at(line, a + EDGE - offset), line_at(line, b - EDGE - offset));
                tier.push(Gesture { duration_s: b - a, d_val: pa, slope: (pb - pa) / (b - a), s_val: g.s_val.clone(), tau_s: g.tau_s, neutral: g.neutral });
            }
        } else {
            tier.push(g.clone());
        }
        begin = end;
    }
    tier
}

impl LiveVoice {
    /**
        VocalTractLab 2.4's, stepped `oversampling` times a sample, each step's system solved by `solver`, its geometry on
        `workers` threads and its frames' part on one more. */
    /*
        (It begins at its speaker's own rest pitch -- its folds' -- where the model's neutral F0 is a man's 120 Hz
        for every speaker: a woman's or a child's body began at a man's pitch. 2.4's men's is that 120 Hz.) */
    pub fn new24(tract: v24::tract::VocalTract, glottis: v24::glottis::Glottis2025, oversampling: usize, solver: v24::tds::Solver, workers: usize, lookahead: usize) -> LiveVoice {
        let neutral_tract: [f64; NUM_PARAMS] = std::array::from_fn(|k| tract.param[k].neutral);
        let mut neutral_glottis: Vec<f64> = glottis.control.iter().map(|p| p.neutral).collect();
        neutral_glottis[FREQUENCY] = glottis.statics[v24::glottis::REST_F0].x;
        let (shapes, glottis_shapes) = (tract.shapes.clone(), glottis.shapes.clone());
        let statics = glottis.statics.iter().map(|p| p.x).collect();
        let scoring = Box::new(Scoring { tract: tract.clone(), glottis: glottis.clone(), returns: None });
        let mut synth = Box::new(v24::synth::Synthesizer::new(glottis, v24::tds::TdsModel::new()));
        synth.tds.options.solver = solver;
        synth.set_oversampling(oversampling);
        let pipeline = v24::pipeline::Pipeline::new(&tract, &synth, workers, lookahead);
        let engine = Engine { synth, pipeline, sent: 0, queued: VecDeque::new(), auto: None };
        LiveVoice::with(shapes, glottis_shapes, neutral_tract, neutral_glottis, statics, engine, scoring, v24::constants::AUDIO_SAMPLING_RATE_HZ as f64, v24::synth::NUM_CHUNK_SAMPLES, lookahead)
    }

    /**
        VocalWind: 2.4's speaker, its acoustics VocalFork 3.0's as `switches` ask (PassiveModel::layout_switches and
        take_switches: losses=, trachea=, cores=, ...), stepped as many times a sample as its physics asks, or
        `oversampling` if more, as vtl-sing and vtl-say make it (acoustics=vocalwind, or vocalfork with 2.4's loss laws: PassiveModel::acoustics); its geometry on `workers` threads
        and its frames' part on one more. */
    /*
        (Built as every program builds it: v24::setup::vocalwind -- its folds, where moved by the air, displacing the
        air they move through unless folds=0 is asked.) */
    pub fn new_vocalwind(tract: v24::tract::VocalTract, glottis: v24::glottis::Glottis2025, switches: &[String], oversampling: usize, solver: v24::tds::Solver, workers: usize, lookahead: usize) -> LiveVoice {
        Self::start_wind(tract, glottis, switches, oversampling, solver, workers, lookahead, None)
    }

    /** As new_vocalwind, for independent trials with one speaker and
    setup. Share the rested model and up to `frames` geometries
    with identical controls. Each new stream starts from rest
    with its own folds, acoustic state and history. */
    #[allow(clippy::too_many_arguments)]
    pub fn repeated_vocalwind<'a>(tract: &'a v24::tract::VocalTract, glottis: &'a v24::glottis::Glottis2025, switches: &'a [String], oversampling: usize, solver: v24::tds::Solver, workers: usize, lookahead: usize, frames: usize) -> impl Fn() -> LiveVoice + Sync + 'a {
        let resting = v24::setup::Resting::new();
        let shapes = Arc::new(crate::live::Shapes::new(frames));
        move || Self::start_wind(tract.clone(), glottis.clone(), switches, oversampling, solver, workers, lookahead, Some((&resting, &shapes)))
    }

    #[allow(clippy::too_many_arguments)]
    fn start_wind(tract: v24::tract::VocalTract, glottis: v24::glottis::Glottis2025, switches: &[String], oversampling: usize, solver: v24::tds::Solver, workers: usize, lookahead: usize, start: Option<(&v24::setup::Resting, &Arc<crate::live::Shapes<v24::tract::TractTube>>)>) -> LiveVoice {
        let mut voice = LiveVoice::new24(tract, glottis, 1, solver, workers, lookahead);
        let scoring = &voice.scoring;
        let Engine { synth, pipeline, .. } = &mut voice.engine;
        let (model, needed) = v24::setup::vocalwind_again(&scoring.tract, &scoring.glottis, synth.tds.options, switches, start.map(|s| s.0));
        synth.use_vocalfork(model);
        synth.set_oversampling(needed.max(oversampling));
        *pipeline = v24::pipeline::Pipeline::sharing(&scoring.tract, synth, workers, lookahead, start.map(|s| Arc::clone(s.1)));
        voice.passive = Some((switches.to_vec(), needed.max(oversampling)));
        voice
    }

    /**
        A vowel's first resonance as its acoustics put it, for the singer's layer (design H2: a woman's vowel opened toward
        the next more open one where her pitch passes it; voices/singing.json `openToPitch`): the phone `name`'s vowel
        shape on its tract, or that shape opened toward `toward`'s by its share (each parameter so far between them), held
        still with the glottis shut, on the passive core's network in frequency (src/v24/passive/frequency.rs) with its own
        switches -- its continuous response's lowest peak over 120 Hz on a 10-Hz grid, or the pole nearest `near` -- its
        pole by the secant method. VocalWind's alone. -> (Hz, its bandwidth Hz). */
    pub fn first_resonance(&self, name: &str, toward: Option<(&str, f64)>, near: Option<f64>) -> Result<(f64, f64), String> {
        use v24::passive::frequency::{Complex, Stepping};
        let network = self.vowel_network(name, toward)?;
        let guess = match near {
            Some(hz) => Complex::resonance(hz, RESONANCE_GUESS_WIDTH_HZ),
            None => {
                let peak = *grid_peaks(|hz| network.response(Complex::tone(hz), Stepping::Continuous).mouth.abs()).first().ok_or("no resonance under 2.5 kHz")?;
                Complex::resonance(peak, RESONANCE_GUESS_WIDTH_HZ)
            }
        };
        network.resonance(guess, Stepping::Continuous).map(|pole| pole.frequency_and_bandwidth()).ok_or_else(|| "its first resonance not found".into())
    }

    /**
        The subglottal system's lowest `count` resonances as the vowel `name`'s acoustics lay it (the trachea as 2.4 lays
        it, the lungs' end held), on the network `first_resonance` reads, its glottis shut: the peaks of the impedance the
        glottis sees below it on the same grid, each its pole by the secant method. VocalWind's alone. -> (Hz, its
        bandwidth Hz, and the impedance's size at its frequency, dPa s/cm^3) each, lowest first. */
    pub fn resonances_below(&self, name: &str, count: usize) -> Result<Vec<(f64, f64, f64)>, String> {
        use v24::passive::frequency::Complex;
        let network = self.vowel_network(name, None)?;
        grid_peaks(|hz| network.below(Complex::tone(hz)).abs())
            .into_iter()
            .take(count)
            .map(|hz| {
                let pole = network.resonance_below(Complex::resonance(hz, RESONANCE_GUESS_WIDTH_HZ)).ok_or_else(|| format!("the subglottal resonance near {hz} Hz not found"))?;
                let (at, bandwidth) = pole.frequency_and_bandwidth();
                Ok((at, bandwidth, network.below(Complex::tone(at)).abs()))
            })
            .collect()
    }

    /**
        A vowel's transfer on its own acoustics at each of `at`'s frequencies, Hz: the size of the lips' flow for a
        tone of unit flow put in above the glottis, on the same network `first_resonance` reads (its glottis shut, no
        noise) -- the vowel as it is, or opened toward another by a share. What a singer's close vowel is opened by
        is found on it (native/vocaltract/close-vowels.mjs: the first harmonics of a note at the pitches recorded
        singers sang). */
    pub fn response_at(&self, name: &str, toward: Option<(&str, f64)>, at: &[f64]) -> Result<Vec<f64>, String> {
        use v24::passive::frequency::{Complex, Stepping};
        let network = self.vowel_network(name, toward)?;
        Ok(at.iter().map(|&hz| network.response(Complex::tone(hz), Stepping::Continuous).mouth.abs()).collect())
    }

    /*
        (A vowel's passive network in frequency, as its own acoustics lay it: its shape, or its shape opened toward
        another's by a share -- each parameter moved that share of the way -- its glottis shut, its noise silent.) */
    fn vowel_network(&self, name: &str, toward: Option<(&str, f64)>) -> Result<v24::passive::frequency::Network, String> {
        use v24::passive::PassiveModel;
        let scoring = &self.scoring;
        let Some((switches, steps)) = &self.passive else { return Err("a vowel's network in frequency: VocalWind's acoustics alone".into()) };
        let tract = &scoring.tract;
        let shape_of = |phone: &str| -> Result<[f64; NUM_PARAMS], String> {
            let shape = crate::segments::vowel_shape_on(phone, |x| tract.shape(x).is_some()).ok_or_else(|| format!("{phone}: no vowel"))?;
            tract.shape(&shape).ok_or_else(|| format!("{phone}: no shape {shape} on its tract"))
        };
        let own = shape_of(name)?;
        let params = match toward {
            None => own,
            Some((other, share)) => {
                let b = shape_of(other)?;
                std::array::from_fn(|i| own[i] + share * (b[i] - own[i]))
            }
        };
        let mut t = tract.clone();
        t.calculate(&params);
        let mut tube = v24::tube::Tube::new();
        tube.set_from_tract(&t.tube());
        let mut options = v24::tds::TdsModel::new().options;
        options.generate_noise_sources = false;
        PassiveModel::layout_switches(&mut options, switches);
        let mut tds = v24::tds::TdsModel::new();
        tds.options = options;
        tds.set_tube(&tube, false);
        let mut k = v24::tds::TubeCoefficients::default();
        tds.tube_coefficients(&mut k);
        let mut model = PassiveModel::new(&tube, options);
        model.take_switches(switches);
        model.set_rate(v24::constants::AUDIO_SAMPLING_RATE_HZ as f64 * *steps as f64);
        let mut glottis = scoring.glottis.clone();
        glottis.calc_geometry();
        let (lengths, _) = glottis.tube_data();
        model.set_glottis_sections(&lengths, &[v24::tube::MIN_AREA_CM2; 2]);
        model.set_pressure_source(0.0, 0);
        Ok(model.network(&k))
    }

    /// The cores its acoustics are stepped on (VocalWind's crew's parts; 1 else).
    pub fn cores(&self) -> usize {
        self.engine.synth.cores()
    }

    /// The pitch its folds rest at (Hz): what a voice untold sounds near.
    pub fn rest_hz(&self) -> f64 {
        self.neutral_glottis[FREQUENCY]
    }

    /**
        Its body's returns (voices/voice-returns.json), by which the consonants of the phrases it sings from now on are said
        as they are spoken (v24::performed): their constrictions standing through their segments, and the folds parted and
        shut as this body answers under the breath the phrase is sung on (crate::parting). Without them, 2.4's rules lay
        both, for a glottis that swings by formula. */
    pub fn answers(&mut self, returns: Returns) {
        self.scoring.returns = Some(returns);
        self.walls = Some([0.0; NUM_MUSCLED]);
    }

    /// Whether it sings phrases (2.4's speakers, and VocalWind).
    pub fn sings(&self) -> bool {
        true
    }

    /**
        A phrase sung from `at` s on its clock, where its first phone begins: its phones, each its SAMPA name (VocalTractLab
        2.4's; "" a pause), its length (s) and its stress, laid end to end from `at`; its F0's line, (s from `at`, Hz),
        straight between its points and held beyond them, approached with the time constant `f0_tau_s`; and its lung
        pressure's line (s from `at`, dPa), the same, over each run of its phones between pauses its rules give pressure to
        (`pressure_tier`; a line of one point a pressure held). Its score made by 2.4's rules from their least pause before
        it (ssml.rs RULES_REACH_24_S), as a reading's is (ssml.rs scores_v24). `flutter_percent`: its glottis's flutter
        over the phrase, 2.4's percent (None: its speaker's shapes' own, 25 in 2.4's speakers) -- Klatt's three sinusoids
        (v24::glottis: 12.7, 7.1 and 4.7 Hz, each half a percent of F0 at 25, 26 cents either way together) laid on the F0
        given, a speech synthesizer's device against a held vowel's sameness. A singer's line is its pitch whole, and on
        it they are heard as tones that are no harmonic's (16 November 2026, a Kyrie with little vibrato
        suggested aliasing, particularly on some low notes): a bass's D3 with
        them, all that is not a harmonic 22 dB under its harmonics and over them from 2 to 8 kHz, each partial there a
        cluster of side tones; without, 31 dB under. -> its score's (start, length) on the clock, and how much of its
        score had passed before it came (s: the voice already stepping beyond its start). */
    pub fn sing(&mut self, at: f64, phones: &[(String, f64, u8)], f0: &[(f64, f64)], pressure: &[(f64, f64)], f0_tau_s: f64, flutter_percent: Option<f64>) -> Result<(f64, f64, f64), String> {
        self.sing_opened(at, phones, &[], f0, pressure, f0_tau_s, flutter_percent)
    }

    /**
        `sing`, its vowels opened where asked: `openings[j]`, for phone j, a more open vowel's phone and the share of the
        way to its shape the phone's vowel goes -- a woman's vowel opened toward the next more open one where her pitch
        passes its first resonance (design H2; voices/singing.json `openToPitch`) -- its vowel gesture, found by the
        phone's time, given a shape between its own and the more open one's, each parameter so far between them, so that
        its movements into and out of it stay its own. Phones none asks of, and any `openings` does not reach, as `sing`. */
    pub fn sing_opened(&mut self, at: f64, phones: &[(String, f64, u8)], openings: &[Option<(String, f64)>], f0: &[(f64, f64)], pressure: &[(f64, f64)], f0_tau_s: f64, flutter_percent: Option<f64>) -> Result<(f64, f64, f64), String> {
        self.sing_with(at, phones, openings, f0, pressure, f0_tau_s, flutter_percent, &Folds::default(), None)
    }

    /**
        `sing_opened`, its folds opened along the phrase where asked (`Folds`): the gap at the vocal processes and the
        chink behind them moved on the phrase's own lines, after the fold law, as far as the glottis is in its modal
        shape; its register on its own line, throughout. `breath_lead_s`: how long before each run of its phones its
        lung pressure begins (s), where stated -- as long as the singer's voice takes to arrive from its breath's start,
        read on the engine (public/shared/vocal/sung-line.js; research/VOCALWIND_DEEPER_MODELS.md, 1.13) -- in the place
        of the rules' own leads, made for a glottis that swings by formula (v24::segments from_segments_with, as a
        reading's breath is led: ssml.rs `retime`); its score begun the rules' least pause before its breath, so that its
        folds are set and its pressure rises from none as the rules' own does. None: the rules' leads. */
    /*
        (a phrase's numbers are numbers: one whose times, lengths, pitches, pressures, folds' lines or breath's lead
        hold one that is not finite is refused whole, as is a lead under nothing)

        (Its score's first pause: the rules' least before its breath, and its breath's lead where stated.)

        (Each opened phone's vowel: the vowel tier's gesture of its shape across the phone's middle, given the blend.)

        (Its F0: a gesture between each two of its points, as a reading's line is made (ssml.rs f0_tier), on the score's
        time line, which begins the rules' pause before `at`.) */
    #[allow(clippy::too_many_arguments)]
    pub fn sing_with(&mut self, at: f64, phones: &[(String, f64, u8)], openings: &[Option<(String, f64)>], f0: &[(f64, f64)], pressure: &[(f64, f64)], f0_tau_s: f64, flutter_percent: Option<f64>, folds: &Folds, breath_lead_s: Option<f64>) -> Result<(f64, f64, f64), String> {
        use crate::phones::RULES_REACH_24_S;
        if phones.is_empty() || f0.is_empty() || pressure.is_empty() {
            return Err("a phrase: its phones, its F0 and its lung pressure".into());
        }
        let lines = [f0, pressure, &folds.gap_cm[..], &folds.chink_cm2[..], &folds.register[..]];
        let numbers = at.is_finite() && f0_tau_s.is_finite() && flutter_percent.map_or(true, f64::is_finite) && breath_lead_s.map_or(true, |s| s.is_finite() && s >= 0.0) && phones.iter().all(|p| p.1.is_finite()) && openings.iter().flatten().all(|o| o.1.is_finite());
        if !numbers || !lines.iter().all(|line| line.iter().all(|p| p.0.is_finite() && p.1.is_finite())) {
            return Err("a phrase's times, lengths, pitches, pressures and breath's lead are numbers, the lead none under nothing: one of them is not".into());
        }
        if self.chart.is_some() {
            self.prepare(phones.iter().map(|p| p.0.as_str()).chain(openings.iter().flatten().map(|o| o.0.as_str())))?;
        }
        let scoring = &self.scoring;
        let reach = RULES_REACH_24_S + breath_lead_s.unwrap_or(0.0);
        let mut segments = vec![Segment { name: String::new(), duration_s: reach, labels: Vec::new() }];
        segments.extend(phones.iter().map(|(name, duration_s, stress)| Segment { name: name.clone(), duration_s: *duration_s, labels: vec![("stress".into(), stress.to_string())] }));
        let mut tract = scoring.tract.clone();
        let mut score = v24::gestural::GesturalScore::new();
        let answered = scoring.returns.as_ref().map(|r| r.at(pressed(pressure, 0.0)));
        let laying = v24::segments::Laying { breath_lead: breath_lead_s, breath_ends: answered.as_ref().map(|at| at.ends_s), standing: answered.is_some(), parted: answered.is_some(), ..Default::default() };
        let laid = score.from_segments_with(&segments, &mut tract, &mut |_, _| {}, &laying);
        let mut begin = reach;
        for (j, (name, duration_s, _)) in phones.iter().enumerate() {
            let middle = begin + 0.5 * duration_s;
            begin += duration_s;
            let Some(Some((toward, share))) = openings.get(j) else { continue };
            let shapes = |phone: &str| crate::segments::vowel_shape_on(phone, |x| tract.shape(x).is_some()).and_then(|s| tract.shape(&s).map(|p| (s, p)));
            let (Some((own, a)), Some((other, b))) = (shapes(name), shapes(toward)) else { continue };
            let blended: [f64; NUM_PARAMS] = std::array::from_fn(|i| a[i] + share * (b[i] - a[i]));
            let named = format!("{own}>{other}@{share}");
            let mut t = 0.0;
            for g in score.seq[crate::gestural::VOWEL].gestures.iter_mut() {
                if t <= middle && middle < t + g.duration_s && g.s_val == own {
                    g.s_val = named.clone();
                    break;
                }
                t += g.duration_s;
            }
            if !tract.shapes.iter().any(|(n, _)| *n == named) {
                tract.shapes.push((named, blended));
            }
        }
        let length = score.duration_s();
        let st = |t: f64| -> f64 { crate::gestural::f0_st(line_at(f0, t)) };
        let mut cuts: Vec<f64> = vec![0.0, length];
        cuts.extend(f0.iter().map(|p| p.0 + reach).filter(|t| *t > 0.0 && *t < length));
        cuts.sort_by(|a, b| a.partial_cmp(b).unwrap());
        cuts.dedup_by(|a, b| (*a - *b).abs() < 1e-9);
        const EDGE: f64 = 1e-9;
        score.seq[F0].gestures = cuts
            .windows(2)
            .map(|w| {
                let (a, b) = (w[0], w[1]);
                let (pa, pb) = (st(a + EDGE - reach), st(b - EDGE - reach));
                Gesture { duration_s: b - a, d_val: pa, slope: (pb - pa) / (b - a), s_val: String::new(), tau_s: f0_tau_s, neutral: false }
            })
            .collect();
        score.seq[LUNG_PRESSURE].gestures = pressure_tier(&score.seq[LUNG_PRESSURE].gestures, pressure, reach);
        self.sung_most_dpa = pressure.iter().fold(self.sung_most_dpa, |most, p| most.max(p.1));
        let making = Making { score, tract, flutter_percent, folds: folds.clone(), reach, laid, pressure: pressure.to_vec() };
        let curves = self.phrase_curves(&making, None)?;
        let first_hz = v24::gestural::params_at(&curves, 0.0).1[FREQUENCY];
        let start = at - reach;
        let late = (self.stepping_at() - start).max(0.0);
        let k = self.phrases.partition_point(|p| p.start <= start);
        let vowels = self.vowels_mapped(&making);
        let following = f0_tau_s == 0. && f0.iter().any(|p| p.1 != f0[0].1);
        self.phrases.insert(k, Phrase { start, length, curves, making, taken: None, first_hz, following, vowels });
        Ok((start, length, late))
    }

    /**
        A phrase's curves from what they are made from: its score's, taken up where `from` says (none: at rest on its
        first targets, as VocalTractLab begins a score), then its flutter, its register, the fold law and its folds'
        lines laid on them, its folds parted and shut for its consonants where its body's returns are known, and last what
        moves their air beside the lungs. */
    /*
        (The register along the phrase, where asked, before the law, which reads it: on the phrase's own time, which
        its score begins its whole reach before -- the rules' pause and its breath's lead -- as its F0 is laid. On the
        rules' pause alone, a led phrase's register came its lead early: the alto's head voice 124 ms before her slur
        up to it, her first note 30 cents flat at its end, 7 December 2026.)

        (The fold law, where asked: the modal shape's controls at each moment's pitch, pressure and register, as far
        as the glottis is in that shape.)

        (The folds opened along the phrase, where asked: each line's value at the curve's moment, the score's time
        beginning its whole reach before `at`, as the register's.) */
    fn phrase_curves(&self, making: &Making, from: Option<&v24::gestural::Joined>) -> Result<v24::gestural::Curves, String> {
        let Making { score, tract, flutter_percent, folds, reach, laid, pressure } = making;
        let scoring = &self.scoring;
        let mut curves = score.curves_from(tract, &scoring.glottis, from);
        if let Some(percent) = *flutter_percent {
            curves.glottis[v24::glottis::FLUTTER].iter_mut().for_each(|x| *x = percent);
        }
        if !folds.register.is_empty() {
            for (i, x) in curves.glottis[v24::glottis::REGISTER].iter_mut().enumerate() {
                *x = line_at(&folds.register, i as f64 / v24::gestural::CURVE_SAMPLING_RATE as f64 - *reach).clamp(0.0, 1.0);
            }
        }
        if let (Some(law), Some(modal)) = (&self.fold_law, scoring.glottis.shape("modal")) {
            law.apply(&mut curves.glottis, &score.glottal_shape_weight("modal"), modal);
        }
        if !folds.gap_cm.is_empty() || !folds.chink_cm2.is_empty() {
            let modal = score.glottal_shape_weight("modal");
            for i in 0..modal.len().min(curves.glottis[v24::glottis::CHINK_AREA].len()) {
                let (w, t) = (modal[i].clamp(0.0, 1.0), i as f64 / v24::gestural::CURVE_SAMPLING_RATE as f64 - *reach);
                if w == 0.0 {
                    continue;
                }
                if !folds.gap_cm.is_empty() {
                    let more = w * line_at(&folds.gap_cm, t);
                    for c in [v24::glottis::LOWER_END_X, v24::glottis::UPPER_END_X] {
                        curves.glottis[c][i] += more;
                    }
                }
                if !folds.chink_cm2.is_empty() {
                    curves.glottis[v24::glottis::CHINK_AREA][i] += w * line_at(&folds.chink_cm2, t);
                }
            }
        }
        if let Some(returns) = &scoring.returns {
            let at = |s: f64| pressed(pressure, s - reach) * laid.risen(s);
            crate::parting::lay_folds(laid, returns, &at, &mut curves, (&scoring.glottis, crate::postures::Unspoken::of(tract, None).as_ref()), 1., |_| {})?;
        }
        crate::airstreams::lay(&laid.moved, &mut curves, tract);
        Ok(curves)
    }

    /**
        The state the voice is in, as its approaches hold it, for a score to be taken up from `at_s` on that score's
        clock: the tract's parameters and the glottis's controls, F0's in the score's semitones. */
    fn standing(&self, at_s: f64) -> v24::gestural::Joined {
        use v24::gestural::Taken;
        let taken = |now: &Approach| Taken { at_s, state: now.f, tau_s: now.tau_s };
        let mut glottis: Vec<Taken> = self.glottis_now.iter().map(taken).collect();
        glottis[PRESSURE] = taken(&self.pressure_now);
        glottis[FREQUENCY] = taken(&self.pitch_now);
        glottis[FREQUENCY].state[0] = crate::gestural::f0_st(hz(self.pitch_now.f[0]));
        v24::gestural::Joined { tract: self.tract_now.iter().map(taken).collect(), glottis }
    }

    /**
        The voice left where a phrase's score has it `t_s` into that score: each approach given the score's state there,
        its value and its derivatives, so that what moves the voice next -- the dial, or another phrase -- takes it up
        moving as it was. */
    /*
        (its value as the phrase's frame gave it -- its curve read between two samples, and what was laid on the
        curve after the score -- where it was held; its derivatives the score's) */
    fn left_at(&mut self, making: &Making, taken: Option<&v24::gestural::Joined>, t_s: f64) {
        let scoring = &self.scoring;
        let (tract, glottis) = making.score.states_at(&making.tract, &scoring.glottis, taken, t_s);
        let leave = |now: &mut Approach, left: &Option<v24::gestural::Taken>, held: bool| {
            let Some(left) = left else { return };
            let value = if held { now.f[0] } else { left.state[0] };
            now.f = left.state;
            now.f[0] = value;
            now.tau_s = left.tau_s;
        };
        for (now, left) in self.tract_now.iter_mut().zip(&tract) {
            leave(now, left, true);
        }
        for (j, left) in glottis.iter().enumerate() {
            match j {
                FREQUENCY => leave(&mut self.pitch_now, left, true),
                PRESSURE => leave(&mut self.pressure_now, left, true),
                _ => leave(&mut self.glottis_now[j], left, true),
            }
        }
    }

    /**
        The time on its clock of the frame it steps next: where its sound reaches that frame's parameters, its engine's
        first frame setting where it begins and each after it reached at its own samples' end, as a score's frames are
        read (v24::gestural, frame i at i frames' time). */
    fn stepping_at(&self) -> f64 {
        self.origin_s + self.engine.sent as f64 * self.frame as f64 / self.rate
    }

    /**
        VocalTractLab 2.4's, beginning at `oversampling` steps a sample, then as many as its reading of itself allows
        (above). */
    pub fn new24_adapting(tract: v24::tract::VocalTract, glottis: v24::glottis::Glottis2025, oversampling: usize, solver: v24::tds::Solver, workers: usize, lookahead: usize) -> LiveVoice {
        let (t, g) = (tract.clone(), glottis.clone());
        let mut voice = LiveVoice::new24(tract, glottis, oversampling, solver, workers, lookahead);
        voice.engine.auto = Some(Box::new(Adapt { tract: t, glottis: g, solver, workers, lookahead, wanted: oversampling, at_once: false }));
        voice
    }

    /// Its steps per sample.
    pub fn oversampling(&self) -> usize {
        self.engine.synth.oversampling()
    }

    /**
        The glottis as it is stepped, for reading and clearing its counters
        (Glottis2025::open_steps). */
    pub fn glottis24(&mut self) -> Option<&mut v24::glottis::Glottis2025> {
        Some(&mut self.engine.synth.glottis)
    }

    /**
        VocalWind's acoustics as stepped, with their diagnostics including
        glottal flow (v24::passive::Trace). */
    pub fn passive24(&mut self) -> Option<&mut v24::passive::PassiveModel> {
        self.engine.synth.passive.as_deref_mut()
    }

    /// Where its steps a sample are its own to choose, those its last reading asks for (None: held as its player chose them).
    pub fn wanted(&self) -> Option<usize> {
        self.engine.auto.as_ref().map(|a| a.wanted)
    }

    #[allow(clippy::too_many_arguments)]
    fn with(shapes: Vec<(String, [f64; NUM_PARAMS])>, glottis_shapes: Vec<(String, Vec<f64>)>, neutral_tract: [f64; NUM_PARAMS], neutral_glottis: Vec<f64>, speaker_statics: Vec<f64>, engine: Engine, scoring: Box<Scoring>, rate: f64, frame: usize, lookahead: usize) -> LiveVoice {
        let controls = Controls {
            vowel: String::new(),
            vowel2: String::new(),
            blend: 0.0,
            tract: [None; NUM_PARAMS],
            pitch: midi_of(neutral_glottis[FREQUENCY]),
            pressure_dpa: neutral_glottis[PRESSURE],
            pitch_ratio: 1.0,
            pressure_ratio: 1.0,
            glottis: String::new(),
            glottis_values: vec![None; neutral_glottis.len()],
            statics: vec![None; speaker_statics.len()],
            tau_s: DEFAULT_TIME_CONSTANT_S,
            ramp_s: DEFAULT_TIME_CONSTANT_S,
            vibrato_hz: 0.0,
            vibrato_cents: 0.0,
            sounding: false,
        };
        LiveVoice {
            shapes,
            made: Vec::new(),
            glottis_shapes,
            neutral_tract,
            neutral_glottis: neutral_glottis.clone(),
            speaker_statics,
            engine,
            scoring,
            chart: None,
            walls: None,
            passive: None,
            phrases: Vec::new(),
            sung: None,
            origin_s: 0.0,
            clock_s: 0.0,
            lookahead: lookahead.max(1) as u64,
            rate,
            frame,
            tract_now: neutral_tract.map(Approach::at),
            glottis_now: neutral_glottis.iter().map(|v| Approach::at(*v)).collect(),
            pressure_now: Approach::at(0.0),
            pitch_now: Approach::at(controls.pitch),
            asked_once: false,
            vowel_asked: v24::masses::VowelSung::default(),
            trace: None,
            controls,
            vibrato_phase: 0.0,
            given: (neutral_tract, neutral_glottis.clone()),
            started: false,
            buffer: VecDeque::new(),
            heard: None,
            reading: None,
            window: Window::new(),
            sound_s: 0.0,
            unstable: (0, 0.0),
            sung_most_dpa: 0.0,
            fold_law: None,
            jitter_share: None,
        }
    }

    pub fn set_chart(&mut self, chart: Option<Box<crate::blend::Chart>>) {
        self.chart = chart;
    }

    /// Prepare a part's phones before its first pull. A complete file already has its unmarked chart.
    pub fn prepare<'a>(&mut self, phones: impl Iterator<Item = &'a str>) -> Result<usize, String> {
        let tract = &mut self.scoring.tract;
        let before = tract.shapes.len();
        if let Some(chart) = &mut self.chart {
            chart.extend(phones, tract)?;
        } else {
            let missed = crate::made::lay_for(tract, phones);
            if !missed.is_empty() {
                return Err(missed.join(", "));
            }
        }
        Ok(tract.shapes.len() - before)
    }

    pub fn shapes(&self) -> Vec<String> {
        self.shapes.iter().map(|(n, _)| n.clone()).collect()
    }

    /**
        A shape made for it, by a name apart from the speaker's shapes': kept while its vowels name it, found after the
        speaker's. */
    pub fn make_shape(&mut self, name: &str, shape: [f64; NUM_PARAMS]) {
        let c = &self.controls;
        self.made.retain(|(n, _)| n != name && (*n == c.vowel || *n == c.vowel2));
        self.made.push((name.to_string(), shape));
    }

    /// Its phrases' modal shape given the fold law (design C), or its speaker's own again (None).
    pub fn set_fold_law(&mut self, law: Option<crate::fold_law::FoldLaw>) {
        self.fold_law = law;
    }

    /**
        Its larynx as a program's settings ask it (v24::setup::larynx_asked, as vtl-say and vtl-sing take it): the sung
        folds' contact and open quotient's law, the fold law its phrases' modal shape follows, a contact asked after
        them, and its folds' jitter as a share of their pitch. */
    pub fn take_larynx(&mut self, larynx: v24::setup::Larynx) -> Result<(), String> {
        if let Some((contact_cm, law)) = larynx.sung {
            self.set_contact(contact_cm);
            self.set_sung_folds(Some(law));
        }
        self.set_fold_law(larynx.fold_law);
        if let Some(cm) = larynx.contact {
            self.set_contact(cm);
        }
        if let Some(share) = larynx.jitter {
            self.set_jitter_share(Some(share));
        }
        Ok(())
    }

    /**
        Its folds' control written to the file at `path` frame by frame from now (research's: vtl-stream's
        VOCALWIND_TRACE): each frame heard, the seconds of its sound, the pitch asked (Hz) and the lungs' pressure (dPa),
        then what the folds moved by the air are told and stand at (v24::masses::Masses::traced). Nothing is written
        where its folds are not theirs. */
    pub fn trace_to(&mut self, path: &str) -> std::io::Result<()> {
        use std::io::Write;
        let mut file = std::io::BufWriter::new(std::fs::File::create(path)?);
        writeln!(file, "s\tasked_hz\tlungs_dpa\ttold_hz\tmap_cents\thold_cents\tstrain_asked\tstrain_stood\tstrain_per_s\tsubglottal_dpa\tsupraglottal_dpa")?;
        self.trace = Some(file);
        Ok(())
    }

    pub fn glottis_shapes(&self) -> Vec<String> {
        self.glottis_shapes.iter().map(|(n, _)| n.clone()).collect()
    }

    /**
        The glottis's static parameters in force: each set by itself, else the speaker's -- its jitter, where a share
        of its pitch is asked and none is set by itself, that share of the pitch its controls ask. Where its folds are
        moved by the air, theirs: the triangular glottis's as its file gives them, which they read and nothing sets
        (until December 2026 the geometric glottis's five were said here beside the masses' sixteen names). */
    pub fn statics(&self) -> Vec<f64> {
        if let Some(masses) = &self.engine.synth.glottis.masses {
            return masses.statics.to_vec();
        }
        let mut statics: Vec<f64> = self.speaker_statics.iter().zip(&self.controls.statics).map(|(own, set)| set.unwrap_or(*own)).collect();
        if let (Some(share), Some(None)) = (self.jitter_share, self.controls.statics.get(v24::glottis::JITTER)) {
            statics[v24::glottis::JITTER] = share * hz(self.controls.pitch);
        }
        statics
    }

    /// Update the active glottis and the copy used on a change of rate.
    fn update_glottis(&mut self, update: impl Fn(&mut v24::glottis::Glottis2025)) {
        let Engine { synth, auto, .. } = &mut self.engine;
        update(&mut synth.glottis);
        if let Some(a) = auto {
            update(&mut a.glottis);
        }
    }

    /// Contact softness in cm. Zero gives VocalTractLab 2.4's hard contact.
    pub fn set_contact(&mut self, cm: f64) -> bool {
        self.update_glottis(|g| g.contact_cm = cm);
        true
    }

    /// A singer's open quotient by effort on its folds (None: 2.4's own): Glottis2025::sung, as `set_contact`.
    pub fn set_sung_folds(&mut self, law: Option<v24::glottis::SungFolds>) -> bool {
        self.update_glottis(|g| g.sung = law);
        true
    }

    /**
        Its folds' jitter a share of the pitch they sound (2.4's percent a hertz; None: its static's own value again):
        each frame's jitter that share of the frame's F0, from the next frame heard. Recorded singers' pitch fluctuates
        in proportion to their pitch (voices/singing.json `jitter`: VocalSet's twenty read as the engine is, and
        Ternström & Friberg 1989's bass), where 2.4's static is one size in hertz at every pitch -- a speaker's 10
        percent a soprano's fluctuation and three times a bass's. A jitter set by itself (`set_static`) holds over it.
        */
    pub fn set_jitter_share(&mut self, share: Option<f64>) -> bool {
        self.jitter_share = share;
        if share.is_none() {
            let set = self.controls.statics[v24::glottis::JITTER];
            self.set_static(v24::glottis::JITTER, set);
        }
        true
    }

    /// The share in force (None: the static's own value).
    pub fn jitter_share(&self) -> Option<f64> {
        self.jitter_share
    }

    /**
        The glottis's static parameter `j` set by itself (None: the speaker's own again), its glottis given it at once;
        false where it has none such. */
    /*
        (a value that is no number is none: refused, as a static it has not is)

        (Kept where its steps change and it is made again.) */
    pub fn set_static(&mut self, j: usize, value: Option<f64>) -> bool {
        let Some(own) = self.speaker_statics.get(j).copied() else { return false };
        if value.is_some_and(|v| !v.is_finite()) {
            return false;
        }
        self.controls.statics[j] = value;
        let x = value.unwrap_or(own);
        let Engine { synth, auto, .. } = &mut self.engine;
        synth.glottis.statics[j].x = x;
        if let Some(a) = auto {
            a.glottis.statics[j].x = x;
        }
        true
    }

    /// The targets the controls give: the tract's 19 parameters and the glottis's.
    pub fn targets(&self) -> ([f64; NUM_PARAMS], Vec<f64>) {
        let c = &self.controls;
        let shape = |name: &str| self.shapes.iter().chain(&self.made).find(|(n, _)| n == name).map(|(_, v)| *v);
        let a = shape(&c.vowel).unwrap_or(self.neutral_tract);
        let b = shape(&c.vowel2).unwrap_or(a);
        let mut tract = [0.0; NUM_PARAMS];
        for j in 0..NUM_PARAMS {
            tract[j] = c.tract[j].unwrap_or(a[j] + c.blend * (b[j] - a[j]));
        }
        let shape = self.glottis_shapes.iter().find(|(n, _)| *n == c.glottis).map(|(_, v)| v.clone()).unwrap_or_else(|| self.neutral_glottis.clone());
        let glottis = shape.iter().enumerate().map(|(j, v)| c.glottis_values.get(j).copied().flatten().unwrap_or(*v)).collect();
        (tract, glottis)
    }

    /**
        The next frame's parameters, the tract's and the glottis's, each a number. The model's inputs are real
        numbers, and their type holds others: a parameter that is not finite -- a control set to no number, a score
        made from one -- is none given, and the frame takes the one before's (the owner's decision, 5 December 2026:
        what runs away is made impossible, never caught by a net). From numbers the passive core makes numbers
        (research/VOCALWIND_DEEPER_MODELS.md, 7, "Nothing presses without limit"). The host may trim the glottal drive
        of both phrases and live controls. These ratios apply once to the requested frame, never to the score or the
        approach state. */
    fn step(&mut self) -> ([f64; NUM_PARAMS], Vec<f64>) {
        let (mut tract, mut glottis) = self.step_asked();
        glottis[FREQUENCY] *= self.controls.pitch_ratio;
        glottis[PRESSURE] *= self.controls.pressure_ratio;
        for (x, given) in tract.iter_mut().zip(&mut self.given.0).chain(glottis.iter_mut().zip(&mut self.given.1)) {
            if x.is_finite() {
                *given = *x;
            } else {
                *x = *given;
            }
        }
        (tract, glottis)
    }

    /**
        Each of a phrase's vowel gestures as its folds' pitch map names it (PitchMap::vowels): the vowel whose shape the
        gesture sings, opened or not (its name before its opening's, `own>other@share`), against the shape each of the
        map's vowels is sung on; none where the map has no line of its own for it, or there is no map. */
    fn vowels_mapped(&self, making: &Making) -> Vec<Option<usize>> {
        let synth = &self.engine.synth;
        let Some(map) = synth.glottis.masses.as_ref().and_then(|m| m.map.as_ref()) else { return Vec::new() };
        let shaped: Vec<String> = map.vowels().iter().map(|v| crate::segments::vowel_shape_on(v, |x| making.tract.shape(x).is_some()).unwrap_or(v.clone())).collect();
        making.score.seq[crate::gestural::VOWEL]
            .gestures
            .iter()
            .map(|g| {
                let own = crate::segments::shape_said(g.s_val.split('>').next().unwrap_or_default());
                shaped.iter().position(|s| crate::segments::shape_said(s) == own)
            })
            .collect()
    }

    /// The next frame's parameters as its score or its controls ask them: the tract's and the glottis's.
    /*
        (A phrase being sung: the frame its score's, the latest begun of those it falls in; the controls' approaches
        left where it leaves them, at rest.)

        (The phrase the last frame was read from, left where this frame is another's or the dial's -- ended, or
        another begun over it: the voice goes on from the state its score had it in.)

        (A phrase's first frame: its curves taken up from the state the voice is in, as of the frame before.)

        (the vowel its folds' map is read at: its score's, from the one before toward the one it falls in, as
        far as its tract has come -- as a singer sets its larynx for the vowel it sings)

        (a vibrato whose rate or depth is no number is none: `step`)

        (Its pitch where no phrase is being sung: the next phrase's first, where one is coming, so that the folds'
        muscles set them for it in the rest before it -- a singer's larynx set before the note, its prephonatory set
        -- else its controls'; and its first frame standing there, as a singer stands ready before the piece begins.
        Begun from the voice's own rest, its muscles brought the folds to a phrase's first pitch only once its breath
        had begun (research/VOCALWIND_DEEPER_MODELS.md, 1.13).) */
    fn step_asked(&mut self) -> ([f64; NUM_PARAMS], Vec<f64>) {
        let dt = self.frame as f64 / self.rate;
        let first = !std::mem::replace(&mut self.asked_once, true);
        let at = self.stepping_at();
        let now = self.phrases.iter().rev().find(|p| p.start <= at && at < p.start + p.length).map(|p| p.start);
        if let Some((start, t_s, _)) = self.sung.take().filter(|(start, ..)| now != Some(*start)) {
            if let Some(k) = self.phrases.iter().position(|p| p.start == start) {
                let p = self.phrases.remove(k);
                self.left_at(&p.making, p.taken.as_ref(), t_s);
                self.phrases.insert(k, p);
            }
        }
        self.phrases.retain(|p| at < p.start + p.length);
        if let Some(k) = self.phrases.iter().rposition(|p| p.start <= at).filter(|k| self.phrases[*k].taken.is_none()) {
            let from = self.standing(at - dt - self.phrases[k].start);
            let curves = self.phrase_curves(&self.phrases[k].making, Some(&from));
            let p = &mut self.phrases[k];
            p.curves = curves.expect("a phrase laid once is laid again");
            p.taken = Some(from);
        }
        if let Some(p) = self.phrases.iter().rev().find(|p| p.start <= at) {
            self.sung = Some((p.start, at - p.start, p.following));
            let mapped = |k: usize| p.vowels.get(k).copied().flatten();
            self.vowel_asked = p.making.score.vowels_at(at - p.start).map_or_else(Default::default, |(before, now, share)| v24::masses::VowelSung { from: before.and_then(mapped), to: mapped(now), share });
            let (t, g) = v24::gestural::params_at(&p.curves, at - p.start);
            let tract: [f64; NUM_PARAMS] = std::array::from_fn(|j| t[j]);
            self.walls = self.walls.map(|_| std::array::from_fn(|m| t.get(NUM_PARAMS + m).copied().unwrap_or(0.0)));
            for (now, v) in self.tract_now.iter_mut().zip(&tract) {
                now.hold(*v);
            }
            for (j, v) in g.iter().enumerate() {
                if j != FREQUENCY && j != PRESSURE {
                    self.glottis_now[j].hold(*v);
                }
            }
            self.pressure_now.hold(g[PRESSURE]);
            self.pitch_now.hold(midi_of(g[FREQUENCY]));
            return (tract, g);
        }
        self.vowel_asked = v24::masses::VowelSung::default();
        self.walls = self.walls.map(|_| [0.0; NUM_MUSCLED]);
        let (target, glottis_target) = self.targets();
        let c = &self.controls;
        let mut tract = [0.0; NUM_PARAMS];
        for j in 0..NUM_PARAMS {
            tract[j] = self.tract_now[j].toward(target[j], c.tau_s, dt);
        }
        let mut g = vec![0.0; glottis_target.len()];
        for (j, v) in glottis_target.iter().enumerate() {
            if j != FREQUENCY && j != PRESSURE {
                g[j] = self.glottis_now[j].toward(*v, c.tau_s, dt);
            }
        }
        let want = if c.sounding { c.pressure_dpa } else { 0.0 };
        g[PRESSURE] = self.pressure_now.toward(want, c.ramp_s, dt);
        let phase = (self.vibrato_phase + std::f64::consts::TAU * c.vibrato_hz * dt) % std::f64::consts::TAU;
        let vibrato = if c.vibrato_hz > 0.0 && phase.is_finite() && c.vibrato_cents.is_finite() {
            self.vibrato_phase = phase;
            c.vibrato_cents / crate::parting::CENTS_ST * phase.sin()
        } else {
            self.vibrato_phase = 0.0;
            0.0
        };
        let pitch = self.phrases.iter().filter(|p| p.start > at).min_by(|a, b| a.start.total_cmp(&b.start)).map_or(c.pitch, |p| midi_of(p.first_hz));
        if first {
            self.pitch_now.hold(pitch);
        }
        g[FREQUENCY] = hz(self.pitch_now.toward(pitch, F0_TIME_CONSTANT_S, dt) + vibrato);
        (tract, g)
    }

    /// `n` samples, made as needed; read, each second of them.
    pub fn pull(&mut self, n: usize) -> Vec<f32> {
        let t0 = Instant::now();
        let made = self.make(n);
        self.window.busy += t0.elapsed().as_secs_f64();
        self.window.sound += n as f64 / self.rate;
        self.clock_s += n as f64 / self.rate;
        if self.window.sound >= 1.0 {
            self.read();
        }
        made
    }

    /// The second's reading (above); where its steps are its own, those it asks for.
    fn read(&mut self) {
        let (wall, me) = (self.window.began.elapsed().as_secs_f64(), counters::thread_id());
        let mut threads: Vec<Share> = counters::threads()
            .iter()
            .map(|t| {
                let before = self.window.threads.iter().find(|b| b.id == t.id).map(|b| b.counts).unwrap_or_default();
                let c = t.counts.since(&before);
                let name = if t.id == me { "acoustics".to_string() } else { t.name.clone() };
                Share { name, core: (c.levels[0].time_ns + c.levels[1].time_ns) as f64 * 1e-9 / wall.max(1e-9), performance: c.performance_share() }
            })
            .collect();
        threads.sort_by(|a, b| (a.name != "acoustics", &a.name).cmp(&(b.name != "acoustics", &b.name)));
        let pace = self.window.sound / self.window.busy.max(1e-9);
        let steps = self.oversampling();
        if let Some(a) = &mut self.engine.auto {
            a.wanted = wanted(1.0 / pace, steps);
            a.at_once = pace < 1.0;
        }
        self.reading = Some(Reading { pace, steps, threads });
        self.window = Window::new();
    }

    /**
        Its steps a sample changed to those its reading asks for, at a silence, or at once where it has fallen behind: the
        synthesizer and its threads made again, the tube from rest. */
    // (Its new engine's first sample where the sound made so far ends: nothing is held made at a change.)
    fn change(&mut self) {
        let silent = !self.controls.sounding && self.pressure_now.f[0] < 1.0;
        let Some(a) = &self.engine.auto else { return };
        if a.wanted == self.engine.synth.oversampling() || !(silent || a.at_once) {
            return;
        }
        let Some(mut a) = self.engine.auto.take() else { return };
        a.at_once = false;
        let mut synth = Box::new(v24::synth::Synthesizer::new(a.glottis.clone(), v24::tds::TdsModel::new()));
        synth.tds.options.solver = a.solver;
        synth.set_oversampling(a.wanted);
        let pipeline = v24::pipeline::Pipeline::new(&a.tract, &synth, a.workers, a.lookahead);
        self.engine = Engine { synth, pipeline, sent: 0, queued: VecDeque::new(), auto: Some(a) };
        self.origin_s = self.sound_s;
        self.started = false;
        self.window = Window::new();
    }

    /*
        Frames asked for `lookahead` ahead of the one heard.

        (The first frame only sets where the synthesis starts, as VocalTractLab's does.)

        (the vowel its folds' map is read at, the frame's own)

        (Its folds' jitter the share of this frame's pitch it is asked, where none is set by itself.)

        (its folds' control after the frame, where traced: `trace_to`)

        (The safety net (13 November 2026, include the temporary safety mechanism): a model gone unstable -- its
        pressures far beyond its breath's, or its sound not finite -- started again from rest at once, the frame
        silent, and said (`unstable`). This protects the VocalTractLab 2.4 network,
        which keeps no account of its energy. The original cases involved its glottis held
        wide open, or a fricative, under a strong flow at 144 and 192 kHz -- are mended
        (v24::tds::Options::passive_bernoulli), and it is kept there for whatever else.
        Under the passive core -- VocalWind, VocalFork -- there is none (the owner's decision, 5 December 2026: a
        runaway is made impossible there, so that nothing need catch one). That core's every step keeps its energy's account to rounding; what it is given comes from the lungs,
        whose pressure is what they are asked, and from its walls, and no wall presses or pulls harder than
        its articulator can (v24::passive `hold_wall`, `carry_wall`; research/VOCALWIND_DEEPER_MODELS.md, 7).
        So nothing in it runs away, and nothing in it is watched, silenced or started again: from 13 November
        to 5 December 2026 the net stood here too, on the air's own stiffness from 21 November, and was itself
        a hole in the sound where it took a lawful pressure for a runaway (the Missa Automatica's Kyrie: its
        four singers started again 42 times in 2:46).)
        */
    fn make(&mut self, n: usize) -> Vec<f32> {
        let frame = self.frame;
        let mut out = [0.0; 256];
        while self.buffer.len() < n {
            if self.engine.queued.len() as u64 <= self.lookahead {
                let (t, g) = self.step();
                let vowel = self.vowel_asked;
                let Engine { pipeline, sent, queued, .. } = &mut self.engine;
                let asked: Vec<f64> = t.iter().copied().chain(self.walls.into_iter().flatten()).collect();
                pipeline.send(&asked, &g, if *sent == 0 { 0 } else { frame });
                *sent += 1;
                queued.push_back((g[FREQUENCY], g[PRESSURE], vowel, self.sung.is_some_and(|(_, _, following)| following)));
                continue;
            }
            let made = if self.started { frame } else { 0 };
            if self.started && self.buffer.is_empty() {
                self.change();
                if !self.started {
                    continue;
                }
            }
            let Engine { synth, pipeline, queued, .. } = &mut self.engine;
            let (f0, pressure, vowel, following) = queued.pop_front().expect("a frame's glottis");
            if let Some(m) = synth.glottis.masses.as_mut() {
                m.vowel = vowel;
                m.following = following;
            }
            if let (Some(share), None) = (self.jitter_share, self.controls.statics[v24::glottis::JITTER]) {
                synth.glottis.statics[v24::glottis::JITTER].x = share * f0;
            }
            if made > 0 {
                synth.add_records(&mut out[..made], pipeline);
            }
            if let Some(t) = pipeline.heard() {
                self.heard = Some(Heard { areas: t.area_cm2.to_vec(), lengths: t.length_cm.to_vec(), f0, pressure });
            }
            if let (Some(file), Some(masses)) = (self.trace.as_mut(), synth.glottis.masses.as_ref()) {
                use std::io::Write;
                let at = self.sound_s + made as f64 / self.rate;
                let line: Vec<String> = [at, f0, pressure].iter().chain(masses.traced().iter()).map(|x| x.to_string()).collect();
                writeln!(file, "{}", line.join("\t")).and_then(|_| file.flush()).expect("the trace written");
            }
            if synth.passive.is_none() {
                let bound_dpa = unstable_beyond_dpa(self.controls.pressure_dpa.max(self.sung_most_dpa));
                let inside = (0..v24::tube::NUM_SECTIONS).all(|i| synth.section_pressure(i).abs() <= bound_dpa);
                if !inside || out[..made].iter().any(|x| !x.is_finite()) {
                    out[..made].iter_mut().for_each(|x| *x = 0.0);
                    self.unstable = (self.unstable.0 + 1, self.sound_s);
                    synth.reset();
                }
            }
            self.sound_s += made as f64 / self.rate;
            self.started = true;
            self.buffer.extend(out[..made].iter().map(|x| *x as f32));
        }
        self.buffer.drain(..n).collect()
    }
}

#[cfg(test)]
mod tests {
    use super::{pressure_tier, wanted, Approach, Gesture, F0_TIME_CONSTANT_S};

    /**
        A fifth-order critically damped step from rest, from 0 toward 1: what VocalTractLab's `param_curve` makes of one
        target (its c0 -1, each c_k c_{k-1}/(k tau)). */
    fn step_response(t: f64, tau_s: f64) -> f64 {
        let u = t / tau_s;
        1.0 - (-u).exp() * (1.0 + u + u * u / 2.0 + u * u * u / 6.0 + u * u * u * u / 24.0)
    }

    /**
        The dial's controls approached as a score's targets are: a step from rest the engine's step response, frame by
        frame; a target held over many frames the same as one gesture over them all; half made at the engine's own time
        to half (v24::gestural::time_to_step_response_value_s, to its twentieth of a time constant); none at once. */
    /*
        (Moved on by a new target in mid-course, frame by frame or in one gesture: the same.)

        (Each derivative to a billionth of a unit step's own size at that order, 1/tau^d.)

        (Half made where the engine's own reckoning says.)

        (A slower target takes the derivatives down by the ratio of the time constants, as the engine's does.)

        (None: at once.) */
    #[test]
    fn the_dials_controls_approached_as_a_scores_targets() {
        let dt = 120.0 / 48000.0;
        let mut x = Approach::at(0.0);
        for i in 1..=200 {
            let v = x.toward(1.0, F0_TIME_CONSTANT_S, dt);
            assert!((v - step_response(i as f64 * dt, F0_TIME_CONSTANT_S)).abs() < 1e-12, "frame {i}: {v}");
        }
        let (mut a, mut b) = (Approach::at(0.0), Approach::at(0.0));
        for _ in 0..8 {
            a.toward(1.0, 0.01, dt);
            b.toward(1.0, 0.01, dt);
        }
        for _ in 0..40 {
            a.toward(0.3, 0.01, dt);
        }
        b.toward(0.3, 0.01, 40.0 * dt);
        assert!((0..5).all(|d| (a.f[d] - b.f[d]).abs() <= 1e-9 * 0.01f64.powi(-(d as i32))), "{:?} {:?}", a.f, b.f);
        let half = crate::v24::gestural::time_to_step_response_value_s(0.5, F0_TIME_CONSTANT_S);
        assert!((step_response(half, F0_TIME_CONSTANT_S) - 0.5).abs() < 0.03 && (half - 0.0915).abs() < 0.001, "{half}");
        let mut c = Approach::at(0.0);
        c.toward(1.0, 0.01, dt);
        let before = c.f;
        c.toward(1.0, 0.02, 0.0);
        assert!((c.f[1] - before[1] * 0.5).abs() < 1e-9 * before[1].abs() && (c.f[4] - before[4] / 16.0).abs() < 1e-9 * before[4].abs());
        assert_eq!(c.toward(5.0, 0.0, dt), 5.0);
        assert_eq!(c.f, [5.0, 0.0, 0.0, 0.0, 0.0]);
    }

    /** Every repeated start is independent. A change of pressure changes the sound and leaves no motion in the next stream. */
    #[test]
    fn the_same_model_at_rest_gives_the_same_samples() {
        use crate::blend::{synthesis_home, voices_file, Voices};
        use crate::v24::{speaker::Speaker, tds::Solver};
        use super::LiveVoice;
        let file = Voices::read(&voices_file()).unwrap().file(&synthesis_home(), "JD2").unwrap();
        if !std::path::Path::new(&file).exists() {
            eprintln!("skipped: JD2's speaker file is not on this machine ({file})");
            return;
        }
        let speaker = Speaker::read(&file).unwrap();
        let play = |mut v: LiveVoice, dpa| {
            v.controls.vowel = "i".into();
            v.controls.glottis = "modal".into();
            v.controls.pitch = 60.;
            v.controls.pressure_dpa = dpa;
            v.controls.sounding = true;
            let sound = v.pull(crate::v24::synth::NUM_CHUNK_SAMPLES * 48);
            assert!(sound.iter().all(|x| x.is_finite()) && sound.iter().any(|x| *x != 0.));
            (v.oversampling(), sound.into_iter().map(f32::to_bits).collect::<Vec<_>>())
        };
        let (t, g) = (&speaker.tract, &speaker.glottis);
        let start = LiveVoice::repeated_vocalwind(t, g, &[], 1, Solver::Envelope, 1, 4, 48);
        let first = play(start(), 8000.);
        assert_ne!(first, play(start(), 12000.));
        assert_eq!(first, play(start(), 8000.));
        assert_eq!(first, play(LiveVoice::new_vocalwind(t.clone(), g.clone(), &[], 1, Solver::Envelope, 1, 4), 8000.));
    }

    /**
        VocalWind's glottis takes the lung pressure it is given beyond 2.4's range (16,000 dPa in the speaker files): JD2
        on /a/ at C3 at 24,000 dPa louder than at 16,000; 2.4's own glottis holds both at 16,000, at one level once its
        breath has risen. */
    #[test]
    fn vocalwind_takes_pressures_beyond_24s_range() {
        use crate::blend::{synthesis_home, voices_file, Voices};
        use crate::v24;
        let file = Voices::read(&voices_file()).unwrap().file(&synthesis_home(), "JD2").unwrap();
        if !std::path::Path::new(&file).exists() {
            eprintln!("skipped: JD2's speaker file is not on this machine ({file})");
            return;
        }
        let speaker = v24::speaker::Speaker::read(&file).unwrap();
        let sung = |vocalwind: bool, dpa: f64| -> Vec<f32> {
            let (t, g) = (speaker.tract.clone(), speaker.glottis.clone());
            let mut voice = if vocalwind { super::LiveVoice::new_vocalwind(t, g, &[], 1, v24::tds::Solver::Envelope, 1, 4) } else { super::LiveVoice::new24(t, g, 1, v24::tds::Solver::Envelope, 1, 4) };
            voice.controls.vowel = "a".into();
            voice.controls.glottis = "modal".into();
            voice.controls.pitch = 48.0;
            voice.controls.pressure_dpa = dpa;
            voice.controls.sounding = true;
            voice.pull(28800)
        };
        let level = |x: &[f32]| 10.0 * (x[19200..].iter().map(|v| (*v as f64).powi(2)).sum::<f64>() / 9600.0).log10();
        let (loud, louder) = (sung(true, 16000.0), sung(true, 24000.0));
        assert!(level(&louder) - level(&loud) > 3.0, "VocalWind: {:.2} dB at 16,000 dPa, {:.2} at 24,000", level(&loud), level(&louder));
        let (held, asked) = (sung(false, 16000.0), sung(false, 24000.0));
        assert!((level(&asked) - level(&held)).abs() < 0.05, "2.4: {:.3} dB at 16,000 dPa, {:.3} at 24,000", level(&held), level(&asked));
    }

    /**
        A voice at full scale is not a model gone unstable: JD2 on /a/ at C#4 at 50,000 dPa (a singer's beyond fff there)
        sounds through, never started again, its peaks beyond full scale (until 15 November 2026 the safety net took them
        for an unstable model and silenced the note but for its noise). */
    /*
        (And the net reads VocalWind's own pressures, the lungs' under the folds, where 2.4's network, which VocalWind
        leaves unstepped, stands at rest.) */
    #[test]
    fn a_voice_at_full_scale_sounds_through() {
        use crate::blend::{synthesis_home, voices_file, Voices};
        use crate::v24;
        let file = Voices::read(&voices_file()).unwrap().file(&synthesis_home(), "JD2").unwrap();
        if !std::path::Path::new(&file).exists() {
            eprintln!("skipped: JD2's speaker file is not on this machine ({file})");
            return;
        }
        let speaker = v24::speaker::Speaker::read(&file).unwrap();
        let mut voice = super::LiveVoice::new_vocalwind(speaker.tract, speaker.glottis, &[], 1, v24::tds::Solver::Envelope, 1, 4);
        voice.controls.vowel = "a".into();
        voice.controls.glottis = "modal".into();
        voice.controls.pitch = 61.0;
        voice.controls.pressure_dpa = 50000.0;
        voice.controls.sounding = true;
        let sung = voice.pull(28800);
        let peak = sung[14400..].iter().fold(0f32, |m, v| m.max(v.abs()));
        let level = 10.0 * (sung[14400..].iter().map(|v| (*v as f64).powi(2)).sum::<f64>() / 14400.0).log10();
        assert_eq!(voice.unstable.0, 0, "started again {} times, the last at {:.3} s", voice.unstable.0, voice.unstable.1);
        assert!(peak > 1.0 && level > -12.0, "its peak {peak:.2}, its level {level:.2} dBFS");
        let synth = &voice.engine.synth;
        let (own, rest) = (synth.section_pressure(v24::tube::LAST_TRACHEA_SECTION), synth.tds.section_pressure(v24::tube::LAST_TRACHEA_SECTION));
        assert!(own > 0.0 && rest == 0.0, "under the folds: {own:.0} dPa read, 2.4's network {rest:.0}");
    }

    /// A phrase sung with its flutter asked has that flutter through its whole score; none asked, its speaker's own.
    #[test]
    fn a_sung_phrase_takes_the_flutter_it_is_asked() {
        use crate::blend::{synthesis_home, voices_file, Voices};
        use crate::v24;
        let file = Voices::read(&voices_file()).unwrap().file(&synthesis_home(), "JD2").unwrap();
        if !std::path::Path::new(&file).exists() {
            eprintln!("skipped: {file} is not there");
            return;
        }
        let flutter = |asked: Option<f64>| -> Vec<f64> {
            let speaker = v24::speaker::Speaker::read(&file).unwrap();
            let mut voice = super::LiveVoice::new24(speaker.tract, speaker.glottis, 1, v24::tds::Solver::Envelope, 1, 4);
            voice.sing(1.0, &[("a".to_string(), 0.5, 1)], &[(0.0, 147.0)], &[(0.0, 8000.0)], 0.0, asked).unwrap();
            voice.phrases[0].curves.glottis[v24::glottis::FLUTTER].clone()
        };
        let (own, none) = (flutter(None), flutter(Some(0.0)));
        assert!(none.iter().all(|x| *x == 0.0), "asked none");
        assert!(own.iter().any(|x| *x > 0.0), "its speaker's own");
        assert_eq!(own.len(), none.len());
    }

    /**
        A phrase's folds opened along it (LiveVoice::sing_with, Folds): none asked, `sing`'s own curves; a gap and a chink
        asked, both edges' gap at the vocal processes and the chink behind them greater by so much where the vowel is
        held; and on a line that rises through the phrase, by the line's value at each moment -- nothing before it
        begins, half of it half way, the whole from its end. */
    /*
        (a curve s seconds into the vowel: the score begins the rules' pause before the phrase, and a led phrase's
        breath's lead before that)

        (its register the line's, from chest to falsetto: none before, half way at the middle, whole after)

        (its breath led, as a singer's is: its lines laid on the phrase's own time as its F0 is, not its lead early --
        the alto's head voice had come 124 ms before her slur up to it, 7 December 2026) */
    #[test]
    fn a_sung_phrase_opens_its_folds_as_asked() {
        use crate::blend::{synthesis_home, voices_file, Voices};
        use crate::v24;
        use crate::v24::glottis::{CHINK_AREA, LOWER_END_X, REGISTER, UPPER_END_X};
        let file = Voices::read(&voices_file()).unwrap().file(&synthesis_home(), "JD2").unwrap();
        if !std::path::Path::new(&file).exists() {
            eprintln!("skipped: {file} is not there");
            return;
        }
        let sung_led = |folds: &super::Folds, lead: Option<f64>| -> [Vec<f64>; 4] {
            let speaker = v24::speaker::Speaker::read(&file).unwrap();
            let mut voice = super::LiveVoice::new24(speaker.tract, speaker.glottis, 1, v24::tds::Solver::Envelope, 1, 4);
            voice.sing_with(1.0, &[("a".to_string(), 2.0, 1)], &[], &[(0.0, 147.0)], &[(0.0, 8000.0)], 0.0, Some(0.0), folds, lead).unwrap();
            let g = &voice.phrases[0].curves.glottis;
            [g[LOWER_END_X].clone(), g[UPPER_END_X].clone(), g[CHINK_AREA].clone(), g[REGISTER].clone()]
        };
        let sung = |folds: &super::Folds| sung_led(folds, None);
        let at_led = |c: &[f64], s: f64, lead: f64| c[((crate::phones::RULES_REACH_24_S + lead + s) * v24::gestural::CURVE_SAMPLING_RATE as f64).round() as usize];
        let at = |c: &[f64], s: f64| at_led(c, s, 0.0);
        const NEAR: f64 = 1e-6;
        let plain = sung(&super::Folds::default());
        assert_eq!(plain, sung(&super::Folds { gap_cm: vec![(0.0, 0.0)], chink_cm2: vec![(0.0, 0.0)], register: vec![(0.0, 0.0)] }), "nothing added: sing's own");
        assert!(plain[3].iter().all(|x| *x == 0.0), "2.4's speakers sing in chest");
        let held = sung(&super::Folds { gap_cm: vec![(0.0, 0.03)], chink_cm2: vec![(0.0, 0.05)], ..Default::default() });
        for (k, more) in [(0, 0.03), (1, 0.03), (2, 0.05)] {
            assert!((at(&held[k], 1.0) - at(&plain[k], 1.0) - more).abs() < NEAR, "curve {k}: {} over {} by other than {more}", at(&held[k], 1.0), at(&plain[k], 1.0));
        }
        let rising = sung(&super::Folds { gap_cm: vec![(0.5, 0.0), (1.5, 0.06)], register: vec![(0.5, 0.0), (1.5, 1.0)], ..Default::default() });
        for (s, more) in [(0.4, 0.0), (1.0, 0.03), (1.6, 0.06)] {
            for k in 0..2 {
                assert!((at(&rising[k], s) - at(&plain[k], s) - more).abs() < NEAR, "edge {k} at {s} s: {} over {} by other than {more}", at(&rising[k], s), at(&plain[k], s));
            }
            assert_eq!(at(&rising[2], s), at(&plain[2], s), "its chink its own");
            assert!((at(&rising[3], s) - more / 0.06).abs() < NEAR, "the register at {s} s: {}", at(&rising[3], s));
        }
        const LEAD: f64 = 0.12;
        let led = sung_led(&super::Folds { gap_cm: vec![(0.5, 0.0), (1.5, 0.06)], register: vec![(0.5, 0.0), (1.5, 1.0)], ..Default::default() }, Some(LEAD));
        for (s, more) in [(0.4, 0.0), (1.0, 0.03), (1.6, 0.06)] {
            assert!((at_led(&led[3], s, LEAD) - more / 0.06).abs() < NEAR, "led: the register at {s} s: {}", at_led(&led[3], s, LEAD));
        }
    }

    /**
        A vowel opened toward a more open one (design H2, LiveVoice::sing_opened and first_resonance): asked no share, a
        held [i]'s tract curves are `sing`'s; asked half the way to [a], each held parameter half way between [i]'s and the
        opened one's; and on VocalWind's network the first resonance rises from [i]'s through the blend to [a]'s. */
    // (each parameter where the vowel is held: three quarters of the way through the phrase)
    #[test]
    fn a_vowel_opened_toward_a_more_open_one() {
        use crate::blend::{synthesis_home, voices_file, Voices};
        use crate::v24;
        let file = Voices::read(&voices_file()).unwrap().file(&synthesis_home(), "W02").unwrap();
        if !std::path::Path::new(&file).exists() {
            eprintln!("skipped: {file} is not there");
            return;
        }
        let held = |opening: Option<(String, f64)>| -> Vec<f64> {
            let speaker = v24::speaker::Speaker::read(&file).unwrap();
            let mut voice = super::LiveVoice::new24(speaker.tract, speaker.glottis, 1, v24::tds::Solver::Envelope, 1, 4);
            voice.sing_opened(1.0, &[("i".to_string(), 1.0, 1)], &[opening], &[(0.0, 587.0)], &[(0.0, 8000.0)], 0.0, Some(0.0)).unwrap();
            let c = &voice.phrases[0].curves.tract;
            c.iter().map(|p| p[p.len() * 3 / 4]).collect()
        };
        let speaker = v24::speaker::Speaker::read(&file).unwrap();
        let mut plain = super::LiveVoice::new24(speaker.tract, speaker.glottis, 1, v24::tds::Solver::Envelope, 1, 4);
        plain.sing(1.0, &[("i".to_string(), 1.0, 1)], &[(0.0, 587.0)], &[(0.0, 8000.0)], 0.0, Some(0.0)).unwrap();
        let unopened: Vec<f64> = plain.phrases[0].curves.tract.iter().map(|p| p[p.len() * 3 / 4]).collect();
        assert_eq!(held(None), unopened, "no opening asked: sing's own");
        assert_eq!(held(Some(("a".to_string(), 0.0))), unopened, "a share of none: sing's own");
        let (half, whole) = (held(Some(("a".to_string(), 0.5))), held(Some(("a".to_string(), 1.0))));
        for (k, ((u, h), w)) in unopened.iter().zip(&half).zip(&whole).enumerate() {
            assert!((h - 0.5 * (u + w)).abs() <= 1e-6 * (1.0 + u.abs() + w.abs()), "parameter {k}: {h} not half way from {u} to {w}");
        }
        let speaker = v24::speaker::Speaker::read(&file).unwrap();
        let wind = super::LiveVoice::new_vocalwind(speaker.tract, speaker.glottis, &["acoustics=vocalwind".to_string()], 1, v24::tds::Solver::Envelope, 1, 4);
        let (i, _) = wind.first_resonance("i", None, None).unwrap();
        let (blend, _) = wind.first_resonance("i", Some(("a", 0.5)), Some(i)).unwrap();
        let (a, _) = wind.first_resonance("a", None, None).unwrap();
        assert!(i < blend && blend < a + 50.0 && i > 250.0 && a < 900.0, "[i] {i:.0} Hz, half way to [a] {blend:.0}, [a] {a:.0}");
    }

    /**
        VocalWind without its turbulence noise where noise=0 is asked: until 16 November 2026 the synthesizer's reset gave
        the passive core its own options back, the noise on whatever was asked. A held [s] sung with its noise and without,
        the voice mended as every voice that sounds is (vtl-stream's `mended=1`): unmended, VocalTractLab's sampling of
        a cut in a point (`surface::is_line`) has one cross-section behind the incisors 1.73 or 1.38 cm2 at postures a
        rounding apart -- each change a pulse in the silence while what such a contact cuts off was taken as air its
        walls swept out (until 5 December 2026: `v24::passive`,
        `a_tongues_side_crossing_the_rule_leaves_no_pulse_at_the_lips`). */
    #[test]
    fn vocalwind_without_its_noise_where_asked() {
        use crate::blend::{synthesis_home, voices_file, Voices};
        use crate::v24;
        let file = Voices::read(&voices_file()).unwrap().file(&synthesis_home(), "JD2").unwrap();
        if !std::path::Path::new(&file).exists() {
            eprintln!("skipped: {file} is not there");
            return;
        }
        let rms = |switches: &[String]| -> f64 {
            let mut speaker = v24::speaker::Speaker::read(&file).unwrap();
            speaker.tract.mended = true;
            speaker.glottis.mended = true;
            let mut voice = super::LiveVoice::new_vocalwind(speaker.tract, speaker.glottis, switches, 1, v24::tds::Solver::Envelope, 1, 4);
            voice.sing(0.5, &[("s".to_string(), 0.6, 1)], &[(0.0, 120.0)], &[(0.0, 8000.0)], 0.0, None).unwrap();
            let x = voice.pull(57600);
            let held = &x[33600..48000];
            (held.iter().map(|v| (*v as f64).powi(2)).sum::<f64>() / held.len() as f64).sqrt()
        };
        let (with, without) = (rms(&[]), rms(&["noise=0".to_string()]));
        assert!(with > 0.0 && without < 1e-2 * with, "an [s] with its noise {with:.3e}, without {without:.3e}");
    }

    /**
        VocalWind's glottis takes the pitch it is given beyond 2.4's range (40 to 600 Hz): W02 on /a/ at G5 sounds at G5,
        its fundamental there far over anything at 600 Hz; 2.4's own glottis holds it at 600 Hz. */
    // (A frequency's power in the last 0.3 s, Hann-windowed: the DFT at that one frequency.)
    #[test]
    fn vocalwind_sings_above_24s_600_hz() {
        use crate::blend::{synthesis_home, voices_file, Voices};
        use crate::v24;
        let file = Voices::read(&voices_file()).unwrap().file(&synthesis_home(), "W02").unwrap();
        if !std::path::Path::new(&file).exists() {
            eprintln!("skipped: W02's speaker file is not on this machine ({file})");
            return;
        }
        let speaker = v24::speaker::Speaker::read(&file).unwrap();
        let sung = |vocalwind: bool| -> Vec<f32> {
            let (t, g) = (speaker.tract.clone(), speaker.glottis.clone());
            let mut voice = if vocalwind { super::LiveVoice::new_vocalwind(t, g, &[], 1, v24::tds::Solver::Envelope, 1, 4) } else { super::LiveVoice::new24(t, g, 1, v24::tds::Solver::Envelope, 1, 4) };
            voice.controls.vowel = "a".into();
            voice.controls.glottis = "modal".into();
            voice.controls.pitch = 79.0;
            voice.controls.pressure_dpa = 16000.0;
            voice.controls.sounding = true;
            voice.pull(28800)
        };
        let power = |x: &[f32], hz: f64| {
            let tail = &x[x.len() - 14400..];
            let n = tail.len() as f64;
            let (mut re, mut im) = (0.0, 0.0);
            for (i, v) in tail.iter().enumerate() {
                let w = 0.5 * (1.0 - (2.0 * std::f64::consts::PI * i as f64 / (n - 1.0)).cos()) * *v as f64;
                let phase = 2.0 * std::f64::consts::PI * hz * i as f64 / 48000.0;
                re += w * phase.cos();
                im -= w * phase.sin();
            }
            re * re + im * im
        };
        let g5 = 440.0 * 2f64.powf(10.0 / 12.0);
        let (wind, held) = (sung(true), sung(false));
        assert!(power(&wind, g5) > 100.0 * power(&wind, 600.0), "VocalWind: {:.3e} at G5, {:.3e} at 600 Hz", power(&wind, g5), power(&wind, 600.0));
        assert!(power(&held, 600.0) > 100.0 * power(&held, g5), "2.4: {:.3e} at 600 Hz, {:.3e} at G5", power(&held, 600.0), power(&held, g5));
    }

    /// The hold follows a curve only during its directly commanded phrase.
    #[test]
    fn a_moving_reference_ends_with_its_phrase() {
        use crate::blend::{synthesis_home, voices_file, Voices};
        use crate::v24;
        let file = Voices::read(&voices_file()).unwrap().file(&synthesis_home(), "JD2").unwrap();
        let Ok(speaker) = v24::speaker::Speaker::read(&file) else { assert!(!std::path::Path::new(&file).exists()); return };
        let mut voice = super::LiveVoice::new24(speaker.tract, speaker.glottis, 1, v24::tds::Solver::Envelope, 1, 4);
        for (end_hz, tau, following) in [(240., 0., true), (220., 0., false), (240., 0.03, false)] {
            let at = voice.stepping_at() + 0.6;
            let (start, length, _) = voice.sing(at, &[("a".to_owned(), 0.4, 1)], &[(0., 220.), (0.3, end_hz)], &[(0., 8000.)], tau, None).unwrap();
            while voice.stepping_at() < start {
                frame_of(&mut voice);
                assert!(voice.sung.is_none());
            }
            while voice.stepping_at() < start + length {
                frame_of(&mut voice);
                assert_eq!(voice.sung.unwrap().2, following);
            }
            frame_of(&mut voice);
            assert!(voice.sung.is_none());
        }
    }

    /// A physical larynx inherits no periodic pitch drive. Stopping explicit vibrato restores the unbent note.
    #[test]
    fn unmarked_pitch_and_explicit_vibrato() {
        use crate::{blend, v24::{glottis::FLUTTER, masses::FLUTTER_HZ, setup, speaker::Speaker, tds::Solver}};
        let file = blend::Voices::read(&blend::voices_file()).unwrap().file(&blend::synthesis_home(), "W02").unwrap();
        let Ok(mut speaker) = Speaker::read(&file) else { assert!(!std::path::Path::new(&file).exists()); return };
        let args = crate::parting::File::open().unwrap().settings;
        setup::lay_body(&mut speaker, &args, &setup::masses_asked(&args).unwrap(), &file).unwrap();
        assert!(speaker.glottis.shapes.iter().all(|(_, shape)| shape[FLUTTER] == 0.0));
        let mut voice = super::LiveVoice::new24(speaker.tract, speaker.glottis, 1, Solver::Envelope, 1, 1);
        let pitch = voice.step().1;
        assert_eq!(pitch[FLUTTER], 0.0);
        voice.controls.vibrato_cents = crate::parting::CENTS_ST;
        voice.controls.vibrato_hz = FLUTTER_HZ[0];
        assert!(voice.step().1[super::FREQUENCY] > pitch[super::FREQUENCY]);
        for rate in [0.0, f64::NAN] {
            voice.controls.vibrato_hz = rate;
            assert_eq!(voice.step().1[super::FREQUENCY], pitch[super::FREQUENCY]);
        }
    }

    /**
        The live voice's pitch moved on the dial: its F0 approached at the larynx's measured time constant, the vibrato on
        it as set; its pressure at the breath's rise and fall. */
    #[test]
    fn the_dials_pitch_at_the_larynxs_pace() {
        use crate::blend::{synthesis_home, voices_file, Voices};
        use crate::v24;
        let file = Voices::read(&voices_file()).unwrap().file(&synthesis_home(), "JD2").unwrap();
        if !std::path::Path::new(&file).exists() {
            eprintln!("skipped: JD2's speaker file is not on this machine ({file})");
            return;
        }
        let speaker = v24::speaker::Speaker::read(&file).unwrap();
        let mut voice = super::LiveVoice::new24(speaker.tract, speaker.glottis, 1, v24::tds::Solver::Envelope, 1, 4);
        let dt = voice.frame as f64 / voice.rate;
        voice.controls.pitch = 60.0;
        voice.controls.pressure_dpa = 8000.0;
        voice.controls.ramp_s = 0.02;
        voice.controls.sounding = true;
        for _ in 0..400 {
            voice.step();
        }
        let midi = super::midi_of;
        voice.controls.pitch = 67.0;
        for i in 1..=80 {
            let (_, g) = voice.step();
            let want = 60.0 + 7.0 * step_response(i as f64 * dt, F0_TIME_CONSTANT_S);
            assert!((midi(g[super::FREQUENCY]) - want).abs() < 1e-9, "frame {i}: {} for {want}", midi(g[super::FREQUENCY]));
        }
        voice.controls.sounding = false;
        for i in 1..=40 {
            let (_, g) = voice.step();
            let want = 8000.0 * (1.0 - step_response(i as f64 * dt, 0.02));
            assert!((g[super::PRESSURE] - want).abs() < 1e-6, "frame {i}: {} for {want}", g[super::PRESSURE]);
        }
    }

    /**
        The folds set before a phrase, as a singer's larynx is set before the note (research/VOCALWIND_DEEPER_MODELS.md,
        1.13): where no phrase is being sung the voice is asked the next one's first pitch, and its first frame stands
        there -- JD2 given a phrase at 220 Hz 0.6 s on its clock, every frame's F0 220 Hz from its first to its phrase's
        score's start; with none coming, its first frame at its controls' pitch at once, never approached from where the
        voice was made. */
    #[test]
    fn the_folds_are_set_for_the_next_phrase() {
        use crate::blend::{synthesis_home, voices_file, Voices};
        use crate::v24;
        let file = Voices::read(&voices_file()).unwrap().file(&synthesis_home(), "JD2").unwrap();
        if !std::path::Path::new(&file).exists() {
            eprintln!("skipped: JD2's speaker file is not on this machine ({file})");
            return;
        }
        let speaker = v24::speaker::Speaker::read(&file).unwrap();
        let (hz, near_hz) = (220.0, 0.01);
        let mut voice = super::LiveVoice::new24(speaker.tract.clone(), speaker.glottis.clone(), 1, v24::tds::Solver::Envelope, 1, 4);
        let (start, _, _) = voice.sing(0.6, &[("a".to_string(), 0.4, 1)], &[(0.0, hz)], &[(0.0, 8000.0)], 0.0, Some(0.0)).unwrap();
        let dt = voice.frame as f64 / voice.rate;
        for i in 0..(start / dt).floor() as usize {
            let (_, g) = frame_of(&mut voice);
            assert!((g[super::FREQUENCY] - hz).abs() < near_hz, "frame {i}: {} Hz asked before a phrase at {hz}", g[super::FREQUENCY]);
        }
        let mut idle = super::LiveVoice::new24(speaker.tract, speaker.glottis, 1, v24::tds::Solver::Envelope, 1, 4);
        idle.controls.pitch = 50.0;
        let (_, g) = frame_of(&mut idle);
        assert!((g[super::FREQUENCY] - super::hz(50.0)).abs() < near_hz, "its first frame at {} Hz, its controls' {}", g[super::FREQUENCY], super::hz(50.0));
    }

    /**
        A sung consonant is laid as a spoken one where the body's returns are known: its folds stand as far apart as silences
        them while the mouth is shut for a [t], and together again in the vowels beside it; an [s]'s tongue stands at its
        passage from a tenth to nine tenths of it, no wider than a constriction that stands may be
        (languages/rules-2.4.json `closing.closed_area_factor`), where VocalTractLab's rules have let it go before its end; and a phrase
        with no consonant has its folds wait apart for its voice, as a spoken one's do, and is then the same to the bit until its
        breath is let go, when they part to end its voice, as they end a spoken one's. */
    #[test]
    fn a_sung_consonant_is_laid_as_a_spoken_one() {
        use crate::blend::{synthesis_home, voices_file, Voices};
        use crate::parting::Returns;
        use crate::v24;
        use crate::v24::glottis::LOWER_END_X;
        let file = Voices::read(&voices_file()).unwrap().file(&synthesis_home(), "JD2").unwrap();
        if !std::path::Path::new(&file).exists() {
            eprintln!("skipped: JD2's speaker file is not on this machine ({file})");
            return;
        }
        let returns = Returns::of(&[("JD2".to_string(), 1.0)], v24::speaker::Speaker::read(&file).unwrap().glottis.statics[v24::glottis::REST_F0].x).unwrap();
        const VOWEL_S: f64 = 0.4;
        const CONSONANT_S: f64 = 0.14;
        const LEAD_S: f64 = 0.15;
        const DPA: f64 = 8000.0;
        let sung = |answered: bool, consonant: &str| {
            let mut speaker = v24::speaker::Speaker::read(&file).unwrap();
            speaker.triangular.as_ref().expect("JD2's triangular glottis").lay_on(&mut speaker.glottis);
            let mut voice = super::LiveVoice::new24(speaker.tract, speaker.glottis, 1, v24::tds::Solver::Envelope, 1, 4);
            if answered {
                voice.answers(returns.clone());
            }
            let phones = [("a", VOWEL_S), (consonant, CONSONANT_S), ("a", VOWEL_S)].map(|(name, s)| (name.to_string(), s, 1));
            voice.sing_with(1.0, &phones, &[], &[(0.0, 147.0)], &[(0.0, DPA)], 0.0, Some(0.0), &super::Folds::default(), Some(LEAD_S)).unwrap();
            let curves = voice.phrases[0].curves.clone();
            move |s: f64| {
                let (tract, glottis) = v24::gestural::params_at(&curves, crate::phones::RULES_REACH_24_S + LEAD_S + s);
                (tract[..v24::tract::NUM_PARAMS].to_vec(), glottis[LOWER_END_X])
            }
        };
        let (stop, modal) = (sung(true, "t"), sung(true, "a")(VOWEL_S).1);
        let silent = returns.at(1.0).silent_cm;
        let widest = (0..=100).map(|k| stop(VOWEL_S + CONSONANT_S * k as f64 / 100.0).1).fold(f64::MIN, f64::max);
        assert!(widest - modal > 0.95 * silent, "a sung [t]'s folds come {} cm beyond their vowel's, where {silent} silences them", widest - modal);
        for s in [0.5 * VOWEL_S, 1.6 * VOWEL_S + CONSONANT_S] {
            assert!((stop(s).1 - modal).abs() < 1e-3, "at {s} s, in a vowel, its folds stand at {}, modal at {modal}", stop(s).1);
        }
        let mut tract = v24::speaker::Speaker::read(&file).unwrap().tract;
        let mut wider = |answered: bool| {
            let hiss = sung(answered, "s");
            let [begun, held, ended] = [0.1, 0.5, 0.9].map(|share| {
                tract.calculate(&hiss(VOWEL_S + CONSONANT_S * share).0);
                let tube = tract.tube();
                (0..tube.area_cm2.len()).filter(|&i| tube.articulator[i] == v24::tube::Articulator::Tongue).map(|i| tube.area_cm2[i]).fold(f64::MAX, f64::min)
            });
            begun.max(ended) / held
        };
        let (spoken, by_rule, stands) = (wider(true), wider(false), crate::rules::rules24().closing.closed_area_factor);
        assert!(spoken <= stands && by_rule > stands, "an [s]'s passage comes to {spoken} of its width within it as spoken, {by_rule} by the rules: one that stands, to {stands}");
        let (with, without) = (sung(true, "a"), sung(false, "a"));
        let (over_s, at_1) = (2.0 * VOWEL_S + CONSONANT_S, returns.at(1.0));
        let same = |s: f64| with(s) == without(s);
        assert!(with(0.0).1 > modal && without(0.0).1 == modal, "its folds do not wait for its voice");
        let voiced = |s: &f64| *s > 0.5 * VOWEL_S && *s < over_s - at_1.ends_s;
        assert!((0..100).map(|k| 0.01 * k as f64).filter(voiced).all(same), "a phrase of vowels is not the same once its voice is there and before its breath is let go");
        assert!(with(over_s).1 > modal && without(over_s).1 == modal, "the voice is not ended by its folds");
    }

    /**
        A phrase's breath led as asked (research/VOCALWIND_DEEPER_MODELS.md, 1.13): its score begun the rules' least
        pause before its breath, which rises from that lead before its first phone -- JD2's [a] led 0.15 s, its lung
        pressure at its first phone within a hundredth of its line's, none before its lead; on the rules' own lead (four
        of its time constants before a vowel) under half its line's there. */
    #[test]
    fn a_phrases_breath_led_as_asked() {
        use crate::blend::{synthesis_home, voices_file, Voices};
        use crate::phones::RULES_REACH_24_S;
        use crate::v24;
        let file = Voices::read(&voices_file()).unwrap().file(&synthesis_home(), "JD2").unwrap();
        if !std::path::Path::new(&file).exists() {
            eprintln!("skipped: JD2's speaker file is not on this machine ({file})");
            return;
        }
        let speaker = v24::speaker::Speaker::read(&file).unwrap();
        let (at, lead, dpa) = (1.0, 0.15, 8000.0);
        let lungs = |voice: &super::LiveVoice, t: f64| {
            let p = &voice.phrases[0];
            v24::gestural::params_at(&p.curves, t - p.start).1[super::PRESSURE]
        };
        let mut led = super::LiveVoice::new24(speaker.tract.clone(), speaker.glottis.clone(), 1, v24::tds::Solver::Envelope, 1, 4);
        let (start, _, _) = led.sing_with(at, &[("a".to_string(), 0.5, 1)], &[], &[(0.0, 147.0)], &[(0.0, dpa)], 0.0, Some(0.0), &super::Folds::default(), Some(lead)).unwrap();
        assert!((start - (at - RULES_REACH_24_S - lead)).abs() < 1e-12, "its score begun at {start}");
        assert!((lungs(&led, at) - dpa).abs() < dpa / 100.0, "led: {} dPa at its first phone", lungs(&led, at));
        assert!(lungs(&led, at - lead - RULES_REACH_24_S / 2.0) == 0.0, "led: no breath before its lead");
        let mut plain = super::LiveVoice::new24(speaker.tract, speaker.glottis, 1, v24::tds::Solver::Envelope, 1, 4);
        plain.sing(at, &[("a".to_string(), 0.5, 1)], &[(0.0, 147.0)], &[(0.0, dpa)], 0.0, Some(0.0)).unwrap();
        assert!(lungs(&plain, at) < dpa / 2.0, "the rules' lead: {} dPa at its first phone", lungs(&plain, at));
        assert!(led.sing_with(at, &[("a".to_string(), 0.5, 1)], &[], &[(0.0, 147.0)], &[(0.0, dpa)], 0.0, Some(0.0), &super::Folds::default(), Some(-lead)).is_err(), "a lead under nothing refused");
    }

    /**
        A share asked of its folds' jitter: each frame heard has that share of its pitch, a jitter set by itself holds
        over it, and the share let go gives the speaker's own back. */
    // (Men's share, as voices/singing.json has it; a second of sound at each of two pitches.)
    #[test]
    fn its_jitter_a_share_of_its_pitch_where_asked() {
        use crate::blend::{synthesis_home, voices_file, Voices};
        use crate::v24;
        use crate::v24::glottis::JITTER;
        let file = Voices::read(&voices_file()).unwrap().file(&synthesis_home(), "JD2").unwrap();
        if !std::path::Path::new(&file).exists() {
            eprintln!("skipped: JD2's speaker file is not on this machine ({file})");
            return;
        }
        let speaker = v24::speaker::Speaker::read(&file).unwrap();
        let own = speaker.glottis.statics[JITTER].x;
        let mut voice = super::LiveVoice::new24(speaker.tract, speaker.glottis, 1, v24::tds::Solver::Envelope, 1, 4);
        let (share, second) = (0.0196, voice.rate as usize);
        assert!(voice.set_jitter_share(Some(share)));
        voice.controls.pressure_dpa = 8000.0;
        voice.controls.sounding = true;
        for midi in [45.0, 64.0] {
            voice.controls.pitch = midi;
            voice.pull(second);
            let (f0, jitter) = (voice.heard.as_ref().unwrap().f0, voice.glottis24().unwrap().statics[JITTER].x);
            assert!((f0 - 440.0 * 2f64.powf((midi - 69.0) / 12.0)).abs() < 1.0, "at {midi}: {f0} Hz");
            assert!((jitter - share * f0).abs() < 1e-9, "at {f0} Hz: {jitter} percent for {}", share * f0);
        }
        assert!((voice.statics()[JITTER] - share * 440.0 * 2f64.powf((64.0 - 69.0) / 12.0)).abs() < 1e-9, "said among its statics, at the pitch asked");
        assert!(voice.set_static(JITTER, Some(3.0)));
        voice.pull(second / 10);
        assert_eq!(voice.glottis24().unwrap().statics[JITTER].x, 3.0, "a jitter set by itself holds over the share");
        assert!(voice.set_static(JITTER, None));
        voice.pull(second / 10);
        let f0 = voice.heard.as_ref().unwrap().f0;
        assert!((voice.glottis24().unwrap().statics[JITTER].x - share * f0).abs() < 1e-9, "let go, the share's again");
        assert!(voice.set_jitter_share(None));
        voice.pull(second / 10);
        assert_eq!(voice.glottis24().unwrap().statics[JITTER].x, own, "the share let go, the speaker's own");
    }

    /**
        The statics a voice says are those its folds read: the geometric glottis's where it is laid, and, where its
        folds are moved by the air, their own -- the triangular glottis's as its file gives them, every one. */
    #[test]
    fn the_folds_moved_by_the_air_say_their_own_statics() {
        use crate::blend::{synthesis_home, voices_file, Voices};
        use crate::v24;
        let file = Voices::read(&voices_file()).unwrap().file(&synthesis_home(), "JD2").unwrap();
        if !std::path::Path::new(&file).exists() {
            eprintln!("skipped: JD2's speaker file is not on this machine ({file})");
            return;
        }
        let speaker = v24::speaker::Speaker::read(&file).unwrap();
        let laid: Vec<f64> = speaker.glottis.statics.iter().map(|p| p.x).collect();
        assert_eq!(super::LiveVoice::new24(speaker.tract, speaker.glottis, 1, v24::tds::Solver::Envelope, 1, 4).statics(), laid);
        let mut speaker = v24::speaker::Speaker::read(&file).unwrap();
        let triangular = speaker.triangular.take().expect("JD2's triangular glottis");
        triangular.lay_on(&mut speaker.glottis);
        let moved = super::LiveVoice::new24(speaker.tract, speaker.glottis, 1, v24::tds::Solver::Envelope, 1, 4).statics();
        assert_eq!(moved, triangular.masses.statics.to_vec());
        assert_ne!(moved.len(), laid.len(), "the masses' statics are not the laid glottis's");
    }

    /*
        (The rules' tier: none for 0.1 s, a run of phones at 8000 dPa for 1 s, none after; the phrase's first phone 0.1 s
        into the score.)

        A pressure held: the run at it, the rules' none kept.

        A step at 0.4 s: the run cut there, each side at its own, approached with the run's time constant.

        A rise: one gesture, its slope the line's. */
    #[test]
    fn a_phrase_sung_on_its_pressure_line() {
        let g = |d: f64, v: f64| Gesture { duration_s: d, d_val: v, slope: 0.0, s_val: String::new(), tau_s: 0.01, neutral: false };
        let rules = [g(0.1, 0.0), g(1.0, 8000.0), g(0.3, 0.0)];
        let shown = |line: &[(f64, f64)]| pressure_tier(&rules, line, 0.1).iter().map(|g| (g.duration_s, g.d_val, g.slope, g.tau_s)).collect::<Vec<_>>();
        let near = |a: &[(f64, f64, f64, f64)], b: &[(f64, f64, f64, f64)]| {
            a.len() == b.len() && a.iter().zip(b).all(|(x, y)| (x.0 - y.0).abs() < 1e-6 && (x.1 - y.1).abs() < 1e-3 && (x.2 - y.2).abs() < 1e-3 && x.3 == y.3)
        };
        let held = shown(&[(0.0, 9000.0)]);
        assert!(near(&held, &[(0.1, 0.0, 0.0, 0.01), (1.0, 9000.0, 0.0, 0.01), (0.3, 0.0, 0.0, 0.01)]), "{held:?}");
        let stepped = shown(&[(0.0, 6000.0), (0.4, 6000.0), (0.4, 12000.0)]);
        assert!(near(&stepped, &[(0.1, 0.0, 0.0, 0.01), (0.4, 6000.0, 0.0, 0.01), (0.6, 12000.0, 0.0, 0.01), (0.3, 0.0, 0.0, 0.01)]), "{stepped:?}");
        let rising = shown(&[(0.0, 6000.0), (1.0, 10000.0)]);
        assert!(near(&rising, &[(0.1, 0.0, 0.0, 0.01), (1.0, 6000.0, 4000.0, 0.01), (0.3, 0.0, 0.0, 0.01)]), "{rising:?}");
    }

    /**
        One frame of the voice stepped as `make` steps it, its clock moved on by the frame (the frames a phrase is read
        by, without their sound). */
    fn frame_of(voice: &mut super::LiveVoice) -> ([f64; crate::v24::tract::NUM_PARAMS], Vec<f64>) {
        let made = voice.step();
        voice.engine.sent += 1;
        made
    }

    #[test]
    fn glottal_feedback_is_relative_and_releases_on_both_live_and_scored_frames() {
        use crate::blend::{synthesis_home, voices_file, Voices};
        use crate::v24;
        let file = Voices::read(&voices_file()).unwrap().file(&synthesis_home(), "JD2").unwrap();
        if !std::path::Path::new(&file).exists() {
            eprintln!("skipped: {file} is not there");
            return;
        }
        let speaker = v24::speaker::Speaker::read(&file).unwrap();
        for scored in [false, true] {
            let start = || {
                let mut v = super::LiveVoice::new_vocalwind(speaker.tract.clone(), speaker.glottis.clone(), &[], 1, v24::tds::Solver::Envelope, 1, 1);
                v.controls.sounding = true;
                v.controls.pressure_dpa = 8000.0;
                if scored {
                    v.sing(0.1, &[("a".into(), 1.0, 1)], &[(0.0, 130.0)], &[(0.0, 8000.0)], 0.01, Some(0.0)).unwrap();
                }
                v
            };
            let (mut original, mut driven) = (start(), start());
            for (pitch, pressure) in [(1.0, 1.0), (1.03, 0.9), (1.0, 1.0)] {
                driven.controls.pitch_ratio = pitch;
                driven.controls.pressure_ratio = pressure;
                let mut sounded = false;
                for _ in 0..120 {
                    let (tract, mut glottis) = frame_of(&mut original);
                    sounded |= glottis[super::PRESSURE] > 0.0;
                    glottis[super::FREQUENCY] *= pitch;
                    glottis[super::PRESSURE] *= pressure;
                    assert_eq!(frame_of(&mut driven), (tract, glottis));
                }
                assert!(sounded);
            }
        }
    }

    /**
        A phrase laid on a voice standing in another posture is taken up from that posture (4 December 2026: until then
        its first frame was its score's, at rest on its first targets, and the voice jumped there in a frame -- a singer
        idling on an open vowel shut for a [k] in 2.5 ms). JD2 sounding [a] at 8,000 dPa, given [k i]: no parameter of
        the tract moves in the phrase's first frame by more than a hundredth of its way to the score's first target,
        nor its lung pressure, which the score begins at nothing; and half a second on the phrase is its score's own,
        within a thousandth of that way. */
    // (the score as VocalTractLab begins it: at rest on its first targets)
    #[test]
    fn a_phrase_is_taken_up_from_where_the_voice_stands() {
        use crate::blend::{synthesis_home, voices_file, Voices};
        use crate::phones::RULES_REACH_24_S;
        use crate::v24;
        const FIRST_FRAME: f64 = 0.01;
        const SETTLED: f64 = 0.001;
        const SETTLED_S: f64 = 0.5;
        const FAR_CM: f64 = 0.5;
        let file = Voices::read(&voices_file()).unwrap().file(&synthesis_home(), "JD2").unwrap();
        if !std::path::Path::new(&file).exists() {
            eprintln!("skipped: JD2's speaker file is not on this machine ({file})");
            return;
        }
        let speaker = v24::speaker::Speaker::read(&file).unwrap();
        let mut voice = super::LiveVoice::new24(speaker.tract, speaker.glottis, 1, v24::tds::Solver::Envelope, 1, 4);
        let dt = voice.frame as f64 / voice.rate;
        voice.controls.vowel = "a".into();
        voice.controls.pressure_dpa = 8000.0;
        voice.controls.ramp_s = 0.02;
        voice.controls.sounding = true;
        let mut stood = frame_of(&mut voice);
        for _ in 0..400 {
            stood = frame_of(&mut voice);
        }
        let at = voice.stepping_at() + 4.0 * dt + RULES_REACH_24_S;
        let (start, _, late) = voice.sing(at, &[("k".to_string(), 0.08, 1), ("i".to_string(), 0.8, 0)], &[(0.0, 147.0)], &[(0.0, 8000.0)], 0.01, Some(0.0)).unwrap();
        assert_eq!(late, 0.0);
        let rest: Vec<Vec<f64>> = voice.phrases[0].curves.tract.clone();
        let way: Vec<f64> = rest.iter().zip(&stood.0).map(|(curve, stood)| (curve[0] - stood).abs()).collect();
        assert!(way.iter().cloned().fold(0.0, f64::max) > FAR_CM, "the score begins far from where the voice stands: {way:?}");
        assert!(voice.phrases[0].curves.glottis[super::PRESSURE][0] < 1.0, "the score begins its pressure at nothing");
        let mut before = stood.clone();
        while voice.stepping_at() < start {
            before = frame_of(&mut voice);
        }
        let first = frame_of(&mut voice);
        assert!(voice.phrases[0].taken.is_some(), "the phrase's first frame");
        for j in 0..v24::tract::NUM_PARAMS {
            assert!((first.0[j] - before.0[j]).abs() <= FIRST_FRAME * way[j] + 1e-12, "parameter {j}: {} then {}, its way {}", before.0[j], first.0[j], way[j]);
        }
        assert!((first.1[super::PRESSURE] - before.1[super::PRESSURE]).abs() < FIRST_FRAME * before.1[super::PRESSURE], "its pressure {} then {}", before.1[super::PRESSURE], first.1[super::PRESSURE]);
        while voice.stepping_at() < start + SETTLED_S {
            frame_of(&mut voice);
        }
        let (then, now) = (voice.stepping_at() - start, frame_of(&mut voice));
        let own = v24::gestural::params_at(&v24::gestural::Curves { tract: rest, glottis: Vec::new() }, then).0;
        for j in 0..v24::tract::NUM_PARAMS {
            assert!((now.0[j] - own[j]).abs() <= SETTLED * way[j] + 1e-9, "parameter {j} {SETTLED_S} s on: {} for its score's {}", now.0[j], own[j]);
        }
    }

    /**
        A voice leaves a phrase moving as its score had it: where a phrase ends on a phone too short to be reached, the
        frame after it goes on at the pace of the frame before, where until 4 December 2026 it stood still for a frame
        (each approach held at rest). JD2 on [a i], the [i] 30 ms long, the dial quicker than the score so that no pace
        is scaled down (a target slower than the one before it is entered more slowly, VocalTractLab's rule). */
    // (the parameter moving most as the phrase ends)
    #[test]
    fn a_voice_leaves_a_phrase_moving_as_its_score_had_it() {
        use crate::blend::{synthesis_home, voices_file, Voices};
        use crate::phones::RULES_REACH_24_S;
        use crate::v24;
        const QUICK_S: f64 = 0.004;
        const MOVING_CM: f64 = 0.01;
        const PACE_KEPT: f64 = 0.5;
        let file = Voices::read(&voices_file()).unwrap().file(&synthesis_home(), "JD2").unwrap();
        if !std::path::Path::new(&file).exists() {
            eprintln!("skipped: JD2's speaker file is not on this machine ({file})");
            return;
        }
        let speaker = v24::speaker::Speaker::read(&file).unwrap();
        let mut voice = super::LiveVoice::new24(speaker.tract, speaker.glottis, 1, v24::tds::Solver::Envelope, 1, 4);
        let dt = voice.frame as f64 / voice.rate;
        voice.controls.vowel = "a".into();
        voice.controls.tau_s = QUICK_S;
        for _ in 0..40 {
            frame_of(&mut voice);
        }
        let at = voice.stepping_at() + 4.0 * dt + RULES_REACH_24_S;
        let (start, length, _) = voice.sing(at, &[("a".to_string(), 0.3, 1), ("i".to_string(), 0.03, 0)], &[(0.0, 147.0)], &[(0.0, 8000.0)], 0.01, Some(0.0)).unwrap();
        let mut frames = Vec::new();
        while voice.stepping_at() < start + length + 4.0 * dt {
            let at = voice.stepping_at();
            frames.push((at < start + length, frame_of(&mut voice).0));
        }
        let last = frames.iter().rposition(|(sung, _)| *sung).unwrap();
        let pace = |j: usize, i: usize| frames[i].1[j] - frames[i - 1].1[j];
        let j = (0..v24::tract::NUM_PARAMS).max_by(|a, b| pace(*a, last).abs().partial_cmp(&pace(*b, last).abs()).unwrap()).unwrap();
        let (before, after) = (pace(j, last), pace(j, last + 1));
        assert!(before.abs() > MOVING_CM, "the phrase ends moving: parameter {j} by {before} in its last frame");
        assert!((after - before).abs() < PACE_KEPT * before.abs(), "parameter {j}: {before} in the phrase's last frame, {after} in the frame after");
    }

    /**
        Phrases begun on a closure by a voice standing on an open vowel, with no net under them (the owner's decision,
        5 December 2026: a runaway is made impossible, never caught): VocalWind's JD2 silent on [a], given [k a], and closures one upon another, [k p k p a], at a
        loud singer's 24,000 dPa and at four times that. Every sample is finite; no section's pressure, read sample
        by sample, passes the air's own stiffness, rho c^2 -- the rule the net stood on there until 5 December 2026
        --; and the model is never started again. (Until 4 December 2026 the tract shut in a frame and the air in the
        closing passage was squeezed to three and four times that stiffness: the Kyrie's first [k], seven sections at
        2.0e6 to 4.1e6 dPa.) A closure's walls may come to their strength's limit (v24::passive `hold_wall`), the
        sections' pressure then at about the tongue's strength. A single closure's stay at their score: the last
        film of air between the surfaces as they meet is pressed to 3.9e5 dPa, under the tongue's strength, and as
        it opens they are held back by 6e-6 cm3 (measured). Between two closures the air is shut in, and squeezed
        as the second shuts: there they stand off by a hundredth of a cubic centimetre and more (0.014; at four
        times the pressure, 0.074), and are held back by 0.0015 and 0.0031 as it opens. (Until 6 December 2026 the
        walls' motion fell whole on a passage's air where air lay cut off beside it, `PassiveModel::cut_vented`: a
        single closure's walls then stood off by 3.6e-5 cm3 on that film, and two closures' by 0.106 and 0.519.)
        Read every 480 samples, as it was until 5 December 2026, a single closure's walls were never seen at their
        limit, and this test said they never came to it (research/RESEARCH_BACKLOG.md, "A closure's last film is
        squeezed in a frame"). And three cores sing each as one does, to the bit.

        All that of walls laid where the score has them (`flesh=laid`). Moved by their weight, as every voice's are since
        25 December 2026 (v24::flesh), they give the air time to go, or go no further than it lets them: none comes to its
        limit in any of the three, and no section's pressure passes that of the same phrase with its walls laid.

        The samples pulled before the walls are read again: one, so that no wall at its limit goes unread.

        The most a closure's walls stand off their score, or are held back from it, on the film of air between
        the surfaces as they meet or part (cm3); the least they stand off where a closure squeezes the air shut
        in between it and the one before, and the most they are held back as that opens. */
    /*
        -> the sound; the sections' greatest pressure, and the most the walls stood off their score and were held
        back from it (one core's: several cores' main thread holds its own part's alone); the cores it was stepped on */
    #[test]
    fn a_phrase_begun_on_a_closure_squeezes_no_air_past_its_stiffness() {
        use crate::blend::{synthesis_home, voices_file, Voices};
        use crate::v24;
        const LOUD_DPA: f64 = 24000.0;
        const STANDING: usize = 14400;
        const SUNG: usize = 28800;
        const PULLED: usize = 1;
        const CORES: usize = 3;
        const FILM_CM3: f64 = 1e-3;
        const SHUT_IN_CM3: f64 = 0.005;
        const SHUT_IN_BACK_CM3: f64 = 0.01;
        let file = Voices::read(&voices_file()).unwrap().file(&synthesis_home(), "JD2").unwrap();
        if !std::path::Path::new(&file).exists() {
            eprintln!("skipped: JD2's speaker file is not on this machine ({file})");
            return;
        }
        let stiffness = v24::constants::AMBIENT_DENSITY_CGS * v24::constants::SOUND_VELOCITY_CGS * v24::constants::SOUND_VELOCITY_CGS;
        let sing = |phones: &[(&str, f64)], lungs: f64, switches: &[String]| {
            let speaker = v24::speaker::Speaker::read(&file).unwrap();
            let mut voice = super::LiveVoice::new_vocalwind(speaker.tract, speaker.glottis, switches, 1, v24::tds::Solver::Envelope, 1, 4);
            voice.controls.vowel = "a".into();
            voice.pull(STANDING);
            let at = voice.clock_s + 0.25;
            let phones: Vec<(String, f64, u8)> = phones.iter().enumerate().map(|(i, (name, s))| (name.to_string(), *s, u8::from(i == 0))).collect();
            voice.sing(at, &phones, &[(0.0, 147.0)], &[(0.0, lungs)], 0.01, Some(0.0)).unwrap();
            let (mut sung, mut most, mut stood_off, mut held_back) = (Vec::with_capacity(SUNG), 0.0f64, 0.0f64, 0.0f64);
            while sung.len() < SUNG {
                sung.extend(voice.pull(PULLED));
        let synth = &voice.engine.synth;
                most = (0..v24::tube::NUM_SECTIONS).fold(most, |m, i| m.max(synth.section_pressure(i).abs()));
                let (off, back) = synth.passive.as_ref().unwrap().walls_yield();
                (stood_off, held_back) = (stood_off.max(off), held_back.max(back));
            }
            assert_eq!(voice.unstable.0, 0);
            assert!(sung.iter().all(|x| x.is_finite()));
            (sung, most, (stood_off, held_back), voice.cores())
        };
        let several = std::thread::available_parallelism().map_or(1, |n| n.get()) >= CORES;
        let (shared, laid) = ([format!("cores={CORES}")], ["flesh=laid".to_string()]);
        let closure: &[(&str, f64)] = &[("k", 0.08), ("a", 0.3)];
        let closures: &[(&str, f64)] = &[("k", 0.03), ("p", 0.03), ("k", 0.03), ("p", 0.03), ("a", 0.2)];
        for (phones, lungs, shut_in) in [(closure, LOUD_DPA, false), (closures, LOUD_DPA, true), (closures, 4.0 * LOUD_DPA, true)] {
            let (_, most, (stood_off, held_back), _) = sing(phones, lungs, &laid);
            eprintln!("{} phones, the lungs at {lungs} dPa: a section's pressure {most:.3e} dPa at the most; the walls stood off their score by {stood_off:.3e} cm3 and were held back from it by {held_back:.3e}", phones.len());
            assert!(most <= stiffness, "a section's pressure {most:.3e} dPa, the air's own stiffness {stiffness:.3e}");
            assert!(most > lungs.min(LOUD_DPA), "the closure held the lungs' pressure and more: {most:.3e} dPa at the most");
            assert_eq!(stood_off >= SHUT_IN_CM3, shut_in, "the walls stood off their score by {stood_off:.3e} cm3 at the most");
            assert!(shut_in || stood_off <= FILM_CM3, "a single closure's walls stood off their score by {stood_off:.3e} cm3: more than the film between its surfaces");
            assert!(held_back <= if shut_in { SHUT_IN_BACK_CM3 } else { FILM_CM3 }, "the walls were held back from their score by {held_back:.3e} cm3 as a closure opened");
            let (sung, moved, (stood_off, held_back), _) = sing(phones, lungs, &[]);
            eprintln!("moved by their weight: {moved:.3e} dPa, {stood_off:.3e} cm3, {held_back:.3e}");
            assert!(moved <= most && moved > lungs.min(LOUD_DPA), "a section's pressure {moved:.3e} dPa with the walls moved by their weight, {most:.3e} with them laid");
            assert!(stood_off <= FILM_CM3 && held_back <= FILM_CM3, "walls moved by their weight stood off their score by {stood_off:.3e} cm3, and were held back from it by {held_back:.3e}");
            if several {
                let (crewed, _, _, cores) = sing(phones, lungs, &shared);
                assert_eq!(cores, CORES);
                assert!(sung.iter().zip(&crewed).all(|(a, b)| a.to_bits() == b.to_bits()), "{CORES} cores sing it as one does");
            }
        }
    }

    /**
        The model's inputs are numbers (the owner's decision, 5 December 2026, as above): with no net under VocalWind, a control set to
        what is no number -- not a number, or without end either way -- is none given. JD2 singing [a], every control
        then so set at once: every sample finite; set to numbers again, it sings on as loud as before. A static so
        set is refused, and a phrase holding one in any line. */
    #[test]
    fn a_control_that_is_no_number_is_none_given() {
        use crate::blend::{synthesis_home, voices_file, Voices};
        use crate::v24;
        const SECOND: usize = 48000;
        let file = Voices::read(&voices_file()).unwrap().file(&synthesis_home(), "JD2").unwrap();
        if !std::path::Path::new(&file).exists() {
            eprintln!("skipped: JD2's speaker file is not on this machine ({file})");
            return;
        }
        let speaker = v24::speaker::Speaker::read(&file).unwrap();
        let mut voice = super::LiveVoice::new_vocalwind(speaker.tract, speaker.glottis, &[], 1, v24::tds::Solver::Envelope, 1, 4);
        voice.controls.vowel = "a".into();
        voice.controls.pressure_dpa = 8000.0;
        voice.controls.sounding = true;
        let level = |sound: &[f32]| (sound.iter().map(|x| (*x as f64).powi(2)).sum::<f64>() / sound.len() as f64).sqrt();
        voice.pull(SECOND);
        let before = level(&voice.pull(SECOND / 2));
        assert!(before > 0.0);
        let asked = voice.controls.clone();
        for none in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            let c = &mut voice.controls;
            (c.pressure_dpa, c.pitch, c.blend, c.tau_s, c.ramp_s, c.vibrato_hz, c.vibrato_cents) = (none, none, none, none, none, none, none);
            c.tract.iter_mut().chain(c.glottis_values.iter_mut()).for_each(|x| *x = Some(none));
            assert!(voice.pull(SECOND / 4).iter().all(|x| x.is_finite()), "every control {none}");
            assert!(!voice.set_static(0, Some(none)));
        }
        voice.controls = asked;
        voice.pull(SECOND / 2);
        let after = level(&voice.pull(SECOND / 2));
        assert!((after / before - 1.0).abs() < 0.05, "its level {after} once its controls are numbers again, {before} before");
        let at = voice.clock_s + 0.25;
        let phones = [("a".to_string(), 0.3, 1)];
        for none in [f64::NAN, f64::INFINITY] {
            assert!(voice.sing(at, &[("a".to_string(), none, 1)], &[(0.0, 147.0)], &[(0.0, 8000.0)], 0.01, Some(0.0)).is_err());
            assert!(voice.sing(at, &phones, &[(0.0, none)], &[(0.0, 8000.0)], 0.01, Some(0.0)).is_err());
            assert!(voice.sing(at, &phones, &[(0.0, 147.0)], &[(none, 8000.0)], 0.01, Some(0.0)).is_err());
            assert!(voice.sing(none, &phones, &[(0.0, 147.0)], &[(0.0, 8000.0)], 0.01, Some(0.0)).is_err());
            assert!(voice.sing(at, &phones, &[(0.0, 147.0)], &[(0.0, 8000.0)], none, Some(none)).is_err());
        }
        assert!(voice.sing(at, &phones, &[(0.0, 147.0)], &[(0.0, f64::MAX)], 0.01, Some(0.0)).is_ok());
        assert!(voice.pull(SECOND).iter().all(|x| x.is_finite()), "a phrase asked the greatest pressure there is");
    }

    /*
        (As read on the M5: 2.4's order at 3 steps taking 64% of real time stays; at 2, 44%, takes 3.)

        (Above 70% and up to 90% held; above 90%, as many as would take 70%.) */
    #[test]
    fn the_steps_a_reading_asks_for() {
        assert_eq!(wanted(0.64, 3), 3);
        assert_eq!(wanted(0.44, 2), 3);
        assert_eq!(wanted(0.14, 1), 4);
        assert_eq!(wanted(0.85, 4), 4);
        assert_eq!(wanted(0.95, 4), 2);
        assert_eq!(wanted(0.95, 3), 2);
        assert_eq!(wanted(1.6, 2), 1);
        assert_eq!(wanted(1.6, 1), 1);
    }

    /**
        A vowel made for the voice from its speaker's vowel space (vtl-stream's `vowel=[ɨ]`, `place=`): its target, found
        after the speaker's own shapes, kept while its vowels name it. */
    // (Another made for vowel2 keeps the first; a third, the first let go, drops it.)
    #[test]
    fn a_vowel_made_from_the_speakers_space() {
        use crate::blend::{synthesis_home, voices_file, Voices};
        use crate::v24;
        use crate::vowel_space::space;
        let file = Voices::read(&voices_file()).unwrap().file(&synthesis_home(), "JD2").unwrap();
        if !std::path::Path::new(&file).exists() {
            eprintln!("skipped: JD2's speaker file is not on this machine ({file})");
            return;
        }
        let speaker = v24::speaker::Speaker::read(&file).unwrap();
        let sounded = space().of_speaker(&mut speaker.tract.clone()).unwrap();
        let made = sounded.space.at(space().place("ɨ").unwrap());
        let mut voice = super::LiveVoice::new24(speaker.tract, speaker.glottis, 1, v24::tds::Solver::Envelope, 1, 4);
        assert!(!voice.shapes().contains(&"[ɨ]".to_string()));
        voice.make_shape("[ɨ]", made);
        voice.controls.vowel = "[ɨ]".into();
        assert_eq!(voice.targets().0, made);
        voice.make_shape("@3,1,0.5,0", sounded.space.at(crate::vowel_space::Place::new(3.0, 1.0, 0.5)));
        voice.controls.vowel2 = "@3,1,0.5,0".into();
        assert_eq!(voice.made.len(), 2);
        voice.controls.vowel = "i".into();
        voice.make_shape("[æ]", made);
        assert_eq!(voice.made.iter().map(|(n, _)| n.as_str()).collect::<Vec<_>>(), ["@3,1,0.5,0", "[æ]"]);
        assert_eq!(voice.targets().0, voice.shapes.iter().find(|(n, _)| n == "i").unwrap().1);
    }
}
