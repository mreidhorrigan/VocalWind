/*
    VocalTractLab run live: its geometry, the costly part (each frame's cuts through the tract's meshes), made ahead on
    other cores while one thread steps the tube. A frame's tube is a function of its parameters alone -- but where it finds no incisors along its center line:
    there VocalTractLab keeps the last frame's position and, within the frame, holds the areas around it open. A worker
    that makes such a frame assumes what its own tract last held; the frames are taken back in their order, and one made
    on another position than the last frame's is made again on it, so the sound is the sequential synthesis's to the bit
    (examples/v24_bench.rs). Each worker holds its own copy of the vocal tract. A frame whose
    parameters are the last frame's, to the bit, is the last frame's tube again -- its incisors found where they were,
    or the position that frame left kept -- and is not made again: a held shape's articulators settle to fixed values
    within a second, and its geometry, which cost two threads some 0.3 of a core each, then costs nothing. */
use std::collections::{BTreeMap, BTreeSet, VecDeque};
use std::sync::mpsc::{channel, Receiver, Sender};
use std::sync::{Arc, Mutex};
use std::thread::JoinHandle;
use musebots_registry::arithmetic::PAIR;

/// What the pool asks of a version's vocal tract.
pub trait Geometry: Clone + Send + 'static {
    type Tube: Clone + Send + 'static;
    /// This frame's geometry from its parameters.
    fn calculate(&mut self, params: &[f64]);
    /**
        The same as the frame after the frame of `before`'s, where a version tells its cutting planes' own motion
        from its walls' (2.4's: v24::tract::VocalTract::calculate_after) -- a function of the two frames' parameters
        alone, but where either laying finds no incisors. Else `calculate`. */
    fn calculate_after(&mut self, before: &[f64], params: &[f64]) {
        let _ = before;
        self.calculate(params)
    }
    fn tube(&self) -> Self::Tube;
    /// A frame's tube given again for a frame that is the last one's to the bit: nothing has moved in it.
    fn still(tube: &Self::Tube) -> Self::Tube {
        tube.clone()
    }
    /**
        The tube of a frame between two whose geometry was made one after the other, as far from the first to the second as
        `share.1`, the frame before it as far as `share.0`: every measure in a straight line between theirs. */
    fn between(from: &Self::Tube, to: &Self::Tube, share: (f64, f64)) -> Self::Tube;
    /// Where the incisors are taken to be: found this frame, or kept from the last.
    fn incisor_pos_cm(&self) -> f64;
    fn set_incisor_pos_cm(&mut self, pos_cm: f64);
    fn incisors_found(tube: &Self::Tube) -> bool;
    fn tube_incisor_pos_cm(tube: &Self::Tube) -> f64;
}

impl Geometry for crate::v24::tract::VocalTract {
    type Tube = crate::v24::tract::TractTube;
    fn calculate(&mut self, params: &[f64]) {
        crate::v24::tract::VocalTract::calculate(self, params)
    }
    fn calculate_after(&mut self, before: &[f64], params: &[f64]) {
        crate::v24::tract::VocalTract::calculate_after(self, before, params)
    }
    fn tube(&self) -> Self::Tube {
        crate::v24::tract::VocalTract::tube(self)
    }
    /// (its tissue on the planes before is then its own: no plane of it has moved)
    fn still(tube: &Self::Tube) -> Self::Tube {
        let mut t = tube.clone();
        t.held = None;
        t
    }
    fn between(from: &Self::Tube, to: &Self::Tube, share: (f64, f64)) -> Self::Tube {
        to.after(from, share)
    }
    fn incisor_pos_cm(&self) -> f64 {
        self.incisor_pos_cm
    }
    fn set_incisor_pos_cm(&mut self, pos_cm: f64) {
        self.incisor_pos_cm = pos_cm;
    }
    /**
        (in both its layings: its own, and its tissue's on the planes before it -- either shaped by the position
        its tract held where it found none) */
    fn incisors_found(tube: &Self::Tube) -> bool {
        tube.incisor_found && tube.held.as_ref().map_or(true, |held| held.incisor_found)
    }
    fn tube_incisor_pos_cm(tube: &Self::Tube) -> f64 {
        tube.incisor_pos_cm
    }
}

/**
    A frame made: its ticket, its tube, the incisor position its worker's tract held before it, its parameters, and
    those of the frame before it (none for the first). */
type Made<T> = (u64, T, f64, Vec<f64>, Option<Vec<f64>>);
/// A frame asked of a worker: its ticket, its parameters, and those of the frame before it.
type Asked = (u64, Vec<f64>, Option<Vec<f64>>);

/**
    Geometry made ahead on `workers` threads, handed back in the order asked.

    `last_incisor_pos_cm`: The last frame's incisor position, as the sequential synthesis's tract would hold it, and a tract of its own to
    make again a frame made on another.

    `remade`: Frames made again (each on the thread that takes them).

    `last_asked`: The last frame asked for's parameters; the frames asked for that repeat the frame before (not sent), and the
    last tube given, which they are given again; how many so given, and the frames sent to the workers.

    `told`: Whether each frame is made after the frame before it, its cutting planes' own motion told from its walls'
    (`Geometry::calculate_after`): where its tubes go to acoustics that read it, the passive core's
    (v24::synth::Stepper::smooth). Off, as made, each is laid alone -- at half the cost a frame, for 2.4's own
    network, which takes every change for the walls'.

    `every`: One frame in so many is made (all of them, as made); those between are laid between the two made about them
    (`Geometry::between`), so that a frame is had once the next one to be made was asked for (`wants`).

    `frames`: Frames asked for, and given. `making`: the frames asked of the workers and not yet taken from them. `skipped`: the
    last frame asked for, where it is not one to be made. `about`: the two last taken, the later one last. */
pub struct GeometryPool<G: Geometry> {
    senders: Vec<Sender<Asked>>,
    results: Receiver<Made<G::Tube>>,
    handles: Vec<JoinHandle<()>>,
    next_seq: u64,
    next_out: u64,
    ready: BTreeMap<u64, (G::Tube, f64, Vec<f64>, Option<Vec<f64>>)>,
    last_incisor_pos_cm: f64,
    own: G,
    pub remade: u64,
    last_asked: Option<Vec<f64>>,
    repeats: BTreeSet<u64>,
    last_given: Option<G::Tube>,
    pub repeated: u64,
    sent: u64,
    pub told: bool,
    pub every: u64,
    frames: (u64, u64),
    making: VecDeque<u64>,
    skipped: Option<(u64, Vec<f64>)>,
    about: [Option<(u64, G::Tube)>; PAIR],
}

/** The same tract starting each of a series of trials. The first
two terms distinguish the position assumed for the incisors and
the actual tract controls. Where the cutting planes move, include
the preceding controls as well. */
type Request = (u64, Vec<u64>, Option<Vec<u64>>);
type Entry<T> = Arc<Mutex<Option<T>>>;

pub(crate) struct Shapes<T> {
    capacity: usize,
    tubes: Mutex<BTreeMap<Request, Entry<T>>>,
}

impl<T> Shapes<T> {
    pub(crate) fn new(capacity: usize) -> Self {
        Self { capacity, tubes: Mutex::new(BTreeMap::new()) }
    }

    /** A bounded store for one immutable body. Wait for the same
    tube on another worker, keeping all other frames independent.
    Once full, the worker still computes any missing frame. */
    fn entry(&self, incisors: f64, params: &[f64], before: Option<&[f64]>) -> Option<Entry<T>> {
        let bits = |frame: &[f64]| frame.iter().map(|v| v.to_bits()).collect();
        let key = (incisors.to_bits(), bits(params), before.map(bits));
        let mut tubes = self.tubes.lock().unwrap();
        if tubes.len() >= self.capacity {
            return tubes.get(&key).cloned();
        }
        Some(tubes.entry(key).or_default().clone())
    }
}

impl<G: Geometry> GeometryPool<G> {
    pub fn new(tract: &G, workers: usize) -> GeometryPool<G> {
        Self::sharing(tract, workers, None)
    }

    pub(crate) fn sharing(tract: &G, workers: usize, frames: Option<Arc<Shapes<G::Tube>>>) -> GeometryPool<G> {
        let (result_tx, results) = channel();
        let mut senders = Vec::new();
        let mut handles = Vec::new();
        for w in 0..workers.max(1) {
            let (tx, rx) = channel::<Asked>();
            let out = result_tx.clone();
            let shared = frames.clone();
            let mut vt = tract.clone();
            handles.push(
                std::thread::Builder::new()
                    .name(format!("vocal-tract-geometry-{w}"))
                    .spawn(move || {
                        while let Ok((seq, params, before)) = rx.recv() {
                            let counted = crate::tally::Bracket::at(0);
                            let assumed = vt.incisor_pos_cm();
                            let shape = shared.as_ref().and_then(|held| held.entry(assumed, &params, before.as_deref()));
                            let mut entry = shape.as_ref().map(|s| s.lock().unwrap());
                            let tube = match entry.as_deref().and_then(Option::as_ref) {
                                Some(tube) => {
                                    vt.set_incisor_pos_cm(G::tube_incisor_pos_cm(tube));
                                    tube.clone()
                                }
                                None => {
                                    match &before {
                                        Some(before) => vt.calculate_after(before, &params),
                                        None => vt.calculate(&params),
                                    }
                                    let tube = vt.tube();
                                    if let Some(cell) = entry.as_deref_mut() {
                                        *cell = Some(tube.clone());
                                    }
                                    tube
                                }
                            };
                            drop(entry);
                            counted.end(crate::tally::Piece::Geometry, 0);
                            if out.send((seq, tube, assumed, params, before)).is_err() {
                                break;
                            }
                        }
                    })
                    .expect("a geometry thread"),
            );
            senders.push(tx);
        }
        GeometryPool {
            senders,
            results,
            handles,
            next_seq: 0,
            next_out: 0,
            ready: BTreeMap::new(),
            last_incisor_pos_cm: tract.incisor_pos_cm(),
            own: tract.clone(),
            remade: 0,
            last_asked: None,
            repeats: BTreeSet::new(),
            last_given: None,
            repeated: 0,
            sent: 0,
            told: false,
            every: 1,
            frames: (0, 0),
            making: VecDeque::new(),
            skipped: None,
            about: [None, None],
        }
    }

    /// Asks for a frame's geometry: of the workers where it is one to be made.
    pub fn submit(&mut self, params: &[f64]) {
        let frame = self.frames.0;
        self.frames.0 += 1;
        if frame % self.every == 0 {
            self.make(params);
            self.making.push_back(frame);
            self.skipped = None;
        } else {
            self.skipped = Some((frame, params.to_vec()));
        }
    }

    /// No frame will be asked for after the last: it is made whichever it is.
    pub fn end(&mut self) {
        if let Some((frame, params)) = self.skipped.take() {
            self.make(&params);
            self.making.push_back(frame);
        }
    }

    /// Frames asked for and not yet taken.
    pub fn pending(&self) -> u64 {
        self.frames.0 - self.frames.1
    }

    /// Whether the next frame waits for one not asked for yet, the one made after it.
    pub fn wants(&self) -> bool {
        let reached = self.making.back().copied().or(self.about[1].as_ref().map(|(frame, _)| *frame));
        reached.is_none_or(|frame| frame < self.frames.1)
    }

    /// The next frame's tube in order, waiting for what it needs if `wait`; None where it is not made yet or `wants` another.
    pub fn next(&mut self, wait: bool) -> Option<G::Tube> {
        let frame = self.frames.1;
        while self.about[1].as_ref().is_none_or(|(made, _)| *made < frame) {
            let made = *self.making.front()?;
            let tube = self.take(wait)?;
            self.making.pop_front();
            self.about.swap(0, 1);
            self.about[1] = Some((made, tube));
        }
        self.frames.1 += 1;
        let (made, to) = self.about[1].as_ref()?;
        match &self.about[0] {
            Some((since, from)) if made - since > 1 => {
                let share = |frame: u64| (frame - since) as f64 / (made - since) as f64;
                Some(G::between(from, to, (share(frame - 1), share(frame))))
            }
            _ => Some(to.clone()),
        }
    }

    /// Asks the workers for a frame's geometry.
    /*
        (The last frame's parameters again, to the bit: its tube again, given as it is taken.)

        (made after the frame before it, whose parameters go with it, where its planes' motion is to be told:
        Geometry::calculate_after, `told`) */
    fn make(&mut self, params: &[f64]) {
        let seq = self.next_seq;
        self.next_seq += 1;
        let same = |last: &Vec<f64>| last.len() == params.len() && last.iter().zip(params).all(|(a, b)| a.to_bits() == b.to_bits());
        if self.last_asked.as_ref().map_or(false, same) {
            self.repeats.insert(seq);
            return;
        }
        let before = self.last_asked.replace(params.to_vec()).filter(|_| self.told);
        let w = (self.sent % self.senders.len() as u64) as usize;
        self.sent += 1;
        self.senders[w].send((seq, params.to_vec(), before)).expect("a geometry thread");
    }

    /// The next frame's geometry of those asked of the workers, in order: waiting for it if `wait`, else None until it is made.
    /*
        (No incisors found, and its worker's tract held another position than the last frame's: made again on
        that one, as the sequential synthesis makes it.) */
    fn take(&mut self, wait: bool) -> Option<G::Tube> {
        if self.next_out == self.next_seq {
            return None;
        }
        if self.repeats.remove(&self.next_out) {
            self.next_out += 1;
            self.repeated += 1;
            return self.last_given.as_ref().map(G::still);
        }
        loop {
            if let Some((mut t, assumed, params, before)) = self.ready.remove(&self.next_out) {
                self.next_out += 1;
                if !G::incisors_found(&t) && assumed.to_bits() != self.last_incisor_pos_cm.to_bits() {
                    self.own.set_incisor_pos_cm(self.last_incisor_pos_cm);
                    match &before {
                        Some(before) => self.own.calculate_after(before, &params),
                        None => self.own.calculate(&params),
                    }
                    t = self.own.tube();
                    self.remade += 1;
                }
                self.last_incisor_pos_cm = G::tube_incisor_pos_cm(&t);
                self.last_given = Some(t.clone());
                return Some(t);
            }
            let got = if wait { self.results.recv().ok() } else { self.results.try_recv().ok() };
            match got {
                Some((seq, t, assumed, params, before)) => {
                    self.ready.insert(seq, (t, assumed, params, before));
                }
                None => return None,
            }
        }
    }
}

impl<G: Geometry> Drop for GeometryPool<G> {
    fn drop(&mut self) {
        self.senders.clear();
        for h in self.handles.drain(..) {
            let _ = h.join();
        }
    }
}

/**
    A whole passage (each frame its tract's and glottis's parameters, `frame` samples apart) synthesized with its
    geometry made on `workers` other threads, up to `lookahead` frames ahead, each frame's tube and glottis handed to
    `add` with the samples it fills (none for the first, which only sets where the synthesis starts). `told`: each
    frame made after the one before it, for acoustics that read its planes' own motion (`GeometryPool::told`); `every`: one in
    so many of them made (`GeometryPool::every`). */
pub fn render_with<G: Geometry>(tract: &G, frames: &[(Vec<f64>, Vec<f64>)], frame: usize, workers: usize, lookahead: usize, (told, every): (bool, u64), mut add: impl FnMut(&G::Tube, &[f64], &mut [f64])) -> Vec<f64> {
    let mut pool = GeometryPool::new(tract, workers);
    (pool.told, pool.every) = (told, every);
    let mut out = vec![0.0; frames.len().saturating_sub(1) * frame];
    let mut asked = 0;
    for (f, (_, glottis)) in frames.iter().enumerate() {
        while asked < frames.len() && (pool.pending() < lookahead.max(1) as u64 || pool.wants()) {
            pool.submit(&frames[asked].0);
            asked += 1;
            if asked == frames.len() {
                pool.end();
            }
        }
        let geometry = pool.next(true).expect("a frame's geometry");
        let span = if f == 0 { 0..0 } else { (f - 1) * frame..f * frame };
        add(&geometry, glottis, &mut out[span]);
    }
    out
}

/**
    2.4, at the synthesizer's steps a sample: its sequential synthesis's sound (Synthesizer::add_tract a frame at a
    time from this tract), to the bit -- the bringing back to 48 kHz's delay still in it. */
pub fn render_v24(tract: &crate::v24::tract::VocalTract, synth: &mut crate::v24::synth::Synthesizer, frames: &[(Vec<f64>, Vec<f64>)], workers: usize, lookahead: usize) -> Vec<f64> {
    render_v24_jittered(tract, synth, frames, workers, lookahead, None)
}

/**
    The same, its folds' jitter a share of each frame's pitch where asked (`share`, 2.4's percent a hertz:
    v24::setup::Larynx `jitter`), given its glottis before the frame is stepped, as the live voice gives it
    (stream.rs LiveVoice::set_jitter_share). */
pub fn render_v24_jittered(tract: &crate::v24::tract::VocalTract, synth: &mut crate::v24::synth::Synthesizer, frames: &[(Vec<f64>, Vec<f64>)], workers: usize, lookahead: usize, share: Option<f64>) -> Vec<f64> {
    render_v24_trial(tract, synth, frames, workers, lookahead, share, Rendering::default())
}

/**
    One held-vowel trial's geometry, shared by copies of the same voice. Each trial still computes the score and
    every frame's controls. Reuse needs the same starting tract, geometry settings and frame parameters. The
    glottis, its pressure and the acoustic state are always stepped again. No sound is retained.
*/
#[derive(PartialEq)]
pub(crate) struct TrialGeometry {
    tract: Box<crate::v24::tract::VocalTract>,
    shapes: (bool, u64),
    workers: usize,
    params: Vec<Vec<u64>>,
    tubes: Vec<crate::v24::tract::TractTube>,
}

impl TrialGeometry {
    fn matches(&self, tract: &crate::v24::tract::VocalTract, frames: &[(Vec<f64>, Vec<f64>)], workers: usize, shapes: (bool, u64)) -> bool {
        self.workers == workers && self.shapes == shapes && self.params.len() == frames.len() && *self.tract == *tract
            && self.params.iter().zip(frames).all(|(was, (now, _))| was.iter().copied().eq(now.iter().map(|x| x.to_bits())))
    }
}

/** A held-vowel trial may share geometry. A performance may let go
of pitch feedback between the sung parts of a phrase. The underlying
movements of the muscles and the acoustic state continue across it. */
#[derive(Default)]
pub(crate) struct Rendering<'a> {
    pub trial: Option<&'a std::sync::OnceLock<TrialGeometry>>,
    pub singing: Option<&'a dyn Fn(f64) -> bool>,
}

/** Keep the accumulated correction within a sung run. Let it go
on leaving, so the next note starts with the folds as they are. */
fn feedback(held: &mut Option<crate::v24::masses::PitchHold>, singing: bool) {
    if singing != held.is_some() {
        *held = singing.then(Default::default);
    }
}

/// The same rendering with the first geometry of a held-vowel trial available to its later trials.
pub(crate) fn render_v24_trial(
    tract: &crate::v24::tract::VocalTract, synth: &mut crate::v24::synth::Synthesizer, frames: &[(Vec<f64>, Vec<f64>)],
    workers: usize, lookahead: usize, share: Option<f64>, Rendering { trial, singing }: Rendering<'_>,
) -> Vec<f64> {
    use crate::v24::constants::AUDIO_SAMPLING_RATE_HZ;
    use crate::v24::glottis::{FREQUENCY, JITTER};
    use crate::v24::synth::NUM_CHUNK_SAMPLES;
    use crate::v24::tract::TractTube;
    synth.reset();
    let shapes = (synth.stepper.smooth, synth.stepper.shapes_every);
    let singing = singing.filter(|_| synth.glottis.masses.as_ref().is_some_and(|m| m.hold.is_some()));
    let mut samples = 0;
    let mut play = |t: &TractTube, g: &[f64], out: &mut [f64]| {
        if let Some(on_note) = singing {
            let held = &mut synth.glottis.masses.as_mut().unwrap().hold;
            let now = on_note(samples as f64 / f64::from(AUDIO_SAMPLING_RATE_HZ));
            feedback(held, now);
            samples += out.len();
        }
        if let Some(share) = share {
            synth.glottis.statics[JITTER].x = share * g[FREQUENCY];
        }
        synth.add_geometry(t, g, out)
    };
    let Some(trial) = trial.filter(|_| tract.trial_geometry.is_none()) else {
        return render_with(tract, frames, NUM_CHUNK_SAMPLES, workers, lookahead, shapes, play);
    };
    if let Some(previous) = trial.get() {
        if previous.matches(tract, frames, workers, shapes) {
            let mut out = vec![0.0; frames.len().saturating_sub(1) * NUM_CHUNK_SAMPLES];
            for (i, (tube, (_, controls))) in previous.tubes.iter().zip(frames).enumerate() {
                play(tube, controls, &mut out[i.saturating_sub(1) * NUM_CHUNK_SAMPLES..i * NUM_CHUNK_SAMPLES]);
            }
            return out;
        }
        return render_with(tract, frames, NUM_CHUNK_SAMPLES, workers, lookahead, shapes, play);
    }
    let mut tubes = Vec::with_capacity(frames.len());
    let audio = render_with(tract, frames, NUM_CHUNK_SAMPLES, workers, lookahead, shapes, |tube, g, out| {
        tubes.push(tube.clone());
        play(tube, g, out);
    });
    let params = frames.iter().map(|(values, _)| values.iter().map(|x| x.to_bits()).collect()).collect();
    let _ = trial.set(TrialGeometry { tract: Box::new(tract.clone()), shapes, workers, params, tubes });
    audio
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_spoken_interruption_releases_the_last_notes_correction() {
        let mut held = Some(crate::v24::masses::PitchHold { cents: 37. });
        feedback(&mut held, true);
        assert_eq!(held.as_ref().unwrap().cents, 37.);
        feedback(&mut held, false);
        assert!(held.is_none());
        feedback(&mut held, true);
        assert_eq!(held.unwrap().cents, 0.);
    }

    /// Another pressure and a new copy of the voice share only geometry. Changed geometry must take the ordinary path.
    #[test]
    fn held_trials_share_shapes_and_start_the_sound_again() {
        use crate::blend::{synthesis_home, voices_file, Voices};
        use crate::muscles::{self, File};
        use crate::v24::glottis::REST_F0;
        use crate::v24::voice::Voice;
        use std::sync::Arc;

        let file = Voices::read(&voices_file()).unwrap().file(&synthesis_home(), "JD2").unwrap();
        if !std::path::Path::new(&file).exists() {
            eprintln!("skipped: {file} is not there");
            return;
        }
        let settings = File::open().unwrap();
        let mut voice = Voice::asked(&file, &settings.settings).unwrap();
        assert!(settings.lay_on(&[("JD2".into(), 1.0)], &mut voice.speaker.glottis).unwrap());
        let hz = voice.speaker.glottis.statics[REST_F0].x;
        let mut sought = settings.sought;
        sought.vowel_s = sought.read_s;
        let dpa = |i: usize| sought.over_threshold[i] * muscles::threshold_dpa(crate::fold_law::threshold_kpa().unwrap(), 0.0);
        let (_, light) = muscles::held_samples(&voice.clone(), &sought, (hz, 0.0, dpa(0))).unwrap();
        let store = voice.speaker.tract.trial_geometry.as_ref().unwrap();
        let weak = Arc::downgrade(store);
        let first = store.get().unwrap();
        assert!(first.tract.trial_geometry.is_none());
        let mut frames: Vec<_> = first.params.iter().map(|p| (p.iter().map(|&bits| f64::from_bits(bits)).collect::<Vec<_>>(), Vec::new())).collect();
        assert!(first.matches(&first.tract, &frames, first.workers, first.shapes));
        assert!(!first.matches(&first.tract, &frames[1..], first.workers, first.shapes));
        assert!(!first.matches(&first.tract, &frames, first.workers, (!first.shapes.0, first.shapes.1)));
        let mut altered = first.tract.clone();
        altered.incisor_pos_cm += 1.0;
        assert!(!first.matches(&altered, &frames, first.workers, first.shapes));
        altered = first.tract.clone();
        altered.anatomy.lips_width_cm += 1.0;
        assert!(!first.matches(&altered, &frames, first.workers, first.shapes));
        frames[0].0[0] = f64::from_bits(first.params[0][0] ^ 1);
        assert!(!first.matches(&first.tract, &frames, first.workers, first.shapes));
        let next = (hz, 0.0, dpa(1));
        let (heard, samples) = muscles::held_samples(&voice, &sought, next).unwrap();
        assert!(samples != light);
        voice.speaker.tract.trial_geometry = None;
        assert!(weak.upgrade().is_none(), "the last voice releases the geometry");
        let (expected, without) = muscles::held_samples(&voice, &sought, next).unwrap();
        assert_eq!(heard, expected);
        assert_eq!(samples.len(), without.len());
        assert!(samples.iter().zip(&without).all(|(x, y)| x.to_bits() == y.to_bits()));
    }

    /**
        A tract whose tube is its parameter, but for a parameter under zero, where it finds no incisors and its tube is
        the position it holds from the last frame -- as VocalTractLab's areas are shaped by it. */
    #[derive(Clone)]
    struct Toy {
        incisor: f64,
        made: f64,
        found: bool,
    }

    impl Geometry for Toy {
        type Tube = (f64, f64, bool);
        fn calculate(&mut self, params: &[f64]) {
            std::thread::sleep(std::time::Duration::from_micros((params[0].abs() * 7.0) as u64 % 300));
            self.found = params[0] >= 0.0;
            if self.found {
                self.incisor = params[0];
            }
            self.made = self.incisor * 10.0 + params[0];
        }
        fn tube(&self) -> Self::Tube {
            (self.made, self.incisor, self.found)
        }
        fn incisor_pos_cm(&self) -> f64 {
            self.incisor
        }
        fn set_incisor_pos_cm(&mut self, pos_cm: f64) {
            self.incisor = pos_cm;
        }
        fn incisors_found(t: &Self::Tube) -> bool {
            t.2
        }
        fn tube_incisor_pos_cm(t: &Self::Tube) -> f64 {
            t.1
        }
        fn between(from: &Self::Tube, to: &Self::Tube, share: (f64, f64)) -> Self::Tube {
            (from.0 + share.1 * (to.0 - from.0), share.1 - share.0, to.2)
        }
    }

    #[test]
    fn a_repeated_tract_still_follows_the_incisors_and_cutting_planes() {
        let tract = Toy { incisor: 2.5, made: 0., found: false };
        let frames = Arc::new(Shapes::new(3));
        let sing = |parameters: &[f64]| {
            let mut pool = GeometryPool::sharing(&tract, 1, Some(frames.clone()));
            pool.told = true;
            parameters.iter().map(|&p| {
                pool.submit(&[p]);
                pool.next(true).unwrap().0
            }).collect::<Vec<_>>()
        };
        assert_eq!(sing(&[3., -1., 4.]), [33., 29., 44.]);
        assert_eq!(sing(&[3., -1., -2.]), [33., 29., 28.]);
        assert_eq!(sing(&[5., -1., 4.]), [55., 49., 44.]);
        assert_eq!(frames.tubes.lock().unwrap().len(), 3);
        assert!(frames.entry(3., &[-1.], Some(&[3.])).is_some());
        assert!(frames.entry(3., &[-1.], Some(&[4.])).is_none());
        assert!(frames.entry(3., &[-1.], None).is_none());
        assert!(frames.entry(4., &[-1.], Some(&[3.])).is_none());
        assert!(frames.entry(3., &[f64::from_bits((-1f64).to_bits() + 1)], Some(&[3.])).is_none());
    }

    /**
        A shape between two that were laid is where walls going evenly from the one to the other would have it: each measure's
        mean half way; and what the cutting planes did of themselves on the way is shared out over it, so that what is summed
        of them along the frames is what they did in all, and no wall is given any of it. */
    #[test]
    fn a_shape_between_two_shares_out_what_the_planes_did() {
        use crate::blend::{synthesis_home, voices_file, Voices};
        use crate::v24::tube::{Tube, FIRST_PHARYNX_SECTION, NUM_PHARYNX_MOUTH_SECTIONS};
        use crate::v24::{speaker::Speaker, tract::VocalTract};
        const EVERY: usize = 9;
        const PART: f64 = 0.1;
        const NEAR_CM2: f64 = 1e-3;
        let file = Voices::read(&voices_file()).unwrap().file(&synthesis_home(), "JD2").unwrap();
        if !std::path::Path::new(&file).exists() {
            eprintln!("skipped: {file} is not there");
            return;
        }
        let mut tract = Speaker::read(&file).unwrap().tract;
        tract.mended = true;
        let stations: Vec<_> = tract.shapes.iter().step_by(EVERY).map(|(_, shape)| *shape).collect();
        let mut told = 0.0f64;
        for pair in stations.windows(2) {
            let on: Vec<f64> = pair[0].iter().zip(&pair[1]).map(|(a, b)| a + PART * (b - a)).collect();
            tract.calculate(&pair[0]);
            let from = tract.tube();
            tract.calculate_after(&pair[0], &on);
            let to = tract.tube();
            let between = |share| <VocalTract as Geometry>::between(&from, &to, share);
            let (half, whole) = (between((0.0, 0.5)), between((0.5, 1.0)));
            assert!((0..from.area_cm2.len()).all(|s| (half.area_cm2[s] - 0.5 * (from.area_cm2[s] + to.area_cm2[s])).abs() < 1e-12 && whole.area_cm2[s] == to.area_cm2[s]));
            let planes = |tube| {
                let mut laid = Tube::new();
                laid.set_from_tract(tube);
                laid.section[FIRST_PHARYNX_SECTION..FIRST_PHARYNX_SECTION + NUM_PHARYNX_MOUTH_SECTIONS].iter().map(|s| s.anew_cm2).collect::<Vec<f64>>()
            };
            for ((a, b), all) in planes(&half).into_iter().zip(planes(&whole)).zip(planes(&to)) {
                assert!((a + b - all).abs() < NEAR_CM2, "the planes did {all} cm2, and {a} and {b} of it are told");
                told = told.max(all.abs());
            }
        }
        assert!(told > NEAR_CM2, "no plane moved: the test tests nothing");
    }

    /**
        One frame in so many made, the others between: each made one is the sequential's, those between lie on the line
        from the one before them to the one after, as many of its shares apart as there are frames; the last is made
        whichever it is; and every frame is given as soon as those about it are asked for. */
    #[test]
    fn frames_between_those_made_lie_between_them() {
        let params: Vec<f64> = (0..200).map(|k| ((k * k) % 17) as f64).collect();
        let whole: Vec<f64> = params.iter().map(|p| p * 10.0 + p).collect();
        for (every, count) in [(1, 200), (2, 200), (2, 199), (3, 200), (4, 198)] {
            let mut pool = GeometryPool::new(&Toy { incisor: 2.5, made: 0.0, found: false }, 2);
            pool.every = every as u64;
            let mut asked = 0;
            for frame in 0..count {
                while asked < count && pool.wants() {
                    pool.submit(&[params[asked]]);
                    asked += 1;
                    if asked == count {
                        pool.end();
                    }
                }
                assert!(asked <= frame + every, "frame {frame} waited for {asked} to be asked for, one in {every} made");
                let (from, to) = (frame / every * every, (frame.div_ceil(every) * every).min(count - 1));
                let share = if to > from { (frame - from) as f64 / (to - from) as f64 } else { 0.0 };
                let got = pool.next(true).expect("asked for");
                assert!((got.0 - (whole[from] + share * (whole[to] - whole[from]))).abs() < 1e-9, "frame {frame} of {count}, one in {every} made: {got:?}");
            }
            assert!(pool.next(false).is_none() && pool.pending() == 0);
        }
    }

    // (Runs of a frame repeated, after frames with incisors and without: given again, not made.)
    #[test]
    fn frames_without_incisors_come_out_as_the_sequential_ones() {
        let params: Vec<f64> = (0..400).map(|k| if k % 7 == 3 || k % 11 == 5 { -((k % 13) as f64) - 1.0 } else { (k % 17) as f64 }).flat_map(|p| std::iter::repeat(p).take(if p < -5.0 || p == 4.0 { 3 } else { 1 })).collect();
        let mut sequential = Toy { incisor: 2.5, made: 0.0, found: false };
        let expected: Vec<(f64, f64, bool)> = params.iter().map(|p| {
            sequential.calculate(&[*p]);
            sequential.tube()
        }).collect();
        for workers in 1..=4 {
            let mut pool = GeometryPool::new(&Toy { incisor: 2.5, made: 0.0, found: false }, workers);
            let mut got = Vec::new();
            let mut asked = 0;
            while got.len() < params.len() {
                while asked < params.len() && pool.pending() < 8 {
                    pool.submit(&[params[asked]]);
                    asked += 1;
                }
                got.push(pool.next(true).unwrap());
            }
            assert_eq!(got, expected, "{workers} workers");
            if workers > 1 {
                assert!(pool.remade > 0, "no frame was made on a stale position: the test tests nothing");
            }
            assert!(pool.repeated > 0, "no frame was given again: the test tests nothing");
        }
    }
}
