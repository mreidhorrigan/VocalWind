/*
    Where a step's work goes, counted on the engine as it plays (the owner, 23 November 2026: "when we're optimizing for
    speed, we measure performance mainly in instructions, operations, et cetera, because the machine is usually loaded in
    a way that makes clock time not very useful except rarely"). Built with the feature `tally` alone: on one step in
    SAMPLED, each named piece of it is bracketed by its thread's own counts (src/counters.rs: the instructions it retired
    and the cycles it ran, on each kind of core), and an empty bracket beside them gives what a bracket itself costs, to
    be taken off; on every step, each wait's spins are summed. The sums are kept by piece and by part of the network,
    read and cleared by vtl-stream's `counted`. A sampled step's pieces are slower by their brackets, so its waits are
    not counted by bracket (the threads' totals and the spins tell them). Without the feature every bracket is nothing,
    the code as it was; with it, none of the model's arithmetic changes: the same bytes. */

/**
    A step's pieces: the acoustics' thread's own; a part's four stages, whoever steps them; the waits; one core's.

    `Empty`: An empty bracket: what a bracket costs.

    `Front`: The step's record waited for from the front's thread (src/v24/pipeline.rs), and then copied for the crew.

    `GlottisFrom`: The glottis's step before the acoustics' and after it (synth.rs glottis_from, glottis_after).

    `Take`: The noise given the step before's branch currents (each smoothed: TdsModel::take_flows), then its sources stepped
    and posted for the parts.

    `Laid`: A part's stages (passive/parallel.rs).

    `WaitLaid`: What the acoustics' thread waits on, by spins: its neighbours' terms, their flows, the parts' currents, their
    outputs; and a worker's waits: for the step's record, and for each stage it could take (to lay, to correct, to
    solve, to finish).

    `RelaidMoving`: A part's elements laid anew, counted (as a wait's spins) each time its elements are laid: of the pharynx and
    the mouth, and the others.

    `LayTract`: One core's step: the tract laid, the rest laid (the glottis's edge, the joins, the noise's sources), and the
    step on what is laid, in its parts (PassiveModel::step_laid).

    `PartLay`: A part's stages in their pieces (passive/parallel.rs laid, corrected, solved, finished): its tract laid, its
    flows held, its drives, its terms posted and scattered; theirs read and gathered, its pressures corrected; the
    noise added, its flows solved, posted, its currents, its flows scattered, the next step's elements laid ahead;
    theirs read and gathered, its nodes stepped, its outputs. */
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Piece {
    Empty,
    Front,
    Record,
    GlottisFrom,
    GlottisAfter,
    Take,
    Noise,
    Laid,
    Corrected,
    Solved,
    Finished,
    WaitLaid,
    WaitSolved,
    WaitCurrents,
    WaitTotal,
    WaitReady,
    WaitToLay,
    WaitToCorrect,
    WaitToSolve,
    WaitToFinish,
    RelaidMoving,
    RelaidStill,
    LayTract,
    LayRest,
    Held,
    Correct,
    Force,
    Elements,
    Lumped,
    Nodes,
    Joins,
    Flows,
    PartLay,
    PartHold,
    PartTmp,
    PostTerms,
    ScatterTerms,
    ReadTerms,
    GatherTerms,
    PartForce,
    PartNoise,
    PartSolve,
    PostFlows,
    PartCurrents,
    ScatterFlows,
    LayAhead,
    ReadFlows,
    GatherFlows,
    PartFinish,
    Outputs,
}

/// Every piece, in order, with its name as `counted` writes it.
pub const PIECES: [(Piece, &str); 50] = [
    (Piece::Empty, "empty"),
    (Piece::Front, "front"),
    (Piece::Record, "record"),
    (Piece::GlottisFrom, "glottis_from"),
    (Piece::GlottisAfter, "glottis_after"),
    (Piece::Take, "take"),
    (Piece::Noise, "noise"),
    (Piece::Laid, "laid"),
    (Piece::Corrected, "corrected"),
    (Piece::Solved, "solved"),
    (Piece::Finished, "finished"),
    (Piece::WaitLaid, "wait_laid"),
    (Piece::WaitSolved, "wait_solved"),
    (Piece::WaitCurrents, "wait_currents"),
    (Piece::WaitTotal, "wait_total"),
    (Piece::WaitReady, "wait_ready"),
    (Piece::WaitToLay, "wait_to_lay"),
    (Piece::WaitToCorrect, "wait_to_correct"),
    (Piece::WaitToSolve, "wait_to_solve"),
    (Piece::WaitToFinish, "wait_to_finish"),
    (Piece::RelaidMoving, "relaid_moving"),
    (Piece::RelaidStill, "relaid_still"),
    (Piece::LayTract, "lay_tract"),
    (Piece::LayRest, "lay_rest"),
    (Piece::Held, "held"),
    (Piece::Correct, "correct"),
    (Piece::Force, "force"),
    (Piece::Elements, "elements"),
    (Piece::Lumped, "lumped"),
    (Piece::Nodes, "nodes"),
    (Piece::Joins, "joins"),
    (Piece::Flows, "flows"),
    (Piece::PartLay, "part_lay"),
    (Piece::PartHold, "part_hold"),
    (Piece::PartTmp, "part_tmp"),
    (Piece::PostTerms, "post_terms"),
    (Piece::ScatterTerms, "scatter_terms"),
    (Piece::ReadTerms, "read_terms"),
    (Piece::GatherTerms, "gather_terms"),
    (Piece::PartForce, "part_force"),
    (Piece::PartNoise, "part_noise"),
    (Piece::PartSolve, "part_solve"),
    (Piece::PostFlows, "post_flows"),
    (Piece::PartCurrents, "part_currents"),
    (Piece::ScatterFlows, "scatter_flows"),
    (Piece::LayAhead, "lay_ahead"),
    (Piece::ReadFlows, "read_flows"),
    (Piece::GatherFlows, "gather_flows"),
    (Piece::PartFinish, "part_finish"),
    (Piece::Outputs, "outputs"),
];

/// The parts counted apart: the crew's most (parallel.rs RING - 1), and one more.
pub const PARTS: usize = 8;

/**
    One step in this many is bracketed: a prime, so that each of a sample's steps is sampled alike, and rare enough that
    the brackets' own cost (two calls into the kernel each, some microseconds a sampled step) is under a percent of the
    whole. */
pub const SAMPLED: u64 = 1009;

/**
    Every wait's spins (and every count kept as spins, as the elements laid anew), sorted into this many bins: the
    first for none, each after it from a power of four (1 to 3, 4 to 15, ...), the last all from 4^(SPREAD - 2) up --
    whether a wait's mean is its stages' phases, a few spins every step, or a thread off its core now and then,
    thousands at once. */
pub const SPREAD: usize = 8;

/// A bracket about a piece of a sampled step: nothing where the step is not sampled, or without the feature.
pub struct Bracket(#[cfg(feature = "tally")] Option<crate::counters::Counts>);

impl Bracket {
    /// Begun, where this thread's step is sampled (`at`, `step`).
    #[inline(always)]
    pub fn begin() -> Bracket {
        #[cfg(feature = "tally")]
        {
            Bracket(if on::NOW.with(|n| n.get()) { crate::counters::Counts::now() } else { None })
        }
        #[cfg(not(feature = "tally"))]
        {
            Bracket()
        }
    }

    /**
        Begun where step `step` is sampled, whatever this thread's own step (a part's stage, stepped by its worker or by
        the acoustics' thread helping it). */
    #[inline(always)]
    pub fn at(step: u64) -> Bracket {
        #[cfg(feature = "tally")]
        {
            Bracket(if step % SAMPLED == 0 { crate::counters::Counts::now() } else { None })
        }
        #[cfg(not(feature = "tally"))]
        {
            let _ = step;
            Bracket()
        }
    }

    /// Ended: what it counted summed to `piece` of `part`.
    #[inline(always)]
    pub fn end(self, piece: Piece, part: usize) {
        #[cfg(feature = "tally")]
        if let Some(a) = self.0 {
            if let Some(b) = crate::counters::Counts::now() {
                on::add(piece, part, &b.since(&a));
            }
        }
        #[cfg(not(feature = "tally"))]
        let _ = (piece, part);
    }
}

/// This thread is at step `step` (counted from 1 by whoever steps it): whether it is sampled.
#[inline(always)]
pub fn at(step: u64) -> bool {
    #[cfg(feature = "tally")]
    {
        let sampled = step % SAMPLED == 0;
        on::NOW.with(|n| n.set(sampled));
        sampled
    }
    #[cfg(not(feature = "tally"))]
    {
        let _ = step;
        false
    }
}

/// This thread's next step, by its own count (one core's steps): whether it is sampled.
#[inline(always)]
pub fn step() -> bool {
    #[cfg(feature = "tally")]
    {
        let s = on::STEPS.with(|n| {
            n.set(n.get() + 1);
            n.get()
        });
        at(s)
    }
    #[cfg(not(feature = "tally"))]
    {
        false
    }
}

/// An empty bracket at this thread's step where it is sampled, for `part`; and at step `step`.
#[inline(always)]
pub fn empty(part: usize) {
    Bracket::begin().end(Piece::Empty, part);
}

#[inline(always)]
pub fn empty_at(step: u64, part: usize) {
    Bracket::at(step).end(Piece::Empty, part);
}

/// A wait's spins, summed to `piece` of `part` (every step's).
#[inline(always)]
pub fn spun(piece: Piece, part: usize, spins: u64) {
    #[cfg(feature = "tally")]
    on::spun(piece, part, spins);
    #[cfg(not(feature = "tally"))]
    let _ = (piece, part, spins);
}

/**
    A crew's parts as it was made (Crew::new), said as a JSON array, kept to be read with the counts: what each part
    holds, against what its stages cost. Said only where built to count. */
pub fn parts(said: impl FnOnce() -> String) {
    #[cfg(feature = "tally")]
    on::parts(said());
    #[cfg(not(feature = "tally"))]
    let _ = said;
}

/**
    What has been counted since it was last read, as JSON (null without the feature), and cleared:
    `{"sampled":SAMPLED,"parts":[...]|null,"pieces":[{"piece","part","n","instructions":[P,E],"cycles":[P,E],"waits",
    "spins","spread":[[waits,spins],...]}]}`, the instructions and cycles summed over its `n` brackets, the spins over
    its `waits`, and both in their bins (SPREAD); `parts` the last crew's (`parts`), kept. */
pub fn json() -> String {
    #[cfg(feature = "tally")]
    {
        on::json()
    }
    #[cfg(not(feature = "tally"))]
    {
        "null".into()
    }
}

#[cfg(feature = "tally")]
mod on {
    use super::{Piece, PARTS, PIECES, SAMPLED, SPREAD};
    use crate::counters::Counts;
    use std::cell::Cell;
    use std::sync::atomic::{AtomicU64, Ordering};

    thread_local! {
        pub static NOW: Cell<bool> = const { Cell::new(false) };
        pub static STEPS: Cell<u64> = const { Cell::new(0) };
    }

    /// `spread`: Its waits and their spins in their bins (SPREAD).
    /*
        (Each in a cache line of its own, Apple silicon's 128 bytes: a part's thread sums its waits every step, and would
        otherwise share its line with another part's.) */
    #[repr(align(128))]
    struct Slot {
        n: AtomicU64,
        instructions: [AtomicU64; 2],
        cycles: [AtomicU64; 2],
        waits: AtomicU64,
        spins: AtomicU64,
        spread: [[AtomicU64; 2]; SPREAD],
    }

    #[allow(clippy::declare_interior_mutable_const)]
    const NONE: [AtomicU64; 2] = [AtomicU64::new(0), AtomicU64::new(0)];
    #[allow(clippy::declare_interior_mutable_const)]
    const ZERO: Slot = Slot {
        n: AtomicU64::new(0),
        instructions: [AtomicU64::new(0), AtomicU64::new(0)],
        cycles: [AtomicU64::new(0), AtomicU64::new(0)],
        waits: AtomicU64::new(0),
        spins: AtomicU64::new(0),
        spread: [NONE; SPREAD],
    };
    #[allow(clippy::declare_interior_mutable_const)]
    const ROW: [Slot; PARTS] = [ZERO; PARTS];
    static SLOTS: [[Slot; PARTS]; PIECES.len()] = [ROW; PIECES.len()];

    // (PIECES lists the pieces in their order: `in_order` below.)
    fn slot(piece: Piece, part: usize) -> &'static Slot {
        &SLOTS[piece as usize][part.min(PARTS - 1)]
    }

    pub fn add(piece: Piece, part: usize, c: &Counts) {
        let s = slot(piece, part);
        s.n.fetch_add(1, Ordering::Relaxed);
        for l in 0..2 {
            s.instructions[l].fetch_add(c.levels[l].instructions, Ordering::Relaxed);
            s.cycles[l].fetch_add(c.levels[l].cycles, Ordering::Relaxed);
        }
    }

    pub fn spun(piece: Piece, part: usize, spins: u64) {
        let s = slot(piece, part);
        s.waits.fetch_add(1, Ordering::Relaxed);
        s.spins.fetch_add(spins, Ordering::Relaxed);
        let bin = &s.spread[bin(spins)];
        bin[0].fetch_add(1, Ordering::Relaxed);
        bin[1].fetch_add(spins, Ordering::Relaxed);
    }

    /// A wait's bin (SPREAD): none, then a power of four's spins to the next's.
    pub(super) fn bin(spins: u64) -> usize {
        if spins == 0 {
            0
        } else {
            (1 + spins.ilog2() as usize / 2).min(SPREAD - 1)
        }
    }

    // (Said once as a crew is made, off the audio's path.)
    static PARTS_SAID: std::sync::Mutex<String> = std::sync::Mutex::new(String::new());

    pub fn parts(said: String) {
        *PARTS_SAID.lock().unwrap_or_else(|e| e.into_inner()) = said;
    }

    pub fn json() -> String {
        let mut rows = Vec::new();
        for (i, (_, name)) in PIECES.iter().enumerate() {
            for (part, s) in SLOTS[i].iter().enumerate() {
                let take = |a: &AtomicU64| a.swap(0, Ordering::Relaxed);
                let (n, waits) = (take(&s.n), take(&s.waits));
                let (ip, ie, cp, ce, spins) = (take(&s.instructions[0]), take(&s.instructions[1]), take(&s.cycles[0]), take(&s.cycles[1]), take(&s.spins));
                let spread: Vec<String> = s.spread.iter().map(|b| format!("[{},{}]", take(&b[0]), take(&b[1]))).collect();
                if n > 0 || waits > 0 {
                    rows.push(format!("{{\"piece\":\"{name}\",\"part\":{part},\"n\":{n},\"instructions\":[{ip},{ie}],\"cycles\":[{cp},{ce}],\"waits\":{waits},\"spins\":{spins},\"spread\":[{}]}}", spread.join(",")));
                }
            }
        }
        let said = PARTS_SAID.lock().unwrap_or_else(|e| e.into_inner()).clone();
        format!("{{\"sampled\":{SAMPLED},\"parts\":{},\"pieces\":[{}]}}", if said.is_empty() { "null" } else { &said }, rows.join(","))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn in_order() {
        for (i, (piece, _)) in PIECES.iter().enumerate() {
            assert_eq!(*piece as usize, i, "{piece:?} listed out of its order");
        }
    }

    // (the last part's slots, which no crew steps -- its parts are fewer -- as other tests may step one meanwhile)
    #[cfg(feature = "tally")]
    #[test]
    fn a_sampled_step_counted_and_others_not() {
        if crate::counters::Counts::now().is_none() {
            return;
        }
        let part = PARTS - 1;
        let mine = |read: &str, piece: &str| read.contains(&format!("\"piece\":\"{piece}\",\"part\":{part},"));
        let _ = json();
        for s in 1..=2 * SAMPLED {
            at(s);
            let b = Bracket::begin();
            let mut x = 1.0f64;
            for i in 0..1000u64 {
                x = x * 1.000_000_1 + (i & 1) as f64 * 1e-9;
            }
            assert!(x > 1.0);
            b.end(Piece::Laid, part);
            empty(part);
        }
        let read = json();
        assert!(read.contains(&format!("\"piece\":\"laid\",\"part\":{part},\"n\":2,")), "{read}");
        assert!(read.contains(&format!("\"piece\":\"empty\",\"part\":{part},\"n\":2,")), "{read}");
        let again = json();
        assert!(!mine(&again, "laid") && !mine(&again, "empty"), "cleared once read: {again}");
    }

    // (none; 1 to 3; 4 to 15; ...; the last bin all from 4^(SPREAD - 2) up)
    #[cfg(feature = "tally")]
    #[test]
    fn a_wait_binned_by_its_spins() {
        let last = 1u64 << (2 * (SPREAD - 2));
        for (spins, bin) in [(0, 0), (1, 1), (3, 1), (4, 2), (15, 2), (16, 3), (last - 1, SPREAD - 2), (last, SPREAD - 1), (u64::MAX, SPREAD - 1)] {
            assert_eq!(on::bin(spins), bin, "{spins} spins");
        }
    }
}
