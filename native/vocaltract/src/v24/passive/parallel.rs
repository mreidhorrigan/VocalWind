/*!
    VocalWind's step on several cores (research/VOCAL_TRACT_REALTIME_PLAN.md, 6, "The step spread over cores"; the owner,
    14 November 2026: "Ok, proceed with multicore and with the trachea redesign, ..."). Where 2.4 solves every pressure
    of the tube together each step, VocalWind's scheme, OpenWInD's, is explicit: each flow from the pressures beside it,
    each pressure from its own flows, the correction the same over B and B^T. So the network is cut into parts, each a
    run of whole elements in their order -- the main thread's the trachea, the glottis and the pharynx's first; the
    sinuses with every element at their necks -- of about equal cost
    (`spans`), each stepped on a core of its own in a copy of the model of its own, as the winds' engine steps a bore
    (native/openwind/src/parallel.rs).

    A node two parts' elements meet at (a shared node) each of them steps alike in its copy: its air summed from every
    element at it, each part laying the other's elements there as far as their air (`HALO`); its inflow summed from
    every element's flow at it in the elements' order, the other part's posted on its board -- twice a step, the
    corrected pressure's terms (B^T M_u^-1 B p) and the new flows, each by the step's parity with the count of the steps
    posted -- so that each node and edge does the arithmetic it does on one core, in the same order: the same bytes. A
    part waits on the parts beside it alone, but for the noise: its jets' turbulence steps on the main thread, as on one
    core, from every part's flows of the step before and what each part's step did to it -- struck where it strikes,
    fed where its joins and ends lose -- (each part's posted as soon as its flows are solved), and every part lays it on
    the elements of its own it strikes just before it solves them -- its pressures corrected meanwhile.

    Each part's outputs -- the mouth's and the nostrils' flows, and its skin's, summed in the nodes' order part after
    part, each a step behind the part before -- are read by the main thread some steps late, a call's last steps' once
    its parts are done (`Crew::finish`). Not with the thermal half of the boundary layer, nor the energy's account: those
    a synthesizer steps on one core. The main thread's model holds its own part's state alone while its crew lives
    (`Crew::gather` for the rest); the step on one core (PassiveModel::proceed_time_step_with) is the reference each
    phase here follows, held to it byte for byte (test/audio/vocaltract.test.mjs).

    A part's step goes in four stages -- laid, corrected, solved, finished -- cut where it reads what others post, each
    begun once all it reads is posted, so that it runs through without a wait. Each stage is taken by whichever thread
    comes to it first: its worker, or the main thread where it waits on the crew and the part's worker sleeps, or has
    left it untaken HELP spins once it could -- as the winds' crew takes a part's step (the owner, 15 November 2026, of
    its design: "yes, proceed with this design"; "The winds have been through heavy optimization already, so we should
    take advantage of the discoveries there"). So a worker late to a call -- woken late, or taken off its core while
    others' work fills the machine -- does not hold the steps back: the main thread steps its part for it. Whoever steps
    it, a part is stepped in the same copy of the model (its `Seat`), in the same order: the same bytes. */

use super::*;
use crate::tally::{self, Bracket, Piece};
use crate::v24::synth::StepRecord;
use std::cell::UnsafeCell;
use std::ops::Range;
use std::sync::atomic::{AtomicBool, AtomicU64, Ordering};
use std::sync::Arc;
use std::thread::JoinHandle;
use std::time::{Duration, Instant};

/**
    What a part is charged a step, in instructions, as the offline singer's phrase spends them (VocalWind 4.0 as
    singMidi2 sings, a tenor's "Kyrie eleison" at mezzo-forte, five steps a sample; counted on the engine by its tally,
    src/tally.rs, on two to six cores, and fitted by least squares to every part's four stages, within 1.8 thousand
    instructions of each: native/vocaltract/count-singer.mjs --fit; research/VOCAL_TRACT_REALTIME_PLAN.md, "The offline
    singer in real time"): an element of the pharynx or the mouth, laid again as the tract moves; any other's -- the
    trachea's, the fossa's, the nose's, each stepped as fully, its viscous branches solved as a moving one's, and laid
    again where its interpolated tube's last bit moves --; a part's own, whatever its elements; and the main thread's
    part's beyond them, less: its glottis's elements solved in the main thread's own work (MAIN_COST, glottis_from). */
const MOVING_COST: f64 = 1.54e3;
const STILL_COST: f64 = 1.00e3;
const PART_COST: f64 = 3.50e3;
const MAIN_PART_COST: f64 = -2.99e3;
/**
    The main thread's own work a step, beside its part: the glottis, the noise given its currents and stepped, the
    step's record (MAIN_COST, counted as above); and with the step's tube made there too (MAIN_COST_WITH_TUBE:
    Synthesizer::add_tube; add_records takes them made), as the earlier profile found the tube's part against the rest
    (195 against 47, claude-scratch/vocalwind-proof/profile/multicore), not yet counted. */
pub const MAIN_COST: f64 = 12.7e3;
pub const MAIN_COST_WITH_TUBE: f64 = MAIN_COST * 195.0 / 47.0;

/// Steps' records kept for the parts to read (the main thread writes the next while the slowest reads the last).
const RECORDS: usize = 4;
/// Steps of outputs kept (the skin's sums a step behind each part before).
const RING: usize = 8;
/// The most elements a part posts, and flows it gives the noise (all the noise takes, at most).
const BOUNDARY: usize = 8;
const CURRENTS: usize = TAKEN_FLOWS;
/// How long a worker spins for the next call before it sleeps (as the winds' crew's).
const IDLE: Duration = Duration::from_micros(250);
/**
    How long the main thread, waiting on the crew, leaves a stage of an awake worker's part untaken that it could take,
    before it steps it itself (PassiveModel::help, the default): spins, some 0.3-1.3 us -- past the moment a worker on
    its core takes a stage it can (a few of its loops), short of a stage (some 1 us on three cores). (The winds' crew
    waits 4096 spins on any part, past their step's 1-3 us; the voice's, under other runs' load, sang its phrase twice
    as fast and more with 256 as with 4096: claude-scratch/vocalwind-proof/crew-help/timing-2.4.txt.) */
pub const HELP: u32 = 1 << 8;
/**
    A part's step's stages (`stage_at`): its elements laid and its pressures' terms at its shared nodes posted; the
    other parts' read and its pressures corrected; the noise added and its flows solved and posted; the others' read
    and its nodes stepped, its outputs posted. */
const LAID: u64 = 1;
const CORRECTED: u64 = 2;
const SOLVED: u64 = 3;
const FINISHED: u64 = 4;
/**
    The key's mark of an element laid as far as its air alone (another part's, at a node shared: `part_lay`), never one
    laid whole. */
const HALO: u64 = 1 << 63;

/// What lies in a cache line of its own (Apple silicon's are 128 bytes).
#[repr(align(128))]
struct Line<X>(X);

/**
    A part's values for the parts beside it -- its elements' at its shared nodes, two each -- by the step's parity, with
    the count of the steps posted. */
struct Post {
    done: AtomicU64,
    values: UnsafeCell<[[f64; 2 * BOUNDARY]; 2]>,
}

/// The jets' turbulence a step as the main thread laid it (PassiveModel::jets_terms): each jet's terms, in order.
#[derive(Clone, Copy)]
struct Terms {
    n: usize,
    terms: [JetTerm; JET_KINDS],
}

/// The main thread's terms by the step's parity, with the count.
struct Noise {
    done: AtomicU64,
    slots: UnsafeCell<[Terms; 2]>,
}

/**
    What a part's step did to the jets' turbulence (PassiveModel::part_jets): by the jet's kind, each of its two
    strikes its solve made, and the energy that share then held (PassiveModel::jets_struck); what the glottis's edge's
    jet lost, where the part steps the glottis (erg); and what each of the stores its span lists was fed (`stirred`,
    in that order; erg -- nothing where a join's narrower side is another part's). */
#[derive(Clone, Copy)]
struct Jets {
    struck: [[f64; 4]; JET_KINDS],
    glottis: f64,
    fed: [f64; STORES],
}

/// Nothing done to the jets' turbulence.
const NO_JETS: Jets = Jets { struck: [[0.0; 4]; JET_KINDS], glottis: 0.0, fed: [0.0; STORES] };

/**
    A part's branch currents for the noise (its `currents`) and what its step did to the jets' turbulence, by parity,
    with the count. */
struct Currents {
    done: AtomicU64,
    values: UnsafeCell<[[f64; CURRENTS]; 2]>,
    jets: UnsafeCell<[Jets; 2]>,
}

/**
    A part's outputs, RING steps of them: the mouth's and the nostrils' flows where it radiates (and the last step
    posted), and the skin's sum through its nodes (and the last step summed). */
struct Outputs {
    done: AtomicU64,
    summed: AtomicU64,
    mouth: UnsafeCell<[f64; RING]>,
    nostrils: UnsafeCell<[f64; RING]>,
    skin: UnsafeCell<[f64; RING]>,
}

/**
    A worker's part's stages (`stage_at`): the last taken, by its worker or the main thread, and the last done; and
    whether the main thread has found its worker off its core (`help`), until the worker takes a stage again. */
struct Turn {
    taken: AtomicU64,
    staged: AtomicU64,
    late: AtomicBool,
}

struct Boards {
    x1: Line<Post>,
    x2: Line<Post>,
    currents: Line<Currents>,
    outputs: Line<Outputs>,
    asleep: Line<AtomicBool>,
    turn: Line<Turn>,
}

/**
    A worker's part's own: its copy of the model, its skin's walls' flows kept (RING steps of them), and the step whose
    elements it has laid ahead (`lay_ahead`). */
struct Seat {
    m: PassiveModel,
    kept: Vec<f64>,
    ahead: u64,
}

/**
    `ready`: The last step whose record is written (the main thread's): a worker may begin it.

    `last`: The call's last step: a part sums its skin's last steps once it has done it.

    `seats`: Each worker's part's seat (the parts after the main thread's), stepped by whichever thread has taken its stage,
    touched by the main thread between calls.

    `help`: The spins the main thread waits on a worker awake before it steps its part (PassiveModel::help; never, None),
    and the stages it has stepped so (the main thread's alone). */
struct Shared {
    ready: Line<AtomicU64>,
    last: Line<AtomicU64>,
    stop: AtomicBool,
    noise: Line<Noise>,
    boards: Vec<Boards>,
    records: Box<[UnsafeCell<StepRecord>]>,
    seats: Box<[Line<UnsafeCell<Seat>>]>,
    help: Option<u32>,
    helped: Line<AtomicU64>,
}

/*
    (Each place written by one thread only, at a step whose parity or slot none reads meanwhile -- none reads a step's but
    after the count that tells of it, and none is two steps behind the noise that every part waits for -- before that
    count; read only after it. A seat is stepped by the thread that has taken the stage alone, the counts ordering one
    stage's taker after the last's.) */
unsafe impl Sync for Shared {}

/**
    A part: the run of elements one thread steps, and what it steps with them.

    `element_runs`: Its elements as runs on consecutive nodes, each with its first (NONE for an element alone: `element_runs`).

    `nodes`: Its acoustic nodes but the lungs' (its elements', those shared too; its cavities), each with its walls' nodes;
    and both as runs of consecutive nodes, for the passes that take each node alike (`node_runs`).

    `interior`: Its nodes no other part's element meets (the lungs' too: their inflow scattered), and those shared (gathered).

    `held`: Whether an acoustic node is one it steps.

    `walls`: Its walls (their places among the walls; and as runs of consecutive places), its other lumped edges (the
    glottis, the necks, the radiation's inductances: edges' indices, in order), its radiating ends, and the joins any
    of its elements or necks is on.

    `wall_windows`: Its walls as runs whose nodes run on too (a wall a node, in the nodes' order, but at the radiating ends: Passive
    Model::new), each with its first wall's node: B and its transpose taken over them as windows.

    `stirred`: The jets' turbulence's stores it may feed: its joins' stirred ones' (PassiveModel::join_store) and its
    radiating ends'.

    `halo`: The other parts' elements at its shared nodes, and where each is posted: (element, part, place).

    `boundary`: Its own elements at nodes shared, in order: what it posts.

    `currents`: The branch currents it gives the noise, and its skin's walls' edges in the nodes' order (a shared node's given
    to the part whose element laid it). */
struct Span {
    part: usize,
    elements: Range<usize>,
    element_runs: Vec<(Range<usize>, usize)>,
    nodes: Vec<usize>,
    wall_nodes: Vec<usize>,
    node_runs: Vec<Range<usize>>,
    interior: Vec<usize>,
    cut: Vec<usize>,
    held: Vec<bool>,
    walls: Vec<usize>,
    wall_runs: Vec<Range<usize>>,
    wall_windows: Vec<(Range<usize>, usize)>,
    lumped: Vec<usize>,
    radiating: Vec<usize>,
    joins: Vec<usize>,
    stirred: Vec<usize>,
    halo: Vec<usize>,
    reads: Vec<(usize, usize, usize)>,
    beside: Vec<usize>,
    boundary: Vec<usize>,
    currents: Vec<usize>,
    skin: Vec<usize>,
    glottis: bool,
    sinuses: bool,
    cost: f64,
}

/// A slice's first `n` pairs (an element's two edges, or two walls, at a time), with no bound checked within them.
fn pairs<T>(x: &[T], n: usize) -> &[[T; 2]] {
    &x.as_chunks::<2>().0[..n]
}

fn pairs_mut<T>(x: &mut [T], n: usize) -> &mut [[T; 2]] {
    &mut x.as_chunks_mut::<2>().0[..n]
}

/**
    A part's elements as runs whose nodes run on (each element's three from where the one before ended, as a duct's
    past its first are numbered: PassiveModel::new), each with its first node; an element whose first node is elsewhere
    (the fossa's first and the nose's, at the pharynx), a run of its own with NONE: B and its transpose taken as windows
    on the nodes, in the elements' order. */
fn element_runs(elements: &[Element], range: Range<usize>) -> Vec<(Range<usize>, usize)> {
    let mut runs: Vec<(Range<usize>, usize)> = Vec::new();
    for e in range {
        let [a, b, c] = elements[e].nodes;
        let windowed = b == a + 1 && c == b + 1;
        match runs.last_mut() {
            Some((r, base)) if windowed && *base != NONE && a == *base + 2 * r.len() => r.end += 1,
            _ => runs.push((e..e + 1, if windowed { a } else { NONE })),
        }
    }
    runs
}

/// Walls' places (rising) as runs of consecutive places whose nodes (`from`) are consecutive too, each with its first's.
fn wall_windows(from: &[usize], walls: &[usize]) -> Vec<(Range<usize>, usize)> {
    let mut runs: Vec<(Range<usize>, usize)> = Vec::new();
    for &w in walls {
        match runs.last_mut() {
            Some((r, base)) if r.end == w && from[w] == *base + r.len() => r.end += 1,
            _ => runs.push((w..w + 1, from[w])),
        }
    }
    runs
}

/// Indices in rising order as their runs of consecutive ones.
fn runs(list: impl IntoIterator<Item = usize>) -> Vec<Range<usize>> {
    let mut runs: Vec<Range<usize>> = Vec::new();
    for i in list {
        match runs.last_mut() {
            Some(r) if r.end == i => r.end += 1,
            _ => runs.push(i..i + 1),
        }
    }
    runs
}

impl Span {
    /// Whether a join's side (an element's two flows, or a neck) is its own.
    fn owns(&self, s: &Side) -> bool {
        if s.count == 2 {
            self.elements.contains(&(s.edge / 2))
        } else {
            self.sinuses
        }
    }

    /// Whether what a jet strikes at `e` (`JetTerm`) is its own.
    fn struck(&self, e: usize) -> bool {
        if e == WITHIN_GLOTTIS {
            self.glottis
        } else {
            self.elements.contains(&e)
        }
    }
}

/**
    The network cut into `parts` runs of whole elements, the largest's cost the least it can be and, of the cuts that
    make it so, the evenest (the least sum of the parts' costs squared: no part left lighter than it need be, should
    the main thread's part be the largest whatever the others), the main thread's charged `main_cost` besides: a part
    begins past the pharynx's first element (the glottis with the trachea, on the main thread), or anywhere after but
    between the first and the last element at a node a sinus's neck meets (every element at the necks, and so the
    sinuses, on one part). */
/*
    (the first and the last element at a node a neck meets)

    (the least largest part: least[k][i] over parts 0..=k, part k ending where at[i] begins the next)

    (of the cuts whose parts are none larger, the evenest: even[k][i] the least sum of parts 0..=k's costs
    squared)

    each acoustic node's parts: its elements', a cavity its sinus's

    (the part whose element laid each node -- its middle or its end --, the pharynx's first node the glottis's)

    (and its flow out through its exit face, the part's that steps its last element)

    (the main thread's own go to its noise unposted) */
fn spans(m: &PassiveModel, parts: usize, main_cost: f64) -> Vec<Span> {
    let n_el = m.elements.len();
    let first_pharynx = m.first_element[tube::FIRST_PHARYNX_SECTION];
    let first_fossa = m.first_element[tube::FIRST_FOSSA_SECTION];
    let first_nose = m.first_element[tube::FIRST_NOSE_SECTION];
    assert!(first_pharynx == m.last_element[tube::LAST_TRACHEA_SECTION] + 1 && first_fossa == m.last_element[tube::LAST_MOUTH_SECTION] + 1 && first_nose > first_fossa, "the ducts laid in their order");
    let at_necks: Vec<usize> = m
        .neck
        .iter()
        .flat_map(|&e| {
            let edge = m.edges[e - m.fe_edges];
            m.parts[m.parts_from[edge.from]..m.parts_from[edge.from + 1]].iter().map(|&(el, _)| el)
        })
        .collect();
    let (first_necked, necked) = (*at_necks.iter().min().expect("the sinuses' necks at the nose"), *at_necks.iter().max().expect("the sinuses' necks at the nose"));
    assert!(first_necked >= first_nose, "the sinuses' necks at the nose");
    let moving = |s: usize| (tube::FIRST_PHARYNX_SECTION..=tube::LAST_MOUTH_SECTION).contains(&s);
    let mut sum = vec![0.0; n_el + 1];
    for (e, el) in m.elements.iter().enumerate() {
        sum[e + 1] = sum[e] + if moving(el.section) { MOVING_COST } else { STILL_COST };
    }
    let cost = |a: usize, b: usize| sum[b] - sum[a] + PART_COST;
    let main_part = |b: usize| cost(0, b) + main_cost + MAIN_PART_COST;
    let at: Vec<usize> = (first_pharynx + 1..n_el).filter(|&c| c <= first_necked || c > necked).collect();
    let parts = parts.clamp(1, at.len() + 1);
    let mut bounds = vec![0];
    if parts > 1 {
        let mut least = vec![vec![f64::INFINITY; at.len()]; parts - 1];
        for i in 0..at.len() {
            least[0][i] = main_part(at[i]);
        }
        for k in 1..parts - 1 {
            for i in 0..at.len() {
                for j in 0..i {
                    least[k][i] = least[k][i].min(least[k - 1][j].max(cost(at[j], at[i])));
                }
            }
        }
        let top = (0..at.len()).map(|j| least[parts - 2][j].max(cost(at[j], n_el))).fold(f64::INFINITY, f64::min);
        let mut even = vec![vec![f64::INFINITY; at.len()]; parts - 1];
        let mut from = vec![vec![0usize; at.len()]; parts - 1];
        for i in 0..at.len() {
            let c = main_part(at[i]);
            if c <= top {
                even[0][i] = c * c;
            }
        }
        for k in 1..parts - 1 {
            for i in 0..at.len() {
                for j in 0..i {
                    let c = cost(at[j], at[i]);
                    if c <= top && even[k - 1][j] + c * c < even[k][i] {
                        even[k][i] = even[k - 1][j] + c * c;
                        from[k][i] = j;
                    }
                }
            }
        }
        let (mut i, mut evenest) = (0, f64::INFINITY);
        for j in 0..at.len() {
            let c = cost(at[j], n_el);
            if c <= top && even[parts - 2][j] + c * c < evenest {
                evenest = even[parts - 2][j] + c * c;
                i = j;
            }
        }
        let mut cuts = vec![at[i]];
        for k in (1..parts - 1).rev() {
            i = from[k][i];
            cuts.push(at[i]);
        }
        cuts.reverse();
        bounds.extend(cuts);
    }
    bounds.push(n_el);
    let mut owner = vec![0; n_el];
    for p in 0..parts {
        owner[bounds[p]..bounds[p + 1]].iter_mut().for_each(|o| *o = p);
    }
    let sinus_part = owner[first_necked];
    let acoustic = m.walls.acoustic;
    let mut holders: Vec<Vec<usize>> = vec![Vec::new(); acoustic];
    for (n, h) in holders.iter_mut().enumerate() {
        for &(e, _) in &m.parts[m.parts_from[n]..m.parts_from[n + 1]] {
            if !h.contains(&owner[e]) {
                h.push(owner[e]);
            }
        }
    }
    for &c in &m.cavity {
        holders[c] = vec![sinus_part];
    }
    let lumped_part = |i: usize| -> usize {
        match m.edges[i].kind {
            Kind::Glottis => owner[m.last_element[tube::LAST_TRACHEA_SECTION]],
            Kind::Neck(_) => sinus_part,
            Kind::Inductance(w) => owner[m.radiating[w].0],
            Kind::Wall => unreachable!("the walls are not among the lumped edges before them"),
        }
    };
    for (i, edge) in m.edges[..m.walls.first].iter().enumerate() {
        for n in [edge.from, edge.to] {
            assert!(n == ATMOSPHERE || holders[n] == [lumped_part(i)], "a lumped edge at a node two parts share");
        }
    }
    let side_part = |s: &Side| if s.count == 2 { owner[s.edge / 2] } else { sinus_part };
    let mut laid_by = vec![NONE; acoustic];
    for (e, el) in m.elements.iter().enumerate() {
        laid_by[el.nodes[1]] = owner[e];
        laid_by[el.nodes[2]] = owner[e];
    }
    laid_by[m.pharynx_bottom] = owner[first_pharynx];
    let section_part = |i: usize| -> usize {
        if i == tube::LOWER_GLOTTIS_SECTION || i == tube::UPPER_GLOTTIS_SECTION || i == tube::FIRST_PHARYNX_SECTION {
            owner[first_pharynx]
        } else if i >= tube::FIRST_SINUS_SECTION {
            sinus_part
        } else {
            owner[m.first_element[i]]
        }
    };
    let exit_part = |i: usize| -> usize {
        if i == tube::LOWER_GLOTTIS_SECTION || i == tube::UPPER_GLOTTIS_SECTION || i >= tube::FIRST_SINUS_SECTION {
            section_part(i)
        } else {
            owner[m.last_element[i]]
        }
    };
    let wall_place = |e: usize| e - m.fe_edges - m.walls.first;
    let mut spans: Vec<Span> = (0..parts)
        .map(|p| {
            let held: Vec<bool> = (0..m.mp.len()).map(|n| n < acoustic && holders[n].contains(&p)).collect();
            let nodes: Vec<usize> = (1..acoustic).filter(|&n| held[n]).collect();
            let cut: Vec<usize> = nodes.iter().copied().filter(|&n| holders[n].len() > 1).collect();
            let interior = (0..acoustic).filter(|&n| held[n] && holders[n].len() == 1).collect();
            let walls: Vec<usize> = nodes.iter().filter(|&&n| m.wall_edge[n] != NONE).map(|&n| wall_place(m.wall_edge[n])).collect();
            let wall_nodes = walls.iter().map(|&i| acoustic + i).collect();
            let lumped = (0..m.walls.first).filter(|&i| lumped_part(i) == p).map(|i| m.fe_edges + i).collect();
            let radiating: Vec<usize> = (0..2).filter(|&w| owner[m.radiating[w].0] == p).collect();
            let joins: Vec<usize> = (0..m.joins.len()).filter(|&j| side_part(&m.joins[j].up) == p || side_part(&m.joins[j].down) == p).collect();
            let stirred = joins.iter().map(|&j| m.join_store[j]).filter(|&s| s != NONE).chain(radiating.iter().map(|&w| END_STORES + w)).collect();
            let mut halo = Vec::new();
            for &c in &cut {
                for &(e, _) in &m.parts[m.parts_from[c]..m.parts_from[c + 1]] {
                    if owner[e] != p && !halo.contains(&e) {
                        halo.push(e);
                    }
                }
            }
            halo.sort_unstable();
            let boundary: Vec<usize> = (bounds[p]..bounds[p + 1]).filter(|&e| m.elements[e].nodes.iter().any(|&n| holders[n].len() > 1)).collect();
            assert!(boundary.len() <= BOUNDARY, "a part posting more elements than its board holds");
            let mut currents: Vec<usize> = (0..NUM_SECTIONS).filter(|&i| section_part(i) == p).collect();
            for &w in &radiating {
                currents.extend([NUM_SECTIONS + 2 * w, NUM_SECTIONS + 2 * w + 1]);
            }
            currents.extend((0..NUM_SECTIONS).filter(|&i| exit_part(i) == p).map(|i| NUM_BRANCH_CURRENTS + i));
            assert!(p == 0 || currents.len() <= CURRENTS, "part {p} of {parts} (elements {:?} of {n_el}) gives {} currents: more than its board holds", bounds[p]..bounds[p + 1], currents.len());
            let skin = m.skin_walls.iter().copied().filter(|&e| laid_by[m.walls.from[wall_place(e)]] == p).collect();
            Span {
                part: p,
                elements: bounds[p]..bounds[p + 1],
                element_runs: element_runs(&m.elements, bounds[p]..bounds[p + 1]),
                node_runs: runs(nodes.iter().chain(&wall_nodes).copied()),
                nodes,
                wall_nodes,
                interior,
                cut,
                held,
                wall_runs: runs(walls.iter().copied()),
                wall_windows: wall_windows(&m.walls.from, &walls),
                walls,
                lumped,
                radiating,
                joins,
                stirred,
                halo,
                reads: Vec::new(),
                beside: Vec::new(),
                boundary,
                currents,
                skin,
                glottis: p == owner[first_pharynx],
                sinuses: p == sinus_part,
                cost: if p == 0 { main_part(bounds[1]) } else { cost(bounds[p], bounds[p + 1]) },
            }
        })
        .collect();
    assert!(spans[0].glottis, "the glottis on the main thread");
    assert!(spans.iter().flat_map(|s| s.skin.iter().copied()).eq(m.skin_walls.iter().copied()), "the skin's walls part after part in the nodes' order");
    for p in 0..parts {
        let reads: Vec<(usize, usize, usize)> = spans[p]
            .halo
            .iter()
            .map(|&e| (e, owner[e], spans[owner[e]].boundary.iter().position(|&b| b == e).expect("a halo element posted")))
            .collect();
        let mut beside: Vec<usize> = reads.iter().map(|r| r.1).collect();
        beside.sort_unstable();
        beside.dedup();
        spans[p].reads = reads;
        spans[p].beside = beside;
    }
    spans
}

impl PassiveModel {
    /**
        `lay` for a part: its elements', glottis's, sinuses', ends' and joins' terms, and the air at its nodes -- a shared
        node's summed from every element at it, the other parts' laid as far as their air (`HALO`). Not the noise's
        (`part_noise`), added just before its flows are solved. Its elements laid already where `ahead` (`lay_ahead`). */
    fn part_lay(&mut self, span: &Span, k: &TubeCoefficients, ahead: bool) {
        if span.glottis {
            self.cpos[self.glottis_edge] = 0.0;
            self.cneg[self.glottis_edge] = 0.0;
        }
        if span.sinuses {
            for e in self.neck {
                self.cpos[e] = 0.0;
                self.cneg[e] = 0.0;
            }
        }
        let own = span.elements.clone();
        self.jpos[own.clone()].iter_mut().for_each(|x| *x = 0.0);
        self.jneg[own.clone()].iter_mut().for_each(|x| *x = 0.0);
        if !ahead {
            self.part_lay_elements(span, k);
        }
        self.part_lay_rest(span, k);
    }

    /**
        A part's own elements laid (each anew where its section's area, length or shape has moved by a bit, or the laws
        asked of it), the other parts' at the nodes it shares as far as their air, and the nodes they touch marked for
        their air summed (`part_lay`'s first half): nothing its step's last stage reads, nor anything from the step's
        flows, so that it can be laid as soon as the step's record is posted (`lay_ahead`). */
    /*
        (the laws asked, and the surfaces' factor: an element laid under others laid again)

        (every array cut to the part's elements first: none's place or length read again after each store, no bound
        checked an element -- the arithmetic as before, element by element)

        (as on one core: the air a contact cuts off beside its passage, and what its planes' own motion has
        made of the two together)

        (and as on one core: what the air under a tongue's top behind it has sent its passage)

        (as on one core: the walls' surface the whole's, with what a contact cuts off beside the passage)

        (as on one core: what its air is to be held by, its stretch and its widening since it was last held,
        and the share of its passage that was moving where cut-off air is let back into it -- of what passed
        between the two alone)

        (and as on one core: what its planes' own motion made of its passage counted in at rest, or out
        with its own speed)

        (the surfaces' factor: the viscous boundary layer's impedance times it, its resistances and its
        masses alike, on either law)

        (the other parts' elements at the nodes it shares: their air alone, under a key of their own)

        (its elements laid anew, the moving and the still, counted where built to count: src/tally.rs) */
    fn part_lay_elements(&mut self, span: &Span, k: &TubeCoefficients) {
        let dt = self.time_step;
        let rho = AMBIENT_DENSITY_CGS;
        let own = span.elements.clone();
        let laws = self.viscous_layer as u64 | (self.thermal_layer as u64) << 1 | (self.own_circumference as u64) << 2 | (self.fitted_law as u64) << 3 | (self.branch_flow as u64) << 4 | (self.surfaces.to_bits() & !0x1F);
        let (own_circumference, viscous_layer, fitted_law, surfaces, flow) = (self.own_circumference, self.viscous_layer, self.fitted_law, self.surfaces, self.branch_flow);
        let n = own.len();
        let elements = &self.elements[own.clone()];
        let (fresh, laid, relaid, held_by) = (&mut self.fresh[own.clone()], &mut self.laid[own.clone()], &mut self.relaid[own.clone()], &mut self.held_by[own.clone()]);
        let (circ, laid_a, laid_j) = (&mut self.circ[own.clone()], &mut self.laid_a[own.clone()], &mut self.laid_j[own.clone()]);
        let (laid_c, laid_n) = (&mut self.laid_c[own.clone()], &mut self.laid_n[own.clone()]);
        let (laid_s, laid_g, laid_m) = (&mut self.laid_s[own.clone()], &mut self.laid_g[own.clone()], &mut self.laid_m[own.clone()]);
        let (mu, r, branches) = (pairs_mut(&mut self.mu[2 * own.start..2 * own.end], n), pairs_mut(&mut self.r[2 * own.start..2 * own.end], n), &mut self.branches[own.clone()]);
        let (dirty, touched) = (&mut self.dirty, &mut self.touched);
        for i in 0..n {
            let el = elements[i];
            let a = k.area[el.section].max(MIN_AREA_CM2);
            let j = k.length[el.section] / el.parts as f64 / 2.0;
            let (wall, own) = wall_of(k, el.section, own_circumference, viscous_layer);
            let cut = k.cut_off[el.section].max(0.0);
            let anew = k.anew[el.section];
            let sent = k.sent[el.section] / el.parts as f64 / 2.0;
            let (gives, pressed_in) = (k.gives_more[el.section], k.pressed_in[el.section]);
            let key = [a.to_bits(), j.to_bits(), wall.to_bits(), dt.to_bits(), laws, cut.to_bits(), anew.to_bits(), sent.to_bits(), gives.to_bits(), pressed_in.to_bits()];
            fresh[i] = laid[i] != key;
            if !fresh[i] {
                continue;
            }
            for &node in &el.nodes {
                if !dirty[node] {
                    dirty[node] = true;
                    touched.push(node);
                }
            }
            circ[i] = 2.0 * (PI * (a + cut)).sqrt() * if own { wall } else { 1.0 };
            let passed = passed_between(laid_a[i], a, laid_c[i], cut);
            let (grown, shrunk) = recounted_shares(laid_a[i], a, laid_c[i], cut, anew - laid_n[i]);
            let by = if laid_j[i] > 0.0 { [j / laid_j[i], a / laid_a[i], moving_share(a, -passed) * grown, kept_share(laid_a[i], passed) * shrunk] } else { [1.0; HELD_BY] };
            held_by[i] = if relaid[i] { std::array::from_fn(|x| held_by[i][x] * by[x]) } else { by };
            laid_a[i] = a;
            laid_c[i] = cut;
            laid_n[i] = anew;
            laid_s[i] = sent;
            laid_g[i] = gives;
            laid_m[i] = pressed_in;
            laid_j[i] = j;
            laid[i] = key;
            relaid[i] = true;
            let m = j * rho / a;
            mu[i] = [m, m];
            if viscous_layer {
                let (fitted_law, surfaces) = if own { (false, 1.0) } else { (fitted_law, surfaces) };
                let (unit, tau) = if fitted_law { fitted_scale(a) } else { (PI * AIR_VISCOSITY_CGS / (a * a) * wall * wall, 0.0) };
                let unit = unit * surfaces;
                let resistance = j * unit * DIFFUSIVE_A0;
                r[i] = [resistance, resistance];
                branches[i].lay(a, j, unit, tau, fitted_law, surfaces, dt, flow);
            } else {
                let viscous = j * viscous_per_length(a);
                r[i] = [viscous, viscous];
            }
        }
        for &e in &span.halo {
            let el = self.elements[e];
            let a = k.area[el.section].max(MIN_AREA_CM2);
            let j = k.length[el.section] / el.parts as f64 / 2.0;
            let (wall, own) = wall_of(k, el.section, self.own_circumference, self.viscous_layer);
            let cut = k.cut_off[el.section].max(0.0);
            let anew = k.anew[el.section];
            let sent = k.sent[el.section] / el.parts as f64 / 2.0;
            let (gives, pressed_in) = (k.gives_more[el.section], k.pressed_in[el.section]);
            let key = [a.to_bits(), j.to_bits(), wall.to_bits(), dt.to_bits(), laws | HALO, cut.to_bits(), anew.to_bits(), sent.to_bits(), gives.to_bits(), pressed_in.to_bits()];
            if self.laid[e] == key {
                continue;
            }
            for &n in &el.nodes {
                if span.held[n] && !self.dirty[n] {
                    self.dirty[n] = true;
                    self.touched.push(n);
                }
            }
            self.circ[e] = 2.0 * (PI * (a + cut)).sqrt() * if own { wall } else { 1.0 };
            self.laid_a[e] = a;
            self.laid_c[e] = cut;
            self.laid_n[e] = anew;
            self.laid_s[e] = sent;
            self.laid_g[e] = gives;
            self.laid_m[e] = pressed_in;
            self.laid_j[e] = j;
            self.laid[e] = key;
        }
        if !self.noise.options.piriform_fossa {
            for at in 0..self.pockets.len() {
                let (e, shut) = self.pocket_shut(at, k);
                if own.contains(&e) {
                    self.r[2 * e] += shut / 2.0;
                    self.r[2 * e + 1] += shut / 2.0;
                    self.laid[e] = [u64::MAX; LAID_KEYS];
                }
            }
        }
        if cfg!(feature = "tally") {
            let (mut moving, mut still) = (0, 0);
            for e in own.filter(|&e| self.fresh[e]) {
                if (tube::FIRST_PHARYNX_SECTION..=tube::LAST_MOUTH_SECTION).contains(&self.elements[e].section) {
                    moving += 1;
                } else {
                    still += 1;
                }
            }
            tally::spun(Piece::RelaidMoving, span.part, moving);
            tally::spun(Piece::RelaidStill, span.part, still);
        }
    }

    /**
        The rest of `part_lay`, its elements laid: its sinuses' terms; its nodes' air summed where an element at them
        was laid anew, and their walls'; its ends', its glottis's and its joins' terms. */
    /*
        (its nodes' walls, where their tissue was asked anew)

        (every array taken as a slice first: none's place or length read again after each store -- the arithmetic as
        before, node by node; the node_y's cleared first, as nothing before the walls reads them)

        (as on one core: its volume with its elements' areas as they stood, the rest what its walls displaced;
        and the same of the air a contact cuts off beside its passage -- of what its walls displaced, what
        falls on that air; and of its wall's surface, what has turned to its passage's air since, or from it)

        (and as on one core: of its whole's change, what its planes' own motion made, and what of that falls
        to the air beside its passage)

        (and as on one core: what the air under a tongue's top behind it has sent its passage since)

        (and as on one core: of its wall's surface, what its planes' own motion made)

        (as on one core: what a contact cut off of each node's air, or let back -- a shared node in each of its
        parts' copies alike)

        (first what its walls vented of the air beside it, as on one core: `vent_air`)

        (then, as on one core, what its planes' own motion made of the air beside its passage and of
        its passage's, each counted again at its own pressure, before the line between the two moves)

        (as on one core: laid again where its surface has changed, or its planes' own motion made some of it)

        (as on one core: its motion carried as its surface changes, with its walls' own and as patches
        of it turn)

        (as on one core: 2.4's piston, or the category's Pade form at the opening's area)

        (as on one core: a wall at its strength's limit holds its pressure, at the nodes this part steps -- a
        shared node in each of its parts' copies alike)

        (as on one core: a jet's loss past a widening, on the flow issuing from the narrower side)

        (as on one core: a jet into the open air recovers nothing) */
    fn part_lay_rest(&mut self, span: &Span, k: &TubeCoefficients) {
        let dt = self.time_step;
        let rho = AMBIENT_DENSITY_CGS;
        let stiffness = rho * SOUND_VELOCITY_CGS * SOUND_VELOCITY_CGS;
        if span.sinuses {
            for n in 0..tube::NUM_SINUS_SECTIONS {
                let s = tube::FIRST_SINUS_SECTION + n;
                let v = k.volume[s];
                let (a, l) = (k.area[s].max(MIN_AREA_CM2), k.length[s]);
                let key = [v.to_bits(), a.to_bits(), l.to_bits()];
                if self.sinus_laid[n] != key {
                    self.sinus_laid[n] = key;
                    self.sinus_surf[n] = 4.0 * PI * ((3.0 * v) / (4.0 * PI)).powf(2.0 / 3.0);
                    self.mu[self.neck[n]] = rho * l / a;
                    const EMPIRICAL_FACTOR: f64 = 15.0;
                    self.r[self.neck[n]] = EMPIRICAL_FACTOR * (8.0 * AIR_VISCOSITY_CGS * PI * l) / (a * a);
                    let c = self.cavity[n];
                    if !self.dirty[c] {
                        self.dirty[c] = true;
                        self.touched.push(c);
                    }
                }
            }
        }
        self.touch_walls(span.nodes.iter().copied());
        for &w in &span.radiating {
            let (e, end) = self.radiating[w];
            let mid = self.elements[e].nodes[1];
            if self.dirty[mid] != self.dirty[end] {
                let n = if self.dirty[mid] { end } else { mid };
                self.dirty[n] = true;
                self.touched.push(n);
            }
        }
        if self.node_y_live {
            self.node_y.iter_mut().for_each(|x| *x = 0.0);
            self.node_y_live = false;
        }
        let (fe_edges, half_step) = (self.fe_edges, 0.5 * dt);
        let (measured, cavity, sinus_mass_factor, tissue) = (self.sinus_walls_measured, self.cavity, self.sinus_mass_factor, self.wall_tissue);
        let (touched, dirty) = (&self.touched, &mut self.dirty[..]);
        let (vol, surf, mp, own) = (&mut self.vol[..], &mut self.surf[..], &mut self.mp[..], &mut self.own[..]);
        let (surf_turned, cut_vented) = (&mut self.surf_turned[..], &mut self.cut_vented[..]);
        let (parts, parts_from, laid_j, laid_a, circ) = (&self.parts[..], &self.parts_from[..], &self.laid_j[..], &self.laid_a[..], &self.circ[..]);
        let (moved, stepped_a) = (&mut self.moved[..], &mut self.stepped_a[..]);
        let (laid_c, stepped_c, cut_vol, cut_stood) = (&self.laid_c[..], &mut self.stepped_c[..], &mut self.cut_vol[..], &mut self.cut_stood[..]);
        let (laid_n, stepped_n) = (&self.laid_n[..], &mut self.stepped_n[..]);
        let (laid_s, stepped_s) = (&self.laid_s[..], &mut self.stepped_s[..]);
        let (again, cut_again, vol_stood) = (&mut self.again[..], &mut self.cut_again[..], &mut self.vol_stood[..]);
        let surf_again = &mut self.surf_again[..];
        let (laid_g, surf_gives) = (&self.laid_g[..], &mut self.surf_gives[..]);
        let (laid_m, surf_pressed) = (&self.laid_m[..], &mut self.surf_pressed[..]);
        for &n in touched {
            let (mut v, mut s) = (0.0, 0.0);
            let mut stood = 0.0;
            let (mut cut, mut was) = (0.0, 0.0);
            let (mut vented, mut turned) = (0.0, 0.0);
            let (mut anew, mut anew_beside) = (0.0, 0.0);
            let mut wall_again = 0.0;
            let mut sent = 0.0;
            let (mut gives, mut pressed_in) = (0.0, 0.0);
            for &(e, m) in &parts[parts_from[n]..parts_from[n + 1]] {
                v += GL_W[m] * laid_j[e] * laid_a[e];
                stood += GL_W[m] * laid_j[e] * stepped_a[e];
                cut += GL_W[m] * laid_j[e] * laid_c[e];
                was += GL_W[m] * laid_j[e] * stepped_c[e];
                let planes = laid_n[e] - stepped_n[e];
                let (walls, beside) = vented_area(stepped_a[e], laid_a[e], stepped_c[e], laid_c[e], planes);
                vented += GL_W[m] * laid_j[e] * walls;
                anew += GL_W[m] * laid_j[e] * planes;
                anew_beside += GL_W[m] * laid_j[e] * beside;
                sent += GL_W[m] * (laid_s[e] - stepped_s[e]);
                let part = GL_W[m] * laid_j[e] * circ[e];
                let faces = facing_share(laid_a[e], laid_c[e]);
                let faced = facing_share(stepped_a[e], stepped_c[e]);
                s += part * faces;
                gives += part * faces * laid_g[e];
                pressed_in += part * faces * laid_m[e];
                turned += part * (faces - faced);
                if planes != 0.0 {
                    wall_again += GL_W[m] * laid_j[e] * surface_again(circ[e], laid_a[e] + laid_c[e], planes) * faced;
                }
            }
            vol[n] = v;
            surf[n] = s;
            surf_gives[n] = gives;
            surf_pressed[n] = pressed_in;
            surf_turned[n] = turned;
            moved[n] = (if vented == 0.0 { (v + cut) - (stood + was) } else { ((v + cut) - (stood + was)) - vented }) - anew;
            if sent != 0.0 {
                moved[n] += sent;
            }
            cut_vol[n] = cut;
            cut_stood[n] = was;
            cut_vented[n] = vented;
            again[n] = anew - anew_beside;
            cut_again[n] = anew_beside;
            surf_again[n] = wall_again;
            vol_stood[n] = stood;
        }
        for &n in touched {
            for &(e, _) in &parts[parts_from[n]..parts_from[n + 1]] {
                stepped_a[e] = laid_a[e];
                stepped_c[e] = laid_c[e];
                stepped_n[e] = laid_n[e];
                stepped_s[e] = laid_s[e];
            }
        }
        if span.sinuses {
            for n in 0..tube::NUM_SINUS_SECTIONS {
                let c = cavity[n];
                if dirty[c] {
                    vol[c] += k.volume[tube::FIRST_SINUS_SECTION + n];
                    surf[c] += self.sinus_surf[n];
                }
            }
        }
        for &w in &span.radiating {
            let (e, end) = self.radiating[w];
            let mid = self.elements[e].nodes[1];
            if dirty[mid] {
                vol[mid] += vol[end];
                surf[mid] += surf[end];
                surf_gives[mid] += surf_gives[end];
                surf_pressed[mid] += surf_pressed[end];
                surf_turned[mid] += surf_turned[end];
                moved[mid] += moved[end];
                cut_vol[mid] += cut_vol[end];
                cut_stood[mid] += cut_stood[end];
                cut_vented[mid] += cut_vented[end];
                again[mid] += again[end];
                cut_again[mid] += cut_again[end];
                surf_again[mid] += surf_again[end];
                vol_stood[mid] += vol_stood[end];
                vol[end] = 0.0;
                surf[end] = 0.0;
                surf_gives[end] = 0.0;
                surf_pressed[end] = 0.0;
                surf_turned[end] = 0.0;
                moved[end] = 0.0;
                cut_vol[end] = 0.0;
                cut_stood[end] = 0.0;
                cut_vented[end] = 0.0;
                again[end] = 0.0;
                cut_again[end] = 0.0;
                surf_again[end] = 0.0;
                vol_stood[end] = 0.0;
            }
        }
        let vol_laid = &mut self.vol_laid[..];
        for &n in touched {
            if n == LUNGS {
                continue;
            }
            let bits = vol[n].to_bits();
            if vol_laid[n] != bits {
                vol_laid[n] = bits;
                mp[n] = vol[n] / stiffness;
            }
        }
        for &w in &span.radiating {
            mp[self.radiating[w].1] = 1.0;
        }
        if self.started {
            for &n in touched {
                let (vented, was) = (cut_vented[n], cut_stood[n]);
                if vented != 0.0 {
                    vent_air(n, vented, was, &mut self.cut_q);
                }
                let (passed, was) = if vented == 0.0 { (cut_vol[n] - was, was) } else { ((cut_vol[n] - was) - vented, was + vented) };
                let beside = cut_again[n];
                let (passed, was) = if beside == 0.0 {
                    (passed, was)
                } else {
                    let now = count_beside_again(n, beside, was, &mut self.cut_q);
                    (cut_vol[n] - now, now)
                };
                let planes = again[n];
                if planes != 0.0 && n != LUNGS {
                    count_again(n, planes, vol_stood[n], vol[n], self.held_at[n], &mut self.q, &mut self.q_prev, &mut self.hold);
                }
                if passed != 0.0 && n != LUNGS {
                    pass_air(n, passed, vol[n], was, self.held_at[n] != 0.0, &mut self.q, &mut self.q_prev, &mut self.cut_q);
                }
            }
        }
        let (mu, r, wall_laid) = (&mut self.mu[..], &mut self.r[..], &mut self.wall_laid[..]);
        let (wall_edge, edges, node_y) = (&self.wall_edge[..], &self.edges[..], &self.node_y[..]);
        for &n in touched {
            let e = wall_edge[n];
            if e == NONE {
                continue;
            }
            let (i, to) = (e - fe_edges, edges[e - fe_edges].to);
            let surface = surf[n].max(MIN_AREA_CM2);
            let again = surf_again[n];
            let gives = 1.0 + surf_gives[n] / surface;
            let pressed = surf_pressed[n] / surface;
            let anew = std::mem::replace(&mut self.wall_pressed[i], pressed) != pressed;
            if wall_laid[i] != surface.to_bits() || self.wall_gives[i] != gives || again != 0.0 || anew {
                wall_laid[i] = surface.to_bits();
                let (mass, damping, stiffness) = tissue_per_area(measured && cavity.contains(&n), sinus_mass_factor, tissue);
                let was = std::mem::replace(&mut self.wall_surface[i], surface);
                if was > 0.0 && (was != surface || again != 0.0) {
                    super::carry_surface(surface, was, surf_turned[n], again, n, to, e, &mut self.q, &mut self.q_prev, &mut self.used, &mut self.pi);
                }
                super::carry_tension(gives / std::mem::replace(&mut self.wall_gives[i], gives), to, &mut self.q, &mut self.q_prev);
                mu[e] = mass / surface;
                r[e] = (damping + slows(pressed)) / surface;
                mp[to] = surface / stiffness * gives;
                own[to] = mp[to] + half_step * node_y[to];
            }
        }
        self.any_pressed = self.wall_pressed.iter().any(|&by| by != 0.0);
        for &w in &span.radiating {
            let e = self.radiation[w];
            let (resistance, inductance) = match self.radiation_law {
                None => k.radiation[w],
                Some((delta, beta_c)) => pade_radiation(k.area[if w == 0 { tube::LAST_MOUTH_SECTION } else { tube::LAST_NOSE_SECTION }], delta, beta_c),
            };
            mu[e] = inductance;
            r[e] = 0.0;
            self.resistance[w] = resistance;
        }
        for &n in touched {
            own[n] = mp[n] + half_step * node_y[n];
            dirty[n] = false;
        }
        self.touched.clear();
        self.lay_press(k);
        for i in 0..self.pressed.len() {
            let n = self.pressed[i];
            if span.held[n] {
                self.hold_wall(n);
            }
        }
        if span.glottis {
            self.lay_glottis(k);
        }
        for &n in &span.joins {
            let jn = self.joins[n];
            let store = self.join_store[n];
            if store != NONE {
                self.stir_lost[store].2 = 0.0;
            }
            let (au, ad) = (k.area[jn.up.section].max(MIN_AREA_CM2), k.area[jn.down.section].max(MIN_AREA_CM2));
            let key = [au.to_bits(), ad.to_bits()];
            if self.join_laid[n] != key {
                self.join_laid[n] = key;
                self.join_c[n] = 0.5 * rho * (1.0 / (au.min(ad) * au.min(ad)) - 1.0 / (au.max(ad) * au.max(ad)));
                self.join_length[n] = REATTACHMENT_STEP_HEIGHTS * ((au.max(ad) / PI).sqrt() - (au.min(ad) / PI).sqrt());
            }
            let c = self.join_c[n];
            let fraction = jn.given_back(self.borda_carnot, k, [au, ad]);
            if fraction >= 1.0 || c <= 0.0 {
                continue;
            }
            let narrow = if jn.branch || ad < au { jn.down } else { jn.up };
            if !span.owns(&narrow) {
                continue;
            }
            let flow = if narrow.count == 2 { 0.5 * (self.u[narrow.edge] + self.u[narrow.edge + 1]) } else { self.u[narrow.edge] };
            let share = if self.reattachment { recovered_share(fraction, c, jn.lagged.abs(), flow) } else { fraction };
            let lost = (1.0 - share) * c;
            if store != NONE {
                self.stir_lost[store] = (narrow.edge / 2, ad > au, lost);
            }
            let (pos, neg) = if narrow.count == 2 { (&mut self.jpos[narrow.edge / 2], &mut self.jneg[narrow.edge / 2]) } else { (&mut self.cpos[narrow.edge], &mut self.cneg[narrow.edge]) };
            if ad > au {
                *pos += lost;
            } else {
                *neg += lost;
            }
        }
        for &w in &span.radiating {
            self.lay_end(k, w);
        }
    }

    /**
        The jets' turbulence (as the main thread laid it: `terms`) on the elements of a part's own it strikes, as on
        one core (`jets_strike`), and the volumes' growth into its sinks: `lay`'s last part. */
    // (as on one core: the air its nodes' walls displaced, a sink where a node's air grows)
    fn part_noise(&mut self, span: &Span, terms: &[JetTerm]) {
        let dt = self.time_step;
        for r in &span.node_runs {
            self.f[r.clone()].fill(0.0);
        }
        self.jets_strike(terms, |e| span.struck(e));
        let ((l1, l2), (a1, a2)) = ((self.glottis.0[0], self.glottis.0[1]), (self.glottis.1[0], self.glottis.1[1]));
        let glottis_volume = l1 * a1 + l2 * a2;
        let started = self.started;
        for r in &span.node_runs {
            for (f, moved) in self.f[r.clone()].iter_mut().zip(self.moved[r.clone()].iter_mut()) {
                if *moved != 0.0 {
                    if started {
                        *f += *moved / dt;
                    }
                    *moved = 0.0;
                }
            }
        }
        if self.started && self.folds_displace && span.glottis {
            let half = 0.5 * (glottis_volume - self.glottis_volume) / dt;
            self.f[self.trachea_top] += half;
            self.f[self.pharynx_bottom] += half;
        }
        if span.glottis {
            self.glottis_volume = glottis_volume;
            self.f[self.pharynx_bottom] -= self.injected;
        }
    }

    /**
        The air's velocity held where an element was laid anew (step_laid's), for a part's edges: its momenta by its
        stretch, its viscous branches' flows by its widening and their momenta those flows' on the branches as laid. */
    /*
        (every array cut to the part's elements first, an element's two edges a pair: the same products)

        (as on one core: an element shorter than the step carries refused before it is stepped)

        (the fourth, the share kept at a cut, is the thermal layer's, which steps on one core) */
    fn part_hold(&mut self, span: &Span) {
        let own = span.elements.clone();
        let (n, edges) = (own.len(), 2 * own.start..2 * own.end);
        let viscous = self.viscous_layer;
        let (least_j, laid_j) = (self.least_j, &self.laid_j[own.clone()]);
        let (relaid, held_by, branches) = (&mut self.relaid[own.clone()], &self.held_by[own.clone()], &self.branches[own]);
        let pi = pairs_mut(&mut self.pi[edges.clone()], n);
        let (vmom, vflow) = (pairs_mut(&mut self.vmom[edges.clone()], n), pairs_mut(&mut self.vflow[edges], n));
        for k in 0..n {
            if !relaid[k] {
                continue;
            }
            relaid[k] = false;
            assert!(laid_j[k] >= least_j, "an element is {:.4} cm long, shorter than the step carries ({:.4} cm): more steps a sample (oversampling=)", 2.0 * laid_j[k], 2.0 * least_j);
            let [stretch, widening, moving, _] = held_by[k];
            for q in 0..2 {
                pi[k][q] *= stretch * moving;
                if viscous {
                    for i in 0..DIFFUSIVE_N {
                        vflow[k][q][i] *= widening * moving;
                        vmom[k][q][i] = branches[k].l[i] * vflow[k][q][i];
                    }
                }
            }
        }
    }

    /**
        A part's flows from its momenta, its nodes' pressures, and its edges' drives from them over their masses
        (`correct`'s first half: M_u^-1 B p). */
    fn part_tmp(&mut self, span: &Span) {
        let own = span.elements.clone();
        let wall_first = self.fe_edges + self.walls.first;
        let flows = |u: &mut [f64], pi: &[f64], mu: &[f64], edges: Range<usize>| {
            for ((u, pi), mu) in u[edges.clone()].iter_mut().zip(&pi[edges.clone()]).zip(&mu[edges]) {
                *u = pi / mu;
            }
        };
        flows(&mut self.u, &self.pi, &self.mu, 2 * own.start..2 * own.end);
        for &e in &span.lumped {
            self.u[e] = self.pi[e] / self.mu[e];
        }
        for r in &span.wall_runs {
            flows(&mut self.u, &self.pi, &self.mu, wall_first + r.start..wall_first + r.end);
        }
        for r in &span.node_runs {
            for ((p, q), mp) in self.p[r.clone()].iter_mut().zip(&self.q[r.clone()]).zip(&self.mp[r.clone()]) {
                *p = q / mp;
            }
        }
        if span.glottis {
            self.p[LUNGS] = 0.0;
        }
        for &w in &span.radiating {
            self.p[self.radiating[w].1] = 0.0;
        }
        self.part_b(span, false);
    }

    /**
        B x over a part's edges (apply_b's): from the pressures into `tmp` over each edge's mass, or from the corrected
        pressures into `force`. */
    /*
        (an element alone by its nodes; a run as a window on them, each element's first node the last one's end --
        the same arithmetic, edge by edge) */
    fn part_b(&mut self, span: &Span, force: bool) {
        let fe = self.fe_edges;
        let (x, out) = if force { (&self.pt, &mut self.force) } else { (&self.p, &mut self.tmp) };
        let over = |e: usize, v: f64| if force { v } else { v / self.mu[e] };
        for (run, base) in &span.element_runs {
            if *base == NONE {
                for e in run.clone() {
                    let [a, b, c] = self.elements[e].nodes;
                    let (xa, xb, xc) = (x[a], x[b], x[c]);
                    for q in 0..2 {
                        out[2 * e + q] = over(2 * e + q, D[q][0] * xa + D[q][1] * xb + D[q][2] * xc);
                    }
                }
                continue;
            }
            let n = run.len();
            let window = &x[*base..*base + 2 * n + 1];
            let (mut xa, ends) = (window[0], window[1..].as_chunks::<2>().0);
            let outs = pairs_mut(&mut out[2 * run.start..2 * run.end], n);
            if force {
                for (&[xb, xc], o) in ends.iter().zip(outs) {
                    *o = [D[0][0] * xa + D[0][1] * xb + D[0][2] * xc, D[1][0] * xa + D[1][1] * xb + D[1][2] * xc];
                    xa = xc;
                }
            } else {
                for ((&[xb, xc], o), mu) in ends.iter().zip(outs).zip(pairs(&self.mu[2 * run.start..2 * run.end], n)) {
                    *o = [(D[0][0] * xa + D[0][1] * xb + D[0][2] * xc) / mu[0], (D[1][0] * xa + D[1][1] * xb + D[1][2] * xc) / mu[1]];
                    xa = xc;
                }
            }
        }
        for &e in &span.lumped {
            let edge = self.edges[e - fe];
            out[e] = over(e, if edge.to == ATMOSPHERE { 0.0 } else { x[edge.to] } - x[edge.from]);
        }
        let (first, acoustic) = (fe + self.walls.first, self.walls.acoustic);
        for (r, base) in &span.wall_windows {
            let (edges, from, at) = (first + r.start..first + r.end, &x[*base..*base + r.len()], &x[acoustic + r.start..acoustic + r.end]);
            if force {
                for ((o, &from), &at) in out[edges].iter_mut().zip(from).zip(at) {
                    *o = at - from;
                }
            } else {
                for (((o, &from), &at), mu) in out[edges.clone()].iter_mut().zip(from).zip(at).zip(&self.mu[edges]) {
                    *o = (at - from) / mu;
                }
            }
        }
    }

    /**
        B^T y over a part's edges into its nodes' inflows (apply_bt's), but at the nodes it shares (`part_gather`): from
        the drives over the masses (`tmp`), or from the flows. */
    /*
        (as part_b's: each node's inflows added in the elements' order, an element's three in theirs)

        (each wall at a node of its own: their order among themselves no matter) */
    fn part_scatter(&mut self, span: &Span, flows: bool) {
        let fe = self.fe_edges;
        let y = if flows { &self.u } else { &self.tmp };
        let acc = &mut self.acc;
        for &n in &span.interior {
            acc[n] = 0.0;
        }
        for (run, base) in &span.element_runs {
            if *base == NONE {
                for e in run.clone() {
                    let (y0, y1) = (y[2 * e], y[2 * e + 1]);
                    let nodes = self.elements[e].nodes;
                    for m in 0..3 {
                        acc[nodes[m]] += D[0][m] * y0 + D[1][m] * y1;
                    }
                }
                continue;
            }
            let n = run.len();
            let (first, rest) = acc[*base..*base + 2 * n + 1].split_at_mut(1);
            let mut at_a = &mut first[0];
            for (&[y0, y1], [mid, end]) in pairs(&y[2 * run.start..2 * run.end], n).iter().zip(rest.as_chunks_mut::<2>().0) {
                *at_a += D[0][0] * y0 + D[1][0] * y1;
                *mid += D[0][1] * y0 + D[1][1] * y1;
                *end += D[0][2] * y0 + D[1][2] * y1;
                at_a = end;
            }
        }
        for &e in &span.lumped {
            let edge = self.edges[e - fe];
            acc[edge.from] -= y[e];
            if edge.to != ATMOSPHERE {
                acc[edge.to] += y[e];
            }
        }
        let (first, (acc, at)) = (fe + self.walls.first, acc.split_at_mut(self.walls.acoustic));
        for (r, base) in &span.wall_windows {
            for ((yw, from), at) in y[first + r.start..first + r.end].iter().zip(&mut acc[*base..*base + r.len()]).zip(&mut at[r.clone()]) {
                *from -= yw;
                *at = 0.0 + yw;
            }
        }
    }

    /**
        A shared node's inflow, every element's at it in their order (its `parts`, the other parts' values as posted),
        then its wall's: as apply_bt sums it. */
    fn part_gather(&mut self, span: &Span, flows: bool) {
        let y = if flows { &self.u } else { &self.tmp };
        for &c in &span.cut {
            let mut v = 0.0;
            for &(e, m) in &self.parts[self.parts_from[c]..self.parts_from[c + 1]] {
                v += D[0][m] * y[2 * e] + D[1][m] * y[2 * e + 1];
            }
            let w = self.wall_edge[c];
            if w != NONE {
                v -= y[w];
            }
            self.acc[c] = v;
        }
    }

    /// A part's corrected pressures (`correct`'s second half), the lungs' held, and its edges' drives from them, its walls' own muscles' with them (`press_walls`).
    /*
        (the glottis's two nodes together, where they share a compliance -- `correct`'s: both the glottis's part's
        own, no other part's element at either) */
    fn part_force(&mut self, span: &Span) {
        let dt = self.time_step;
        let twelfth = dt * dt / 12.0;
        for r in &span.node_runs {
            for (((pt, p), acc), own) in self.pt[r.clone()].iter_mut().zip(&self.p[r.clone()]).zip(&self.acc[r.clone()]).zip(&self.own[r.clone()]) {
                *pt = p - twelfth * acc / own;
            }
        }
        if span.glottis && self.shared > 0.0 {
            let (a, b) = (self.trachea_top, self.pharynx_bottom);
            let [xa, xb] = self.with_shared([self.acc[a], self.acc[b]]);
            self.pt[a] = self.p[a] - dt * dt / 12.0 * xa;
            self.pt[b] = self.p[b] - dt * dt / 12.0 * xb;
        }
        for &w in &span.radiating {
            self.pt[self.radiating[w].1] = 0.0;
        }
        if span.glottis {
            self.pt[LUNGS] = self.lungs;
        }
        self.part_b(span, true);
        if self.any_pressed {
            let (drives, by) = (self.fe_edges + self.walls.first, self.walls.first);
            for (r, _) in &span.wall_windows {
                let pressed = &self.wall_pressed[by + r.start..by + r.end];
                self.force[drives + r.start..drives + r.end].iter_mut().zip(pressed).for_each(|(drive, by)| *drive += by);
            }
        }
    }

    /**
        A part's flows solved (proceed_time_step_with's, without the account): its elements', its lumped edges' and
        walls', its radiating ends'. */
    /*
        (each element's two edges a pair, every array cut to the part's elements: no bound checked an element --
        the arithmetic proceed_time_step_with's, edge by edge, as before)

        (what strikes here, as on one core: its push on the mean)

        (the walls' edges as their runs, two at a time where neither is in a block: each lane an edge's arithmetic
        in its order, as one at a time -- the compiler free to take the two together; the same bytes) */
    fn part_solve(&mut self, span: &Span) {
        let dt = self.time_step;
        let own = span.elements.clone();
        let (n, edges, viscous, flow) = (own.len(), 2 * own.start..2 * own.end, self.viscous_layer, self.branch_flow);
        let (mu, r, force, block) = (pairs(&self.mu[edges.clone()], n), pairs(&self.r[edges.clone()], n), pairs(&self.force[edges.clone()], n), pairs(&self.in_block[edges.clone()], n));
        let (u, um, pi) = (pairs_mut(&mut self.u[edges.clone()], n), pairs_mut(&mut self.um[edges.clone()], n), pairs_mut(&mut self.pi[edges.clone()], n));
        let (vmom, vflow) = (pairs_mut(&mut self.vmom[edges.clone()], n), pairs_mut(&mut self.vflow[edges.clone()], n));
        let (jpos, jneg, branches) = (&self.jpos[own.clone()], &self.jneg[own.clone()], &self.branches[own.clone()]);
        let strike = &self.strike[own.clone()];
        for k in 0..n {
            if block[k][0] {
                continue;
            }
            let b = &branches[k];
            let ((psi, h0), h1) = if !viscous {
                ((0.0, 0.0), 0.0)
            } else if flow {
                ((b.psi, branches_drive_flow(&b.rk, &vflow[k][0])), branches_drive_flow(&b.rk, &vflow[k][1]))
            } else {
                ((b.psi, branches_drive(&b.rk, &vmom[k][0], &b.l)), branches_drive(&b.rk, &vmom[k][1], &b.l))
            };
            let (m, beta) = (mu[k][0], 2.0 * mu[k][0] / dt + r[k][0] + psi);
            let g0 = 2.0 * m * u[k][0] / dt - force[k][0] + h0;
            let g1 = 2.0 * m * u[k][1] / dt - force[k][1] + h1;
            let sum = g0 + g1;
            let [resists, pushes] = strike[k];
            let (with, drive) = (beta + resists, sum - pushes);
            let c = if drive >= 0.0 { jpos[k] } else { jneg[k] };
            let mean = drive / (with + (with * with + c * drive.abs()).sqrt());
            let delta = 0.5 * (g0 - g1) / beta;
            let centred = [1.0, -1.0].map(|sign| mean + sign * delta);
            if viscous && flow {
                for q in 0..2 {
                    branches_step_flow::<false>(centred[q], &b.r, &b.low_over_high, &b.r_over_high, &mut vflow[k][q]);
                }
            } else if viscous {
                branches_step_pair(centred, b, &mut vmom[k], &mut vflow[k]);
            }
            for q in 0..2 {
                let u1 = 2.0 * centred[q] - u[k][q];
                um[k][q] = centred[q];
                pi[k][q] = m * u1;
                u[k][q] = u1;
            }
        }
        let wall_first = self.fe_edges + self.walls.first;
        for &e in &span.lumped {
            if self.in_block[e] {
                continue;
            }
            let (m, u0) = (self.mu[e], self.u[e]);
            let [resists, pushes] = if e == self.glottis_edge { on_an_edge(self.glottis_strike, dt) } else { [0.0; 2] };
            let one = lumped_flow(dt, m, u0, self.force[e] + pushes, self.r[e] + resists, self.cpos[e], self.cneg[e]);
            self.um[e] = one;
            let u1 = 2.0 * one - u0;
            self.pi[e] = m * u1;
            self.u[e] = u1;
        }
        for run in &span.wall_runs {
            let edges = wall_first + run.start..wall_first + run.end;
            let n = edges.len();
            let h = n / 2;
            let (mu, force, r) = (pairs(&self.mu[edges.clone()], h), pairs(&self.force[edges.clone()], h), pairs(&self.r[edges.clone()], h));
            let (cpos, cneg, block) = (pairs(&self.cpos[edges.clone()], h), pairs(&self.cneg[edges.clone()], h), pairs(&self.in_block[edges.clone()], h));
            let (u, um, pi) = (pairs_mut(&mut self.u[edges.clone()], h), pairs_mut(&mut self.um[edges.clone()], h), pairs_mut(&mut self.pi[edges.clone()], h));
            for k in 0..h {
                if block[k][0] || block[k][1] {
                    for q in 0..2 {
                        if block[k][q] {
                            continue;
                        }
                        let one = lumped_flow(dt, mu[k][q], u[k][q], force[k][q], r[k][q], cpos[k][q], cneg[k][q]);
                        um[k][q] = one;
                        let u1 = 2.0 * one - u[k][q];
                        pi[k][q] = mu[k][q] * u1;
                        u[k][q] = u1;
                    }
                    continue;
                }
                let u0 = u[k];
                let two = [0, 1].map(|q| lumped_flow(dt, mu[k][q], u0[q], force[k][q], r[k][q], cpos[k][q], cneg[k][q]));
                let u1 = [2.0 * two[0] - u0[0], 2.0 * two[1] - u0[1]];
                um[k] = two;
                pi[k] = [mu[k][0] * u1[0], mu[k][1] * u1[1]];
                u[k] = u1;
            }
            if n % 2 == 1 {
                let e = edges.end - 1;
                if !self.in_block[e] {
                    let (m, u0) = (self.mu[e], self.u[e]);
                    let one = lumped_flow(dt, m, u0, self.force[e], self.r[e], self.cpos[e], self.cneg[e]);
                    self.um[e] = one;
                    let u1 = 2.0 * one - u0;
                    self.pi[e] = m * u1;
                    self.u[e] = u1;
                }
            }
        }
        for &w in &span.radiating {
            self.radiate(w);
        }
    }

    /**
        What a part's step did to the jets' turbulence (`Jets`), as one core books it (step_laid): its strikes, by the
        jet's kind (`jets_struck`); what the glottis's edge's jet lost, the part's that steps the glottis; and what its
        stores were fed (`store_fed`, its span's `stirred`). */
    fn part_jets(&mut self, span: &Span, terms: &[JetTerm]) -> Jets {
        let mut jets = NO_JETS;
        if span.glottis {
            self.glottis_jet = self.glottis_jet_lost();
            jets.glottis = self.glottis_jet;
        }
        jets.struck = self.jets_struck(terms, |e| span.struck(e), |e| self.element_flowed(e));
        for (f, &s) in jets.fed.iter_mut().zip(&span.stirred) {
            *f = self.store_fed(s);
        }
        jets
    }

    /// A part's flows for the noise as one core takes them (step_laid's `flows`, `current`), into its `flows`.
    fn part_currents(&mut self, span: &Span) {
        for &i in &span.currents {
            self.flows[i] = self.current(i);
        }
    }

    /// A part's step ended: its nodes' contents from their inflows, its flows kept, its joins' recoveries.
    /*
        (the glottis's two nodes together, where they share a compliance -- proceed_time_step_with's: what each
        would have taken alone, given to the two with the shared one between them) */
    fn part_finish(&mut self, span: &Span, k: &TubeCoefficients) {
        let dt = self.time_step;
        std::mem::swap(&mut self.q, &mut self.q_prev);
        for &w in &span.radiating {
            let end = self.radiating[w].1;
            self.acc[end] = 0.0;
            self.f[end] = 0.0;
        }
        for r in &span.node_runs {
            for (((q, q_prev), acc), f) in self.q[r.clone()].iter_mut().zip(&self.q_prev[r.clone()]).zip(&self.acc[r.clone()]).zip(&self.f[r.clone()]) {
                *q = q_prev + dt * (acc - f);
            }
        }
        if span.glottis && self.implicit_glottis {
            let (a, b) = (self.trachea_top, self.pharynx_bottom);
            let alone = [a, b].map(|n| self.own[n] * (self.q[n] - self.q_prev[n]) / self.mp[n]);
            let [da, db] = self.with_shared(alone);
            self.q[a] = self.q_prev[a] + self.mp[a] * da;
            self.q[b] = self.q_prev[b] + self.mp[b] * db;
            self.shared_moved = self.shared * (db - da);
        }
        let own = span.elements.clone();
        let wall_first = self.fe_edges + self.walls.first;
        self.used[2 * own.start..2 * own.end].copy_from_slice(&self.u[2 * own.start..2 * own.end]);
        for &e in &span.lumped {
            self.used[e] = self.u[e];
        }
        for r in &span.wall_runs {
            let edges = wall_first + r.start..wall_first + r.end;
            self.used[edges.clone()].copy_from_slice(&self.u[edges]);
        }
        std::mem::swap(&mut self.f_prev, &mut self.f);
        self.started = true;
        for &n in &span.joins {
            let jn = self.joins[n];
            let flow_at = |s: &Side| -> f64 {
                if s.count == 1 {
                    self.u[s.edge]
                } else {
                    0.5 * (self.u[s.edge] + self.u[s.edge + 1])
                }
            };
            let (au, ad) = (k.area[jn.up.section].max(MIN_AREA_CM2), k.area[jn.down.section].max(MIN_AREA_CM2));
            let flow = if jn.branch || ad < au { flow_at(&jn.down) } else { flow_at(&jn.up) };
            let an = au.min(ad);
            let c = self.join_c[n];
            let fraction = jn.given_back(self.borda_carnot, k, [au, ad]);
            let target = if ad > au && flow > 0.0 {
                -fraction * c * flow * flow
            } else if au > ad && flow < 0.0 {
                fraction * c * flow * flow
            } else {
                0.0
            };
            let reach = if self.reattachment {
                let length = self.join_length[n];
                let held = if fraction * c > 0.0 { (jn.lagged.abs() / (fraction * c)).sqrt() } else { 0.0 };
                if length > 0.0 {
                    1.0 - (-dt * (flow.abs().max(held) / an) / length).exp()
                } else {
                    1.0
                }
            } else {
                1.0
            };
            self.joins[n].lagged += reach * (target - jn.lagged);
        }
    }

    /// Whether it has stepped since it was made or its motion set at rest (a crew is made from a model at rest).
    pub fn has_stepped(&self) -> bool {
        self.started
    }
}

/// The stage `i` of step `s` (LAID ..= FINISHED) counted from the first's first, 1; the step and the stage of one.
#[inline]
fn stage_at(s: u64, i: u64) -> u64 {
    4 * (s - 1) + i
}

#[inline]
fn step_of(g: u64) -> u64 {
    g.div_ceil(4)
}

#[inline]
fn stage_of(g: u64) -> u64 {
    (g - 1) % 4 + 1
}

/**
    A worker's wait for the next step's record: spun, then slept once it has waited past IDLE (woken by the step that
    ends it). False once the crew is let go. (Its spins tallied for part `p`: src/tally.rs.) */
// (said asleep before the count is read again, as the main thread counts before it reads who sleeps)
fn wait_ready(shared: &Shared, asleep: &AtomicBool, want: u64, p: usize) -> bool {
    let (mut spins, mut since) = (0u32, None::<Instant>);
    loop {
        if shared.ready.0.load(Ordering::Acquire) >= want {
            tally::spun(Piece::WaitReady, p, spins as u64);
            return true;
        }
        if shared.stop.load(Ordering::Acquire) {
            return false;
        }
        spins = spins.wrapping_add(1);
        if spins % 256 == 0 && since.get_or_insert_with(Instant::now).elapsed() > IDLE {
            asleep.store(true, Ordering::SeqCst);
            if shared.ready.0.load(Ordering::SeqCst) < want && !shared.stop.load(Ordering::SeqCst) {
                std::thread::park();
            }
            asleep.store(false, Ordering::SeqCst);
            since = None;
        }
        std::hint::spin_loop();
    }
}

/// A part's elements' values at its shared nodes posted for the step.
// SAFETY: this parity's values are read by none until the count below tells of them (Shared).
fn post(board: &Post, s: u64, boundary: &[usize], y: &[f64]) {
    let slot = unsafe { &mut (*board.values.get())[(s & 1) as usize] };
    for (j, &e) in boundary.iter().enumerate() {
        slot[2 * j] = y[2 * e];
        slot[2 * j + 1] = y[2 * e + 1];
    }
    board.done.store(s, Ordering::Release);
}

/**
    The other parts' elements' values at a part's shared nodes, as they posted them for the step, into `y` (posted:
    the stage's taker has seen them so, `takeable` or the main thread's `until`). */
// SAFETY: posted, and not written again until this part has posted what follows from it.
fn read(shared: &Shared, span: &Span, s: u64, flows: bool, y: &mut [f64]) {
    let post = |q: usize| if flows { &shared.boards[q].x2.0 } else { &shared.boards[q].x1.0 };
    for &(e, q, j) in &span.reads {
        debug_assert!(post(q).done.load(Ordering::Acquire) >= s, "a part's values read before they were posted");
        let slot = unsafe { &(*post(q).values.get())[(s & 1) as usize] };
        y[2 * e] = slot[2 * j];
        y[2 * e + 1] = slot[2 * j + 1];
    }
}

/**
    An element's two edges' viscous branches stepped from their centred flows `um` (`branches_step`'s, without the
    losses), lane by lane: the compiler free to take the two edges together. */
#[inline(always)]
fn branches_step_pair(um: [f64; 2], b: &Branches, mom: &mut [[f64; DIFFUSIVE_N]; 2], flow: &mut [[f64; DIFFUSIVE_N]; 2]) {
    for i in 0..DIFFUSIVE_N {
        for q in 0..2 {
            let v0 = mom[q][i] / b.l[i];
            let v1 = (b.low[i] * v0 + b.r[i] * um[q]) / b.high[i];
            mom[q][i] = b.l[i] * v1;
            flow[q][i] = v1;
        }
    }
}

/**
    A lumped edge's centred flow solved from its mass `m`, its flow `u0`, the pressures' drive `force`, its resistance
    `r` and its jet's loss for a flow either way (never negative: the root real): step_laid's arithmetic, in its
    order. Nothing else acts on it. */
#[inline(always)]
fn lumped_flow(dt: f64, m: f64, u0: f64, force: f64, r: f64, cpos: f64, cneg: f64) -> f64 {
    let g = 2.0 * m * u0 / dt - force;
    let beta = 2.0 * m / dt + r;
    let c = if g >= 0.0 { cpos } else { cneg };
    2.0 * g / (beta + (beta * beta + 4.0 * c * g.abs()).sqrt())
}

/**
    A part's step's first stage: its elements laid (but where they were laid `ahead`), its pressures' terms at its shared
    nodes posted, its own scattered. */
fn laid(m: &mut PassiveModel, span: &Span, k: &TubeCoefficients, shared: &Shared, s: u64, ahead: bool) {
    let p = span.part;
    counted(s, p, Piece::PartLay, || m.part_lay(span, k, ahead));
    counted(s, p, Piece::PartHold, || m.part_hold(span));
    counted(s, p, Piece::PartTmp, || m.part_tmp(span));
    counted(s, p, Piece::PostTerms, || post(&shared.boards[span.part].x1.0, s, &span.boundary, &m.tmp));
    counted(s, p, Piece::ScatterTerms, || m.part_scatter(span, false));
}

/// `f`, counted as `piece` of part `p` where step `s` is sampled (src/tally.rs; nothing without the feature).
#[inline(always)]
fn counted<R>(s: u64, p: usize, piece: Piece, f: impl FnOnce() -> R) -> R {
    let bracket = Bracket::at(s);
    let r = f();
    bracket.end(piece, p);
    r
}

/// Its second, once the parts beside it have posted theirs: their terms read, its pressures corrected.
fn corrected(m: &mut PassiveModel, span: &Span, shared: &Shared, s: u64) {
    let p = span.part;
    counted(s, p, Piece::ReadTerms, || read(shared, span, s, false, &mut m.tmp));
    counted(s, p, Piece::GatherTerms, || m.part_gather(span, false));
    counted(s, p, Piece::PartForce, || m.part_force(span));
}

/**
    Its third, once the step's noise is posted: the jets' turbulence laid where it strikes in it, its flows solved and
    posted, its currents made (`m.flows`) and what its step did to the jets (`part_jets`) -- a worker's posted on
    `currents`, the main thread's part's returned --, its own flows scattered. */
/*
    SAFETY: as `post`'s.

    SAFETY: as `post`'s. */
fn solved(m: &mut PassiveModel, span: &Span, shared: &Shared, s: u64, terms: &[JetTerm], currents: Option<&Currents>) -> Jets {
    let p = span.part;
    counted(s, p, Piece::PartNoise, || m.part_noise(span, terms));
    counted(s, p, Piece::PartSolve, || m.part_solve(span));
    counted(s, p, Piece::PostFlows, || post(&shared.boards[span.part].x2.0, s, &span.boundary, &m.u));
    let jets = counted(s, p, Piece::PartCurrents, || {
        m.part_currents(span);
        let jets = m.part_jets(span, terms);
        if let Some(board) = currents {
            let slot = unsafe { &mut (*board.values.get())[(s & 1) as usize] };
            for (j, &i) in span.currents.iter().enumerate() {
                slot[j] = m.flows[i];
            }
            unsafe { (*board.jets.get())[(s & 1) as usize] = jets };
            board.done.store(s, Ordering::Release);
        }
        jets
    });
    counted(s, p, Piece::ScatterFlows, || m.part_scatter(span, true));
    jets
}

/**
    The next step's elements laid where its record is posted (a step ahead within a call: `Crew::post`), once the part
    has solved and posted the step's flows -- what its first stage would lay, which the step's last stage reads none of
    (`part_lay_elements`): laid while the part would wait on its neighbours' flows, rather than while they would wait on
    its terms. The same arithmetic on the same values: the same bytes. Whether it was (the step laid ahead). */
// SAFETY: written before `ready` told of it, and not written again until every part is done with its step (RECORDS).
fn lay_ahead(m: &mut PassiveModel, span: &Span, shared: &Shared, s: u64) -> bool {
    if shared.ready.0.load(Ordering::Acquire) <= s {
        return false;
    }
    let k = unsafe { &(*shared.records[((s + 1) as usize) % RECORDS].get()).tube };
    counted(s, span.part, Piece::LayAhead, || m.part_lay_elements(span, k));
    true
}

/// Its last, once the parts beside it have posted their flows: theirs read, its nodes stepped, its outputs posted.
fn finished(m: &mut PassiveModel, span: &Span, k: &TubeCoefficients, shared: &Shared, s: u64, kept: &mut [f64]) {
    let p = span.part;
    counted(s, p, Piece::ReadFlows, || read(shared, span, s, true, &mut m.u));
    counted(s, p, Piece::GatherFlows, || m.part_gather(span, true));
    counted(s, p, Piece::PartFinish, || m.part_finish(span, k));
    counted(s, p, Piece::Outputs, || outputs(m, span, shared, s, kept));
}

/**
    A part's outputs at the step posted, its skin's walls' flows kept (`kept`, RING steps of them), and its skin summed
    on the part's before as many steps behind as it is parts from the first. */
// SAFETY: as `post`'s, RING steps of them.
fn outputs(m: &PassiveModel, span: &Span, shared: &Shared, s: u64, kept: &mut [f64]) {
    let out = &shared.boards[span.part].outputs.0;
    let slot = (s as usize) % RING;
    for &w in &span.radiating {
        let e = m.radiating[w].0;
        let v = D[0][2] * m.u[2 * e] + D[1][2] * m.u[2 * e + 1];
        unsafe {
            if w == 0 {
                (*out.mouth.get())[slot] = v;
            } else {
                (*out.nostrils.get())[slot] = v;
            }
        }
    }
    out.done.store(s, Ordering::Release);
    let n = span.skin.len();
    for (j, &e) in span.skin.iter().enumerate() {
        kept[slot * n + j] = m.u[e];
    }
    let lag = span.part as u64;
    if s > lag {
        sum_skin(m.noise.options.radiation_from_skin, span, shared, s - lag, kept);
    }
}

/**
    A part's skin summed at step `t` (once): the part's before's sum, then its walls' flows in the nodes' order -- the
    skin's sum on one core, part after part. */
/*
    SAFETY: summed (the stage's taker has seen it so: `takeable`), and not written again for RING steps.

    SAFETY: as `post`'s. */
fn sum_skin(on: bool, span: &Span, shared: &Shared, t: u64, kept: &[f64]) {
    let out = &shared.boards[span.part].outputs.0;
    if out.summed.load(Ordering::Relaxed) >= t {
        return;
    }
    let slot = (t as usize) % RING;
    let mut skin = if span.part == 0 {
        0.0
    } else {
        let before = &shared.boards[span.part - 1].outputs.0;
        debug_assert!(before.summed.load(Ordering::Acquire) >= t, "a part's skin summed before the part before's");
        unsafe { (*before.skin.get())[slot] }
    };
    if on {
        let n = span.skin.len();
        for &v in &kept[slot * n..(slot + 1) * n] {
            skin += v;
        }
    }
    unsafe {
        (*out.skin.get())[slot] = skin;
    }
    out.summed.store(t, Ordering::Release);
}

/**
    A crew let go should a part's stage panic, on its worker or where the main thread steps it, so that the threads
    waiting on what it would have posted end in their turn -- a worker returning, the main thread unwinding (`until`) --
    rather than spin for ever: the panic's own message said by its thread. */
struct LetGo<'a>(&'a Shared);

impl Drop for LetGo<'_> {
    fn drop(&mut self) {
        if std::thread::panicking() {
            self.0.stop.store(true, Ordering::SeqCst);
        }
    }
}

/**
    Whether worker part `p`'s stage `g`, its stage before done, can be taken: all it reads posted -- for its first, the
    step's record; its second, the terms of the parts beside it; its third, the step's noise; its last, their flows and
    the part before's skin summed as far as its own sum reads it (to the call's last step, at that step). */
fn takeable(shared: &Shared, spans: &[Span], p: usize, g: u64) -> bool {
    let (s, span, boards) = (step_of(g), &spans[p], &shared.boards);
    match stage_of(g) {
        LAID => shared.ready.0.load(Ordering::Acquire) >= s,
        CORRECTED => span.beside.iter().all(|&q| boards[q].x1.0.done.load(Ordering::Acquire) >= s),
        SOLVED => shared.noise.0.done.load(Ordering::Acquire) >= s,
        _ => {
            let summed = if s == shared.last.0.load(Ordering::Acquire) { s } else { s.saturating_sub(p as u64) };
            span.beside.iter().all(|&q| boards[q].x2.0.done.load(Ordering::Acquire) >= s)
                && boards[p - 1].outputs.0.summed.load(Ordering::Acquire) >= summed
        }
    }
}

/**
    Worker part `p`'s stage `g` in its seat, its skin's last steps summed at the call's last.

    # Safety
    Taken by the calling thread alone (`Turn::taken`), its stage before done (`Turn::staged`), and `takeable`. */
/*
    (Written before `ready` told of it, and not again until every part is done with it: RECORDS.)

    (counted on a sampled step, where built to count: src/tally.rs)

    (Posted, and not written again until every part has solved its flows: Shared.) */
unsafe fn stage(shared: &Shared, spans: &[Span], p: usize, g: u64) {
    let (span, s) = (&spans[p], step_of(g));
    let seat = &mut *shared.seats[p - 1].0.get();
    let k = &(*shared.records[(s as usize) % RECORDS].get()).tube;
    let counted = Bracket::at(s);
    let piece = match stage_of(g) {
        LAID => {
            laid(&mut seat.m, span, k, shared, s, seat.ahead == s);
            Piece::Laid
        }
        CORRECTED => {
            corrected(&mut seat.m, span, shared, s);
            Piece::Corrected
        }
        SOLVED => {
            let terms = &(*shared.noise.0.slots.get())[(s & 1) as usize];
            solved(&mut seat.m, span, shared, s, &terms.terms[..terms.n], Some(&shared.boards[p].currents.0));
            if lay_ahead(&mut seat.m, span, shared, s) {
                seat.ahead = s + 1;
            }
            Piece::Solved
        }
        _ => {
            finished(&mut seat.m, span, k, shared, s, &mut seat.kept);
            if s == shared.last.0.load(Ordering::Acquire) {
                let from = shared.boards[p].outputs.0.summed.load(Ordering::Relaxed) + 1;
                for t in from..=s {
                    sum_skin(seat.m.noise.options.radiation_from_skin, span, shared, t, &seat.kept);
                }
            }
            Piece::Finished
        }
    };
    counted.end(piece, p);
    if piece == Piece::Laid {
        tally::empty_at(s, p);
    }
}

/**
    A worker's thread: its part's stages in turn, each taken as soon as it can be -- where the main thread has not taken
    it first, which it then waits out --, and between calls the next step's record waited for (`wait_ready`). */
/*
    (its spins, and as they were when it last took a stage: tallied, src/tally.rs)

    SAFETY: taken here alone, its stage before done, and takeable.

    (the core yielded now and then, where the machine has more threads than cores) */
fn worker(shared: &Shared, spans: &[Span], p: usize) {
    let _let_go = LetGo(shared);
    let (turn, asleep) = (&shared.boards[p].turn.0, &shared.boards[p].asleep.0);
    let (mut spins, mut since) = (0u32, 0u32);
    loop {
        let g = turn.staged.load(Ordering::Acquire) + 1;
        if shared.ready.0.load(Ordering::Acquire) < step_of(g) {
            if !wait_ready(shared, asleep, step_of(g), p) {
                return;
            }
        } else if turn.taken.load(Ordering::Relaxed) < g && takeable(shared, spans, p, g) && turn.taken.fetch_max(g, Ordering::AcqRel) < g {
            if turn.late.load(Ordering::Relaxed) {
                turn.late.store(false, Ordering::Relaxed);
            }
            let waited = match stage_of(g) {
                LAID => Piece::WaitToLay,
                CORRECTED => Piece::WaitToCorrect,
                SOLVED => Piece::WaitToSolve,
                _ => Piece::WaitToFinish,
            };
            tally::spun(waited, p, spins.wrapping_sub(since) as u64);
            since = spins;
            unsafe { stage(shared, spans, p, g) };
            turn.staged.store(g, Ordering::Release);
        } else {
            spins = spins.wrapping_add(1);
            if spins & 0xfff == 0 {
                if shared.stop.load(Ordering::Acquire) {
                    return;
                }
                std::thread::yield_now();
            } else {
                std::hint::spin_loop();
            }
        }
    }
}

/**
    A count the main thread waits for, to `want`: meanwhile, every 32 spins, what of each worker's part it can take to
    stage `upto` stepped here where its worker sleeps or has left it untaken (`help`). Never yielding its core, as the
    winds' crew's main thread never does: every part waits on it. Unwinds once its crew is let go (`LetGo`; no panic's
    message: nothing went wrong in it), so that the crew's Drop can join its workers. Its spins (tallied: src/tally.rs). */
// (each worker's part's next stage as this wait first saw it takeable and untaken, and the spin it saw it at)
fn until(shared: &Shared, spans: &[Span], count: &AtomicU64, want: u64, upto: u64) -> u64 {
    let mut spins = 0u32;
    let mut seen = [(0u64, 0u32); RING];
    while count.load(Ordering::Acquire) < want {
        spins = spins.wrapping_add(1);
        if spins % 32 == 0 {
            if shared.stop.load(Ordering::Acquire) {
                std::panic::resume_unwind(Box::new("the crew let go"));
            }
            if let Some(after) = shared.help {
                help(shared, spans, upto, after, spins, &mut seen);
            }
        }
        std::hint::spin_loop();
    }
    spins as u64
}

/**
    Each worker's part's stages to `upto`, each as it can be taken, stepped here -- each taken first -- where its
    worker sleeps, or has left a stage untaken `after` spins of this wait (`seen`): a worker awake and on its core takes
    a stage it can within a few of them, so that one which has not is off its core, and its part's stages are stepped
    here as they can be until it takes one again (`Turn::late`). */
// SAFETY: taken here alone, its stage before done, and takeable.
fn help(shared: &Shared, spans: &[Span], upto: u64, after: u32, spins: u32, seen: &mut [(u64, u32)]) {
    for p in 1..spans.len() {
        let boards = &shared.boards[p];
        let turn = &boards.turn.0;
        let mut late = after == 0 || boards.asleep.0.load(Ordering::Relaxed) || turn.late.load(Ordering::Relaxed);
        loop {
            let g = turn.staged.load(Ordering::Acquire) + 1;
            if g > upto || turn.taken.load(Ordering::Relaxed) >= g || !takeable(shared, spans, p, g) {
                break;
            }
            if !late {
                if seen[p].0 != g {
                    seen[p] = (g, spins);
                    break;
                }
                if spins.wrapping_sub(seen[p].1) < after {
                    break;
                }
                late = true;
                turn.late.store(true, Ordering::Relaxed);
            }
            if turn.taken.fetch_max(g, Ordering::AcqRel) >= g {
                break;
            }
            let _let_go = LetGo(shared);
            unsafe { stage(shared, spans, p, g) };
            turn.staged.store(g, Ordering::Release);
            shared.helped.0.fetch_add(1, Ordering::Relaxed);
        }
    }
}

/**
    VocalWind's network stepped on several cores: the main thread's part (the trachea, the glottis, the pharynx's first)
    stepped in the main thread's model, each other part on a thread of its own in a copy -- or by the main thread where
    it waits on it and its thread is late (`help`) --, and the steps' totals as they come. */
/*
    `n`: (The steps stepped; the call's first; the last step whose flows the noise has taken; the glottis's areas as laid
    for the last step stepped, which the noise divides that step's flows by (the next step's laid before they are
    taken); the step whose elements the main thread's part has laid ahead; the call's totals; a step's jets' terms,
    and what the main thread's part's step did to them; the main thread's part's skin's flows kept.) */
pub struct Crew {
    shared: Arc<Shared>,
    workers: Vec<JoinHandle<()>>,
    spans: Arc<Vec<Span>>,
    n: u64,
    first: u64,
    fed: u64,
    glottis_laid: [f64; 2],
    ahead: u64,
    totals: Vec<f64>,
    terms: Vec<JetTerm>,
    jets: Jets,
    kept: Vec<f64>,
}

impl Crew {
    /**
        The model `main` -- at rest, and with neither the thermal layer nor the energy's account -- stepped in `parts`
        parts, the main thread's own work a step `main_cost` beside its part (MAIN_COST, MAIN_COST_WITH_TUBE). The
        calling thread, which steps the first part, is asked onto the performance cores with its workers: the parts are cut
        even for cores alike, and one part on an efficiency core paces them all (a loaded Mac moves a thread of default
        service there; measured 14 November 2026, research/VOCAL_TRACT_REALTIME_PLAN.md 6). */
    // (Fewer parts than RING: a step's outputs are read as many steps late as there are parts, and kept RING steps.)
    pub fn new(main: &PassiveModel, parts: usize, main_cost: f64) -> Crew {
        assert!(!main.thermal_live() && main.account.is_none(), "the thermal layer (the measured airways' too) and the energy's account step on one core");
        assert!(!main.started, "a crew is made from a model at rest");
        crate::counters::prefer_performance_cores();
        let spans = Arc::new(spans(main, parts.min(RING - 1), main_cost));
        let parts = spans.len();
        tally::parts(|| {
            let moving = |s: &Span| s.elements.clone().filter(|&e| (tube::FIRST_PHARYNX_SECTION..=tube::LAST_MOUTH_SECTION).contains(&main.elements[e].section)).count();
            let said: Vec<String> = spans
                .iter()
                .map(|s| {
                    format!(
                        "{{\"elements\":[{},{}],\"moving\":{},\"nodes\":{},\"walls\":{},\"lumped\":{},\"halo\":{},\"cut\":{},\"joins\":{},\"currents\":{},\"cost\":{}}}",
                        s.elements.start,
                        s.elements.end,
                        moving(s),
                        s.nodes.len(),
                        s.walls.len(),
                        s.lumped.len(),
                        s.halo.len(),
                        s.cut.len(),
                        s.joins.len(),
                        s.currents.len(),
                        s.cost
                    )
                })
                .collect();
            format!("[{}]", said.join(","))
        });
        let boards = (0..parts)
            .map(|_| Boards {
                x1: Line(Post { done: AtomicU64::new(0), values: UnsafeCell::new([[0.0; 2 * BOUNDARY]; 2]) }),
                x2: Line(Post { done: AtomicU64::new(0), values: UnsafeCell::new([[0.0; 2 * BOUNDARY]; 2]) }),
                currents: Line(Currents { done: AtomicU64::new(0), values: UnsafeCell::new([[0.0; CURRENTS]; 2]), jets: UnsafeCell::new([NO_JETS; 2]) }),
                outputs: Line(Outputs {
                    done: AtomicU64::new(0),
                    summed: AtomicU64::new(0),
                    mouth: UnsafeCell::new([0.0; RING]),
                    nostrils: UnsafeCell::new([0.0; RING]),
                    skin: UnsafeCell::new([0.0; RING]),
                }),
                asleep: Line(AtomicBool::new(false)),
                turn: Line(Turn { taken: AtomicU64::new(0), staged: AtomicU64::new(0), late: AtomicBool::new(false) }),
            })
            .collect();
        let empty = Terms { n: 0, terms: [JetTerm::NO_TERM; JET_KINDS] };
        let shared = Arc::new(Shared {
            ready: Line(AtomicU64::new(0)),
            last: Line(AtomicU64::new(0)),
            stop: AtomicBool::new(false),
            noise: Line(Noise { done: AtomicU64::new(0), slots: UnsafeCell::new([empty; 2]) }),
            boards,
            records: (0..RECORDS).map(|_| UnsafeCell::new(StepRecord::default())).collect(),
            seats: (1..parts).map(|p| Line(UnsafeCell::new(Seat { m: main.clone(), kept: vec![0.0; RING * spans[p].skin.len()], ahead: 0 }))).collect(),
            help: main.help,
            helped: Line(AtomicU64::new(0)),
        });
        let workers = (1..parts)
            .map(|p| {
                let (shared, spans) = (Arc::clone(&shared), Arc::clone(&spans));
                std::thread::Builder::new()
                    .name(format!("vocalwind part {p}"))
                    .spawn(move || {
                        crate::counters::prefer_performance_cores();
                        worker(&shared, &spans, p)
                    })
                    .expect("a thread for a part of the network")
            })
            .collect();
        let kept = vec![0.0; RING * spans[0].skin.len()];
        Crew { shared, workers, spans, n: 0, first: 1, fed: 0, glottis_laid: main.glottis.1, ahead: 0, totals: Vec::new(), terms: Vec::with_capacity(JET_KINDS), jets: NO_JETS, kept }
    }

    /// Its parts: each one's elements and its cost a step (the main thread's work counted in the first's).
    pub fn parts(&self) -> Vec<(Range<usize>, f64)> {
        self.spans.iter().map(|s| (s.elements.clone(), s.cost)).collect()
    }

    /// The stages of its workers' parts the main thread has stepped (`help`), and theirs all, since it was made.
    pub fn helped(&self) -> (u64, u64) {
        (self.shared.helped.0.load(Ordering::Relaxed), 4 * self.n * (self.spans.len() as u64 - 1))
    }

    /// A call of `steps` steps begins.
    pub fn begin(&mut self, steps: usize) {
        self.first = self.n + 1;
        self.totals.clear();
        self.totals.resize(steps, 0.0);
        self.shared.last.0.store(self.n + steps as u64, Ordering::Release);
    }

    /**
        Whether a record is to be posted before the next step: the call's records are posted a step ahead of their
        steps, the next step's and the one after it, to the call's last (each part lays a step's elements as soon as
        it has solved the step before: `lay_ahead`). */
    pub fn wants(&self) -> bool {
        let ready = self.shared.ready.0.load(Ordering::Relaxed);
        ready < (self.n + 2).min(self.shared.last.0.load(Ordering::Relaxed))
    }

    /// The next record to post, to be made (Stepper::step) or copied in before `post`.
    /*
        SAFETY: none reads it until `post` tells of it, and every part is done with the record this slot held,
        RECORDS steps back: posted a step ahead at most, while each part has solved the step two back (the noise of
        the step before took its flows), and so finished the step before that. */
    pub fn record(&mut self) -> &mut StepRecord {
        let r = self.shared.ready.0.load(Ordering::Relaxed) + 1;
        unsafe { &mut *self.shared.records[(r as usize) % RECORDS].get() }
    }

    /**
        The record written (`record`), told to the parts: each may begin its step on it at once, or lay its elements
        for it as soon as it has solved the step before (`lay_ahead`). */
    pub fn post(&mut self) {
        let shared = &*self.shared;
        shared.ready.0.store(shared.ready.0.load(Ordering::Relaxed) + 1, Ordering::SeqCst);
        for (w, b) in shared.boards[1..].iter().enumerate() {
            if b.asleep.0.load(Ordering::SeqCst) {
                self.workers[w].thread().unpark();
            }
        }
    }

    /// The next step's record, posted (`post`): read beside the parts as the main thread steps the glottis to it.
    // SAFETY: written before `ready` told of it, and only read from now until every part is done with it.
    pub fn current(&self) -> &StepRecord {
        let s = self.n + 1;
        assert!(self.shared.ready.0.load(Ordering::Relaxed) >= s, "a step's record posted before it is read");
        unsafe { &*self.shared.records[(s as usize) % RECORDS].get() }
    }

    /**
        One step from its record (`record`, `post`), the glottis's sections and the lungs' pressure set on the main
        thread's model `main`. */
    /*
        SAFETY: written before `ready` told of it.

        (each piece counted on a sampled step, where built to count: src/tally.rs)

        its own part laid first, which reads nothing of the noise: the step's noise waits on every part's flows of
        the step before, and its own laying meanwhile is the wait's

        the noise, as one core steps it: from every part's flows a step before, and its jets' turbulence as every
        part's step left it, for every part to lay before it solves its own

        (no account on several cores: what decayed goes untold)

        SAFETY: every part has read this parity's terms of two steps back (it solved its flows since).

        its own part's other stages, each once the parts beside it have posted what it reads

        (the last part's skin summed to it at its step before this) */
    pub fn step(&mut self, main: &mut PassiveModel) {
        let s = self.n + 1;
        let (shared, spans) = (&*self.shared, &self.spans[..]);
        assert!(shared.ready.0.load(Ordering::Relaxed) >= s, "a step's record posted before it is stepped");
        let k = unsafe { &(*shared.records[(s as usize) % RECORDS].get()).tube };
        tally::empty_at(s, 0);
        let span = &spans[0];
        let counted = Bracket::at(s);
        laid(main, span, k, shared, s, self.ahead == s);
        counted.end(Piece::Laid, 0);
        if self.fed + 1 < s {
            Self::take(shared, spans, main, &self.jets, self.glottis_laid, s - 1, s);
            self.fed = s - 1;
        }
        self.glottis_laid = main.glottis.1;
        let counted = Bracket::at(s);
        main.noise.step_noise(k);
        main.jets_terms(k);
        self.terms.clear();
        self.terms.extend_from_slice(&main.jet_terms);
        {
            let noise = &shared.noise.0;
            let slot = unsafe { &mut (*noise.slots.get())[(s & 1) as usize] };
            slot.n = self.terms.len();
            slot.terms[..slot.n].copy_from_slice(&self.terms);
            noise.done.store(s, Ordering::Release);
        }
        counted.end(Piece::Noise, 0);
        for &q in &span.beside {
            tally::spun(Piece::WaitLaid, 0, until(shared, spans, &shared.boards[q].x1.0.done, s, stage_at(s, LAID)));
        }
        let counted = Bracket::at(s);
        corrected(main, span, shared, s);
        counted.end(Piece::Corrected, 0);
        let counted = Bracket::at(s);
        self.jets = solved(main, span, shared, s, &self.terms, None);
        if lay_ahead(main, span, shared, s) {
            self.ahead = s + 1;
        }
        counted.end(Piece::Solved, 0);
        for &q in &span.beside {
            tally::spun(Piece::WaitSolved, 0, until(shared, spans, &shared.boards[q].x2.0.done, s, stage_at(s, SOLVED)));
        }
        let counted = Bracket::at(s);
        finished(main, span, k, shared, s, &mut self.kept);
        counted.end(Piece::Finished, 0);
        let parts = spans.len() as u64;
        if s > parts && s - parts >= self.first {
            self.totals[(s - parts - self.first) as usize] = Self::total(shared, spans, s - parts, stage_at(s - 1, FINISHED));
        }
        self.n = s;
    }

    /// The step the next `step` steps (counted from 1).
    pub fn next(&self) -> u64 {
        self.n + 1
    }

    /**
        The noise given every part's flows at step `t` (the main thread's own already in its `flows`) over the glottis's
        areas as laid for it (`glottis_cm2`), and its jets' turbulence after that step, as one core keeps it
        (step_laid, `jets_settle`): as the parts' strikes left it -- what the main thread's part's step did `own` --,
        then fed what the jets' losses took; at step `now`. */
    /*
        SAFETY: posted, and not written again until the noise this takes them for is posted.

        SAFETY: as the currents'. (An element is struck, a loss laid and the glottis stepped in one part alone:
        the others' nothing, added exactly.) */
    fn take(shared: &Shared, spans: &[Span], main: &mut PassiveModel, own: &Jets, glottis_cm2: [f64; 2], t: u64, now: u64) {
        let (mut struck, mut glottis, mut fed) = (own.struck, own.glottis, [0.0; STORES]);
        for (f, &s) in own.fed.iter().zip(&spans[0].stirred) {
            fed[s] += f;
        }
        for p in 1..spans.len() {
            let board = &shared.boards[p].currents.0;
            tally::spun(Piece::WaitCurrents, 0, until(shared, spans, &board.done, t, stage_at(t, SOLVED)));
            let slot = unsafe { &(*board.values.get())[(t & 1) as usize] };
            for (j, &i) in spans[p].currents.iter().enumerate() {
                main.flows[i] = slot[j];
            }
            let jets = unsafe { &(*board.jets.get())[(t & 1) as usize] };
            for (kind, j) in jets.struck.iter().enumerate() {
                for i in 0..2 {
                    if j[2 * i] != 0.0 {
                        struck[kind][2 * i] = j[2 * i];
                        struck[kind][2 * i + 1] = j[2 * i + 1];
                    }
                }
            }
            glottis += jets.glottis;
            for (f, &s) in jets.fed.iter().zip(&spans[p].stirred) {
                fed[s] += f;
            }
        }
        main.jets_settle(&struck, &mut fed, glottis);
        let counted = Bracket::at(now);
        main.noise.take_flows(&main.flows, glottis_cm2);
        counted.end(Piece::Take, 0);
    }

    /**
        Step `t`'s total radiated, as one core sums it: the mouth's, the nostrils', the skin's (the main thread helping
        its crew to stage `upto` while it waits on them). */
    /*
        SAFETY: posted, and not written again for RING steps.

        SAFETY: as above. */
    fn total(shared: &Shared, spans: &[Span], t: u64, upto: u64) -> f64 {
        let slot = (t as usize) % RING;
        let mut out = [0.0; 2];
        for (p, span) in spans.iter().enumerate() {
            let board = &shared.boards[p].outputs.0;
            for &w in &span.radiating {
                tally::spun(Piece::WaitTotal, 0, until(shared, spans, &board.done, t, upto));
                out[w] = unsafe { if w == 0 { (*board.mouth.get())[slot] } else { (*board.nostrils.get())[slot] } };
            }
        }
        let last = &shared.boards[spans.len() - 1].outputs.0;
        tally::spun(Piece::WaitTotal, 0, until(shared, spans, &last.summed, t, upto));
        let skin = unsafe { (*last.skin.get())[slot] };
        out[0] + out[1] + skin
    }

    /**
        The call's totals, a step's each, into `totals` once every part is done with them; the noise given the last
        step's flows. */
    pub fn finish(&mut self, main: &mut PassiveModel, totals: &mut Vec<f64>) {
        let s = self.n;
        let (shared, spans) = (&*self.shared, &self.spans[..]);
        let from = self.first.max((s + 1).saturating_sub(spans.len() as u64));
        for t in from..=s {
            self.totals[(t - self.first) as usize] = Self::total(shared, spans, t, stage_at(s, FINISHED));
        }
        if self.fed < s {
            Self::take(shared, spans, main, &self.jets, self.glottis_laid, s, s);
            self.fed = s;
        }
        std::mem::swap(&mut self.totals, totals);
    }

    /**
        The whole network's state as one core holds it, into the main thread's model (between calls): each worker's
        part's nodes' contents and pressures -- with what a wall at its strength's limit holds its node by
        (`PassiveModel::hold_wall`) --, its edges' flows and momenta, the surface each of its walls' motion is carried
        on (`carry_wall`), its joins' recoveries. */
    /*
        SAFETY: between calls, every stage of its part done (its skin's last sums read in `finish`).

        (and the air a contact cuts off beside each node's passage: its volume and what it holds) */
    pub fn gather(&self, main: &mut PassiveModel) {
        let (fe, wall_first) = (main.fe_edges, main.fe_edges + main.walls.first);
        for p in 1..self.spans.len() {
            let span = &self.spans[p];
            let m = unsafe { &(*self.shared.seats[p - 1].0.get()).m };
            for &n in span.nodes.iter().chain(&span.wall_nodes) {
                main.q[n] = m.q[n];
                main.q_prev[n] = m.q_prev[n];
                main.p[n] = m.p[n];
                main.pt[n] = m.pt[n];
            }
            for &n in &span.nodes {
                main.cut_vol[n] = m.cut_vol[n];
                main.cut_q[n] = m.cut_q[n];
            }
            for &n in &span.nodes {
                if m.held_at[n] != 0.0 || main.held_at[n] != 0.0 {
                    main.held_at[n] = m.held_at[n];
                    main.hold[n] = m.hold[n];
                    main.mp[n] = m.mp[n];
                    main.own[n] = m.own[n];
                }
            }
            for &i in &span.walls {
                main.wall_surface[main.walls.first + i] = m.wall_surface[main.walls.first + i];
                main.wall_gives[main.walls.first + i] = m.wall_gives[main.walls.first + i];
                main.wall_pressed[main.walls.first + i] = m.wall_pressed[main.walls.first + i];
            }
            let own = span.elements.clone();
            for e in (2 * own.start..2 * own.end).chain(span.lumped.iter().copied()).chain(span.walls.iter().map(|&i| wall_first + i)) {
                main.u[e] = m.u[e];
                main.pi[e] = m.pi[e];
                main.used[e] = m.used[e];
                main.um[e] = m.um[e];
                if e < fe {
                    main.vmom[e] = m.vmom[e];
                    main.vflow[e] = m.vflow[e];
                }
            }
            for &j in &span.joins {
                main.joins[j].lagged = m.joins[j].lagged;
            }
        }
        main.any_pressed = main.wall_pressed.iter().any(|&by| by != 0.0);
    }
}

impl Drop for Crew {
    fn drop(&mut self) {
        self.shared.stop.store(true, Ordering::SeqCst);
        for w in &self.workers {
            w.thread().unpark();
        }
        for w in self.workers.drain(..) {
            let _ = w.join();
        }
    }
}
