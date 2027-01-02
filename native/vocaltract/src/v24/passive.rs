/*
    VocalFork 3.0's acoustics (research/VOCAL_TRACT_PASSIVE_CORE.md): VocalTractLab 2.4's tube -- its trachea, pharynx
    and mouth, piriform fossa, nose and sinuses, each section as the step takes it -- on a scheme passive by
    construction, in place of 2.4's lumped network (v24::tds). On 13 November 2026 we adopted the design on
    condition that each departure from VocalTractLab improve physical accuracy.
      Each section is one element of order 2 (or more, where a section of the nose or fossa is longer than
    MAX_ELEMENT_CM, or the trachea's is laid finer: Trachea): its pressure continuous at the Gauss-Lobatto nodes (each
    node a compliance, its share of the volume), its flow at its two Gauss nodes (each an inertance); the glottis's two
    sections one lumped edge; each sinus a neck into a cavity; each node a wall (a mass, a damper and a spring, 2.4's
    per unit area over the node's surface); the radiation at the lips and nostrils 2.4's piston, a resistance and an
    inductance in parallel. The lungs hold the trachea's first node. The lips'
    and nostrils' end nodes hold no air (their share of the last section's goes to its middle node): their pressure
    follows from Kirchhoff's law, so that the radiation's resistance couples the last element's flows and the radiation's
    inductance (radiate) -- the end's compliance against the radiation's mass, a mode of the discretization alone, near
    420 kHz where the lips close, is not there to bound the step.
      The model is its energy (research/VOCAL_TRACT_PASSIVE_CORE.md, "One mechanism"; 27 November 2026, account
    for all energy within the model itself). A step carries each node's air (compliance x pressure) and each edge's momentum (inertance x flow); every
    edge's flow is stepped alone from the pressures corrected to fourth order in time (the leapfrog's
    energy-consistent correction, every coupling in it) and its own losses, centred in time, each a resistance that is
    never negative. The nodes take the flows and the air the walls displace. The account tracks the losses, the lungs
    holding the trachea's first node, and the moving walls and folds. An optional diaphragm in the sampled model
    exchanges work in a separate conservative substep (`implant`).
      What a voice adds to a bore, each as a loss or as the walls' motion through the energy function:
      - a jet is a loss: past a widening the flow issuing from the narrower section loses the share of its dynamic
        pressure it does not recover (2.4's shares; none recovered until the jet reattaches: `reattachment`,
        REATTACHMENT_STEP_HEIGHTS; and toward the lips only what it has room to give back before it meets the teeth or the
        open air: TubeCoefficients::room), a quadratic resistance on that section's own flow, solved in closed form; so that
        a node's pressure is its flow's total pressure, and the folds are given the pressure on their walls
        (`glottis_pressures`);
      - noise is a jet's turbulence: the energy a jet loses is not yet heat but turbulence, kept where it is lost --
        each join's own past a widening, each open end's, the glottis's jets' (`stores`) -- which decays as its fluid
        passes its reattachment on or its eddies turn over; and, where a jet strikes -- the teeth, a wall: 2.4's
        obstacles, shared between two sections as 2.4 shares them -- the turbulence stirred between its narrowest
        section and there pushes on the air by the pressure 2.4's level laws, or the glottis's jet's own
        (src/v24/jet.rs), give that jet's noise, by the share of that turbulence there is. What the air takes of that
        push the stores give, exactly, and what the air gives back they take: a coupling that makes no energy,
        whatever the noise's sample (`jets_terms`, the solve's `struck`, `jets_settle`). Every noise is so the
        breath's own energy, handed on; there is no source of noise;
      - a jet into the open air recovers nothing: the flow out of the lips and the nostrils loses its dynamic
        pressure whole (a node's pressure being its flow's total pressure), the flow in none;
      - a wall moves the air through the energy function: the air's velocity stands as an element is laid anew
        (`held_by`) and the air a wall displaces is sunk at its nodes (`moved`); the frames the walls are laid from
        are joined with no corner (v24::synth::Stepper::smooth, Tube::spline), a wall's speed being what its air goes by.
      The step's limit is held where an element is stepped (`least_j`): one shorter than the step carries is refused.
      As 2.4: its glottis's and its joins' recovered shares, its losses' laws and constants, its walls, its radiation.
    Otherwise, each for the physics: the resonances to 20 kHz (2.4's network up to 223 cents flat between 5 and 19 kHz);
    the walls at every node; the joins' losses on each section's own flow, and beside a branch as anywhere (2.4
    recovers the whole where a section branches: a jet past a widening loses the same with a branch beside it).
      Not yet: the dip of the static pressure inside a constriction as a state of the nodes (reversible: to come back as
    a coupling between neighbouring flows that gives nothing, the plan's "Dropped"); a widening taken as one diffuser,
    its angle given (`borda_carnot`, off: 2.4's stepped tube draws a diffuser as many small steps); and a glottis
    laid by a formula displaces no air (`folds_displace`), its corners hard: the folds moved by the air do. (The
    sections' own sliding along the tract as its centre line moves, long taken for their walls' motion, is told from
    it since 6 December 2026: `again`.) */
use super::constants::*;
use super::flesh::slows;
use super::tds::{draws_in, Options, Radiated, TdsModel, TubeCoefficients, GLOTTIS_JET, GLOTTIS_WALL_JET, JET_KINDS, LIPS_JET, MIN_AREA_CM2, NUM_BRANCH_CURRENTS, TAKEN_FLOWS};
use super::glottis::Glottis2025;
use super::tract::VocalTract;
use super::tube::{self, Tube, NUM_SECTIONS};
use crate::tally::{Bracket, Piece};
use crate::airflow::{centred, expansion, lost_term, reattach, recovered_share};
use crate::airflow::{jet_kept, Strike};
use std::f64::consts::PI;
use std::ops::Range;
use musebots_registry::arithmetic::{EIGHT, HALF, PAIR, QUADRUPLE, TRIPLE, TWO};

/// The network as a still tube lays it, solved in frequency (PassiveModel::network).
pub mod frequency;
/// Its step on several cores, to the bit what one core gives (PassiveModel::cores).
pub mod parallel;

/**
    The longest element a static section (the nose's, the fossa's; the trachea's where `Trachea::Finer` asks it) is cut
    into (cm): at order 2 and the fourth-order step, every resonance to 19 kHz within some 1.2 cents of a fine
    reference (research/VOCAL_TRACT_PASSIVE_CORE.md). The pharynx's and mouth's sections, 0.23 to 0.6 cm in every shape
    of 2.4's speakers, are an element each. */
pub const MAX_ELEMENT_CM: f64 = 0.45;

/**
    How finely the trachea is laid out (14 November 2026, use one element per tracheal section and retain a
    higher accuracy option for offline rendering or future efficient high-frequency
    work). Its sections are the speaker's centimetres, its area given once
    in each: finer elements change nothing of its shape, only how near its waves come to the continuous tube's at the
    top of the band -- its resonance at 5 kHz 0.4 cents flat laid by sections, 0.005 laid as finely as the other static
    ducts, 59 in 2.4's own lumped sections; at 10 kHz 7.1, 0.08 and 239 (a uniform tube). Through a voicing glottis
    (0.1 cm^2) the voice by sections within 0.054 dB of the finer layout below 4 kHz and 0.41 dB to 10 kHz, its
    resonances to 5 kHz within 0.36 cents; through a wide one (1 cm^2), 0.2 dB below 5 kHz and up to 5.6 dB, mostly in
    dips, between 8 and 10 (examples/vocalfork_trachea.rs; research/VOCAL_TRACT_REALTIME_PLAN.md, 6, "The trachea at
    2.4's resolution"). Options::fork_trachea; `trachea=` (layout_switches).

    `Sections`: One element to each of its sections, 2.4's own resolution: the default, a still step some 23% the cheaper.

    `Finer`: Each section in elements no longer than this (cm): `trachea=fine` as every other static duct, MAX_ELEMENT_CM (as
    the trachea was laid before 14 November 2026), or finer still. */
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Trachea {
    Sections,
    Finer(f64),
}

/// A `trachea=` switch's value: sections, fine, or a length in centimetres.
fn trachea_switch(v: &str) -> Trachea {
    match v {
        "sections" => Trachea::Sections,
        "fine" => Trachea::Finer(MAX_ELEMENT_CM),
        cm => match cm.parse::<f64>() {
            Ok(cm) if cm.is_finite() && cm > 0.0 => Trachea::Finer(cm),
            _ => panic!("trachea={v}: sections, fine, or the longest element in centimetres"),
        },
    }
}

/**
    How far past a sudden widening the jet reattaches, in step heights (the widening's radius less the narrowing's): the
    pressure it recovers is reached over that length at the jet's speed. Turbulent reattachment behind a step at 5 to 8
    step heights (Eaton & Johnston 1981, "A review of research on subsonic turbulent flow reattachment", AIAA Journal
    19(9) 1093-1100); about 8 in an axisymmetric sudden expansion at Reynolds numbers of 10^4 (Experiments in Fluids
    2025, doi:10.1007/s00348-025-04018-9, its title and authors to be recorded); speech's jets are at some 10^4. */
pub use super::constants::REATTACHMENT_STEP_HEIGHTS;

/**
    The glottis's sections' area at their widest, for the step's limit (cm^2): above what 2.4's glottis opens to (its
    folds 0.3 cm apart over some 1.6 cm, its chink 0.25 cm^2, about 0.7). */
pub const WIDEST_GLOTTIS_CM2: f64 = 1.0;


/**
    What an element's coefficients are laid from, as bits (`PassiveModel::laid`): its passage's area, its half
    length, its wall's shape, the step, the laws asked, the air a contact cuts off beside it, its planes' own
    motion's sum, what the air under a tongue's top has sent its passage, how much its wall gives and how hard its
    muscles press it in. */
pub(crate) const LAID_KEYS: usize = 10;
/// Of those, the step and the laws asked.
const KEYED_LAWS: Range<usize> = 3..5;
/**
    What an element's air is held by where it is laid anew (`PassiveModel::held_by`): its stretch, its widening,
    the share of it that was moving and the share of it kept. */
pub(crate) const HELD_BY: usize = 4;
/// The step's limit, every mode's w dt, kept to this share of the corrected leapfrog's 2 sqrt 3 (steps_needed).
const STEP_MARGIN: f64 = 0.9;
/// That limit squared: (2 sqrt 3)^2.
const LIMIT_SQUARED: f64 = 12.0;
/**
    An element's own highest frequency squared, in units of sound's speed over its half length, squared: the largest
    eigenvalue of its three nodes' compliances' inverse times its two flows' coupling (order 2: 0, 3 and 6). No mode
    of a network of such elements is higher than its shortest element's own (I. Fried 1972, "Bounds on the extremal
    eigenvalues of the finite element stiffness and mass matrices and their spectral condition number", Journal of
    Sound and Vibration 22(4), 407-418, doi:10.1016/0022-460X(72)90452-X), so that the step carries every element
    whose half length is at least sound's speed times the step times the root of this over LIMIT_SQUARED. */
const ELEMENT_HIGHEST_SQUARED: f64 = 6.0;
/**
    The correction's share of the step squared (`correct`: x - dt^2/12 D^-1 B^T M_u^-1 B x), whose twelfth is where the
    limit's 2 sqrt 3 comes from. */
const CORRECTION: f64 = 1.0 / LIMIT_SQUARED;
/**
    The glottis's edge stepped implicitly (`implicit_glottis`): the compliance its two nodes share, as a share of the
    step squared over the edge's inertance -- the least at which no glottis can take a mode past the limit. With M' the
    nodes' compliances and that shared one, and K_e the network's stiffness without the glottis's edge, every mode has
    (w dt)^2 <= (w_e dt)^2 + 1 / share: the edge's own part of any mode is at most 1 / (share dt^2), whatever its
    inertance, and the rest's is what `steps_needed` holds to STEP_MARGIN^2 of the limit squared. So 1 / share must fit
    in what the margin leaves, LIMIT_SQUARED (1 - STEP_MARGIN^2): 0.4386 at a margin of 0.9 (a half would do; a quarter,
    the plain trapezoid's, would not be shown safe beside the fourth-order correction). */
const SHARED_COMPLIANCE: f64 = 1.0 / (LIMIT_SQUARED * (1.0 - STEP_MARGIN * STEP_MARGIN));

mod diffusion;
mod implant;
use diffusion::*;
mod sampled;
mod slit;
use crate::technique::FoldSite;
pub use slit::{SlitCover, SlitLoad, VentricularContact, VentricularShear};
mod respiration;
pub use respiration::Respiration;
pub(crate) use sampled::{fused, viscous_side_by_side};
pub use sampled::{Meeting, Nodes};
use sampled::Sampling;
mod viscous;
pub(crate) use viscous::viscous_per_length;
use viscous::*;
/// A share's thermal branches: its storage c_0 and one for each term of the representation.
const THERMAL_N: usize = DIFFUSIVE_N + 1;

/*
    Order 2. The pressure's nodes at -1, 0, 1 (Gauss-Lobatto, weights 1/3, 4/3, 1/3); the flow's at -1/sqrt 3 and
    1/sqrt 3 (Gauss, weights 1, 1). D[k][m]: the pressure's m-th basis's derivative at the flow's k-th node (L0' = x - 1/2,
    L1' = -2x, L2' = x + 1/2), the element's coupling (w_k D[k][m], w_k = 1), its length cancelling. */
const S3: f64 = 0.577_350_269_189_625_8;
/// An element's pressures: its nodes at its two ends and its middle.
const NODES: usize = 3;
/// Its flows: one either side of its middle.
const FLOWS: usize = NODES - 1;
const GL_W: [f64; NODES] = [1.0 / 3.0, 4.0 / 3.0, 1.0 / 3.0];
const D: [[f64; NODES]; FLOWS] = [[-S3 - 0.5, 2.0 * S3, 0.5 - S3], [S3 - 0.5, -2.0 * S3, S3 + 0.5]];

const LUNGS: usize = 0;
const ATMOSPHERE: usize = usize::MAX;
const NONE: usize = usize::MAX;

#[derive(Clone, Copy, Debug)]
struct Element {
    section: usize,
    parts: usize,
    nodes: [usize; 3],
}

/**
    `Neck`: A sinus's neck (its section).

    `Inductance`: The radiation's inductance (0 the mouth, 1 the nostrils). */
#[derive(Clone, Copy, Debug, PartialEq)]
enum Kind {
    Glottis,
    Neck(usize),
    Wall,
    Inductance(usize),
}

/// A lumped edge, from one node to another (or the atmosphere).
#[derive(Clone, Copy, Debug)]
struct Edge {
    kind: Kind,
    from: usize,
    to: usize,
}

/**
    The walls, the last of the lumped edges: the first's place among them, the first wall's node (wall i's is the
    i-th after it, the acoustic nodes all before it), and each wall's acoustic node (its edge's `from`). */
#[derive(Clone, Debug)]
struct Walls {
    first: usize,
    acoustic: usize,
    from: Vec<usize>,
}

/**
    A measured airway's wall (PassiveModel::tree): a thin shell of soft tissue and cartilage side by side, each its mass,
    damping and stiffness per unit area -- density times the wall's thickness h, viscosity times h over the branch's
    radius squared, Young's modulus times h over the radius squared (acoustics/tract.json `airways.tissues`) -- its soft
    tissue's first; and the share of it that is cartilage. */
#[derive(Clone, Copy, Debug)]
struct AirwayWall {
    tissue: [[f64; 3]; 2],
    cartilage: f64,
}

/// One side of a section's join: its section and its flow edges (an element's two, or a neck's one).
#[derive(Clone, Copy, Debug)]
struct Side {
    section: usize,
    edge: usize,
    count: usize,
}

/**
    Where two sections meet within a duct, or a branch leaves one: a jet is a loss (research/
    VOCAL_TRACT_PASSIVE_CORE.md, "One mechanism"). The flow issuing from the narrower section into the wider loses
    what of its dynamic pressure it does not recover -- 1 less `recovery` (2.4's 0.5; the whole recovered, so nothing
    lost, into a branch) as far as its jet has reattached (`lagged`: the pressure recovered
    where it reattaches, dPa, its sign the drop's along the duct) -- a quadratic resistance on that section's own
    flow, the way it widens; the flow toward the narrower meets nothing. At a branch (`branch`) the term is the
    branch's own flow's. */
#[derive(Clone, Copy, Debug)]
struct Join {
    up: Side,
    down: Side,
    recovery: f64,
    lagged: f64,
    branch: bool,
}

impl Join {
    /// What of Bernoulli's lossless recovery it gives back as the tube lies (`given_back`), toward the lips with the room it has there; a branch's own share.
    fn given_back(&self, borda_carnot: bool, k: &TubeCoefficients, [au, ad]: [f64; PAIR]) -> f64 {
        let room = if ad > au && !self.branch { k.room[self.up.section] } else { 1.0 };
        given_back(borda_carnot, self.recovery, room, au.min(ad), au.max(ad))
    }
}

/// What of Bernoulli's lossless recovery a widening from `narrow` to `wide` gives back: Borda's and Carnot's, else its own `share`, so much of it as its jet has room to (`TubeCoefficients::room`).
fn given_back(borda_carnot: bool, share: f64, room: f64, narrow: f64, wide: f64) -> f64 {
    let r = narrow / wide;
    room * if borda_carnot { TWO * r / (1.0 + r) } else { share }
}

/**
    The energy's account, summed since it began (erg): the energy now (the jets' turbulence in it), what the losses
    took (a jet's only as its turbulence decays), what the lungs gave, and what the walls' and the folds' motion gave -- through the air
    they displace (`volumes`) and through the masses they change with the air's velocity and content held
    (`geometry`), any acoustic work from an implanted speaker (`actuator`), the identity's worst residual and the energy's peak
    (research/VOCAL_TRACT_PASSIVE_CORE.md, "One mechanism"). Where the folds and the air are stepped as one body (`GlottisAir`, the folds' `Exchanged`): the
    folds' own energy now (both folds': their masses' and their springs' and contact's), what their damping took, what
    the muscles gave (the folds' tension, rest and chink changing under them, on the folds and through them on the
    air), what the air gave the folds (`exchanged`), the residual work in the fold solve (signed, positive and
    worst absolute per step), what the squeezed air took
    as it was laid again under the escape law (`escaped`, and the least a step, `escaped_least`) -- and what the air's
    volumes and geometry gave beyond what the folds took and the muscles gave, summed and the largest of a step
    (`tract`, `tract_most`): the tract's own motion's work, and with the tract still nothing but rounding, which is the
    check that what the folds gain the air loses.

    `held`: What the walls at their strength's limit hold now (erg; `PassiveModel::hold_wall`): each one's pressure times
    the air it has taken over what its node's own volume holds at that pressure -- of `energy`, and given by
    `volumes` and `geometry` as every wall's work is; and the most they have held.

    `cut`: What the air cut off beside contacts holds now (erg; `PassiveModel::pass_air`): shut in with the content it
    left the passage with -- of `energy`, come from the passage's own and gone back to it less what their mixing
    loses, which `geometry` has with the rest of laying the tract anew; and the most it has held.

    `recounted`: What counting the passages' air again has given, where the tract's cutting planes moved over tissue that
    stood (erg, summed; less than nothing where it took; `PassiveModel::again`): the air counted in at each
    node, at the pressure it is counted at, halved -- of `geometry`, which has it with the rest of laying the
    tract anew. No wall's work, and no pressure moved by it: the ruler's change, named here so that it is not
    hidden in the walls'. */
#[derive(Clone, Debug, Default)]
pub struct EnergyAccount {
    pub initial_air: f64,
    pub initial_folds: f64,
    pub air_residual: f64,
    pub edge_residual: f64,
    pub worst_edge: f64,
    pub jets_residual: f64,
    pub worst_jets: f64,
    pub energy: f64,
    pub losses: f64,
    pub lungs: f64,
    pub actuator: f64,
    pub volumes: f64,
    pub geometry: f64,
    pub worst_residual: f64,
    pub peak: f64,
    pub folds: f64,
    pub folds_lost: f64,
    pub muscles: f64,
    pub exchanged: f64,
    pub worst_folds_residual: f64,
    pub folds_residual: f64,
    pub positive_folds_residual: f64,
    pub escaped: f64,
    pub escaped_least: f64,
    pub tract: f64,
    pub tract_most: f64,
    pub held: f64,
    pub held_most: f64,
    pub cut: f64,
    pub cut_most: f64,
    pub recounted: f64,
}

impl EnergyAccount {
    /** For an exact air/fold exchange, close the two energy accounts from
    the actual initial state. An initially adducted glottis can already
    store elastic work in its contact springs before the first air step. */
    pub fn residual(&self) -> f64 {
        self.energy + self.folds - self.initial_air - self.initial_folds
            + self.losses + self.folds_lost + self.escaped
            - self.lungs - self.muscles - self.tract
    }
}

/**
    What the air gives the folds at a step's start, where the two are stepped as one body (research/
    VOCALWIND_DEEPER_MODELS.md, 1.10, *The exchange made exact*; `PassiveModel::begin_exchange`): the step; the
    glottis's two nodes' implicit compliances (below, above) and their pressures now; the pressure across the edge now
    less a step before (`changed`); B^T M_u^-1 B P at the two nodes without the glottis's edge (`rest`), from which the
    corrected pressures follow for any inertance of that edge; the edge's momentum of half a step before; the shared
    compliance's share s (nothing where the edge is stepped explicitly); one over the edge's inertance as last laid
    (`laid`), and what the shared compliance moved between the nodes at the last step (`moved`). And what the edge's
    own step takes, which the folds' step makes with theirs: the areas of the trachea's last section and the
    pharynx's first (`beside`, cm^2), and the share of the dynamic pressure recovered where the flow widens into
    the trachea and within and past the glottis (`recovered`) -- its jet's losses; nothing is put across it. With the boundary layer's thermal half, the two nodes' thermal branches:
    what they answer a pressure with (`thermal`, y), what they took at the last step's contents (`taken`, h + y Pt, cm^3/s;
    both nothing without it), and their part of `relaid` with the edge as last laid (`warmed`, erg). What the turbulence the
    jet makes of its parting from the folds' walls pushes the edge's mean flow by (`struck`: a resistance, dPa s/cm^3, and a
    pressure against it, dPa; `on_an_edge`). And, where a step is
    a sample long, the two nodes as the network leaves them without the glottis (`nodes`, passive/sampled.rs), which the
    edge then meets there: `now` the nodes' means over the step with nothing drawn. */
#[derive(Clone, Copy, Debug, Default)]
pub struct GlottisAir {
    pub dt: f64,
    pub own: [f64; 2],
    pub now: [f64; 2],
    pub changed: f64,
    pub rest: [f64; 2],
    pub momentum: f64,
    pub share: f64,
    pub laid: f64,
    pub moved: f64,
    pub beside: [f64; 2],
    pub recovered: [f64; 2],
    pub thermal: [f64; 2],
    pub taken: [f64; 2],
    pub warmed: f64,
    pub struck: [f64; PAIR],
    pub nodes: Option<Nodes>,
}

/**
    The glottis's edge's step as the folds' step made it with theirs (`end_exchange`): its centred flow and its
    momentum after (cm^3/s, g/(cm^4 s) cm^3: as `um` and `pi` hold them), what its losses took of its own energy
    (erg) -- the air's side of them, the folds' walls taking the rest -- and, of all its losses took, its jet's
    part (`jet`, erg: what feeds its jet's turbulence). */
#[derive(Clone, Copy, Debug, Default)]
pub struct GlottisStep {
    pub centred: f64,
    pub momentum: f64,
    pub lost: f64,
    pub jet: f64,
}

/**
    The jets' turbulence's stores (PassiveModel's `stores`), in this order: each stirred join's -- every join within the
    pharynx and mouth, then within the nose, by the section it follows (`stirred_after`) --, the open ends' (the
    mouth's, the nostrils'), and the glottis's two jets' (its mixing's, its walls'). The trachea's and the fossa's
    joins are stirred by no jet that strikes: what they lose is heat at once. */
const STIRRED_JOINS: usize = tube::NUM_PHARYNX_MOUTH_SECTIONS - 1 + tube::NUM_NOSE_SECTIONS - 1;
const END_STORES: usize = STIRRED_JOINS;
const GLOTTIS_STORES: usize = END_STORES + 2;
pub(crate) const STORES: usize = GLOTTIS_STORES + 2;

/// The store of the join past section `i` within its duct, where that join is stirred.
fn stirred_after(i: usize) -> Option<usize> {
    if (tube::FIRST_PHARYNX_SECTION..tube::LAST_MOUTH_SECTION).contains(&i) {
        Some(i - tube::FIRST_PHARYNX_SECTION)
    } else if (tube::FIRST_NOSE_SECTION..tube::LAST_NOSE_SECTION).contains(&i) {
        Some(tube::NUM_PHARYNX_MOUTH_SECTIONS - 1 + i - tube::FIRST_NOSE_SECTION)
    } else {
        None
    }
}

/**
    A join's or an open end's store's jet as the tube now lays it (`area`, each section's): its narrower section, that
    section's area (cm^2), and the length its turbulence decays over (cm) -- a join's, the length its jet reattaches
    over (REATTACHMENT_STEP_HEIGHTS step heights; none where it does not widen); an end's, as many of its own radii. */
fn store_jet(s: usize, area: impl Fn(usize) -> f64) -> (usize, f64, f64) {
    if s >= END_STORES {
        let section = [tube::LAST_MOUTH_SECTION, tube::LAST_NOSE_SECTION][s - END_STORES];
        let a = area(section);
        return (section, a, REATTACHMENT_STEP_HEIGHTS * (a / PI).sqrt());
    }
    let i = if s < tube::NUM_PHARYNX_MOUTH_SECTIONS - 1 { tube::FIRST_PHARYNX_SECTION + s } else { tube::FIRST_NOSE_SECTION + s - (tube::NUM_PHARYNX_MOUTH_SECTIONS - 1) };
    let (au, ad) = (area(i), area(i + 1));
    let (section, narrow, wide) = if au <= ad { (i, au, ad) } else { (i + 1, ad, au) };
    (section, narrow, REATTACHMENT_STEP_HEIGHTS * ((wide / PI).sqrt() - (narrow / PI).sqrt()))
}

/// Struck within the glottis: its edge, and no element.
pub(crate) const WITHIN_GLOTTIS: usize = NONE - 1;

/// A strike on one edge's own flow over a step `dt`: its resistance (dPa s/cm^3) and its pressure against it (dPa).
fn on_an_edge(strike: Strike, dt: f64) -> [f64; PAIR] {
    let (half, pushes) = strike.terms(dt);
    [TWO * half, pushes]
}

/**
    What a step asks of a jet's turbulence (`PassiveModel::jets_terms`): which jet (tds::JetNoise::kind); its coupling
    where it strikes (`gamma`, 1/cm^3: half the pressure it puts on an element's flow over the energy it draws on
    there); the energy it draws on as the step begins (`held`, erg: its shares of what the stores it was stirred in
    hold, `region` of PassiveModel's `regions`); the elements it strikes in, each with its share of that energy (NONE:
    none; WITHIN_GLOTTIS: the glottis's edge); and, a glottis's jet, the share of what the glottis's edge's jet loses that feeds it (`glottal`; nothing:
    not the glottis's). */
#[derive(Clone, Copy, Debug)]
pub(crate) struct JetTerm {
    pub(crate) kind: usize,
    pub(crate) gamma: f64,
    pub(crate) held: f64,
    pub(crate) strikes: [(usize, f64); 2],
    pub(crate) region: (usize, usize),
    pub(crate) glottal: f64,
}

impl JetTerm {
    /// No jet: nothing struck, nothing fed.
    pub(crate) const NO_TERM: JetTerm = JetTerm { kind: 0, gamma: 0.0, held: 0.0, strikes: [(NONE, 0.0); 2], region: (0, 0), glottal: 0.0 };

    /// Its strikes: which of its two each is, the element, and the strike there.
    fn strikes(&self) -> impl Iterator<Item = (usize, usize, Strike)> + '_ {
        let made = |&(_, &(e, held)): &(usize, &(usize, f64))| self.gamma != 0.0 && e != NONE && held != 0.0;
        self.strikes.iter().enumerate().filter(made).map(|(i, &(e, held))| (i, e, Strike { gamma: self.gamma, held }))
    }
}


impl GlottisAir {
    /**
        The two nodes' corrected pressures (dPa; below, above) with the edge's inertance one over `w`: as `correct`
        makes them once the edge is laid so. */
    pub fn corrected(&self, w: f64) -> [f64; 2] {
        let d = self.now[1] - self.now[0];
        let (ya, yb) = (self.rest[0] - w * d, self.rest[1] + w * d);
        let ([da, db], s) = (self.own, self.share * self.dt * self.dt * w);
        let det = da * db + s * (da + db);
        let k = CORRECTION * self.dt * self.dt;
        [self.now[0] - k * ((db + s) * ya + s * yb) / det, self.now[1] - k * (s * ya + (da + s) * yb) / det]
    }

    /**
        What laying the edge with the inertance one over `w` gives the air (erg), over leaving it as last laid: the
        energy's change as its coefficients are laid again with its contents and its momenta held, and the rest of the
        geometry's work (`proceed_time_step_with`'s `geometry` and `rest`, the glottis's edge's part of each) -- the
        edge's own kinetic energy and the correction's and the shared compliance's part in it, each as 1/M goes; and
        half the corrected pressure across the edge times what the last step's flow and shared compliance would have
        moved otherwise. With the thermal half, its part as the two nodes' corrected pressures move with 1/M (`heat`). */
    pub fn relaid(&self, w: f64) -> f64 {
        let (dt, d) = (self.dt, self.now[1] - self.now[0]);
        let before = d - self.changed;
        let [pa, pb] = self.corrected(w);
        (w - self.laid) * (0.5 * self.momentum * self.momentum + 0.5 * (self.share - CORRECTION) * dt * dt * d * before)
            + 0.5 * (pb - pa) * (-dt * self.momentum * (w - self.laid) + self.share * dt * dt * w * self.changed - self.moved)
            + self.heat([pa, pb])
            - self.warmed
    }

    /**
        The thermal half's part of `relaid` at the two nodes' corrected pressures `[pa, pb]` (erg): its energy's and
        its rest's terms in them, summed (the step's flux's terms and the products with the pressures a step before
        cancel between the two) -- for each node -dt Pt (y Pt / 2 + h + y Pt') / 2, h + y Pt' what its branches took at
        the last step's contents (`taken`). Nothing without the thermal half. */
    pub fn heat(&self, [pa, pb]: [f64; 2]) -> f64 {
        -0.5 * self.dt * (pa * (0.5 * self.thermal[0] * pa + self.taken[0]) + pb * (0.5 * self.thermal[1] * pb + self.taken[1]))
    }
}

/**
    For diagnosis (`trace=FILE`): each step's glottis and passages written as they are stepped, `TRACE_VALUES` 64-bit
    floats a step, little-endian -- the glottis's lower and upper sections' areas (cm^2; on the folds' plate, each its
    region's harmonic mean, what the inertance takes: `set_glottis_openings`), its flow (cm^3/s), the flow radiated
    (mouth, nostrils and skin), its jet's two noise pressures (dPa; nothing by 2.4's rule) and the folds' contact area
    (cm^2, `set_folds_contact`); then what a click is judged by (research/VOCALWIND_SPEAKING.md, 17): the least area of
    the tract above the glottis, from the pharynx to the lips (cm^2; a passage shut at MIN_AREA_CM2), the time its
    sound takes from there to the lips (s), the time the glottis's takes (s), the turbulence held above the glottis
    (erg: every join's and end's store, `stores`), the velic port's area (cm^2), the time the passage's sound takes to
    the nostrils, the glottis's, and the port's to the lips and to the nostrils (s) -- each way through the sections
    between, the nose's branching at the pharynx's end, and NaN where a section on it is shut -- and the pressures under
    the folds and over them (dPa), at the rate the model is stepped at. Or, for a measure of the breath
    itself (`Trace::breath`: the source fit's, examples/voice_range.rs; a hiss's, src/parting.rs; whether the folds swing,
    swings.rs), the glottis's flow, the flow radiated, those two pressures and the lesser of the two areas alone, kept in memory from
    the moment asked. On one core alone; a model's copy
    keeps none.

    With the original 2.4 solver, a file records the two areas before
    the solver's minimum, flow leaving the upper section, the pressures
    at the top of the trachea and bottom of the pharynx, and zero for
    turbulence storage, which belongs only to the passive core. */
#[derive(Default)]
pub struct Trace(Option<Sink>, Option<Box<openings::Openings>>, Option<Vec<JetSources>>, Option<Box<Postures>>);

/** Measured at the paced target. Activity is CT, TA, LCA, PCA.
The length coordinate follows target strain at the speed of muscle.
A joint activation of antagonists is visible even at zero net pull.
The tension command includes the body’s pressure-dependent map
and any correction from listening to the preceding cycles. */
#[derive(Clone, Copy, Debug)]
pub struct LaryngealPosture {
    pub note_hz: f64,
    pub told_hz: f64,
    pub map_cents: f64,
    pub lung_dpa: f64,
    pub register: f64,
    pub activity: [f64; QUADRUPLE],
    pub hold_cents: f64,
    pub edge_fraction: f64,
    pub thickness_cm: f64,
    pub target: f64,
    pub strain: f64,
}

struct Postures {
    stride: usize,
    step: usize,
    behind: usize,
    values: Vec<Option<LaryngealPosture>>,
    edges: Option<Vec<EdgeMotion>>,
    sides: Vec<[[f64; PAIR]; PAIR]>,
}

/** Lateral displacement of the lower and upper margins of a
single fold or the average of two in cm at the exchange step. A closed membranous
passage can still leave a posterior airway. */
#[derive(Clone, Copy, Debug)]
pub struct EdgeMotion {
    pub offset_cm: [f64; PAIR],
    pub closed: bool,
}

mod openings;

/** A tongue passage that can direct a jet at an obstacle. The distance
to the incisors is positive behind them, measured from the middle of the
section; `apart_cm` from the passage's own end or beginning, whichever is
the nearer, and nothing where it reaches them. The two areas are the
passage and the mean at the sites struck, in cm². The law of the hiss
gives the fraction of the jet force power reaching the teeth and the
relative width when it reaches them. */
#[derive(Clone, Copy)]
pub struct TongueJet {
    pub behind_incisors_cm: f64,
    pub apart_cm: f64,
    pub to_lips_cm: f64,
    pub area_cm2: f64,
    pub struck_cm2: f64,
    pub on_teeth: f64,
    pub grown: f64,
}

impl TongueJet {
    /// One of a tube's jets, by its kind; none where it has none that strikes.
    pub(crate) fn at(k: &TubeCoefficients, kind: usize) -> Option<Self> {
        let g = k.constriction[..k.num_constrictions].iter()
            .find(|g| g.kind == kind && g.diameter > 0. && g.strike_count > 0)?;
        let at = g.narrowest;
        let middle = HALF * k.length[at];
        let here = k.length[tube::FIRST_PHARYNX_SECTION..at].iter().sum::<f64>() + middle;
        Some(Self {
            behind_incisors_cm: k.incisor_pos_cm - here,
            apart_cm: g.apart_cm,
            to_lips_cm: k.length[at..=tube::LAST_MOUTH_SECTION].iter().sum::<f64>() - middle,
            area_cm2: k.area[at],
            struck_cm2: g.struck,
            on_teeth: g.on_teeth,
            grown: g.grown,
        })
    }
}

/** One step of the jet trace. The pressures are the driving terms at
the sites of impact in dPa, summed over a jet's split strikes. The
signed erg given back to flow also include the reaction of the air.
Neither quantity is a reading of power radiated from the lips.
The probes record dPa behind the incisors and below the velum, and mouth flow in
cm³/s, excluding skin and nasal radiation. The two outgoing tongue
pressures are in order of increasing passage area. Their sum excludes
inward jets. The original tongue entry retains both directions. */
#[derive(Default)]
pub struct JetSources {
    pub passages: [Option<TongueJet>; PAIR],
    pub outward: [f64; PAIR],
    pub exit: f64,
    pub wall: f64,
    pub tongue: f64,
    pub lips: f64,
    pub velum: f64,
    pub glottal_supply: f64,
    pub duct_supply: f64,
    pub glottal_work: f64,
    pub duct_work: f64,
    pub oral: Option<f64>,
    pub below_velum: Option<f64>,
    pub nostrils: f64,
    pub nasal_areas_cm2: [f64; PAIR],
    pub mouth: f64,
}

impl JetSources {
    /// The root of the mean square of one of the pressures over `samples` (dPa).
    pub fn rms(samples: &[JetSources], get: fn(&JetSources) -> f64) -> f64 {
        (samples.iter().map(|j| get(j).powi(2)).sum::<f64>() / samples.len() as f64).sqrt()
    }

    /** Where the outward tongue jet `k` struck over `samples`, each step
    weighted by its squared driving pressure, and the share of that whose
    passage is known. None where it drove nothing. */
    pub fn aimed(samples: &[JetSources], k: usize) -> Option<(TongueJet, f64)> {
        let known = |j: &JetSources| j.passages[k].map(|g| (g, j.outward[k].powi(2)));
        let weight = samples.iter().filter_map(known).map(|(_, w)| w).sum::<f64>();
        if weight <= 0. { return None }
        let mean = |value: fn(TongueJet) -> f64| samples.iter().filter_map(known).map(|(g, w)| w * value(g)).sum::<f64>() / weight;
        let jet = TongueJet {
            behind_incisors_cm: mean(|v| v.behind_incisors_cm),
            apart_cm: mean(|v| v.apart_cm),
            to_lips_cm: mean(|v| v.to_lips_cm),
            area_cm2: mean(|v| v.area_cm2),
            struck_cm2: mean(|v| v.struck_cm2),
            on_teeth: mean(|v| v.on_teeth),
            grown: mean(|v| v.grown),
        };
        Some((jet, weight / samples.iter().map(|j| j.outward[k].powi(2)).sum::<f64>()))
    }

    fn tongue_jets(&mut self, k: &TubeCoefficients) {
        self.passages = super::tds::TONGUE_JETS.map(|kind| TongueJet::at(k, kind));
        let area = |g: Option<TongueJet>| g.map_or(f64::INFINITY, |v| v.area_cm2);
        if area(self.passages[0]) > area(self.passages[1]) {
            self.passages.swap(0, 1);
            self.outward.swap(0, 1);
        }
    }

    fn note(&mut self, terms: &[JetTerm], struck: &[[f64; QUADRUPLE]; JET_KINDS], dt: f64) {
        for t in terms {
            let (sides, _) = struck[t.kind].as_chunks::<PAIR>();
            let pressure = match t.kind {
                GLOTTIS_JET => &mut self.exit,
                GLOTTIS_WALL_JET => &mut self.wall,
                super::tds::VELIC_JET => &mut self.velum,
                k if k == LIPS_JET || Some(k) == super::tds::drawn_in(LIPS_JET) => &mut self.lips,
                _ => &mut self.tongue,
            };
            let work = if t.glottal > 0. { &mut self.glottal_work } else { &mut self.duct_work };
            for (i, _, strike) in t.strikes() {
                let [made, held] = sides[i];
                if made != 0. {
                    let value = strike.terms(dt).1;
                    *pressure += value;
                    if let Some(i) = super::tds::TONGUE_JETS.iter().position(|&kind| kind == t.kind) {
                        self.outward[i] += value;
                    }
                    *work += strike.held - held;
                }
            }
        }
    }
}

/// How many values a step of the trace holds (`Trace`; research/voice-listening/glottis-trace.mjs TRACE reads them).
pub const TRACE_VALUES: usize = 18;

enum Sink {
    File(std::io::BufWriter<std::fs::File>),
    Breath(Vec<Breath>),
    Pulses { flow: Vec<f64>, contact: Vec<f64> },
}

/**
    The breath at a step: the glottis's flow and the flow radiated (cm^3/s), the pressures under the folds and over them (dPa),
    how far apart they stand where they are nearest and how much of them touches (cm^2); and what it goes through over them, how
    wide the passage to the lips is where it is narrowest (cm^2; `MIN_AREA_CM2` where it is shut), how far from the lips that
    is (cm; where it is shut, its front end), how low its air stands where it is thinnest (dPa), and how wide the nose's port
    stands (cm^2). */
#[derive(Clone, Copy, Debug)]
pub struct Breath {
    pub flow: f64,
    pub out: f64,
    pub under: f64,
    pub over: f64,
    pub gap: f64,
    pub contact: f64,
    pub least: f64,
    pub from_lips_cm: f64,
    pub thinnest: f64,
    pub port: f64,
}

/// Where the passage from the folds to the lips is narrowest: its section, and the first and last of those shut with it where it is shut.
fn narrowest(k: &TubeCoefficients) -> (usize, usize, usize) {
    let duct = tube::FIRST_PHARYNX_SECTION..=tube::LAST_MOUTH_SECTION;
    let shut = |i: usize| k.area[i] <= MIN_AREA_CM2;
    let least = duct.clone().fold(tube::FIRST_PHARYNX_SECTION, |j, i| if k.area[i] < k.area[j] { i } else { j });
    let beside = |some: &mut dyn Iterator<Item = usize>| some.take_while(|&i| shut(least) && shut(i)).last().unwrap_or(least);
    (least, beside(&mut (*duct.start()..least).rev()), beside(&mut (least + 1..=*duct.end())))
}

impl Clone for Trace {
    fn clone(&self) -> Trace {
        Trace::default()
    }
}

/** The two solvers lay out the air differently. Keep the glottal
measurements from the solver that made the sound and share just the
paths to the outlets. */
pub(super) struct TraceStep {
    pub areas: [f64; PAIR],
    pub flow: f64,
    pub out: f64,
    pub jet: (f64, f64),
    pub contact: f64,
    pub turbulence: f64,
    pub pressures: [f64; PAIR],
}

impl Trace {
    pub(super) fn tds_log(self) -> Option<Box<Trace>> {
        matches!(self.0, Some(Sink::File(_))).then(|| Box::new(self))
    }

    pub(super) fn write_step(&mut self, k: &TubeCoefficients, point: TraceStep) {
        use std::io::Write;
        let Some(Sink::File(file)) = &mut self.0 else { return };
        let shut = |i: usize| k.area[i] <= MIN_AREA_CM2;
        let along = |parts: &[std::ops::Range<usize>], from: Option<usize>| -> f64 {
            if parts.iter().any(|r| r.clone().any(shut)) {
                return f64::NAN;
            }
            (parts.iter().flat_map(|r| r.clone()).map(|i| k.length[i]).sum::<f64>() + from.map_or(0.0, |i| HALF * k.length[i])) / SOUND_VELOCITY_CGS
        };
        let (mouth_s, nose_s) = (tube::FIRST_MOUTH_SECTION..tube::LAST_MOUTH_SECTION + 1, tube::FIRST_NOSE_SECTION..tube::LAST_NOSE_SECTION + 1);
        let (least, back, front) = narrowest(k);
        if let Some(kept) = &mut self.1 {
            kept.passage(shut(least).then_some((back, front)));
        }
        let glottis_ways = [along(&[tube::FIRST_PHARYNX_SECTION..mouth_s.end], None), along(&[tube::FIRST_PHARYNX_SECTION..mouth_s.start, nose_s.clone()], None)];
        let behind = if back < mouth_s.start { front + 1..mouth_s.start } else { mouth_s.start..back };
        let passage_ways = [along(&[front + 1..mouth_s.end], Some(front)), along(&[behind, nose_s.clone()], Some(if back < mouth_s.start { front } else { back }))];
        let port = tube::FIRST_NOSE_SECTION;
        let port_ways = [along(&[mouth_s.clone()], Some(port)), along(&[port + 1..nose_s.end], Some(port))];
        let values: [f64; TRACE_VALUES] = [
            point.areas[0], point.areas[1], point.flow, point.out, point.jet.0, point.jet.1, point.contact,
            k.area[least], passage_ways[0], glottis_ways[0], point.turbulence, k.area[port],
            passage_ways[1], glottis_ways[1], port_ways[0], port_ways[1], point.pressures[0], point.pressures[1],
        ];
        for v in values {
            file.write_all(&v.to_le_bytes()).expect("the trace written");
        }
    }

    pub fn is_on(&self) -> bool {
        self.0.is_some()
    }

    /// The record written to `path` (`trace=FILE`; a reading's later utterances each to a file of its own, vtl-say).
    pub fn file(path: &str) -> Trace {
        Trace(Some(Sink::File(std::io::BufWriter::new(std::fs::File::create(path).unwrap_or_else(|e| panic!("trace={path}: {e}"))))), None, None, None)
    }

    /// The breath kept, each step's, from now until taken (`take_breath`).
    pub fn breath() -> Trace {
        Trace(Some(Sink::Breath(Vec::new())), None, None, None)
    }

    /// The flow and contact area alone, for measuring cycles and contact in the voice fitter.
    pub(crate) fn pulses() -> Trace {
        let mut trace = Trace::default();
        trace.0 = Some(Sink::Pulses { flow: Vec::new(), contact: Vec::new() });
        trace
    }

    pub(crate) fn take_pulses(&mut self) -> Option<(Vec<f64>, Vec<f64>)> {
        match self.0.take() {
            Some(Sink::Pulses { flow, contact }) => Some((flow, contact)),
            other => {
                self.0 = other;
                None
            }
        }
    }

    /** Retain one sample of the motor state every stride solver
    steps. Only paid for when requested. */
    pub fn with_postures(mut self, stride: usize) -> Self {
        self.3 = Some(Box::new(Postures { stride: stride.max(1), step: 0, behind: 0, values: Vec::new(), edges: None, sides: Vec::new() }));
        self
    }

    /** Use a coarse motor trace alongside full-rate motion. */
    pub fn with_edges(self, stride: usize) -> Self {
        let mut trace = self.with_postures(stride);
        if let Some(log) = &mut trace.3 { log.edges = Some(Vec::new()); }
        trace
    }

    pub fn edges(&self) -> Option<&[EdgeMotion]> {
        let log = self.3.as_ref()?;
        log.edges.as_deref()?.get(log.behind..)
    }

    /** Left and right displacements in cm, each positive toward its
    own side, lower then upper. Present only on a bilateral edge trace. */
    pub fn margins(&self) -> Option<&[[[f64; PAIR]; PAIR]]> {
        let log = self.3.as_ref()?;
        if log.sides.is_empty() { return None }
        log.sides.get(log.behind..)
    }

    pub(super) fn note_posture(&mut self, muscles: &super::masses::Masses, geometry: &super::masses::Geometry) {
        if let Some(log) = &mut self.3 {
            if let Some(edges) = &mut log.edges {
                if let Some(pair) = muscles.margins() { log.sides.push(pair); }
                edges.push(EdgeMotion { offset_cm: muscles.laid(), closed: !geometry.apart() });
            }
            if log.step % log.stride == 0 { log.values.push(muscles.posture()); }
            log.step += 1;
        }
    }

    /// The nearest sampled posture, aligned to the breath trace.
    pub fn posture(&self, step: usize) -> Option<LaryngealPosture> {
        let log = self.3.as_ref()?;
        let nearest = step.checked_add(log.behind)?.checked_add(log.stride / PAIR)? / log.stride;
        *log.values.get(nearest)?
    }

    /** Alongside breath, keep the driving pressures and the transfers
    from the two sets of turbulence stores. */
    pub fn with_sources(mut self) -> Trace {
        self.2 = Some(Vec::new());
        self
    }

    pub fn sources(&self) -> Option<&[JetSources]> {
        self.2.as_deref()
    }

    pub fn take_sources(&mut self) -> Option<Vec<JetSources>> {
        self.2.take()
    }

    /// The breath kept in memory put on the time of what was asked, which the engine is so many of its `steps` behind: the first of them left out.
    pub fn behind(&mut self, steps: usize) {
        if let Some(log) = &mut self.3 { log.behind += steps; }
        if let Some(source) = &mut self.2 {
            source.drain(..steps.min(source.len()));
        }
        match &mut self.0 {
            Some(Sink::Breath(kept)) => {
                kept.drain(..steps.min(kept.len()));
            }
            Some(Sink::Pulses { flow, contact }) => {
                let n = steps.min(flow.len());
                flow.drain(..n);
                contact.drain(..n);
            }
            _ => {}
        }
    }

    /// The breath kept since `breath` (none where it was not asked), the trace off after.
    pub fn take_breath(&mut self) -> Vec<Breath> {
        match self.0.take() {
            Some(Sink::Breath(kept)) => kept,
            other => {
                self.0 = other;
                Vec::new()
            }
        }
    }
}

/**
    For diagnosis (`probe=LOW_HZ:HIGH_HZ:SPACING_HZ:RMS`): a small known flow put into the pharynx's first node at every
    step (`injected`, cm^3/s), so that the network's response can be read while the folds move, as people's tracts are
    read through the lips while they phonate (research/VOCALWIND_DEEPER_MODELS.md, 1.6; native/vocaltract/
    phonating-resonance.mjs): tones every SPACING_HZ from LOW_HZ to HIGH_HZ, each of the same amplitude, the whole's
    root mean square RMS, their phases M. R. Schroeder's (1970, "Synthesis of low-peak-factor signals and binary sequences
    with low autocorrelation", IEEE Trans. Inf. Theory 16(1), 85-89, doi:10.1109/TIT.1970.1054411: the k-th of K at
    -pi k^2/K), from the model's first
    step, the sum at each step's beginning. Each tone a phasor turned by its own angle a step. On one core alone. */
#[derive(Clone)]
pub struct Probe {
    hz: Vec<f64>,
    tones: Vec<[f64; 2]>,
    turns: Vec<[f64; 2]>,
    amplitude: f64,
    dt: f64,
    steps: u64,
}

/**
    (How often the probe's phasors are brought back to unit length, in steps: their rounding's drift kept far under a
    part in 10^12.) */
const PROBE_RENORMALIZED_EVERY: u64 = 1 << 16;

impl Probe {
    /// From the switch's value, LOW_HZ:HIGH_HZ:SPACING_HZ:RMS (cm^3/s).
    // (each tone's amplitude: the root mean square of K tones of amplitude a is a sqrt(K/2))
    pub fn from_switch(v: &str) -> Probe {
        let x: Vec<f64> = v.split(':').map(|x| x.parse().unwrap_or_else(|_| panic!("probe={v}: LOW_HZ:HIGH_HZ:SPACING_HZ:RMS"))).collect();
        let [low, high, spacing, rms] = x[..] else { panic!("probe={v}: LOW_HZ:HIGH_HZ:SPACING_HZ:RMS") };
        assert!(low > 0.0 && high >= low && spacing > 0.0 && rms > 0.0 && x.iter().all(|y| y.is_finite()), "probe={v}: LOW_HZ:HIGH_HZ:SPACING_HZ:RMS, each over 0, HIGH_HZ not under LOW_HZ");
        let count = ((high - low) / spacing).round() as usize + 1;
        let hz: Vec<f64> = (0..count).map(|k| low + k as f64 * spacing).collect();
        let tones = (0..count)
            .map(|k| {
                let phase = -std::f64::consts::PI * (k * k) as f64 / count as f64;
                [phase.cos(), phase.sin()]
            })
            .collect();
        let amplitude = rms * (2.0 / count as f64).sqrt();
        Probe { hz, tones, turns: vec![[1.0, 0.0]; count], amplitude, dt: 0.0, steps: 0 }
    }

    /// The flow at this step's beginning, the tones then turned on by the step `dt` (s).
    pub fn next(&mut self, dt: f64) -> f64 {
        if dt != self.dt {
            self.dt = dt;
            for (turn, &f) in self.turns.iter_mut().zip(&self.hz) {
                let angle = 2.0 * std::f64::consts::PI * f * dt;
                *turn = [angle.cos(), angle.sin()];
            }
        }
        let flow = self.amplitude * self.tones.iter().map(|t| t[0]).sum::<f64>();
        self.steps += 1;
        let unit = self.steps % PROBE_RENORMALIZED_EVERY == 0;
        for (t, r) in self.tones.iter_mut().zip(&self.turns) {
            *t = [t[0] * r[0] - t[1] * r[1], t[0] * r[1] + t[1] * r[0]];
            if unit {
                let norm = t[0].hypot(t[1]);
                *t = [t[0] / norm, t[1] / norm];
            }
        }
        flow
    }
}

/**
    `borda_carnot`: The pressure recovered past a sudden widening as momentum's balance gives it (off): the Borda-Carnot equation,
    rho v^2 r (1 - r) for the narrower area over the wider r, 2r/(1 + r) of Bernoulli's lossless recovery. Right for
    one sudden expansion; but 2.4's stepped tube draws a smooth diffuser as many small steps, each of which it would
    then recover nearly whole, more than a diffuser does -- the reading clicked at a closure with it. Off, 2.4's
    fixed fraction (a half in the tract, the whole at a branch), until a diffuser is taken as one.

    `folds_displace`: The air the folds' motion displaces (off). Real, but its rate is the glottal area's, and 2.4's kinematic glottis
    gives that area hard corners where its slices meet and starts at full swing: taken from it, the folds' air is
    broadband where real folds, meeting through yielding tissue and gathering their swing over cycles, are not -- an
    onset heard as a click, a high band brighter than measured voices'. On again with a glottis whose contact is
    soft (research/VOCAL_TRACT_PASSIVE_CORE.md): the folds moved by the air (v24::masses) are one, and with them the
    air they displace is the other half of the work the pressures do on them (research/VOCALWIND_DEEPER_MODELS.md,
    1.10). The tract's walls' is always taken (`moved`).

    `implicit_glottis`: The glottis's edge stepped implicitly (on, since 21 November 2026 -- enable the
    better-performing option by default; `glottisedge=explicit`, as it was
    stepped before). It is the one edge whose inertance the folds themselves set, and which, light enough
    -- a glottis wide and thin -- takes its mode with its two nodes' air past what an explicit step carries however
    the step was sized (research/VOCALWIND_DEEPER_MODELS.md, 1.10, *Found*: the runaway on the folds moved by the
    air). Implicit, the edge takes the pressure across it over the step before, the
    step's start and its end, in shares s, 1 - 2s and s (s SHARED_COMPLIANCE); written on the nodes, which is the
    same scheme, its two nodes share a compliance s dt^2 / M between them (`shared`), so that their pressures are
    stepped together, two unknowns in closed form, and the edge's own equation stays as it is. With it the step's
    energy is the scheme's as before with that compliance in it (`energy`), and is positive whenever the rest of the
    network is within its limit: the glottis's geometry has left the limit (J. Chabassier & S. Imperiale 2016,
    "Fourth-order energy-preserving locally implicit time discretization for linear wave equations", International
    Journal for Numerical Methods in Engineering 106(8), 593-622, doi:10.1002/nme.5130: the family of scheme). It
    costs the edge's inertance a share s (w dt)^2 of itself at a frequency w: 0.03% at 1 kHz, 3% at 10 kHz, five
    steps a sample. On one core and on several alike: its two nodes are the main thread's part's own, no other
    part's element at either (passive/parallel.rs, `spans`), so the crew steps them together as one core does, the
    same bytes; and the response in frequency of the step takes the shared compliance as the step does
    (passive/frequency.rs, Stepping::Stepped).

    `reattachment`: The recovered pressure reached as the jet reattaches (on); off, at once and within the step, as 2.4 takes it.
    At once, the recovery is a negative resistance that answers any frequency: with the tube resolved, JD2's /a/ and
    /u/ and W02's /a/ then grow a mode near 48 kHz past the epilarynx's widening and run away, at every rate tried
    (5, 10, 20 steps a sample) -- a Strouhal number (f D / U) near 30, where the quasi-steady recovery has no ground
    (it asks St << 1; Howe 1979, "On the theory of unsteady high Reynolds number flow through a circular aperture",
    Proc. R. Soc. Lond. A 366 205-223, doi:10.1098/rspa.1979.0048: the flow's part in an aperture's response
    vanishes as St grows). 2.4's network carries no such mode there, which is why it stands.

    `branch_flow`: The viscous branches stepped on the flows they hold, without a division: their step's weights laid once
    (`Branches::lay`), where a branch's flow is otherwise taken each step as its momentum over its inertance,
    twice, and its step divided by l/dt + r/2 -- each a unit in the last place apart. Off, the momenta, as they
    were (`branchflow=1`; research/VOCAL_TRACT_REALTIME_PLAN.md, 7).

    `viscous_layer`: The ducts' boundary-layer losses as Zwikker and Kosten's law gives them, OpenWInD's diffusive representation of
    it on each element's radius (on, `fitted_law` off: VocalWind 4.0's first step, research/
    VOCAL_TRACT_REALTIME_PLAN.md, 6); on with `fitted_law`, the default, the branches carry 2.4's two laws with
    their frequency left in; off, 2.4's laws (losses=2.4: a section's resistance the larger of a DC and an AC law,
    the AC at 2250 Hz; no thermal loss). The viscous: OpenWInD's branches on every flow node, each a resistance and
    an inertance in parallel, beside Poiseuille's resistance, centred as the edges' own resistances are. The
    glottis and the sinuses' necks keep 2.4's laws. This switch the viscous half, `thermal_layer` the thermal;
    losses=zk both. Checked: the tract's
    transfer within 0.1 cents and 0.5% in bandwidth of Zwikker and Kosten's exact viscous law (examples/
    vocalfork_transfer.rs, research/vocal-tract-passive-core/losses.py).

    `thermal_layer`: The boundary layer's thermal half (above, `viscous_layer`; losses=thermal alone): OpenWInD's branches at every
    node, one set for each element's share of the node (an end node two, each with its element's radius) -- the
    isothermal excess c_0 = (gamma - 1) V / rho c^2 of the share's air, charged through a conductance and eight
    conductance-compliance branches. Stepped by the implicit midpoint, in closed form (a share answers the pressure
    it sees with the flux y v + h: `lay`, `thermal_answers`, `thermal_step`), in the form proved passive in the
    fourth-order step (research/VOCALWIND_BOUNDARY_LAYER.md, F): the branches see the node's corrected pressure,
    its mean over the step, and the correction divides by the node's own implicit compliance, M_p + dt y / 2
    (`own`). The step's energy with them (`energy`) then falls by the losses exactly and is positive under the
    step's present limit; the scheme with the branches on the node's own pressure and M_p in the correction
    (OpenWInD's as published, in this step) can grow.

    `own_circumference`: The boundary layer's losses on each section's own circumference (on; circumference=0 its equal-area circle's,
    kept for comparisons): its wall against its equal-area
    circle's (the mean over the section of the tract's cross-sections': `TubeCoefficients::shape`), the two laws
    then on the section's hydraulic radius 2 A / P, its area kept for its inertance and compliance. A boundary
    layer's loss is the wall's, and a circle has the least wall for its area: Rucz, Esteve Fontestad, Angster &
    Miklós 2025 ("Wall losses in straight ducts with non-circular cross sections", Acta Acustica 9, 10,
    doi:10.1051/aacus/2024084), the scaling exact where the layer is thin and checked against 3D finite elements
    to 1%; where the layer fills the section the hydraulic radius gives a slit two thirds of its steady
    resistance, the equal-area circle a small part of it. 2.4's sections have 1.16 to 1.27 times a circle's wall
    at the median, up to 2.9 at the flattest. Held to measured tracts, the Dresden Vocal Tract Dataset's printed
    vowels: nearer their bandwidths than the circle in 29 of 30 at the first resonance (0.60 of them against 0.47;
    research/VOCALWIND_BOUNDARY_LAYER.md, "The Dresden check"), and on since (13 November 2026, enable this
    whenever the boundary layer is active). It acts on the boundary layer's laws alone: with 2.4's
    losses nothing changes. The pharynx's and the mouth's sections have shapes; the trachea's, the nose's and the
    fossa's are circles still (2.4 has none for them). The yielding walls' surface stays the equal-area circle's,
    as 2.4's.

    `fitted_law`: The ducts' losses by 2.4's two laws with their frequency left in (VocalWind 4.0's losses=fitted; 14
    November 2026, adopt the intermediate loss law between 2.4 and a smooth wall): the DC law the resistance
    at low frequencies, the AC law R_ac (A_ref / A) sqrt(f) at high ones -- as their authors fitted them to printed
    tubes' bandwidths (P. Birkholz & P. Häsner 2026, "Viscous and kinetic losses in transmission-line models of the
    vocal tract", IEEE Access 14, 133468-133479, doi:10.1109/ACCESS.2026.3728208), where 2.4 holds the AC law at
    2250 Hz -- joined as a boundary layer joins Poiseuille's flow to its thin layer, and causal: OpenWInD's
    representation U r(j w tau) on the viscous branches (`viscous_layer`, on with it; no thermal loss), U a_0 the DC
    law and 2 U sqrt(tau) the AC law's K, K sqrt(j w) a resistance R_ac and as much reactance -- an added mass some
    0.9 / sqrt(f) of the air's, 4% at 500 Hz (`fitted_scale`). On each section's area alone, as the laws were
    fitted: not its circumference. The glottis and the sinuses' necks keep 2.4's laws. Checked: the tract's
    transfer against the law's exact chain (research/vocal-tract-passive-core/losses.py `fitted_loss`;
    examples/vocalfork_transfer.rs). Held to measured tracts (research/VOCALWIND_BOUNDARY_LAYER.md): the Dresden
    dataset's printed vowels' first two resonances 0.91 and 1.14 of their bandwidths at the median (2.4's laws 2.05
    and 1.44, the smooth wall's 0.60 and 0.82), 22 and 14 cents under their frequencies (2.4's 11 and 6 over, the
    smooth wall's 11 and 6 under); living tracts' bandwidths, Fant's formulas for them at 2.4's speakers' vowels'
    own resonances, 0.85, 0.95 and 0.80 of the first three for men and 0.83, 0.93 and 0.74 for a woman (2.4's laws
    1.16, 1.06 and 0.76; 1.16, 1.02 and 0.66). The default (14 November 2026, use this law by default in place of
    2.4); losses=2.4 gives 2.4's laws, kept for comparisons.

    `radiation_law`: The radiation at the lips and the nostrils (`radiation=`): None, VocalTractLab 2.4's piston, as the tube's
    coefficients carry it (tds.rs `radiation`); or an opening's radiation in OpenWInD's Pade form, by its category's
    Taylor coefficients (delta, betaC: acoustics/radiation.json) -- VocalWind 4.0's step 2 (16 November 2026,
    adopt the proposed radiation model).

    `wall_tissue`: The walls' tissue (`tissue=`): their mass, damping and stiffness per unit area each VocalTractLab 2.4's
    (acoustics/tract.json, `walls`) times these -- (1, 1, 1), 2.4's own for every speaker, where none is asked; a
    woman's walls as Fant measured them, a blended body's weighed from its speakers', or walls held rigid for checks
    (`tissue_factors`; research/VOCALWIND_BOUNDARY_LAYER.md, "The living tract's losses": 16 November 2026, apply
    the proposed living-tissue losses).

    `sinus_walls_measured`: The sinuses' walls (`sinuswalls=`): as measured, the default -- bone under a thin mucosa, J. Dang & K. Honda's
    (acoustics/tract.json, `sinusWalls`), a rigid tissue's mass factor on them (`sinus_mass_factor`) -- or, false,
    the ducts' walls, as 2.4's network gives them (sinuswalls=2.4).

    `sinus_mass_factor`: The factor on the sinuses' measured walls' mass: a rigid tissue's, else 1 (`sinus_mass_factor`).

    `strength`: The greatest pressure each wall presses on the air with (dPa), as the tissue asked has it (`tissue=`;
    `wall_strength`, acoustics/tract.json `walls.strength`): none asked, men's.

    `surfaces`: The ducts' surfaces (`surfaces=`): the viscous boundary layer's impedance times this, its resistances and its
    masses alike, under either law (the fitted, or Zwikker and Kosten's; the thermal half, whose low-frequency limit
    is the air's own, untouched) -- 1, the law as it is, where none is asked; more where a real tract's surfaces lose
    more (Birkholz, Blandin & Kurbis 2023: printed tracts from MRI up to 67% wider than printed tubes; Fant 1972
    doubled a smooth wall's). Its feasible range in acoustics/tract.json (`free.surfaces`); what sets it, a fit
    (src/fitting.rs; research/VOCALWIND_FITS.md).

    `cores`: The cores a synthesizer steps it over (`cores=`; 1, the default, the calling thread alone): from rest, its
    network cut into so many parts of about equal cost, each stepped on a thread of its own (parallel::Crew; 14
    November 2026, use multiple cores), its outputs to the bit what one core gives. Not
    with the thermal half of the boundary layer, the measured airways (whose heat is always laid, `thermal_live`)
    nor the energy's account, which step on one core.

    `help`: Where it is stepped over several cores, how long the main thread, waiting on the crew, leaves a stage of a part
    whose thread is awake untaken that it could take, before it steps it itself (`help=`, in spins: 1, the
    default, parallel::HELP; eager, none; N, N), as it does at once where the part's thread sleeps; help=0, never
    (the crew as it was first built, for comparisons). The same bytes whichever thread steps a part.

    `trachea`: How its trachea is laid (Options::fork_trachea as it was built): the network's own, fixed with it.

    `noise`: The noise: 2.4's own constrictions and level laws, stepped from this model's flows and given as jets'
    (TdsModel::noise_as_jets, `jets_terms`); its options are this model's.

    `joins`: The joins, and each one's turbulence's store where it is stirred (`stores`; NONE: not stirred).

    `radiation`: The radiation at the mouth and the nostrils: its inductance's edge, the last element, its end node (holding no
    air), its resistance this step, and its end's pressure.

    `in_block`: The edges the radiation's ends solve together (each end's element's two and its inductance).

    `skin_walls`: The walls' edges of the skin's nodes -- the pharynx's, mouth's and nose's -- in the nodes' order (2.4's radiation
    from the skin, summed in that order).

    `moved`: The air each node's walls displaced as its elements were last laid (cm^3; `lay_tract`): its volume's change
    by its elements' areas' at their lengths as now laid -- a wall moving across the air, which the air must make
    way for, a sink at its node where it grows -- each element's area as it stood when its nodes' air was last
    summed kept for it (`stepped_a`). What of a node's volume's change its elements' lengths' make is the line
    laid out anew, no wall's motion, and displaces nothing. Always taken: the air's mass is what a node holds
    (research/VOCAL_TRACT_PASSIVE_CORE.md, "One mechanism").

    `laid_c`: The air a contact cuts off (research/VOCALWIND_DEEPER_MODELS.md, 7, *What a contact cuts off*; 5
    December 2026, implement the second design before the first). Where the tongue's side meets the palate, the
    tract's geometry takes all that lies beside the contact out of the section's passage at once (`k.cut_off`,
    cm^2: the whole area between the walls less the passage's). No wall has moved: that air is where it was. So
    a node's walls displace air by the change of the whole -- its passage's volume and its cut-off air's together
    (`moved`) -- and what passes between the two displaces nothing (`pass_air`): cut off, air leaves the passage
    at the passage's pressure with the content it holds there, and is kept, shut in, as each node's own store
    (`cut_vol`, cm^3, and its content `cut_q`, cm^3 of air over what that volume holds at rest); let back, it
    returns with the content it kept and at rest, the passage's momentum shared with it (`held_by`'s third).
    Each element's cut-off area as last laid and as it stood when its nodes' air was last summed (`laid_c`,
    `stepped_c`), as its passage's (`laid_a`, `stepped_a`). Nothing is made by it: air cut off takes its own
    energy with it, mixing two airs at different pressures and sharing momentum with still air only lose, and
    the air's mass is what the two hold between them. (So of each energy taken at one time. The step holds an
    element's moving energy as the product of its flows half a step apart, and a node's as that of its
    pressures: a cut in the one step where its element's flow turns round gains its share of a product then
    negative, at most `mu` times the square of the flow's change in a step, over 8, and a rejoining in the
    step where its node's pressure passes its cut-off air's the like -- of the step's own order, measured
    3e-11 of the energy held: `air_cut_off_and_let_back_makes_no_energy`.)

    `cut_stood`: (each node's cut-off air's volume with its elements' cut-off areas as they stood when its air was last
    summed, at their lengths as now laid: what has passed since is the rest -- `pass_air`)

    `cut_vented`: A wall's motion falls on the whole's air (research/VOCALWIND_DEEPER_MODELS.md, 7, *A wall's motion falls on
    the whole's air*; 5 December 2026, limit the force exerted on air throughout the tract). The walls bound the
    passage's air and the air beside it together, and the tract's geometry says how much of each lies between
    them, not which wall moved. What they displace as the whole between them changes is shared between the two
    by how much of the whole each is: of a part's whole changing by dW, the air beside its passage takes
    dW S(c / (a + c)) and its passage's air the rest, displaced at its node (`moved`) -- S the cubic step
    (`beside_share`), the law of least degree that leaves both ends as they are known to first order: all on
    the passage's air where nothing lies beside it, none where the passage is shut beside air, and half where
    the two are equal. What falls on the air beside a passage is no air of the tube's: it leaves at rest, or
    comes at rest (`cut_vented`, cm^3 at each node as its air was last summed; `vented_area`, `vent_air`). The
    rest of the change of the air beside a passage is the line between the two moved, no wall's motion
    (`pass_air`): a contact's cut, or the tongue's tip meeting a cutting plane, displaces nothing wherever it
    falls. Where nothing lies beside a passage this is the walls' displacement as it was, to the bit; where a
    passage is shut over air beside it -- under a tongue's tip held to the palate -- its walls press into it
    the square of its share of the whole, next to nothing. (Taken whole on the passage's air, as it was, a
    pocket's walls pressed a shut passage's air to the tongue's strength, and the wall's letting go was a click
    of the model's: the [n] of a spoken "Agnes", test/audio/speaking-ways.) And of each node's wall, what faces
    its passage's air yields to it: each of its parts' surface by the same law (`surf`, `facing_share`), and
    where patches of it turn to the air beside the passage, or from it, their room goes with the air that
    changed hands (`surf_turned`, cm^2 at each node since its air was last summed: `carry_surface`,
    `carry_share`).

    `laid_n`: The planes move and the tissue stands (research/VOCALWIND_DEEPER_MODELS.md, 7, under that name; 5
    December 2026, use these designs where they improve the physics).
    VocalTractLab lays its cutting planes anew for every frame, and of a section's whole's change between two
    frames a part is the planes' own motion over tissue that stands: no wall's. The tube says how much
    (`k.anew`, summed along the frames; each element's as last laid and as it stood when its nodes' air was
    last summed, `laid_n`, `stepped_n`). That part displaces nothing: the walls' motion is the rest of the
    whole's change (`moved`, `cut_vented`), and the air in what is laid anew is counted again where it lies,
    at its own pressure -- the passage's at its node's (`again`, cm^3 at each node as its air was last summed;
    `count_again`), the air beside it at its own (`cut_again`; `count_beside_again`), the two sharing it as
    they share the walls' motion (`beside_share`). It is the ruler's change and no work: no pressure moves by
    it, so nothing presses by it, whatever the planes do, and a wall at its strength's limit keeps the air it
    has taken. What the energy gains or loses with the air counted in or out -- at a pressure p,
    p^2 dV / 2 rho c^2 -- is the account's `recounted`, of its `geometry`. The wall is counted again with its
    air: of each node's wall's surface's change, what the planes' own motion made (`surf_again`, cm^2 at each
    node since its air was last summed) is more of the same wall or less, at the displacement and the velocity
    it had (`count_wall_again`), so that a wall that yields stays in balance with its air -- carried as a
    wall's own surface is (`carry_wall`), the room a patch had made would be pressed into the node as the
    planes took the patch, and a patch they brought would come at rest and draw air until it had yielded. And
    the air's motion is never raised by it: what is counted into a passage brings no momentum, so that the
    flow through it stands and its speed falls, and what is counted out leaves with its own speed
    (`recounted_shares`; `held_by`'s third and fourth). (Taken for the walls' motion, as it was, each of the
    planes' leaps was air pressed or drawn by walls that had not moved.) Not a bit is touched where no plane
    has moved: a posture held, or frames laid alone.

    `laid_s`: What each element's passage has been sent of the air the walls of the room under a tongue's tip displace,
    summed (`TubeCoefficients::sent`: the element's share of its section's, per unit of its nodes' weights;
    cm^3), as laid and as its nodes' air was last summed. Between the two its nodes' air is displaced by so
    much more, beside what the whole between its own walls displaces (`moved`): the room under a tip opens in
    front of the tip, and what its walls displace -- which left the account at rest with the air beside its
    passage (`cut_vented`) -- moves the air there (research/VOCALWIND_DEEPER_MODELS.md, 7, *What the tongue's
    tip displaces goes in front of it*). Nothing where no tongue's tip is, to the bit.

    `vol_stood`: (each node's passage's volume with its elements' areas as they stood when its air was last summed, at
    their lengths as now laid: the room a growth counted again is counted on -- `count_again`)

    `recounted`: (what counting air again has given since the account last took it, erg: `EnergyAccount::recounted`)

    `hold`: Where a wall is at its strength's limit (`hold_wall`), each node's: the pressure it holds (`held_at`, dPa: what
    its wall presses with, or less than nothing by what it pulls with; 0 where the wall stands at its scored
    place -- everywhere, while a tract speaks and sings as scored), and what its content carries over the air its
    node and its wall hold between them (`hold`, cm^3), its compliance then WALL_HELD_COMPLIANCE. Stepped a sample
    at a time none is held so: `yields` has the air each of `pressed`'s walls has given way to (cm^3; less than
    nothing, what it is held back by), in their order (`yield_walls`, src/v24/passive/sampled.rs), and is empty
    otherwise.

    `pressed`: The nodes whose walls move (`wall_moves`: an element of the pharynx, the mouth, the velic port or a nasal aperture at them), in
    their order; each one's wall's strength (dPa: the least of its moving sections', `section_press`), laid again
    where a section's articulator has changed (`articulators`, the sections' as last laid) or the tissue was asked
    anew (`press_stale`).

    `jpos`: Each element's joins' Bernoulli terms, on its mean flow m (the flow through its section): a drop c |m| m, half on
    each of its two flow nodes, so that its own internal mode (the two nodes against each other, which 2.4's
    network has not) takes no part in them. c for m forward, and back.

    `openings`: The openings the air enters and leaves the glottis by, at its lower margin and its upper (cm^2): its sections'
    areas, but where the glottis lays its air along the folds' plate (`set_glottis_openings`) -- what its jets'
    noise and their turbulence's exits read, where `glottis` holds what its inertance takes (and the trace: the
    sections' areas, on the plate their regions' harmonic means).

    `folds_contact_cm2`: The folds' contact area as the glottis has it this step (cm^2; Derived::contact_cm2), for the trace alone.

    `exchange_before`: Where the folds and the air are stepped as one body, between `begin_exchange` and `end_exchange`: the energy
    before the step was laid (the account's), and the air the folds displace over the step, from the node below
    and the node above (cm^3), in place of `folds_displace`'s half of the sections' volume from each.

    `shared`: The compliance the glottis's two nodes share this step (cm^5/dyn; nothing unless `implicit_glottis`), and what
    it moved between them at the last step, the shared compliance times the change of the pressure across the edge.

    `glottis_taken`: With the thermal half, what the glottis's two nodes' thermal branches took at the last step's contents (h + y
    Pt, cm^3/s; below, above): for the folds stepped as one body with the air (`GlottisAir::taken`).

    `glottis_split`: The glottis's edge from the node below it to the middle of each of its two sections, as `lay_glottis` laid it
    for the step (glottis_pressures): the inertance and the viscous resistance to there, and the Bernoulli drops to
    there for a flow up and for a flow down.

    `glottis_beside`: The areas of the trachea's last section and the pharynx's first as the glottis's edge was last laid (cm^2).

    `stores`: The jets' turbulence (erg; `STORES` of it): the energy the jets have lost and not yet given to heat, part of the
    model's energy (`energy`) -- each stirred join's, fed what its own jet loses past it; each open end's, what the
    flow out loses into the open air; the glottis's jets', what its edge's jet loses. And this step's: what each
    jet asks (`jets_terms`) and the stores it draws on, each with its share of it (`regions`); what all that strikes in an
    element resists its mean flow by and pushes on it with (`strike`: `Strike::terms`, summed), and which are struck
    (`struck_list`); what strikes within the glottis
    (`glottis_strike`), and what of the jets' turbulence had decayed where this step's was laid before the folds' own
    step (`jets_decayed`: `begin_exchange`'s); and, for the feeding, each
    stirred join's loss as `lay` laid it (`stir_lost`: its narrower side's element, whether that element's flow
    loses it going forward, and its coefficient -- nothing where none is laid), each open end's coefficient
    (`end_c`) and its flow's factor as `radiate` took it (`end_flow`: |m-| m^2, and whether outward), and what the
    glottis's edge's jet lost over the step (erg).

    `injected`: (Diagnosis: a volume flow into the pharynx's first node, cm^3/s, this step -- the tract's transfer measured from
    it, the glottis shut; or the probe's, while the folds move.)

    `probe`: (Diagnosis: the probe's flow put in at every step, `Probe`; none unless asked.)

    `tci`: Each share's branches' compliances (c_0, then each c_0 a_i) and its conductances' sum Gh, kept likewise.

    `laid`: What each element's coefficients were last laid from -- its section's area, its half length, its wall's shape,
    the step and the losses' switches, as bits -- and whether this step laid them again: an element whose section
    stands (the trachea's, the nose's and the fossa's always; the pharynx's and mouth's while the tract is still)
    keeps them, bit for bit what laying them again would give.

    `relaid`: Each element laid again since its air was last held (`step_laid`), and what it is then held by
    (`held_by`): its half length's stretch, new over old -- its momenta go by it, so that its air's velocity
    stands: Euler's equation, rho dv/dt = -dp/dx, a wall moving across the flow changing the speed only through
    the pressure, and a longer stretch of the line the same air's speed over more of it -- and its area's
    widening, new over old, which its viscous branches' flows go by, as its own flow does. The flow held as an
    area changes, 2.4's way, is no law of the air's: as a constriction closes it makes speed, and with it energy,
    from nothing (research/VOCAL_TRACT_PASSIVE_CORE.md, "One mechanism"). And third, where air a contact had cut
    off is let back into its passage (`laid_c`), the share of the passage's air that was moving: the air let
    back was at rest, and the two share the momentum -- the flow through the element stands, its speed falls,
    and its energy with it. (Air cut off leaves with its own speed, as a narrowing wall's does: 1.) And fourth,
    where a contact cuts some of its passage off, the share of the passage kept (`kept_share`): the thermal
    layer's charges lie in the air and go with it, the share kept at the pressures it had -- held whole on a
    layer grown smaller they would stand at higher ones, energy from nothing. The planes' own motion goes by
    the third and the fourth too (`recounted_shares`): what it counts into a passage comes without momentum
    and with the charges its air has, the fourth then more than 1; what it counts out leaves with both.

    `least_j`: The shortest half length of an element the step carries (cm; `set_rate`: ELEMENT_HIGHEST_SQUARED): one laid
    shorter is refused, its energy no longer bounded below -- never stepped.

    `laid_a`: Each element's area and half length as last laid, and each node's parts of its elements' air -- (element, its
    node m), in the elements' order -- that its volume and surface are summed from (`parts[parts_from[n]..parts_from[n
    + 1]]`); the nodes whose air is to be summed again this step, an element at them or their sinus laid again
    (`touched`, each marked in `dirty`); each node's wall's edge (NONE where it has none); and whether the nodes'
    thermal y may stand other than 0 (the thermal branches on when last laid).

    `pockets`: The first element of each pocket beside the larynx (its template's piriform fossae, v24::tube::Fossae).
    `tree`: Whether its trachea is laid as the airways measured (its template's, v24::tube::airway_tree): their losses
    always Zwikker and Kosten's on their own walls, the heat's with the boundary layer's (`thermal_live`); each of
    their nodes' walls its soft tissue's on its wall's edge and, where its elements have cartilage, its cartilage's
    on a second (`cartilage_edge`, NONE where none) -- each element's wall as last laid (`airway_wall`), and each
    node's two tissues' surfaces, and each surface times its mass, damping and stiffness per unit area, summed over
    its elements' parts (`node_tissue`: their means where two generations meet).

    `vol_laid`: Likewise what each node's compliance, each wall's edge, each join's coefficient and reattachment length and
    each sinus's neck and surface were last laid from (the node's volume, the wall's surface, the join's two areas,
    the sinus's volume, neck area and neck length, as bits), and what the joins and the sinuses keep.

    `wall_surface`: The surface each wall's motion was last carried on (cm^2; 0 before its first lay): `carry_wall`.

    `laid_g`: How much more each element's wall gives than 2.4's (v24::tube::Section::gives_more) as last laid; each node's
    surface times that, summed over its elements' parts (`surf_gives`); and how many times 2.4's each wall gives, as it was
    last laid (`wall_gives`): `carry_tension`.

    `laid_m`: How hard each element's muscles press its wall in (v24::tube::Section::pressed_in_dpa) as last laid; each node's
    surface times that (`surf_pressed`); and each lumped edge's own, dPa (`wall_pressed`; none but a wall's), a force on the
    wall's edge beside its air's and its spring's: bounded, and all it gives the wall counted, in the account's `volumes`
    with every wall's work (`press_walls`; research/VOCALWIND_DEEPER_MODELS.md, 7, *What squeezes the air of an
    ejective*). `any_pressed`: whether any wall is so.

    `stands_within`: How far of itself a passage may be from what its layers' rates were last laid from before they are laid
    again (LINED_SHARE where a step is a sample long, passive/sampled.rs; none else): each element's passage, half length and
    wall's factor then (`lined`), and whether they have been laid again since they were last taken (`relined`). `sizes`: What
    those layers are by, laid with every passage there: what its viscous layer stores by and what resists a steady flow, over
    its flow's inertance, and its thermal shares' isothermal excess.

    `walls_stale`: Whether every wall is to be laid again at the next lay, its node's air summed again with it to the same bits, its
    tissue asked anew (`tissue=`, `sinuswalls=`): a node whose air stands is otherwise not touched, and its wall kept. */
/*
    `mp`: nodes

    `mu`: edges

    `branches`: The boundary layer's (viscous_layer, thermal_layer): each element's viscous branches as laid, both its flow
    nodes' (`Branches`, kept while it stands), and each flow node's momenta they carry (at the half step) and their
    flows as last stepped. Each element's thermal share at each of its three nodes (3 e + m; none at the lungs' node
    nor at a radiating end, whose share its element's middle node takes): its isothermal excess c_0 and its
    conductances' unit this step (g_0 = unit a_0, g_i = unit a_i / b_i; c_i = c_0 a_i); what its midpoint step
    answers a pressure with (y, each branch's gh_i, and h from what it holds); the charges its branches carry (c_0
    P0, then each c_i P_i) now and a step before. Each node's y (its shares' sum), its implicit compliance (`own`,
    M_p + dt y / 2), the flux its branches last took and their answer h this step; the branches' loss last step
    (over dt), and the corrected pressures kept from the step's start. */
#[derive(Clone)]
pub struct PassiveModel {
    pub time_step: f64,
    pub rate_hz: f64,
    pub borda_carnot: bool,
    pub folds_displace: bool,
    pub implicit_glottis: bool,
    pub reattachment: bool,
    pub branch_flow: bool,
    pub viscous_layer: bool,
    pub thermal_layer: bool,
    pub own_circumference: bool,
    pub fitted_law: bool,
    pub radiation_law: Option<(f64, f64)>,
    pub wall_tissue: (f64, f64, f64),
    pub sinus_walls_measured: bool,
    pub sinus_mass_factor: f64,
    pub strength: Strength,
    pub surfaces: f64,
    pub cores: usize,
    pub help: Option<u32>,
    trachea: Trachea,
    pub noise: TdsModel,
    pub account: Option<Box<EnergyAccount>>,
    pub trace: Trace,
    elements: Vec<Element>,
    edges: Vec<Edge>,
    joins: Vec<Join>,
    join_store: Vec<usize>,
    first_element: Vec<usize>,
    pockets: Vec<usize>,
    last_element: Vec<usize>,
    trachea_top: usize,
    pharynx_bottom: usize,
    glottis_edge: usize,
    radiation: [usize; 2],
    radiating: [(usize, usize); 2],
    resistance: [f64; 2],
    end_pressure: [f64; 2],
    in_block: Vec<bool>,
    neck: [usize; tube::NUM_SINUS_SECTIONS],
    cavity: [usize; tube::NUM_SINUS_SECTIONS],
    skin_walls: Vec<usize>,
    walls: Walls,
    fe_edges: usize,
    mp: Vec<f64>,
    q: Vec<f64>,
    q_prev: Vec<f64>,
    p: Vec<f64>,
    pt: Vec<f64>,
    acc: Vec<f64>,
    vol: Vec<f64>,
    moved: Vec<f64>,
    stepped_a: Vec<f64>,
    laid_c: Vec<f64>,
    stepped_c: Vec<f64>,
    cut_vol: Vec<f64>,
    cut_q: Vec<f64>,
    cut_stood: Vec<f64>,
    cut_vented: Vec<f64>,
    surf: Vec<f64>,
    surf_turned: Vec<f64>,
    laid_n: Vec<f64>,
    stepped_n: Vec<f64>,
    laid_s: Vec<f64>,
    stepped_s: Vec<f64>,
    laid_g: Vec<f64>,
    surf_gives: Vec<f64>,
    laid_m: Vec<f64>,
    surf_pressed: Vec<f64>,
    again: Vec<f64>,
    cut_again: Vec<f64>,
    surf_again: Vec<f64>,
    vol_stood: Vec<f64>,
    recounted: f64,
    hold: Vec<f64>,
    held_at: Vec<f64>,
    yields: Vec<f64>,
    pressed: Vec<usize>,
    press: Vec<f64>,
    articulators: [tube::Articulator; NUM_SECTIONS],
    press_stale: bool,
    f: Vec<f64>,
    f_prev: Vec<f64>,
    mu: Vec<f64>,
    r: Vec<f64>,
    cpos: Vec<f64>,
    cneg: Vec<f64>,
    jpos: Vec<f64>,
    jneg: Vec<f64>,
    pi: Vec<f64>,
    u: Vec<f64>,
    um: Vec<f64>,
    used: Vec<f64>,
    force: Vec<f64>,
    tmp: Vec<f64>,
    glottis: ([f64; 2], [f64; 2]),
    openings: [f64; 2],
    folds_contact_cm2: f64,
    glottis_volume: f64,
    exchange_before: f64,
    exchange_sunk: Option<[f64; 2]>,
    exchange_edge: Option<GlottisStep>,
    shared: f64,
    shared_moved: f64,
    glottis_taken: [f64; 2],
    glottis_split: [[f64; 4]; 2],
    glottis_beside: [f64; 2],
    pub(crate) stores: Vec<f64>,
    jet_terms: Vec<JetTerm>,
    regions: Vec<(usize, f64)>,
    strike: Vec<[f64; 2]>,
    struck_list: Vec<usize>,
    glottis_strike: Strike,
    jets_decayed: Option<f64>,
    stir_lost: Vec<(usize, bool, f64)>,
    end_c: [f64; 2],
    end_flow: [(f64, bool); 2],
    glottis_jet: f64,
    lungs: f64,
    respiration: Option<Box<Respiration>>,
    started: bool,
    flows: Vec<f64>,
    pub injected: f64,
    pub probe: Option<Probe>,
    implant: Option<Box<implant::Implant>>,
    branches: Vec<Branches>,
    vmom: Vec<[f64; DIFFUSIVE_N]>,
    vflow: Vec<[f64; DIFFUSIVE_N]>,
    tc0: Vec<f64>,
    tunit: Vec<f64>,
    ty: Vec<f64>,
    tgh: Vec<[f64; DIFFUSIVE_N]>,
    tci: Vec<[f64; THERMAL_N]>,
    tsum: Vec<f64>,
    th: Vec<f64>,
    ts: Vec<[f64; THERMAL_N]>,
    ts_prev: Vec<[f64; THERMAL_N]>,
    own: Vec<f64>,
    node_y: Vec<f64>,
    node_h: Vec<f64>,
    node_flux: Vec<f64>,
    thermal_lost: f64,
    pt_start: Vec<f64>,
    laid: Vec<[u64; LAID_KEYS]>,
    fresh: Vec<bool>,
    relaid: Vec<bool>,
    relined: Vec<bool>,
    lined: Vec<[f64; TRIPLE]>,
    sizes: Vec<[f64; TRIPLE]>,
    stands_within: f64,
    held_by: Vec<[f64; HELD_BY]>,
    least_j: f64,
    circ: Vec<f64>,
    laid_a: Vec<f64>,
    laid_j: Vec<f64>,
    parts_from: Vec<usize>,
    parts: Vec<(usize, usize)>,
    touched: Vec<usize>,
    dirty: Vec<bool>,
    wall_edge: Vec<usize>,
    node_y_live: bool,
    tree: bool,
    cartilage_edge: Vec<usize>,
    airway_wall: Vec<Option<AirwayWall>>,
    node_tissue: Vec<[[f64; 4]; 2]>,
    vol_laid: Vec<u64>,
    wall_laid: Vec<u64>,
    wall_surface: Vec<f64>,
    wall_gives: Vec<f64>,
    wall_pressed: Vec<f64>,
    any_pressed: bool,
    join_laid: Vec<[u64; 2]>,
    join_c: Vec<f64>,
    join_length: Vec<f64>,
    join_faces: Vec<[f64; PAIR]>,
    join_back: Vec<f64>,
    sinus_laid: [[u64; 3]; tube::NUM_SINUS_SECTIONS],
    sinus_surf: [f64; tube::NUM_SINUS_SECTIONS],
    walls_stale: bool,
    sampling: Option<Box<Sampling>>,
    slits: Vec<slit::Slit>,
}


/**
    What an edge's viscous branches add to its drive from the momenta `mom` they hold (PassiveModel::viscous_terms):
    sum_i r_i kappa_i v_i, v_i = mom_i / l_i. (Free of the model, each array its own, so that the compiler may take
    the eight together.) */
#[inline(always)]
fn branches_drive(rk: &[f64; DIFFUSIVE_N], mom: &[f64; DIFFUSIVE_N], l: &[f64; DIFFUSIVE_N]) -> f64 {
    let mut drive = 0.0;
    for i in 0..DIFFUSIVE_N {
        drive += rk[i] * mom[i] / l[i];
    }
    drive
}

/**
    An edge's viscous branches stepped from its centred flow `um` (PassiveModel::viscous_step): each branch's momentum
    and flow, and their losses over the step, over dt, where `LOSS` asks for them. */
#[inline(always)]
fn branches_step<const LOSS: bool>(
    um: f64,
    r: &[f64; DIFFUSIVE_N],
    l: &[f64; DIFFUSIVE_N],
    low: &[f64; DIFFUSIVE_N],
    high: &[f64; DIFFUSIVE_N],
    mom: &mut [f64; DIFFUSIVE_N],
    flow: &mut [f64; DIFFUSIVE_N],
) -> f64 {
    let mut loss = 0.0;
    for i in 0..DIFFUSIVE_N {
        let v0 = mom[i] / l[i];
        let v1 = (low[i] * v0 + r[i] * um) / high[i];
        if LOSS {
            let d = um - 0.5 * (v0 + v1);
            loss += r[i] * d * d;
        }
        mom[i] = l[i] * v1;
        flow[i] = v1;
    }
    loss
}


/**
    A thermal share's midpoint step from its isothermal excess c_0 and its conductances' unit: each branch's gh_i, the
    branches' compliances (c_0, then each c_0 a_i), the conductances' sum Gh and the share's y. */
fn thermal_share(c0: f64, unit: f64, dt: f64) -> ([f64; DIFFUSIVE_N], [f64; THERMAL_N], f64, f64) {
    let (mut gh, mut ci) = ([0.0; DIFFUSIVE_N], [c0; THERMAL_N]);
    let mut sum = unit * DIFFUSIVE_A0;
    for i in 0..DIFFUSIVE_N {
        gh[i] = 1.0 / (DIFFUSIVE_B[i] / (unit * DIFFUSIVE_A[i]) + 0.5 * dt / (c0 * DIFFUSIVE_A[i]));
        ci[1 + i] = c0 * DIFFUSIVE_A[i];
        sum += gh[i];
    }
    (gh, ci, sum, 1.0 / (1.0 / sum + 0.5 * dt / c0))
}

/// Whether each of `now` is within `within` of itself of what `was` was; never where `was` is no number.
#[inline(always)]
fn near<const N: usize>(was: [f64; N], now: [f64; N], within: f64) -> bool {
    was.iter().zip(now).all(|(&was, now)| (now - was).abs() <= within * was)
}

/**
    A wall's mass, damping and stiffness per unit of its area (PassiveModel::wall_per_area): a sinus's cavity's as
    measured where they are asked (`measured_cavity`; a rigid tissue's factor `sinus_mass_factor` on its mass), any other
    the ducts' (2.4's times the tissue asked, `tissue`). */
#[inline(always)]
fn tissue_per_area(measured_cavity: bool, sinus_mass_factor: f64, tissue: (f64, f64, f64)) -> (f64, f64, f64) {
    if measured_cavity {
        return (SINUS_WALL_MASS_PER_UNIT_AREA_CGS * sinus_mass_factor, SINUS_WALL_DAMPING_PER_UNIT_AREA_CGS, SINUS_WALL_STIFFNESS_PER_UNIT_AREA_CGS);
    }
    let (mass, damping, stiffness) = tissue;
    (WALL_MASS_PER_UNIT_AREA_CGS * mass, WALL_DAMPING_PER_UNIT_AREA_CGS * damping, WALL_STIFFNESS_PER_UNIT_AREA_CGS * stiffness)
}

/**
    A section's wall against its equal-area circle's, as its air's losses take it, and whether they are the whole of that
    measured wall's -- Zwikker and Kosten's, without the fitted law or the tract's surfaces' factor, its yielding surface
    that wall's too: a measured airway's always, and the nose's where the boundary layer is asked on each section's own
    circumference (acoustics/tract.json `nasalWalls`). */
#[inline(always)]
fn wall_of(k: &TubeCoefficients, section: usize, own_circumference: bool, viscous_layer: bool) -> (f64, bool) {
    let airway = k.airway_wall[section] > 0.0;
    let nose = own_circumference && viscous_layer && (tube::FIRST_NOSE_SECTION..=tube::LAST_NOSE_SECTION).contains(&section);
    (if own_circumference || airway { k.shape[section].max(1.0) } else { 1.0 }, airway || nose)
}

/**
    The duct a section is one of -- its first and its last section, and whether it ends in the open air (the mouth's
    and the nose's do); none for the glottis's two sections and the sinuses. */
fn duct_of(i: usize) -> Option<(usize, usize, bool)> {
    [
        (tube::FIRST_TRACHEA_SECTION, tube::LAST_TRACHEA_SECTION, false),
        (tube::FIRST_PHARYNX_SECTION, tube::LAST_MOUTH_SECTION, true),
        (tube::FIRST_NOSE_SECTION, tube::LAST_NOSE_SECTION, true),
        (tube::FIRST_FOSSA_SECTION, tube::LAST_FOSSA_SECTION, false),
    ]
    .into_iter()
    .find(|&(first, last, _)| (first..=last).contains(&i))
}

/**
    The passages the glottis and the open air face (cm^2): the trachea's last and the pharynx's first, and the mouth's last
    and the nose's. A jet's loss into each, or out of it, is its step's own (`lay_glottis`, `lay_end`). */
pub(super) fn facing(k: &TubeCoefficients) -> [[f64; PAIR]; PAIR] {
    [[tube::LAST_TRACHEA_SECTION, tube::FIRST_PHARYNX_SECTION], [tube::LAST_MOUTH_SECTION, tube::LAST_NOSE_SECTION]].map(|faces| faces.map(|s| k.area[s].max(MIN_AREA_CM2)))
}

impl PassiveModel {
    /**
        The network for a tube laid out as `template` (its static sections' lengths: the trachea's, the nose's, the
        fossa's; the speaker's), at 48 kHz until set_rate. */
    /*
        (each duct's elements laid from its first section's start, each section's end node kept)

        the skin: the pharynx's, mouth's and nose's nodes (2.4's radiation from them)

        each node's wall, a node of its own (its spring) and an edge (its mass and damping)

        (the airways as measured: their cartilage a second wall at each node of an element that has some)

        each node's parts of its elements' air, in the elements' order

        the joins: within each duct, and where the fossa, the nose and the sinuses branch

        (each join within the pharynx and mouth and within the nose its turbulence's store, in their order)

        (its noise its jets' turbulence: this model takes no source)

        (the nodes whose walls move: every node of an element of the pharynx, the mouth or the velic port, but the
        lips' end, which holds no air) */
    pub fn new(template: &Tube, options: Options) -> PassiveModel {
        struct Laying<'a> {
            template: &'a Tube,
            trachea: Trachea,
            elements: Vec<Element>,
            n_nodes: usize,
            first_element: Vec<usize>,
            last_element: Vec<usize>,
            ends: Vec<usize>,
        }
        impl Laying<'_> {
            fn duct(&mut self, range: std::ops::RangeInclusive<usize>, start: usize) -> usize {
                let mut node = start;
                for i in range {
                    let moving = (tube::FIRST_PHARYNX_SECTION..=tube::LAST_MOUTH_SECTION).contains(&i);
                    let trachea = (tube::FIRST_TRACHEA_SECTION..=tube::LAST_TRACHEA_SECTION).contains(&i);
                    let longest = match self.trachea {
                        Trachea::Sections if trachea => f64::INFINITY,
                        Trachea::Finer(cm) if trachea => cm,
                        _ => MAX_ELEMENT_CM,
                    };
                    let parts = if moving { 1 } else { ((self.template.section[i].length_cm / longest) - 1e-9).ceil().max(1.0) as usize };
                    for _ in 0..parts {
                        let nodes = [node, self.n_nodes, self.n_nodes + 1];
                        self.n_nodes += 2;
                        if self.first_element[i] == NONE {
                            self.first_element[i] = self.elements.len();
                        }
                        self.last_element[i] = self.elements.len();
                        self.elements.push(Element { section: i, parts, nodes });
                        node = nodes[2];
                    }
                    self.ends[i] = node;
                }
                node
            }
        }
        if let Trachea::Finer(cm) = options.fork_trachea {
            assert!(cm.is_finite() && cm > 0.0, "the trachea's elements' length must be a positive number of centimetres, not {cm}");
        }
        let mut lay = Laying { template, trachea: options.fork_trachea, elements: Vec::new(), n_nodes: 1, first_element: vec![NONE; NUM_SECTIONS], last_element: vec![NONE; NUM_SECTIONS], ends: vec![NONE; NUM_SECTIONS] };
        let trachea_top = lay.duct(tube::FIRST_TRACHEA_SECTION..=tube::LAST_TRACHEA_SECTION, LUNGS);
        let pharynx_bottom = lay.n_nodes;
        lay.n_nodes += 1;
        let lips = lay.duct(tube::FIRST_PHARYNX_SECTION..=tube::LAST_MOUTH_SECTION, pharynx_bottom);
        let fossa_at = tube::FIRST_PHARYNX_SECTION + tube::FOSSA_COUPLING_SECTION;
        let fossae = template.fossae().ducts();
        for pocket in &fossae {
            lay.duct(pocket.clone(), lay.ends[fossa_at]);
        }
        let nostrils = lay.duct(tube::FIRST_NOSE_SECTION..=tube::LAST_NOSE_SECTION, lay.ends[tube::LAST_PHARYNX_SECTION]);
        let Laying { elements, mut n_nodes, first_element, last_element, ends, .. } = lay;
        let mut cavity = [0; tube::NUM_SINUS_SECTIONS];
        for c in cavity.iter_mut() {
            *c = n_nodes;
            n_nodes += 1;
        }
        let mut skin = vec![false; n_nodes];
        for el in &elements {
            let s = el.section;
            if (tube::FIRST_PHARYNX_SECTION..=tube::LAST_MOUTH_SECTION).contains(&s) || (tube::FIRST_NOSE_SECTION..=tube::LAST_NOSE_SECTION).contains(&s) {
                for &n in &el.nodes {
                    skin[n] = true;
                }
            }
        }
        let fe_edges = 2 * elements.len();
        let mut edges = vec![Edge { kind: Kind::Glottis, from: trachea_top, to: pharynx_bottom }];
        let mut neck = [0; tube::NUM_SINUS_SECTIONS];
        for n in 0..tube::NUM_SINUS_SECTIONS {
            neck[n] = fe_edges + edges.len();
            edges.push(Edge { kind: Kind::Neck(tube::FIRST_SINUS_SECTION + n), from: ends[tube::FIRST_NOSE_SECTION + tube::SINUS_COUPLING_SECTION[n]], to: cavity[n] });
        }
        let mut radiation = [0; 2];
        for (w, end) in [lips, nostrils].into_iter().enumerate() {
            radiation[w] = fe_edges + edges.len();
            edges.push(Edge { kind: Kind::Inductance(w), from: end, to: ATMOSPHERE });
        }
        let radiating = [(last_element[tube::LAST_MOUTH_SECTION], lips), (last_element[tube::LAST_NOSE_SECTION], nostrils)];
        let mut wall_edge = vec![NONE; n_nodes];
        let (acoustic, first_wall) = (n_nodes, edges.len());
        if options.soft_walls {
            for node in 1..acoustic {
                if node == lips || node == nostrils {
                    continue;
                }
                wall_edge[node] = fe_edges + edges.len();
                edges.push(Edge { kind: Kind::Wall, from: node, to: n_nodes });
                n_nodes += 1;
            }
        }
        let tree = template.section[tube::FIRST_TRACHEA_SECTION..=tube::LAST_TRACHEA_SECTION].iter().any(|s| s.airway_wall_cm > 0.0);
        let mut cartilage_edge = vec![NONE; n_nodes];
        if options.soft_walls && tree {
            for el in elements.iter().filter(|el| template.section[el.section].airway_cartilage > 0.0) {
                for &node in &el.nodes {
                    if node != LUNGS && cartilage_edge[node] == NONE {
                        cartilage_edge[node] = fe_edges + edges.len();
                        edges.push(Edge { kind: Kind::Wall, from: node, to: n_nodes });
                        n_nodes += 1;
                    }
                }
            }
        }
        skin.resize(n_nodes, false);
        wall_edge.resize(n_nodes, NONE);
        cartilage_edge.resize(n_nodes, NONE);
        let skin_walls = (0..n_nodes).filter(|&n| wall_edge[n] != NONE && skin[n]).map(|n| wall_edge[n]).collect();
        let walls = Walls { first: first_wall, acoustic, from: edges[first_wall..].iter().map(|e| e.from).collect() };
        let mut parts_from = vec![0; n_nodes + 1];
        for el in &elements {
            for &n in &el.nodes {
                parts_from[n + 1] += 1;
            }
        }
        for n in 0..n_nodes {
            parts_from[n + 1] += parts_from[n];
        }
        let mut parts = vec![(0, 0); parts_from[n_nodes]];
        let mut next = parts_from.clone();
        for (e, el) in elements.iter().enumerate() {
            for (m, &n) in el.nodes.iter().enumerate() {
                parts[next[n]] = (e, m);
                next[n] += 1;
            }
        }
        let side = |i: usize, at_end: bool| -> Side { Side { section: i, edge: 2 * if at_end { last_element[i] } else { first_element[i] }, count: 2 } };
        let mut joins = Vec::new();
        for (a, b) in [
            (tube::FIRST_TRACHEA_SECTION, tube::LAST_TRACHEA_SECTION),
            (tube::FIRST_PHARYNX_SECTION, tube::LAST_MOUTH_SECTION),
            (tube::FIRST_NOSE_SECTION, tube::LAST_NOSE_SECTION),
        ]
        .into_iter()
        .chain(fossae.iter().map(|pocket| (*pocket.start(), *pocket.end())))
        {
            for i in a..b {
                joins.push(Join { up: side(i, true), down: side(i + 1, false), recovery: TRACT_RECOVERY_COEFF, lagged: 0.0, branch: false });
            }
        }
        for pocket in &fossae {
            joins.push(Join { up: side(fossa_at, true), down: side(*pocket.start(), false), recovery: 1.0, lagged: 0.0, branch: true });
        }
        joins.push(Join { up: side(tube::LAST_PHARYNX_SECTION, true), down: side(tube::FIRST_NOSE_SECTION, false), recovery: 1.0, lagged: 0.0, branch: true });
        for n in 0..tube::NUM_SINUS_SECTIONS {
            let k = tube::FIRST_NOSE_SECTION + tube::SINUS_COUPLING_SECTION[n];
            joins.push(Join { up: side(k, true), down: Side { section: tube::FIRST_SINUS_SECTION + n, edge: neck[n], count: 1 }, recovery: 1.0, lagged: 0.0, branch: true });
        }
        let n_edges = fe_edges + edges.len();
        let mut in_block = vec![false; n_edges];
        for (w, &(e, _)) in radiating.iter().enumerate() {
            in_block[2 * e] = true;
            in_block[2 * e + 1] = true;
            in_block[radiation[w]] = true;
        }
        let join_store: Vec<usize> = joins.iter().map(|jn| if jn.branch { NONE } else { stirred_after(jn.up.section).unwrap_or(NONE) }).collect();
        assert!((0..STIRRED_JOINS).all(|s| join_store.iter().filter(|&&j| j == s).count() == 1), "each stirred join's store one join's");
        let mut noise = TdsModel::new();
        noise.options = Options { noise_rise_s: super::jet::JET_RISE_S, ..options };
        noise.set_hisses(Some(super::jet::HissLaw::default()));
        noise.noise_as_jets();
        let (n_elements, n_joins) = (elements.len(), joins.len());
        let mut pressed: Vec<usize> = elements.iter().filter(|el| wall_moves(el.section)).flat_map(|el| el.nodes).filter(|&n| n != LUNGS && n != lips && n != nostrils).collect();
        pressed.sort_unstable();
        pressed.dedup();
        let mut m = PassiveModel {
            time_step: 1.0 / AUDIO_SAMPLING_RATE_HZ as f64,
            rate_hz: AUDIO_SAMPLING_RATE_HZ as f64,
            folds_displace: false,
            implicit_glottis: true,
            borda_carnot: false,
            reattachment: true,
            branch_flow: false,
            viscous_layer: true,
            thermal_layer: false,
            own_circumference: true,
            fitted_law: true,
            radiation_law: None,
            wall_tissue: (1.0, 1.0, 1.0),
            sinus_walls_measured: true,
            sinus_mass_factor: 1.0,
            strength: wall_strength("men"),
            surfaces: 1.0,
            cores: 1,
            help: Some(parallel::HELP),
            trachea: options.fork_trachea,
            noise,
            account: None,
            trace: Trace::default(),
            elements,
            edges,
            joins,
            join_store,
            first_element,
            pockets: fossae.iter().map(|pocket| *pocket.start()).collect(),
            last_element,
            trachea_top,
            pharynx_bottom,
            glottis_edge: fe_edges,
            radiation,
            radiating,
            resistance: [0.0; 2],
            end_pressure: [0.0; 2],
            in_block,
            neck,
            cavity,
            skin_walls,
            walls,
            fe_edges,
            mp: vec![1.0; n_nodes],
            q: vec![0.0; n_nodes],
            q_prev: vec![0.0; n_nodes],
            p: vec![0.0; n_nodes],
            pt: vec![0.0; n_nodes],
            acc: vec![0.0; n_nodes],
            vol: vec![0.0; n_nodes],
            moved: vec![0.0; n_nodes],
            stepped_a: vec![0.0; n_elements],
            laid_c: vec![0.0; n_elements],
            stepped_c: vec![0.0; n_elements],
            cut_vol: vec![0.0; n_nodes],
            cut_q: vec![0.0; n_nodes],
            cut_stood: vec![0.0; n_nodes],
            cut_vented: vec![0.0; n_nodes],
            surf: vec![0.0; n_nodes],
            surf_turned: vec![0.0; n_nodes],
            laid_n: vec![0.0; n_elements],
            stepped_n: vec![0.0; n_elements],
            laid_s: vec![0.0; n_elements],
            laid_g: vec![0.0; n_elements],
            surf_gives: vec![0.0; n_nodes],
            laid_m: vec![0.0; n_elements],
            surf_pressed: vec![0.0; n_nodes],
            stepped_s: vec![0.0; n_elements],
            again: vec![0.0; n_nodes],
            cut_again: vec![0.0; n_nodes],
            surf_again: vec![0.0; n_nodes],
            vol_stood: vec![0.0; n_nodes],
            recounted: 0.0,
            hold: vec![0.0; n_nodes],
            held_at: vec![0.0; n_nodes],
            yields: Vec::new(),
            pressed,
            press: vec![f64::INFINITY; n_nodes],
            articulators: [tube::Articulator::Other; NUM_SECTIONS],
            press_stale: true,
            f: vec![0.0; n_nodes],
            f_prev: vec![0.0; n_nodes],
            mu: vec![1.0; n_edges],
            r: vec![0.0; n_edges],
            cpos: vec![0.0; n_edges],
            cneg: vec![0.0; n_edges],
            jpos: vec![0.0; fe_edges / 2],
            jneg: vec![0.0; fe_edges / 2],
            pi: vec![0.0; n_edges],
            u: vec![0.0; n_edges],
            um: vec![0.0; n_edges],
            used: vec![0.0; n_edges],
            force: vec![0.0; n_edges],
            tmp: vec![0.0; n_edges],
            glottis: ([0.0; 2], [MIN_AREA_CM2; 2]),
            openings: [MIN_AREA_CM2; 2],
            folds_contact_cm2: 0.0,
            glottis_volume: 0.0,
            exchange_before: 0.0,
            exchange_sunk: None,
            exchange_edge: None,
            shared: 0.0,
            shared_moved: 0.0,
            glottis_taken: [0.0; 2],
            glottis_split: [[0.0; 4]; 2],
            glottis_beside: [1.0; 2],
            stores: vec![0.0; STORES],
            jet_terms: Vec::with_capacity(JET_KINDS),
            regions: Vec::with_capacity(STORES),
            strike: vec![[0.0; 2]; fe_edges / 2],
            struck_list: Vec::with_capacity(2 * JET_KINDS),
            glottis_strike: Strike::default(),
            jets_decayed: None,
            stir_lost: vec![(NONE, true, 0.0); STIRRED_JOINS],
            end_c: [0.0; 2],
            end_flow: [(0.0, true); 2],
            glottis_jet: 0.0,
            lungs: 0.0,
            respiration: None,
            started: false,
            flows: vec![0.0; TAKEN_FLOWS],
            injected: 0.0,
            probe: None,
            implant: None,
            branches: vec![Branches::UNLAID; n_elements],
            vmom: vec![[0.0; DIFFUSIVE_N]; fe_edges],
            vflow: vec![[0.0; DIFFUSIVE_N]; fe_edges],
            tc0: vec![0.0; 3 * n_elements],
            tunit: vec![0.0; 3 * n_elements],
            ty: vec![0.0; 3 * n_elements],
            tgh: vec![[0.0; DIFFUSIVE_N]; 3 * n_elements],
            tci: vec![[1.0; THERMAL_N]; 3 * n_elements],
            tsum: vec![1.0; 3 * n_elements],
            th: vec![0.0; 3 * n_elements],
            ts: vec![[0.0; THERMAL_N]; 3 * n_elements],
            ts_prev: vec![[0.0; THERMAL_N]; 3 * n_elements],
            own: vec![1.0; n_nodes],
            node_y: vec![0.0; n_nodes],
            node_h: vec![0.0; n_nodes],
            node_flux: vec![0.0; n_nodes],
            thermal_lost: 0.0,
            pt_start: vec![0.0; n_nodes],
            laid: vec![[u64::MAX; LAID_KEYS]; n_elements],
            fresh: vec![true; n_elements],
            relaid: vec![true; n_elements],
            relined: vec![true; n_elements],
            lined: vec![[f64::NAN; TRIPLE]; n_elements],
            sizes: vec![[0.0; TRIPLE]; n_elements],
            stands_within: 0.0,
            held_by: vec![[1.0; HELD_BY]; n_elements],
            least_j: 0.0,
            circ: vec![0.0; n_elements],
            laid_a: vec![0.0; n_elements],
            laid_j: vec![0.0; n_elements],
            parts_from,
            parts,
            touched: Vec::with_capacity(n_nodes),
            dirty: vec![false; n_nodes],
            wall_edge,
            node_y_live: false,
            tree,
            cartilage_edge,
            airway_wall: vec![None; n_elements],
            node_tissue: vec![[[0.0; 4]; 2]; n_nodes],
            vol_laid: vec![u64::MAX; n_nodes],
            wall_laid: vec![u64::MAX; n_edges - fe_edges],
            wall_surface: vec![0.0; n_edges - fe_edges],
            wall_gives: vec![1.0; n_edges - fe_edges],
            wall_pressed: vec![0.0; n_edges - fe_edges],
            any_pressed: false,
            walls_stale: false,
            join_laid: vec![[u64::MAX; 2]; n_joins],
            join_c: vec![0.0; n_joins],
            join_length: vec![0.0; n_joins],
            join_faces: vec![[MIN_AREA_CM2; PAIR]; n_joins],
            join_back: vec![0.0; n_joins],
            sinus_laid: [[u64::MAX; 3]; tube::NUM_SINUS_SECTIONS],
            sinus_surf: [0.0; tube::NUM_SINUS_SECTIONS],
            sampling: None,
            slits: Vec::new(),
        };
        m.set_rate(AUDIO_SAMPLING_RATE_HZ as f64);
        m
    }

    /**
        VocalFork for a speaker's tract (as its anatomy has it) and glottis: the network laid out on the tube of the
        tract's neutral shape (its static ducts' lengths, the speaker's; its trachea as `options` asks,
        layout_switches), and the steps a 48-kHz sample its physics asks over every shape of the speaker, the glottis at
        its widest (steps_needed). */
    /*
        (and the neutral shape with each parameter at either end of its range: the shortest its sections go by
        any one of them, so that a manner's larynx or lips, moved past its vowels' own, is carried too) */
    pub fn for_speaker(tract: &VocalTract, glottis: &Glottis2025, options: Options) -> (PassiveModel, usize) {
        Self::for_postures(tract, glottis, options, true)
    }

    /**
        Only the leapfrog needs the largest step count over all postures. Both solvers start with the same
        final call on the neutral tube. That call also sets the model's initial rate, coefficients and glottis. */
    pub(super) fn for_postures(tract: &VocalTract, glottis: &Glottis2025, options: Options, all: bool) -> (PassiveModel, usize) {
        let mut t = tract.clone();
        let tube_of = |t: &mut VocalTract, params: &[f64]| -> Tube {
            t.calculate(params);
            let mut tube = Tube::new();
            tube.set_from_tract(&t.tube());
            tube
        };
        let neutral: Vec<f64> = t.param.iter().map(|p| p.neutral).collect();
        let template = tube_of(&mut t, &neutral);
        let mut model = PassiveModel::new(&template, options);
        let mut g = glottis.clone();
        g.calc_geometry();
        let (lengths, _) = g.tube_data();
        let mut most = 1;
        let mut include = |tube: &Tube| {
            let mut tds = TdsModel::new();
            tds.options = options;
            tds.set_tube(tube, false);
            let mut k = TubeCoefficients::default();
            tds.tube_coefficients(&mut k);
            most = most.max(model.steps_needed(&k, &lengths));
        };
        if all {
            for (_, shape) in &tract.shapes {
                include(&tube_of(&mut t, shape));
            }
            let mut limits = neutral.clone();
            for (i, p) in tract.param.iter().enumerate() {
                for end in [p.min, p.max] {
                    limits[i] = end;
                    include(&tube_of(&mut t, &limits));
                }
                limits[i] = neutral[i];
            }
            include(&tube_of(&mut t, &neutral));
        } else {
            include(&template);
        }
        (model, most)
    }


    /**
        Which acoustics a renderer's key=value arguments ask (16 November 2026, distinguish the earlier VocalFork
        engine from VocalWind; the names' design approved that day): acoustics=vocalwind, the passive core with its fitted wall-loss
        law -- VocalWind 4.0's first step, what every score has been sung on -- or acoustics=vocalfork, the same core
        with VocalTractLab 2.4's own loss laws, VocalFork 3.0 as it was first built (as `acoustics=vocalwind losses=2.4`);
        a losses= given overrides either. -> the switches the core is to take (take_switches, layout_switches), losses=2.4
        first where VocalFork is asked and no losses= is; None where neither is asked (2.4's own network). */
    pub fn acoustics(args: &[String]) -> Option<Vec<String>> {
        match args.iter().rev().find_map(|a| a.strip_prefix("acoustics="))? {
            "vocalwind" => Some(args.to_vec()),
            "vocalfork" => {
                let own = args.iter().any(|a| a.starts_with("losses="));
                Some((!own).then(|| "losses=2.4".to_string()).into_iter().chain(args.iter().cloned()).collect())
            }
            _ => None,
        }
    }

    /**
        The name of what `acoustics` gives: "VocalWind 4.0, step 1 of 4" for the fitted law, else "VocalFork 3.0" and
        its loss law. */
    pub fn named(&self) -> String {
        if self.fitted_law {
            "VocalWind 4.0, step 1 of 4 (the passive core, its fitted wall-loss law)".into()
        } else {
            format!("VocalFork 3.0 (the passive core, {})", if self.viscous_layer || self.thermal_layer { "Zwikker and Kosten's losses" } else { "VocalTractLab 2.4's loss laws" })
        }
    }

    /**
        The switches that lay the network out, from a renderer's key=value arguments, into the options it is built with
        (before PassiveModel::new or for_speaker): trachea=sections|fine|<cm> (Trachea: one element to each of its
        sections, the default; as finely as the other static ducts, MAX_ELEMENT_CM; or in elements no longer than so
        many centimetres). */
    pub fn layout_switches(options: &mut Options, args: &[String]) {
        for a in args {
            if let Some(("trachea", v)) = a.split_once('=') {
                options.fork_trachea = trachea_switch(v);
            }
        }
    }

    /// How its trachea is laid (Trachea): fixed as the network was built.
    pub fn trachea(&self) -> Trachea {
        self.trachea
    }

    /**
        Its physics' switches from a renderer's key=value arguments, where given: folds=0|1 (the air a glottis laid
        by a formula displaces), reattachment=0|1, borda=0|1 (Borda and Carnot's recovery, else 2.4's fixed fraction),
        branchflow=0|1 (the viscous branches stepped on their flows, without a division: `branch_flow`),
        noise=0|1 (the jets' noise), breath=jet|2.4 (the glottis's breath noise by its jet's own laws,
        or by 2.4's rule, the default), hisses=measured|ON_TEETH:ON_WALLS:STROUHAL (the mouth's and the nose's jets' noise
        by their law's sizes, or by sizes of its own: jet::HissLaw), account=0|1 (the energy's account kept), trace=FILE (each step's glottis written
        there, for diagnosis: `Trace`),
        losses=zk|viscous|thermal|fitted|2.4 (the ducts' boundary layer as Zwikker and Kosten's law gives it, either half
        of it, 2.4's laws with their frequency left in -- the default -- or 2.4's laws), circumference=1|0 (Zwikker and
        Kosten's law on each section's own circumference, as it stands, or on its equal-area circle's),
        radiation=piston|unflanged|2.4 (`radiation_category`), tissue=men|women|rigid|2.4|R (the walls' tissue by its
        name, or R its own resonance over 2.4's: `tissue_factors`), sinuswalls=measured|2.4 (the sinuses' walls as
        measured, the default, or the ducts': `sinus_walls_measured`), surfaces=S (the ducts' viscous loss law times S),
        still=0|1 (a section's measures equal in two frames taken as they are between them, else 2.4's weighing, the
        default: tds::Options::still_sections), flesh=measured|laid|HZ (how its walls come to what is asked of them: tds::Options::
        flesh_per_s), shapes=N (one of its frames in so many has its shape laid: tds::Options::shapes_every),
        laid=N (the most samples a tube stands for where a step is one: tds::Options::laid_most),
        chance=N (whose noise its jets draw: tds::Options::noise_seed), cores=N (its
        step over so many cores, `cores`), help=1|eager|0|N (when the main thread steps a late part itself, `help`),
        step=sample|leapfrog (its network stepped once a sample, solved for that step -- the reduction, sampled.rs --, or
        as many times a sample as its shortest element asks, the reference and the default). A
        trachea= lays the network out (layout_switches, before it is built): here it must be the one it was laid with. */
    /*
        (the air a wall displaces is always taken: the air's mass is what a node holds)

        (aspiration=GAIN:CUTOFF_HZ[:RISE_MS]: the glottis's breath noise asked otherwise, a trial's --
        tds.rs Options::aspiration_gain.)

        (breath=jet[:sizes]: the glottis's breath noise by its jet's own laws -- src/v24/jet.rs JetLaw::
        from_switch -- or breath=2.4, 2.4's rule again.)

        (the air's flow held as an area changes, 2.4's way, makes energy from nothing: not to be asked)

        (trace=FILE: each step's glottis written there -- `Trace`.)

        (probe=LOW_HZ:HIGH_HZ:SPACING_HZ:RMS: a known flow put in at the pharynx's first node -- `Probe`.)

        (the airways as measured lose through their boundary layer's branches whatever the tract's laws)

        (an element's key takes the factor but for its last five bits, the switches': every element laid
        anew, so that one moved by less is not kept as it was) */
    pub fn take_switches(&mut self, args: &[String]) {
        for a in args {
            let (k, v) = match a.split_once('=') {
                Some(kv) => kv,
                None => continue,
            };
            let on = v == "1";
            match k {
                "trachea" => assert!(
                    trachea_switch(v) == self.trachea,
                    "trachea={v} lays the network out: give it to PassiveModel::layout_switches before the model is built (laid as {:?})",
                    self.trachea
                ),
                "walls" => assert!(on, "walls=0: the air a wall displaces is the air's own mass and is not to be left out (research/VOCAL_TRACT_PASSIVE_CORE.md, \"One mechanism\")"),
                "folds" => self.folds_displace = on,
                "glottisedge" => {
                    assert!(v == "implicit" || v == "explicit", "glottisedge={v}: implicit or explicit");
                    self.implicit_glottis = v == "implicit";
                }
                "reattachment" => self.reattachment = on,
                "borda" => self.borda_carnot = on,
                "noise" => self.noise.options.generate_noise_sources = on,
                "still" => self.noise.options.still_sections = on,
                "flesh" => self.noise.options.flesh_per_s = if v == "laid" { 0.0 } else if v == "measured" { super::tissue::muscled_per_s() } else { std::f64::consts::TAU * v.parse::<f64>().unwrap_or_else(|_| panic!("flesh={v}: measured, laid or the pitch its walls ring at, Hz")) },
                "shapes" => self.noise.options.shapes_every = Some(v.parse().ok().filter(|n| *n > 0).unwrap_or_else(|| panic!("shapes={v}: a whole number, one frame in so many"))),
                "laid" => self.noise.options.laid_most = Some(v.parse().ok().filter(|n| *n > 0).unwrap_or_else(|| panic!("laid={v}: a whole number, the most samples a tube stands for"))),
                "chance" => self.noise.options.noise_seed = v.parse().unwrap_or_else(|_| panic!("chance={v}: a whole number, whose noise it is")),
                "aspiration" => {
                    let x: Vec<f64> = v.split(':').map(|x| x.parse().unwrap_or_else(|_| panic!("aspiration={v}: GAIN:CUTOFF_HZ[:RISE_MS]"))).collect();
                    let rise_ms = x.get(2).copied().unwrap_or(crate::v24::tds::NOISE_RISE_S * 1e3);
                    assert!(x.len() >= 2 && x.iter().all(|y| *y > 0.0 && y.is_finite()), "aspiration={v}: GAIN:CUTOFF_HZ[:RISE_MS], each over 0");
                    self.noise.set_aspiration(x[0], x[1], rise_ms * 1e-3);
                }
                "hisses" => self.noise.set_hisses(Some(super::jet::HissLaw::from_switch(v).unwrap_or_else(|e| panic!("{e}")))),
                "breath" => self.noise.set_breath(if v == "2.4" { None } else { Some(crate::v24::jet::JetLaw::from_switch(v).unwrap_or_else(|e| panic!("{e}"))) }),
                "tract" | "velocity" => assert!(k == "tract" && !on || k == "velocity" && on, "{k}={v}: the air's velocity is held as an area changes, the tract's and the glottis's alike (research/VOCAL_TRACT_PASSIVE_CORE.md, \"One mechanism\"); 2.4's flow held is not to be had"),
                "branchflow" => self.branch_flow = on,
                "account" => self.account = if on { Some(Box::default()) } else { None },
                "trace" => self.trace = Trace::file(v),
                "probe" => self.probe = Some(Probe::from_switch(v)),
                "losses" => {
                    self.viscous_layer = v == "zk" || v == "viscous" || v == "fitted";
                    self.thermal_layer = v == "zk" || v == "thermal";
                    self.fitted_law = v == "fitted";
                    assert!(self.viscous_layer || !self.tree, "losses={v}: the airways as measured take the boundary layer's viscous branches (losses=zk, viscous or fitted; airways=duct for 2.4's duct)");
                }
                "circumference" => self.own_circumference = on,
                "radiation" => self.radiation_law = radiation_category(v),
                "surfaces" => {
                    self.surfaces = v.parse().ok().filter(|s: &f64| *s > 0.0 && s.is_finite()).unwrap_or_else(|| panic!("surfaces={v}: a factor on the ducts' viscous loss, over 0"));
                    self.laid.iter_mut().for_each(|key| *key = [u64::MAX; LAID_KEYS]);
                }
                "step" => {
                    assert!(v == "sample" || v == "leapfrog", "step={v}: sample or leapfrog");
                    self.set_sampled(v == "sample");
                }
                "tissue" => {
                    self.wall_tissue = tissue_factors(v);
                    self.sinus_mass_factor = sinus_mass_factor(v);
                    self.strength = wall_strength(v);
                    self.press_stale = true;
                    self.walls_anew();
                }
                "sinuswalls" => {
                    assert!(v == "measured" || v == "2.4", "sinuswalls={v}: measured or 2.4");
                    self.sinus_walls_measured = v == "measured";
                    self.walls_anew();
                }
                "cores" => self.cores = v.parse().ok().filter(|&n: &usize| n >= 1).unwrap_or_else(|| panic!("cores={v}: a number of cores, 1 or more")),
                "help" => {
                    self.help = match v {
                        "1" => Some(parallel::HELP),
                        "eager" => Some(0),
                        "0" => None,
                        _ => Some(v.parse().ok().filter(|&n: &u32| n > 1).unwrap_or_else(|| panic!("help={v}: 1, eager, 0 or a number of spins"))),
                    }
                }
                _ => {}
            }
        }
    }

    /// Stepped at `rate_hz` from here on (its motion at rest).
    pub fn set_rate(&mut self, rate_hz: f64) {
        self.rate_hz = rate_hz;
        self.time_step = 1.0 / rate_hz;
        self.least_j = SOUND_VELOCITY_CGS * self.time_step * (ELEMENT_HIGHEST_SQUARED / LIMIT_SQUARED).sqrt();
        self.noise.set_rate(rate_hz);
        self.set_sampled(self.is_sampled());
    }

    /// Every content, flow, lag and source at rest; the noise's generator seeded again, as 2.4's.
    // (every wall back at its scored place: its node's volume and its compliance the scored ones)
    pub fn reset_motion(&mut self) {
        self.rest_slits();
        self.rest_respiration();
        self.reset_implant();
        for v in [&mut self.q, &mut self.q_prev, &mut self.p, &mut self.pt, &mut self.f, &mut self.f_prev] {
            v.iter_mut().for_each(|x| *x = 0.0);
        }

        for v in [&mut self.pi, &mut self.u, &mut self.um, &mut self.used] {
            v.iter_mut().for_each(|x| *x = 0.0);
        }
        self.joins.iter_mut().for_each(|j| j.lagged = 0.0);
        self.flows.iter_mut().for_each(|x| *x = 0.0);
        for v in [&mut self.vmom, &mut self.vflow] {
            v.iter_mut().for_each(|x| *x = [0.0; DIFFUSIVE_N]);
        }
        for v in [&mut self.ts, &mut self.ts_prev] {
            v.iter_mut().for_each(|x| *x = [0.0; THERMAL_N]);
        }
        self.node_flux.iter_mut().for_each(|x| *x = 0.0);
        self.thermal_lost = 0.0;
        self.shared_moved = 0.0;
        self.recounted = 0.0;
        let stiffness = AMBIENT_DENSITY_CGS * SOUND_VELOCITY_CGS * SOUND_VELOCITY_CGS;
        for i in 0..self.pressed.len() {
            let n = self.pressed[i];
            if self.held_at[n] != 0.0 {
                self.mp[n] = self.vol[n] / stiffness;
                self.own[n] = self.mp[n] + HALF * self.time_step * self.node_y[n];
            }
            self.hold[n] = 0.0;
            self.held_at[n] = 0.0;
        }
        self.yields.fill(0.0);
        self.glottis_taken = [0.0; 2];
        self.exchange_sunk = None;
        self.exchange_edge = None;
        self.stores.iter_mut().for_each(|x| *x = 0.0);
        self.jet_terms.clear();
        self.regions.clear();
        self.jets_strike(&[], |_| true);
        self.jets_decayed = None;
        self.stir_lost.iter_mut().for_each(|x| x.2 = 0.0);
        self.end_flow = [(0.0, true); 2];
        self.glottis_jet = 0.0;
        self.noise.reset_motion();
        self.started = false;
        if let Some(mut step) = self.sampling.take() {
            step.rest(self);
            self.sampling = Some(step);
            self.laid.fill([u64::MAX; LAID_KEYS]);
            self.vol_laid.fill(u64::MAX);
        }
        if let Some(a) = self.account.as_mut() {
            **a = EnergyAccount::default();
        }
    }

    /**
        The glottis's two sections as the glottis lays them each step (their lengths and areas, cm, cm^2), its openings
        their areas. */
    pub fn set_glottis_sections(&mut self, lengths_cm: &[f64; 2], areas_cm2: &[f64; 2]) {
        self.glottis = (*lengths_cm, [areas_cm2[0].max(MIN_AREA_CM2), areas_cm2[1].max(MIN_AREA_CM2)]);
        self.openings = self.glottis.1;
        self.noise.set_glottis_sections(lengths_cm, areas_cm2);
    }

    /**
        The openings the air enters and leaves the glottis by, at its lower margin and its upper, and its least opening
        anywhere (cm^2), after its sections (`set_glottis_sections`), where they are not its sections' areas: the folds'
        plate's (src/v24/plate.rs), whose sections' areas are their regions' harmonic means and whose narrowest height
        may lie within it. The noise's glottis is laid on them, so that its jet issues from the glottis's own least
        opening and widens as its exit is wider than that (TdsModel::set_glottis_least). */
    pub fn set_glottis_openings(&mut self, openings_cm2: &[f64; 2], least_cm2: f64) {
        self.openings = [openings_cm2[0].max(MIN_AREA_CM2), openings_cm2[1].max(MIN_AREA_CM2)];
        self.noise.set_glottis_sections(&self.glottis.0, openings_cm2);
        self.noise.set_glottis_least(least_cm2);
    }

    /// The folds' length as the glottis has it this step (cm), for its jet's noise (TdsModel::set_folds_length).
    pub fn set_folds_length(&mut self, cm: f64) {
        self.noise.set_folds_length(cm);
    }

    /// The folds' contact area as the glottis has it this step (cm^2; Derived::contact_cm2), written in the trace.
    pub fn set_folds_contact(&mut self, cm2: f64) {
        self.folds_contact_cm2 = cm2;
    }

    /**
        For diagnosis: every edge's flow as last stepped, what it is, and its resistance against its inertance over the
        step (R dt / 2M: above 1, the centred step reverses it each step). */
    pub fn edges_now(&self) -> Vec<(String, f64, f64)> {
        (0..self.u.len())
            .map(|e| {
                let what = if e < self.fe_edges {
                    format!("section {} flow node {}", self.elements[e / 2].section, e % 2)
                } else {
                    let edge = self.edges[e - self.fe_edges];
                    match edge.kind {
                        Kind::Wall => format!("wall of node {}", edge.from),
                        k => format!("{k:?}"),
                    }
                };
                let c = self.cpos[e].max(self.cneg[e]);
                (what, (self.r[e] + c * self.u[e].abs()) * self.time_step / (2.0 * self.mu[e]), self.u[e])
            })
            .collect()
    }

    /// The glottis's flow (cm^3/s) as last stepped.
    pub fn glottal_flow(&self) -> f64 {
        self.u[self.glottis_edge]
    }

    /**
        The lungs' pressure (dPa), held at the trachea's first node; 2.4's source at its first section, the only place
        it puts one. The lungs press with what they are asked, and no more than a person's breath is measured to make
        (acoustics/tract.json `lungs`; research/VOCALWIND_DEEPER_MODELS.md, 7, "Nothing presses without limit"; 5
        December 2026, bound the pressure the lungs can exert): past it, at it. A pressure that is no
        number is none asked, and theirs stands. */
    pub fn set_pressure_source(&mut self, pressure_dpa: f64, section: i32) {
        assert!(section == tube::FIRST_TRACHEA_SECTION as i32 || pressure_dpa == 0.0, "the lungs' pressure is held at the trachea's start");
        if pressure_dpa.is_finite() {
            let most = LUNGS_GREATEST_KPA * crate::constants::DPA_PER_KPA;
            self.lungs = pressure_dpa.clamp(-LUNGS_PULL_OF_PRESS * most, most);
        }
    }

    /// A section's pressure (dPa): its elements' mean (the glottis's two sections, the nodes below and above them).
    pub fn section_pressure(&self, i: usize) -> f64 {
        if i == tube::LOWER_GLOTTIS_SECTION {
            return self.q[self.trachea_top] / self.mp[self.trachea_top];
        }
        if i == tube::UPPER_GLOTTIS_SECTION {
            return self.q[self.pharynx_bottom] / self.mp[self.pharynx_bottom];
        }
        if i >= tube::FIRST_SINUS_SECTION {
            let c = self.cavity[i - tube::FIRST_SINUS_SECTION];
            return self.q[c] / self.mp[c];
        }
        let (a, b) = (self.first_element[i], self.last_element[i]);
        let mut sum = 0.0;
        for e in a..=b {
            let n = self.elements[e].nodes;
            let pressure = |k: usize| {
                if k == LUNGS {
                    self.respiration().map_or(self.lungs, |r| r.pressure_dpa)
                } else if let Some(w) = self.radiating.iter().position(|&(_, end)| end == k) {
                    self.end_pressure[w]
                } else {
                    self.q[k] / self.mp[k]
                }
            };
            sum += (pressure(n[0]) + 4.0 * pressure(n[1]) + pressure(n[2])) / 6.0;
        }
        sum / (b - a + 1) as f64
    }

    /**
        Whether thermal branches are laid: the thermal layer asked (losses=zk or thermal), or the airways as measured,
        whose heat is always laid (`tree`). Either steps on one core. */
    pub fn thermal_live(&self) -> bool {
        self.thermal_layer || self.tree
    }

    /**
        A measured airway's wall of one tissue at a node (its edge `e`, its spring its own node), from that tissue's
        surface there and that surface times its mass, damping and stiffness per unit area: its mean mass and damping
        over the surface, the edge's; the surface over its mean stiffness, the spring's compliance. */
    fn lay_airway_wall(&mut self, e: usize, [surface, mass, damping, stiffness]: [f64; 4]) {
        let to = self.edges[e - self.fe_edges].to;
        self.mu[e] = mass / (surface * surface);
        self.r[e] = damping / (surface * surface);
        self.mp[to] = surface * surface / stiffness;
        self.own[to] = self.mp[to] + 0.5 * self.time_step * self.node_y[to];
    }

    /**
        A node's wall per unit of its area -- its mass, damping and stiffness: a sinus's cavity's as measured where they
        are asked (`sinus_walls_measured`; a rigid tissue's factor on its mass), every other node's the ducts' (2.4's
        times the tissue asked, `wall_tissue`). */
    fn wall_per_area(&self, n: usize) -> (f64, f64, f64) {
        tissue_per_area(self.sinus_walls_measured && self.cavity.contains(&n), self.sinus_mass_factor, self.wall_tissue)
    }

    /// Every wall laid again at the next lay, its tissue asked anew (`walls_stale`).
    fn walls_anew(&mut self) {
        self.wall_laid.iter_mut().for_each(|b| *b = u64::MAX);
        self.walls_stale = true;
    }

    /**
        Where every wall is to be laid again (`walls_stale`), these nodes' air summed again with theirs: each node of
        theirs that has a wall, not touched already. Before a radiating end's node is paired with its middle node's. */
    fn touch_walls(&mut self, nodes: impl Iterator<Item = usize>) {
        if !self.walls_stale {
            return;
        }
        self.walls_stale = false;
        for n in nodes {
            if self.wall_edge[n] != NONE && !self.dirty[n] {
                self.dirty[n] = true;
                self.touched.push(n);
            }
        }
    }

    /**
        The greatest pressure a moving section's wall presses on the air with (dPa; `strength`), by the articulator
        the tract's geometry names for it: the velic port's the velum's; the tongue's from its back measure -- in the
        pharynx and at the mouth's first section -- to its front measure at the mouth's last, by the section's place.
        None for a section whose walls stand. */
    fn section_press(&self, k: &TubeCoefficients, section: usize) -> Option<f64> {
        if !wall_moves(section) {
            return None;
        }
        let s = self.strength;
        if section >= tube::FIRST_NOSE_SECTION {
            return Some(if tube::NASAL_APERTURES.contains(&section) { s.other } else { s.velum });
        }
        Some(match k.articulator[section] {
            tube::Articulator::Tongue => {
                let along = section.saturating_sub(tube::FIRST_MOUTH_SECTION) as f64 / (tube::LAST_MOUTH_SECTION - tube::FIRST_MOUTH_SECTION) as f64;
                s.tongue_back + along * (s.tongue_front - s.tongue_back)
            }
            tube::Articulator::LowerLip => s.lower_lip,
            tube::Articulator::LowerIncisors => s.lower_incisors,
            _ => s.other,
        })
    }

    /**
        Each moving node's wall's strength (`press`), laid where a section's articulator has changed since it was, or
        the tissue was asked anew: the least of its moving sections' -- the weakest wall round its air gives way first. */
    fn lay_press(&mut self, k: &TubeCoefficients) {
        if !self.press_stale && self.articulators == k.articulator {
            return;
        }
        self.press_stale = false;
        self.articulators = k.articulator;
        for i in 0..self.pressed.len() {
            let n = self.pressed[i];
            let mut least = f64::INFINITY;
            for &(e, _) in &self.parts[self.parts_from[n]..self.parts_from[n + 1]] {
                if let Some(p) = self.section_press(k, self.elements[e].section) {
                    least = least.min(p);
                }
            }
            self.press[n] = least;
        }
    }

    /**
        What node `n`'s wall is to do as the step is laid (`Turn`; `hold_wall`). A wall at its scored place is seized
        where the air its node holds is past what its volume, as laid, holds at its wall's limit -- now and a step
        before, both: a node whose pressure is past the limit for a single step is left to the air (one ringing at
        the step's own rate is the air's affair, and to seize it could give it energy). A held wall is released the
        first step the air its node and its wall hold between them is no more than its node's own volume holds at the
        limit: the wall is back at its scored place. Its limit moved meanwhile -- another articulator at its section,
        another tissue asked -- it holds the new one. */
    #[inline]
    fn wall_turn(&self, n: usize) -> Turn {
        let (held, press) = (self.held_at[n], self.press[n]);
        if held == 0.0 {
            let most = press * self.mp[n];
            let (q, was) = (self.q[n], self.q_prev[n]);
            return if q > most && was > most {
                Turn::Seize(press)
            } else if q < -WALL_PULL_OF_PRESS * most && was < -WALL_PULL_OF_PRESS * most {
                Turn::Seize(-WALL_PULL_OF_PRESS * press)
            } else {
                Turn::Stand
            };
        }
        let at = if held > 0.0 { press } else { -WALL_PULL_OF_PRESS * press };
        let (air, own) = (self.q[n] - self.hold[n], at * self.vol[n] / (AMBIENT_DENSITY_CGS * SOUND_VELOCITY_CGS * SOUND_VELOCITY_CGS));
        if !at.is_finite() || if at > 0.0 { air <= own } else { air >= own } {
            Turn::Release
        } else if at != held {
            Turn::Move(at)
        } else {
            Turn::Stay
        }
    }

    /**
        What a contact cuts off of node `n`'s air, or lets back (`laid_c`): `passed` cm^3 of its passage's volume
        gone to the air beside the contact since its air was last summed (come back from it, where negative), its
        passage's volume and its cut-off air's already laid (`vol`, `cut_vol`; `was` the cut-off air's before -- its
        `cut_stood`, with what its walls vented of it or drew in: `vent_air`).
        Cut off, the air leaves at the node's pressure now with the content it holds there, so that the passage's
        pressure stands; let back, it brings the share of the content the cut-off air kept, at whatever pressure
        that is. The node's content a step before moves by the same amount as its content now, so that the step's
        identity stands as it is (`step_laid`: it asks only that the two differ by the last step's flows), as a held
        wall's does (`turn_wall`). The passage's own energy then falls by its cut-off compliance times its pressure
        squared, halved -- what the air cut off holds, to the erg where none was shut in before it -- and two airs
        brought together at different pressures hold less than they did apart: no energy is made at a contact, and
        the air's mass is what the two hold between them. */
    #[inline]
    fn pass_air(&mut self, n: usize, passed: f64, was: f64) {
        pass_air(n, passed, self.vol[n], was, self.held_at[n] != 0.0, &mut self.q, &mut self.q_prev, &mut self.cut_q);
    }

    /**
        The passage's air at node `n` counted again, its planes' own motion having made `again` cm^3 of its volume
        since its air was last summed (taken it, where negative: `again`), its volume already laid: at the pressure
        it has, which stands (the free `count_again`). What the energy has by it is kept for the account
        (`EnergyAccount::recounted`): the air counted in, at the pressure it is counted at, halved. */
    #[inline]
    fn count_again(&mut self, n: usize, again: f64) {
        let by = count_again(n, again, self.vol_stood[n], self.vol[n], self.held_at[n], &mut self.q, &mut self.q_prev, &mut self.hold);
        if self.account.is_some() {
            self.recounted += HALF * AMBIENT_DENSITY_CGS * SOUND_VELOCITY_CGS * SOUND_VELOCITY_CGS * by * by / again;
        }
    }

    /**
        What the air cut off beside contacts holds now (erg; of `energy`): each node's as its own volume's
        compliance holds its content, shut in. */
    fn cut_holds(&self) -> f64 {
        let stiffness = AMBIENT_DENSITY_CGS * SOUND_VELOCITY_CGS * SOUND_VELOCITY_CGS;
        let mut held = 0.0;
        for (&q, &vol) in self.cut_q.iter().zip(&self.cut_vol) {
            if q != 0.0 && vol > 0.0 {
                held += HALF * stiffness * q * q / vol;
            }
        }
        held
    }

    /**
        A wall at its strength's limit holds its pressure (research/VOCALWIND_DEEPER_MODELS.md, 7, "Walls pressed by a
        bounded force"; 5 December 2026, limit the force each wall can exert). A scored wall moves
        whatever the air does: shut on air that cannot leave, it would press it without limit, the node's pressure
        rho c^2 q / V as its volume V goes to nothing. So where the air a moving node holds is past what its wall
        presses with (`press`, P), the wall gives way at that pressure: it takes whatever air the node is sent and
        gives it back at P, and is at its scored place again when it has given back all it took. A wall giving way at
        a constant pressure is a node of infinite compliance -- a held pressure, as the lungs' node is, which the
        step's own arithmetic carries exactly; a finite one, WALL_HELD_COMPLIANCE (C), stands for it. With Q the air
        the node and its wall hold between them, the node's content is kept as
            q = Q + K,    K = P C - Q as it was seized (`hold`),
        so that its pressure q / C is P and moves from P by the air taken since over C; the content a step before
        moves by the same K, so that the step's identity stands as it is (`step_laid`: it asks only that the two
        differ by the last step's flows). Where the air would pull harder than the wall pulls (WALL_PULL_OF_PRESS of
        P) the wall is held back in the same way, at that pressure under nothing. Between a wall's seizing and its
        release the model is linear and its energy's identity the step's own, the walls' store a part of the energy
        (`held_offset`); seized with its node past the limit on two steps running, and released on the first step it
        is back, the energy's change at either is the node's own compliance times the two steps' pressures past the
        limit, halved: a loss at each, in the account's `geometry` with the rest of the walls' work. A held node only
        gains compliance, so the step's limit stands; and no wall-driven node drives a flow with a pressure past its
        wall's for two steps running. Not a bit is touched where no wall is at its limit. */
    #[inline]
    fn hold_wall(&mut self, n: usize) {
        let turn = self.wall_turn(n);
        if turn != Turn::Stand {
            self.turn_wall(n, turn);
        }
    }

    /**
        `hold_wall`'s work at a node whose wall does not simply stand: its contents, now and a step before, moved
        together and its compliance laid -- the held one, or at its release its scored volume's again. */
    fn turn_wall(&mut self, n: usize, turn: Turn) {
        let (by, mp) = match turn {
            Turn::Stand => return,
            Turn::Stay => (0.0, WALL_HELD_COMPLIANCE),
            Turn::Seize(at) => {
                self.held_at[n] = at;
                (at * WALL_HELD_COMPLIANCE - self.q[n], WALL_HELD_COMPLIANCE)
            }
            Turn::Move(at) => {
                let by = (at - self.held_at[n]) * WALL_HELD_COMPLIANCE;
                self.held_at[n] = at;
                (by, WALL_HELD_COMPLIANCE)
            }
            Turn::Release => {
                self.held_at[n] = 0.0;
                (-self.hold[n], self.vol[n] / (AMBIENT_DENSITY_CGS * SOUND_VELOCITY_CGS * SOUND_VELOCITY_CGS))
            }
        };
        self.q[n] += by;
        self.q_prev[n] += by;
        self.hold[n] = if self.held_at[n] == 0.0 { 0.0 } else { self.hold[n] + by };
        self.mp[n] = mp;
        self.own[n] = mp + HALF * self.time_step * self.node_y[n];
    }

    /**
        `hold_wall` at every moving node, their walls' strengths laid first: `lay_tract`'s last part, once every
        node's compliance is laid. Stepped a sample at a time the walls give way at each step (`yield_walls`), not here. */
    fn hold_walls(&mut self, k: &TubeCoefficients) {
        self.lay_press(k);
        if !self.yields.is_empty() {
            return;
        }
        for i in 0..self.pressed.len() {
            let n = self.pressed[i];
            self.hold_wall(n);
        }
    }

    /// Stepped a sample at a time: the air each wall that has given way holds off its scored place (cm^3, less than nothing where it is held back), and the pressure it holds it at (dPa).
    fn yielded(&self) -> impl Iterator<Item = (f64, f64)> + '_ {
        self.pressed.iter().zip(&self.yields).filter(|(_, air)| **air != 0.0).map(|(&n, &air)| (air, if air > 0.0 { self.press[n] } else { -WALL_PULL_OF_PRESS * self.press[n] }))
    }

    /**
        What the held nodes' compliance holds that is no energy of the air's or of its walls' (erg; `energy` less
        it): with a held node's pressures P + a / C now and P + b / C a step before (P its wall's, C the held
        compliance, a and b the air taken since it was seized), the step's energy of it is
        C P^2 / 2 + P (a + b) / 2 + a b / 2 C; the wall's store and the node's own air hold
        P (Q - P V / rho c^2) + P^2 V / 2 rho c^2 at the mean of the two steps' Q. The rest is this -- so that a node
        seized or released with its own air at P changes the energy by nothing. */
    fn held_offset(&self) -> f64 {
        let stiffness = AMBIENT_DENSITY_CGS * SOUND_VELOCITY_CGS * SOUND_VELOCITY_CGS;
        self.pressed
            .iter()
            .map(|&n| {
                let at = self.held_at[n];
                if at == 0.0 {
                    0.0
                } else {
                    at * (self.hold[n] - HALF * at * (WALL_HELD_COMPLIANCE - self.vol[n] / stiffness))
                }
            })
            .sum()
    }

    /**
        What the walls at their limit hold now (erg; the account's `held`): each one's pressure times the air it has
        taken over what its node's own volume holds at that pressure. */
    fn walls_hold(&self) -> f64 {
        let stiffness = AMBIENT_DENSITY_CGS * SOUND_VELOCITY_CGS * SOUND_VELOCITY_CGS;
        let yielded: f64 = self.yielded().map(|(air, at)| at * air).sum();
        yielded + self.pressed.iter().map(|&n| self.held_at[n] * (self.q[n] - self.hold[n] - self.held_at[n] * self.vol[n] / stiffness)).sum::<f64>()
    }

    /**
        How far its walls stand off their scored places now (cm^3, summed: the volume more that holds, at each one's
        pressure, the air it has taken), and the air their openings are held back by: both nothing while no wall is
        at its strength's limit (`hold_wall`). */
    pub fn walls_yield(&self) -> (f64, f64) {
        let stiffness = AMBIENT_DENSITY_CGS * SOUND_VELOCITY_CGS * SOUND_VELOCITY_CGS;
        let (mut off, mut back) = self.yielded().fold((0.0, 0.0), |(off, back), (air, _)| (off + air.max(0.0), back + (-air).max(0.0)));
        for &n in &self.pressed {
            let at = self.held_at[n];
            if at != 0.0 {
                let over = self.q[n] - self.hold[n] - at * self.vol[n] / stiffness;
                if at > 0.0 {
                    off += (over / (1.0 + at / stiffness)).max(0.0);
                } else {
                    back += (-over).max(0.0);
                }
            }
        }
        (off, back)
    }

    /// The first element of a pocket beside the larynx, and the resistance that shuts it where the fossae are (2.4's, of a passage all but closed).
    fn pocket_shut(&self, at: usize, k: &TubeCoefficients) -> (usize, f64) {
        let section = self.pockets[at];
        (self.first_element[section], EIGHT * AIR_VISCOSITY_CGS * k.length[section] * PI / (MIN_AREA_CM2 * MIN_AREA_CM2))
    }

    /** Per-unit-length viscous law, shared by the duct and its
    deformed supraglottal passages. */
    fn viscous_scale(&self, a: f64, wall: f64, fitted_law: bool, surfaces: f64) -> (f64, f64) {
        let (unit, tau) = match (self.viscous_layer, fitted_law) {
            (true, true) => fitted_scale(a),
            (true, false) => (PI * AIR_VISCOSITY_CGS / (a * a) * wall * wall, 0.0),
            (false, _) => (0.0, 0.0),
        };
        (unit * surfaces, tau)
    }

    /**
        The masses, resistances and volumes of a step from its tube's coefficients and the glottis's sections;
        the noise stepped where `noise`. In two parts, so that folds stepped as one body with the air take their step
        between them (`begin_exchange`): the tract's, then the glottis's edge, the joins, the noise and the sinks. */
    fn lay(&mut self, k: &TubeCoefficients, noise: Option<&TubeCoefficients>) {
        self.lay_tract(k);
        self.lay_rest(k, noise);
    }

    /// `lay`'s first part: every element's, wall's and radiating end's terms, and each node's compliance.
    /*
        (of the lumped edges only the glottis and the necks take quadratic terms: the rest stay 0)

        (the laws asked, and the surfaces' factor: an element laid under others laid again)

        (a measured airway's laws always on its own circumference -- its branches' -- Zwikker and Kosten's, without
        the tract's surfaces' factor)

        (on the section's own circumference its laws' radius is the hydraulic one, the equal-area circle's over `wall`)

        (the air a contact cuts off beside its passage: `laid_c`)

        (and of the two together, what its planes' own motion has made, summed along the frames: `laid_n`)

        (and what the air under a tongue's top behind it has sent its passage, the element's share per
        unit of its nodes' weights, as its length's: `laid_s`)

        (its nodes' air to be summed again, below)

        (the walls' surface: the equal-area circle's, as 2.4's walls are laid; a measured airway's, its branches'
        own, and its wall's tissues per unit area, of its branches' radius)
        The whole's, with what a contact cuts off beside the passage: a cut moves no wall, and the wall
        that bounds the air cut off yields as it did -- on the passage's alone a cut would take a wall's
        surface from it at once, and the room it had yielded with it (`carry_wall`), into the passage's air.

        (what its air is to be held by: its stretch and its widening since its air was last held, and the
        share of its passage that was moving where cut-off air is let back into it -- of what passed between
        the two, `passed_between`: what its walls pressed out of the air beside it, or drew in there, is no
        part of its passage's)

        (and what its planes' own motion made of its passage, or took: counted in at rest, as air let back
        is, so that its flow stands and its speed falls; counted out with its own speed, the thermal layer's
        charges going with it, as air cut off -- neither a flow nor a speed is raised by it: `again`)

        (Poiseuille's resistance, and OpenWInD's branches: per unit length pi mu a_i / (b_i S^2) and rho a_i / S;
        on the section's own circumference the resistances by wall squared, the inertances the area's still.
        The fitted law's (fitted_law) U a_0, U a_i / b_i and U a_i tau, on the area alone. And what the
        centred step takes of each branch: viscous_terms, viscous_step.)

        (the surfaces' factor: the viscous boundary layer's impedance times it, its resistances and its
        masses alike, on either law)

        (2.4's fossa shut: its first section's inlet a resistance as of the least area -- added to what was just
        laid, so that element is marked to be laid again each step)

        (every node's wall, where its tissue was asked anew)

        (a radiating end's air goes to its element's middle node: the two summed again together)

        Each node's air -- its volume and its surface -- summed again where an element at it or its sinus was laid
        again, as every node's was summed each step: from 0 its elements' parts in their order (each its Gauss-Lobatto
        weight of its element's length, of its area and of its circumference), then a cavity's sinus, then a radiating
        end's taken to its element's middle node. Elsewhere it stands, bit for bit.

        (its volume with its elements' areas as they stood when its air was last summed: the rest is what its
        walls displaced; and the same of the air a contact cuts off beside its passage)

        (of what its walls displaced, what falls on the air beside its passage; and of its wall's surface,
        what has turned to its passage's air since, or from it: `cut_vented`)

        (and of its whole's change, what its planes' own motion made, no wall's: all of it, and what of it
        falls to the air beside its passage -- `again`)

        (and what the air under a tongue's top behind it has sent its passage since: `laid_s`)

        (and of its wall's surface, what its planes' own motion made: `surf_again`)

        (a measured airway's: each tissue's share of its surface, and that share times its mass, damping
        and stiffness per unit area)

        (the walls displace air by the whole between them, the passage's and the cut-off air's together: of
        the passage's air, what does not fall on the air beside it -- `cut_vented`)
        (less what its planes' own motion made of the two, which no wall swept: `again`)

        (a node whose volume stands keeps its compliance: an end's the 1 given it below, a wall's node -- no air's
        volume -- its spring's, laid with its edge)

        (what a contact cut off of each node's air, or let back, since its air was last summed: no wall's motion)

        (first what its walls vented of the air beside it, or drew in -- no part of its passage's:
        `vent_air`)

        (then what its planes' own motion made of the air beside its passage and of its passage's, each
        counted again at its own pressure, before the line between the two moves: `again`)

        The thermal branches (thermal_layer): each element's share at each of its nodes -- its length's Gauss-Lobatto
        weight, the radiating elements' ends' with their middle nodes, as their air -- its isothermal excess
        c_0 = (gamma - 1) V / rho c^2 and its conductances' unit pi kappa (gamma - 1) l / (rho^2 c^2 C_p) (OpenWInD's:
        g_0 = unit a_0, g_i = unit a_i / b_i, c_i = c_0 a_i). By the implicit midpoint each branch i answers the
        pressure across it with gh_i = 1 / (1/g_i + dt/2c_i), and the share the pressure v it sees with the flux
        y v + h, y = 1 / (1/Gh + dt/2c_0), Gh = g_0 + sum gh_i (h from what it holds: thermal_answers). A node's y
        is its shares' sum, and M_p + dt y / 2 its implicit compliance, by which the correction divides (`own`, below).
        On the section's own circumference (own_circumference) the conductances are its hydraulic radius's, the
        unit by its wall against the circle's squared; c_0 the area's still.
        A measured airway's thermal branches are laid whether or not the thermal layer is asked (`thermal_live`), on
        its branches' own circumference; with the layer not asked, every other element's are not.

        (its shares none, though the layer was on when they were last laid: nothing else clears them)

        the walls of the nodes whose surface may have changed (and the implicit compliance of a wall's node laid with
        it), and the radiation's inductances

        (laid again where its surface has changed, or its planes' own motion made some of it that its walls'
        took again: `surf_again`)

        (a measured airway's node: its soft tissue on its wall's edge, its cartilage on its second, each by
        its own surface and its mean mass, damping and stiffness per unit area over it)

        (its motion carried as its surface changes: with its walls' own, and as patches of it turn to
        the air beside its passage or from it -- `carry_surface`)

        (2.4's piston as the coefficients carry it; else the category's Pade form at the opening's area.)

        (every node's compliance now laid, the walls' springs too: each node's implicit compliance where its
        compliance or its thermal branches may have changed -- with the thermal branches every node's)

        (and a wall at its strength's limit holds its pressure) */
    fn lay_tract(&mut self, k: &TubeCoefficients) {
        let dt = self.time_step;
        let rho = AMBIENT_DENSITY_CGS;
        let stiffness = rho * SOUND_VELOCITY_CGS * SOUND_VELOCITY_CGS;
        (self.cpos[self.glottis_edge], self.cneg[self.glottis_edge]) = (0.0, 0.0);
        let laws = self.viscous_layer as u64 | (self.thermal_layer as u64) << 1 | (self.own_circumference as u64) << 2 | (self.fitted_law as u64) << 3 | (self.branch_flow as u64) << 4 | (self.surfaces.to_bits() & !0x1F);
        for e in 0..self.elements.len() {
            let el = self.elements[e];
            let a = k.area[el.section].max(MIN_AREA_CM2);
            let j = k.length[el.section] / el.parts as f64 / 2.0;
            let airway = k.airway_wall[el.section] > 0.0;
            let (wall, own) = wall_of(k, el.section, self.own_circumference, self.viscous_layer);
            let (fitted_law, surfaces) = if own { (false, 1.0) } else { (self.fitted_law, self.surfaces) };
            let cut = k.cut_off[el.section].max(0.0);
            let anew = k.anew[el.section];
            let sent = k.sent[el.section] / el.parts as f64 / 2.0;
            let (gives, pressed_in) = (k.gives_more[el.section], k.pressed_in[el.section]);
            let key = [a.to_bits(), j.to_bits(), wall.to_bits(), dt.to_bits(), laws, cut.to_bits(), anew.to_bits(), sent.to_bits(), gives.to_bits(), pressed_in.to_bits()];
            self.fresh[e] = self.laid[e] != key;
            if !self.fresh[e] {
                continue;
            }
            let lawful = self.laid[e][KEYED_LAWS] == key[KEYED_LAWS];
            if (tube::FIRST_TRACHEA_SECTION..=tube::LAST_TRACHEA_SECTION).contains(&el.section) {
                assert!(airway == self.tree, "a network laid out with {} airways is given a tube with {}: its speaker's own (v24::tube::Airways)", if self.tree { "the measured" } else { "2.4's" }, if airway { "the measured" } else { "2.4's" });
            }
            for &n in &el.nodes {
                if !self.dirty[n] {
                    self.dirty[n] = true;
                    self.touched.push(n);
                }
            }
            self.circ[e] = TWO * (PI * (a + cut)).sqrt() * if own { wall } else { 1.0 };
            if airway {
                let (h, radius) = (k.airway_wall[el.section], (a / PI).sqrt() / wall);
                let shell = |density: f64, modulus: f64, viscosity: f64| [density * h, viscosity * h / (radius * radius), modulus * h / (radius * radius)];
                self.airway_wall[e] = Some(AirwayWall {
                    tissue: [
                        shell(tube::AIRWAY_SOFT_DENSITY_CGS, tube::AIRWAY_SOFT_MODULUS_CGS, tube::AIRWAY_SOFT_VISCOSITY_CGS),
                        shell(tube::AIRWAY_CARTILAGE_DENSITY_CGS, tube::AIRWAY_CARTILAGE_MODULUS_CGS, tube::AIRWAY_CARTILAGE_VISCOSITY_CGS),
                    ],
                    cartilage: k.airway_cartilage[el.section],
                });
            }
            let passed = passed_between(self.laid_a[e], a, self.laid_c[e], cut);
            let (grown, shrunk) = recounted_shares(self.laid_a[e], a, self.laid_c[e], cut, anew - self.laid_n[e]);
            let by = if self.laid_j[e] > 0.0 { [j / self.laid_j[e], a / self.laid_a[e], moving_share(a, -passed) * grown, kept_share(self.laid_a[e], passed) * shrunk] } else { [1.0; HELD_BY] };
            self.held_by[e] = if self.relaid[e] { std::array::from_fn(|i| self.held_by[e][i] * by[i]) } else { by };
            self.laid_a[e] = a;
            self.laid_c[e] = cut;
            self.laid_n[e] = anew;
            self.laid_s[e] = sent;
            self.laid_g[e] = gives;
            self.laid_m[e] = pressed_in;
            self.laid_j[e] = j;
            self.laid[e] = key;
            self.relaid[e] = true;
            for q in 0..2 {
                self.mu[2 * e + q] = j * rho / a;
            }
            let (unit, tau) = self.viscous_scale(a, wall, fitted_law, surfaces);
            let lining = [a, j, wall];
            if self.stands_within > 0.0 {
                let stores = if fitted_law { unit * tau * a / rho } else { surfaces };
                let steady = if self.viscous_layer { unit * DIFFUSIVE_A0 } else { viscous_per_length(a) };
                self.sizes[e] = [stores * DIFFUSIVE_A.iter().sum::<f64>(), steady * a / rho, (ADIABATIC_CONSTANT - 1.0) * a * j / stiffness];
                if lawful && near(self.lined[e], lining, self.stands_within) {
                    continue;
                }
            }
            (self.lined[e], self.relined[e]) = (lining, true);
            if self.viscous_layer {
                self.r[2 * e] = j * unit * DIFFUSIVE_A0;
                self.r[2 * e + 1] = self.r[2 * e];
                let flow = self.branch_flow;
                self.branches[e].lay(a, j, unit, tau, fitted_law, surfaces, dt, flow);
            } else {
                let viscous = viscous_per_length(a);
                for q in 0..2 {
                    self.r[2 * e + q] = j * viscous;
                }
            }
        }
        if !self.noise.options.piriform_fossa {
            for at in 0..self.pockets.len() {
                let (e, shut) = self.pocket_shut(at, k);
                self.r[2 * e] += shut / 2.0;
                self.r[2 * e + 1] += shut / 2.0;
                self.laid[e] = [u64::MAX; LAID_KEYS];
                self.lined[e] = [f64::NAN; TRIPLE];
                self.sizes[e][1] = self.r[2 * e] / self.mu[2 * e];
            }
        }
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
        self.touch_walls(0..self.wall_edge.len());
        for (e, end) in self.radiating {
            let mid = self.elements[e].nodes[1];
            if self.dirty[mid] != self.dirty[end] {
                let n = if self.dirty[mid] { end } else { mid };
                self.dirty[n] = true;
                self.touched.push(n);
            }
        }
        for &n in &self.touched {
            let (mut vol, mut surf) = (0.0, 0.0);
            let mut stood = 0.0;
            let (mut cut, mut cut_stood) = (0.0, 0.0);
            let (mut vented, mut turned) = (0.0, 0.0);
            let (mut anew, mut anew_beside) = (0.0, 0.0);
            let mut surf_again = 0.0;
            let mut sent = 0.0;
            let (mut gives, mut pressed_in) = (0.0, 0.0);
            let mut tissue = [[0.0; 4]; 2];
            for &(e, m) in &self.parts[self.parts_from[n]..self.parts_from[n + 1]] {
                vol += GL_W[m] * self.laid_j[e] * self.laid_a[e];
                stood += GL_W[m] * self.laid_j[e] * self.stepped_a[e];
                cut += GL_W[m] * self.laid_j[e] * self.laid_c[e];
                cut_stood += GL_W[m] * self.laid_j[e] * self.stepped_c[e];
                let planes = self.laid_n[e] - self.stepped_n[e];
                let (walls, beside) = vented_area(self.stepped_a[e], self.laid_a[e], self.stepped_c[e], self.laid_c[e], planes);
                vented += GL_W[m] * self.laid_j[e] * walls;
                anew += GL_W[m] * self.laid_j[e] * planes;
                anew_beside += GL_W[m] * self.laid_j[e] * beside;
                sent += GL_W[m] * (self.laid_s[e] - self.stepped_s[e]);
                let part = GL_W[m] * self.laid_j[e] * self.circ[e];
                let faces = facing_share(self.laid_a[e], self.laid_c[e]);
                let faced = facing_share(self.stepped_a[e], self.stepped_c[e]);
                surf += part * faces;
                gives += part * faces * self.laid_g[e];
                pressed_in += part * faces * self.laid_m[e];
                turned += part * (faces - faced);
                if planes != 0.0 {
                    surf_again += GL_W[m] * self.laid_j[e] * surface_again(self.circ[e], self.laid_a[e] + self.laid_c[e], planes) * faced;
                }
                if let Some(w) = self.airway_wall[e] {
                    for (t, share) in [(0, 1.0 - w.cartilage), (1, w.cartilage)] {
                        let s = part * share;
                        tissue[t][0] += s;
                        for x in 0..3 {
                            tissue[t][x + 1] += s * w.tissue[t][x];
                        }
                    }
                }
            }
            self.vol[n] = vol;
            self.surf[n] = surf;
            self.surf_gives[n] = gives;
            self.surf_pressed[n] = pressed_in;
            self.surf_turned[n] = turned;
            self.node_tissue[n] = tissue;
            self.moved[n] = (if vented == 0.0 { (vol + cut) - (stood + cut_stood) } else { ((vol + cut) - (stood + cut_stood)) - vented }) - anew;
            if sent != 0.0 {
                self.moved[n] += sent;
            }
            self.cut_vol[n] = cut;
            self.cut_stood[n] = cut_stood;
            self.cut_vented[n] = vented;
            self.again[n] = anew - anew_beside;
            self.cut_again[n] = anew_beside;
            self.surf_again[n] = surf_again;
            self.vol_stood[n] = stood;
        }
        for &n in &self.touched {
            for &(e, _) in &self.parts[self.parts_from[n]..self.parts_from[n + 1]] {
                self.stepped_a[e] = self.laid_a[e];
                self.stepped_c[e] = self.laid_c[e];
                self.stepped_n[e] = self.laid_n[e];
                self.stepped_s[e] = self.laid_s[e];
            }
        }
        for n in 0..tube::NUM_SINUS_SECTIONS {
            let c = self.cavity[n];
            if self.dirty[c] {
                self.vol[c] += k.volume[tube::FIRST_SINUS_SECTION + n];
                self.surf[c] += self.sinus_surf[n];
            }
        }
        for (e, end) in self.radiating {
            let mid = self.elements[e].nodes[1];
            if self.dirty[mid] {
                self.vol[mid] += self.vol[end];
                self.surf[mid] += self.surf[end];
                self.surf_gives[mid] += self.surf_gives[end];
                self.surf_pressed[mid] += self.surf_pressed[end];
                self.surf_turned[mid] += self.surf_turned[end];
                self.moved[mid] += self.moved[end];
                self.cut_vol[mid] += self.cut_vol[end];
                self.cut_stood[mid] += self.cut_stood[end];
                self.cut_vented[mid] += self.cut_vented[end];
                self.again[mid] += self.again[end];
                self.cut_again[mid] += self.cut_again[end];
                self.surf_again[mid] += self.surf_again[end];
                self.vol_stood[mid] += self.vol_stood[end];
                self.vol[end] = 0.0;
                self.surf[end] = 0.0;
                self.surf_gives[end] = 0.0;
                self.surf_pressed[end] = 0.0;
                self.surf_turned[end] = 0.0;
                self.moved[end] = 0.0;
                self.cut_vol[end] = 0.0;
                self.cut_stood[end] = 0.0;
                self.cut_vented[end] = 0.0;
                self.again[end] = 0.0;
                self.cut_again[end] = 0.0;
                self.surf_again[end] = 0.0;
                self.vol_stood[end] = 0.0;
            }
        }
        for &n in &self.touched {
            if n == LUNGS {
                continue;
            }
            let bits = self.vol[n].to_bits();
            if self.vol_laid[n] != bits {
                self.vol_laid[n] = bits;
                self.mp[n] = self.vol[n] / stiffness;
            }
        }
        for &(_, end) in &self.radiating {
            self.mp[end] = 1.0;
        }
        if self.started {
            for t in 0..self.touched.len() {
                let n = self.touched[t];
                let (vented, was) = (self.cut_vented[n], self.cut_stood[n]);
                if vented != 0.0 {
                    vent_air(n, vented, was, &mut self.cut_q);
                }
                let (passed, was) = if vented == 0.0 { (self.cut_vol[n] - was, was) } else { ((self.cut_vol[n] - was) - vented, was + vented) };
                let beside = self.cut_again[n];
                let (passed, was) = if beside == 0.0 {
                    (passed, was)
                } else {
                    let now = count_beside_again(n, beside, was, &mut self.cut_q);
                    (self.cut_vol[n] - now, now)
                };
                let again = self.again[n];
                if again != 0.0 && n != LUNGS {
                    self.count_again(n, again);
                }
                if passed != 0.0 && n != LUNGS {
                    self.pass_air(n, passed, was);
                }
            }
        }
        let thermal = self.thermal_live();
        let corrected = self.stands_within == 0.0;
        if corrected && (thermal || self.node_y_live) {
            self.node_y.iter_mut().for_each(|x| *x = 0.0);
            self.node_y_live = thermal;
        }
        if thermal {
            let gamma1 = ADIABATIC_CONSTANT - 1.0;
            let diffusivity = HEAT_CONDUCTION_CGS / (rho * SPECIFIC_HEAT_CGS);
            for (e, el) in self.elements.iter().enumerate() {
                if !corrected && !(self.fresh[e] && self.relined[e]) {
                    continue;
                }
                let (wall, own) = wall_of(k, el.section, self.own_circumference, self.viscous_layer);
                if !self.thermal_layer && !own {
                    if self.fresh[e] {
                        self.ty[3 * e..3 * e + 3].iter_mut().for_each(|y| *y = 0.0);
                    }
                    continue;
                }
                if self.fresh[e] {
                    let a = k.area[el.section].max(MIN_AREA_CM2);
                    let j = k.length[el.section] / el.parts as f64 / 2.0;
                    let radiating = self.radiating.iter().any(|&(r, _)| r == e);
                    for m in 0..3 {
                        let length = if el.nodes[m] == LUNGS || (radiating && m == 2) {
                            0.0
                        } else if radiating && m == 1 {
                            (GL_W[1] + GL_W[2]) * j
                        } else {
                            GL_W[m] * j
                        };
                        let share = 3 * e + m;
                        let (c0, unit) = (gamma1 * a * length / stiffness, PI * diffusivity * gamma1 * length / stiffness * wall * wall);
                        self.tc0[share] = c0;
                        self.tunit[share] = unit;
                        self.ty[share] = 0.0;
                        if length > 0.0 {
                            (self.tgh[share], self.tci[share], self.tsum[share], self.ty[share]) = thermal_share(c0, unit, dt);
                        }
                    }
                }
                for m in 0..3 {
                    if corrected && self.ty[3 * e + m] != 0.0 {
                        self.node_y[el.nodes[m]] += self.ty[3 * e + m];
                    }
                }
            }
        }
        for t in 0..self.touched.len() {
            let n = self.touched[t];
            let e = self.wall_edge[n];
            if e == NONE {
                continue;
            }
            let (i, to) = (e - self.fe_edges, self.edges[e - self.fe_edges].to);
            let surface = self.surf[n].max(MIN_AREA_CM2);
            let again = self.surf_again[n];
            let gives = 1.0 + self.surf_gives[n] / surface;
            let margin = self.slits.iter().find_map(|v| v.tissue(self, n, surface, gives));
            let gives = margin.map_or(gives, |(_, by)| by);
            let pressed = self.surf_pressed[n] / surface;
            let anew = std::mem::replace(&mut self.wall_pressed[i], pressed) != pressed;
            if margin.is_some() || self.wall_laid[i] != surface.to_bits() || self.wall_gives[i] != gives || again != 0.0 || anew {
                self.wall_laid[i] = surface.to_bits();
                let tissue = self.node_tissue[n];
                if tissue[0][0] > 0.0 {
                    self.lay_airway_wall(e, tissue[0]);
                    let c = self.cartilage_edge[n];
                    if c != NONE {
                        assert!(tissue[1][0] > 0.0, "a measured airway's cartilage wall where its elements have no cartilage");
                        self.lay_airway_wall(c, tissue[1]);
                    }
                    continue;
                }
                let (mass, damping, stiffness) = margin.map_or_else(|| self.wall_per_area(n), |(t, _)| t.into());
                let was = std::mem::replace(&mut self.wall_surface[i], surface);
                if was > 0.0 && (was != surface || again != 0.0) {
                    carry_surface(surface, was, self.surf_turned[n], again, n, to, e, &mut self.q, &mut self.q_prev, &mut self.used, &mut self.pi);
                }
                carry_tension(gives / std::mem::replace(&mut self.wall_gives[i], gives), to, &mut self.q, &mut self.q_prev);
                self.mu[e] = mass / surface;
                self.r[e] = (damping + slows(pressed)) / surface;
                self.mp[to] = surface / stiffness * gives;
                self.own[to] = self.mp[to] + 0.5 * dt * self.node_y[to];
            }
        }
        for w in 0..2 {
            let e = self.radiation[w];
            let (resistance, inductance) = match self.radiation_law {
                None => k.radiation[w],
                Some((delta, beta_c)) => pade_radiation(k.area[if w == 0 { tube::LAST_MOUTH_SECTION } else { tube::LAST_NOSE_SECTION }], delta, beta_c),
            };
            self.mu[e] = inductance;
            self.r[e] = 0.0;
            self.resistance[w] = resistance;
        }
        if thermal && corrected {
            for ((own, &mp), &y) in self.own.iter_mut().zip(&self.mp).zip(&self.node_y) {
                *own = mp + 0.5 * dt * y;
            }
        } else if corrected {
            for &n in &self.touched {
                self.own[n] = self.mp[n] + 0.5 * dt * self.node_y[n];
            }
        }
        for &n in &self.touched {
            self.dirty[n] = false;
        }
        self.touched.clear();
        self.any_pressed = self.wall_pressed.iter().any(|&by| by != 0.0);
        self.hold_walls(k);
    }

    /// The walls' own muscles' pressure laid on their edges' drives (`wall_pressed`): inward, against the air's.
    fn press_walls(&mut self) {
        if self.any_pressed {
            self.force[self.fe_edges..].iter_mut().zip(&self.wall_pressed).for_each(|(drive, by)| *drive += by);
        }
    }

    /// What the walls' muscles gave them over the step just solved (erg; `press_walls`).
    fn muscles_gave(&self) -> f64 {
        if self.any_pressed { -self.time_step * self.wall_pressed.iter().zip(&self.um[self.fe_edges..]).map(|(by, u)| by * u).sum::<f64>() } else { 0.0 }
    }

    /// `lay`'s second part: the glottis's edge from its sections as set, the joins, the noise and the sinks.
    /*
        The noise, stepped from the last step's flows: its jets' turbulence, laid as the step is taken
        (step_laid, `jets_terms`), never a source (research/VOCAL_TRACT_PASSIVE_CORE.md, "One mechanism").

        The air the walls displace as they move across it (lay_tract: `moved`): a sink at a node where its air
        grows. And the folds', their sections' volume split between the nodes below and above.

        (the folds' own: folds moved by the air meet through yielding tissue and gather their swing over cycles,
        which is what `folds_displace` waited for; stepped as one body with the air,
        what they say they displaced over the step, from the node each part of it is taken from) */
    fn lay_rest(&mut self, k: &TubeCoefficients, noise: Option<&TubeCoefficients>) {
        let dt = self.time_step;
        let [beside, ends] = facing(k);
        self.lay_glottis(beside);
        self.lay_widenings(k);
        self.lay_joins(k, ends);
        let (l1, l2, a1, a2) = (self.glottis.0[0], self.glottis.0[1], self.glottis.1[0], self.glottis.1[1]);
        self.f.iter_mut().for_each(|x| *x = 0.0);
        if let Some(n) = noise {
            self.noise.step_noise(n);
        }
        let glottis_volume = l1 * a1 + l2 * a2;
        let started = self.started;
        for (f, moved) in self.f[1..].iter_mut().zip(self.moved[1..].iter_mut()) {
            if *moved != 0.0 {
                if started {
                    *f += *moved / dt;
                }
                *moved = 0.0;
            }
        }
        if let Some([below, above]) = self.exchange_sunk.take() {
            self.f[self.trachea_top] += below / dt;
            self.f[self.pharynx_bottom] += above / dt;
        } else if self.started && self.folds_displace {
            let half = HALF * (glottis_volume - self.glottis_volume) / dt;
            self.f[self.trachea_top] += half;
            self.f[self.pharynx_bottom] += half;
        }
        self.glottis_volume = glottis_volume;
        self.f[self.pharynx_bottom] -= self.injected;
    }

    /**
        Each join as the tube lies: its two sections' areas, its loss's coefficient and the length its jet reattaches over,
        both kept while the areas stand, and what of the loss it gives back. */
    fn lay_widenings(&mut self, k: &TubeCoefficients) {
        for n in 0..self.joins.len() {
            let jn = &self.joins[n];
            let areas = [jn.up.section, jn.down.section].map(|s| k.area[s].max(MIN_AREA_CM2));
            self.lay_widening(k, n, areas);
        }
    }

    fn lay_widening(&mut self, k: &TubeCoefficients, n: usize, [au, ad]: [f64; PAIR]) {
        let key = [au.to_bits(), ad.to_bits()];
        if self.join_laid[n] != key {
            self.join_laid[n] = key;
            self.join_faces[n] = [au, ad];
            self.join_c[n] = HALF * AMBIENT_DENSITY_CGS * expansion(au.min(ad), au.max(ad));
            self.join_length[n] = REATTACHMENT_STEP_HEIGHTS * ((au.max(ad) / PI).sqrt() - (au.min(ad) / PI).sqrt());
        }
        self.join_back[n] = self.joins[n].given_back(self.borda_carnot, k, [au, ad]);
    }

    /**
        The joins and the open ends, for a step (`lay_rest`'s), laid by `lay_widenings`: a jet's loss past a widening, on the
        flow issuing from the narrower side, the way it widens. */
    /*
        (where the whole is recovered nothing is lost)

        (the jet's flow as last stepped: its element's mean, a neck's own)

        (as far as the jet has reattached -- at once where reattachment is not asked, as 2.4 recovers)

        (where its jet is stirred, what it loses there, for its turbulence: `stores`)

        (on an element's mean flow, the whole loss; on a neck, its own flow) */
    fn lay_joins(&mut self, k: &TubeCoefficients, ends: [f64; PAIR]) {
        if !self.slits.is_empty() { self.slit_flow(k); }
        self.neck.iter().for_each(|&e| (self.cpos[e], self.cneg[e]) = (0.0, 0.0));
        self.jpos.iter_mut().chain(&mut self.jneg).for_each(|x| *x = 0.0);
        for (n, jn) in self.joins.iter().enumerate() {
            let store = self.join_store[n];
            if store != NONE {
                self.stir_lost[store].2 = 0.0;
            }
            let ([au, ad], c, fraction) = (self.join_faces[n], self.join_c[n], self.join_back[n]);
            if fraction >= 1.0 || c <= 0.0 {
                continue;
            }
            let narrow = if jn.branch || ad < au { jn.down } else { jn.up };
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
        for w in 0..2 {
            self.lay_end(ends[w], w);
        }
    }

    /**
        A jet into the open air recovers nothing (`lay`'s, on one core and on several): the flow out of the lips
        (`w` 0) or the nostrils (1) loses its dynamic pressure whole, on its last element's own flow; the flow in,
        drawn from still air, none. (2.4's network, its pressures static, has the same of the flow out: its last
        section's dynamic pressure is taken from its pressure and never given back.) `area`: as wide as it opens (`facing`). */
    // (and kept, for its turbulence: `stores`)
    fn lay_end(&mut self, area: f64, w: usize) {
        self.end_c[w] = 0.5 * AMBIENT_DENSITY_CGS / (area * area);
        self.jpos[self.radiating[w].0] += self.end_c[w];
    }

    /**
        The jets' turbulence a step (research/VOCAL_TRACT_PASSIVE_CORE.md, "One mechanism"; the noise machine's jets,
        TdsModel::jets_now) -> `jet_terms`, and what of it decayed to heat as the step began (erg). The energy a jet
        loses is not yet heat: it is turbulence, kept where it is lost (`stores`) -- past each widening within the
        pharynx and mouth and within the nose, its join's own; out of the lips and the nostrils, their end's; at the
        glottis, its jets' -- and fed what that loss takes each step (`jets_settle`). A join's or an end's decays as its
        fluid passes its reattachment on or as its eddies turn over, whichever is the faster -- the time that length
        takes at its narrower section's speed, or at its turbulence's own (the speed its energy gives the fluid over
        that section's area along that length), so that it decays where the flow has stopped too, as at a closure --
        stepped backward, K / (1 + dt rate): never under nothing nor over what it held, whatever the rate; and all at
        once where its join no longer widens. A glottis's jet's decays so at its own law's speed, and all at once where
        its jet is gone.
          A jet draws on the turbulence stirred where it issues: the stores past its narrowest section up to where it
        strikes, the join it strikes across by the share it strikes past it, so that a strike moving on takes a store
        in as it passes it, never whole at once -- the lips', issuing into the open air, all those to its duct's end
        and the open end's, wherever 2.4 lays its strike among them, and a jet striking at or before its narrowest
        likewise -- or, its flow going back, those behind its narrowest; each store's share the first jet's to ask, its
        rest the next's.
        Where it strikes (2.4's sections, by their shares) it pushes on that element's flow by the law's pressure
        sample times the share of that turbulence there is: the energy held over what the law's own flow, steadily
        lost, would keep in those stores (`reference`: each store's loss's power at that flow times its decay's time),
        never more than the whole -- nor than the pressure's energy in the jet's own mixing volume (`floor`: half the
        sample's size over its narrowest's area along 8 of its radii), so that a store all but empty never makes the
        coupling stiff. So its coupling is gamma = sample / 2 max(reference, floor, held), and its push 2 gamma held,
        shared between its sections. */
    /*
        (each join's and each end's turbulence decays)

        (a jet past a widening from `narrow` to `wide`, `recovered` of its dynamic pressure given back: its loss's
        coefficient and the length it reattaches over; none where it does not widen)

        (the law's own flow)

        (a glottis's jet's own store, fed by the glottis's edge -- the two by halves where both are --, its
        decay its jet's exit that flow's way)

        (the length its turbulence decays over: its reattachment's, or where its jet does not widen that way,
        the scale of its own radius, as into the open air)

        (the `joins` its air goes over, the one `farthest` from its passage by `across` -- the share struck past
        it --, and the open end's where `end`: from the passage out, or, drawn in, as far behind it as it strikes, and
        never through a passage behind that, whose own closure would be taken to have lost what this one does. Of jets
        that go over one join, each has it while its air goes that one's way)

        (each store's steady energy at the law's flow F, over F^2: its loss's coefficient where that flow
        issues from its narrower side, times its decay's time at that flow -- its length over its speed --,
        by the jet's share of it)

        (into the open air: nothing recovered, over 8 of its own radii)

        (a glottis's jet gone, its turbulence has nothing more to strike: heat) */
    pub(crate) fn jets_terms(&mut self, k: &TubeCoefficients) -> f64 {
        let (dt, rho) = (self.time_step, AMBIENT_DENSITY_CGS);
        self.jet_terms.clear();
        self.regions.clear();
        let area = |j: usize| k.area[j].max(MIN_AREA_CM2);
        let mut decayed = 0.0;
        for s in 0..GLOTTIS_STORES {
            let held = self.stores[s];
            if held == 0.0 {
                continue;
            }
            let (section, narrow, length) = store_jet(s, area);
            let kept = jet_kept(held, self.flows[NUM_BRANCH_CURRENTS + section], narrow, length, rho, dt);
            decayed += held - kept;
            self.stores[s] = kept;
        }
        let past = |narrow: f64, wide: f64, recovered: f64| -> (f64, f64, f64) {
            if wide > narrow {
                ((1.0 - recovered) * 0.5 * rho * (1.0 / (narrow * narrow) - 1.0 / (wide * wide)), REATTACHMENT_STEP_HEIGHTS * ((wide / PI).sqrt() - (narrow / PI).sqrt()), narrow)
            } else {
                (0.0, 0.0, narrow)
            }
        };
        let walls_too = self.noise.jets_now().iter().any(|j| j.kind == GLOTTIS_WALL_JET);
        let mut claimed = [0.0; STORES];
        let mut glottis_present = [false; 2];
        for n in 0..self.noise.jets_now().len() {
            let jet = self.noise.jets_now()[n];
            let from = self.regions.len();
            let flow = jet.speed.abs() * jet.area;
            let (reference, glottal) = if jet.kind == GLOTTIS_JET || jet.kind == GLOTTIS_WALL_JET {
                let g = usize::from(jet.kind == GLOTTIS_WALL_JET);
                glottis_present[g] = true;
                let (a1, a2) = (self.openings[0], self.openings[1]);
                let exits = [past(a2, area(tube::FIRST_PHARYNX_SECTION), GLOTTIS_RECOVERY_COEFF), past(a1, area(tube::LAST_TRACHEA_SECTION), TRACT_RECOVERY_COEFF)];
                let (c, length, narrow) = exits[usize::from(jet.speed < 0.0)];
                let scale = if length > 0.0 { length } else { REATTACHMENT_STEP_HEIGHTS * (narrow / PI).sqrt() };
                let s = GLOTTIS_STORES + g;
                let held = self.stores[s];
                let own = (2.0 * held / (rho * narrow * scale)).sqrt();
                let kept = held / (1.0 + dt * (flow / narrow).max(own) / scale);
                decayed += held - kept;
                self.stores[s] = kept;
                self.regions.push((s, 1.0));
                let share = if walls_too { 0.5 } else { 1.0 };
                (share * c * flow * flow * narrow * length, share)
            } else if let Some((first, last, open)) = duct_of(jet.narrowest) {
                let forward = jet.speed >= 0.0 && !draws_in(jet.kind);
                let struck_at = jet.strikes[0].0;
                let past_it = if jet.strike_count > 1 { jet.strikes[1].1 } else { 0.0 };
                let (joins, (farthest, across), end) = if draws_in(jet.kind) {
                    (struck_at.max(first + 1) - 1..jet.narrowest, (struck_at.max(first + 1) - 1, past_it), false)
                } else if !forward {
                    (0..0, (NONE, 0.0), false)
                } else if jet.kind != LIPS_JET && struck_at > jet.narrowest {
                    (jet.narrowest..struck_at + 1, (struck_at, past_it), false)
                } else {
                    (jet.narrowest..last + 1, (last, 0.0), open)
                };
                let mut steady = 0.0;
                for i in joins {
                    let Some(s) = stirred_after(i).filter(|_| draws_in(jet.kind) == (self.flows[NUM_BRANCH_CURRENTS + i] < 0.0)) else { continue };
                    let share = if i == farthest { across } else { 1.0 }.min(1.0 - claimed[s]);
                    if share <= 0.0 {
                        continue;
                    }
                    claimed[s] += share;
                    self.regions.push((s, share));
                    let (au, ad) = (area(i), area(i + 1));
                    if ad != au && (ad > au) == forward {
                        let (narrow, wide) = (au.min(ad), au.max(ad));
                        let room = if forward { k.room[i] } else { 1.0 };
                        let (c, length, _) = past(narrow, wide, given_back(self.borda_carnot, TRACT_RECOVERY_COEFF, room, narrow, wide));
                        steady += share * c * narrow * length;
                    }
                }
                if end {
                    let s = END_STORES + usize::from(first == tube::FIRST_NOSE_SECTION);
                    let share = 1.0 - claimed[s];
                    if share > 0.0 {
                        claimed[s] = 1.0;
                        self.regions.push((s, share));
                        let (_, a, length) = store_jet(s, area);
                        steady += share * 0.5 * rho / (a * a) * a * length;
                    }
                }
                (steady * flow * flow, 0.0)
            } else {
                continue;
            };
            let held = self.regions[from..].iter().fold(0.0, |sum, &(s, share)| sum + share * self.stores[s]);
            let gamma = Strike::new(jet.sample, jet.area, REATTACHMENT_STEP_HEIGHTS, reference, held).gamma;
            let mut strikes = [(NONE, 0.0); 2];
            for (to, &(section, share)) in strikes.iter_mut().zip(&jet.strikes[..jet.strike_count]) {
                *to = (self.first_element[section], share * held);
            }
            if jet.kind == GLOTTIS_WALL_JET {
                strikes[0] = (WITHIN_GLOTTIS, held);
            }
            self.jet_terms.push(JetTerm { kind: jet.kind, gamma, held, strikes, region: (from, self.regions.len()), glottal });
        }
        for g in 0..2 {
            if !glottis_present[g] {
                decayed += self.stores[GLOTTIS_STORES + g];
                self.stores[GLOTTIS_STORES + g] = 0.0;
            }
        }
        decayed
    }

    /**
        This step's jets laid on the elements they strike in (`jets_terms`' terms; a part's own, on several cores:
        `owned`), last step's cleared: an element struck by several, as the lips by what comes from between them and by what
        the tongue sends there, takes them all. Within the glottis one alone strikes, the walls'. */
    pub(crate) fn jets_strike(&mut self, terms: &[JetTerm], owned: impl Fn(usize) -> bool) {
        for n in 0..self.struck_list.len() {
            self.strike[self.struck_list[n]] = [0.0; PAIR];
        }
        self.struck_list.clear();
        self.glottis_strike = Strike::default();
        for (e, strike) in terms.iter().flat_map(JetTerm::strikes).filter_map(|(_, e, strike)| owned(e).then_some((e, strike))) {
            if e == WITHIN_GLOTTIS {
                self.glottis_strike = strike;
                continue;
            }
            if self.strike[e] == [0.0; PAIR] {
                self.struck_list.push(e);
            }
            let (resists, pushes) = strike.terms(self.time_step);
            self.strike[e][0] += resists;
            self.strike[e][1] += pushes;
        }
    }

    /// This step's jets laid and struck, on one core (`jets_terms`, `jets_strike`). -> what of their turbulence decayed (erg).
    pub(super) fn lay_jets(&mut self, k: &TubeCoefficients) -> f64 {
        let decayed = self.jets_terms(k);
        let terms = std::mem::take(&mut self.jet_terms);
        self.jets_strike(&terms, |_| true);
        self.jet_terms = terms;
        decayed
    }

    /**
        What the strikes did, for `jets_settle`: by the jet's kind, each of its two strikes in an element of the
        caller's (`owned`), whether it was made (1) and the energy its share holds after the step: by the element's mean flow
        over it, and by how far its square lies about that in the mean over the step's stages (`flowed`; the glottis's
        edge's own flow within it). */
    pub(crate) fn jets_struck(&self, terms: &[JetTerm], owned: impl Fn(usize) -> bool, flowed: impl Fn(usize) -> [f64; PAIR]) -> [[f64; QUADRUPLE]; JET_KINDS] {
        let mut struck = [[0.0; 4]; JET_KINDS];
        for t in terms {
            for (i, e, strike) in t.strikes().filter(|&(_, e, _)| owned(e)) {
                let [mean, apart] = if e == WITHIN_GLOTTIS { [self.um[self.glottis_edge], 0.0] } else { flowed(e) };
                struck[t.kind][2 * i] = 1.0;
                struck[t.kind][2 * i + 1] = strike.after(mean, self.time_step) + TWO * strike.held * (strike.gamma * self.time_step).powi(2) * apart;
            }
        }
        struck
    }

    /// An element's mean flow over the step just taken, its square about that none: a step of one stage's (`jets_struck`).
    pub(crate) fn element_flowed(&self, e: usize) -> [f64; PAIR] {
        [HALF * (self.um[2 * e] + self.um[2 * e + 1]), 0.0]
    }

    /**
        What a join's or an end's store was fed over the step (erg; `s` one of theirs): a stirred join's, its own jet's
        loss as its narrower side's element's step booked it -- c |m| m^2 dt on that element's centred mean flow (a
        radiating element's as `radiate` took it), where the flow issued from that side --; an open end's, the flow
        out's loss into the open air. Nothing where `lay` laid it no loss (on several cores: where the join's narrower
        side is another part's). */
    pub(crate) fn store_fed(&self, s: usize) -> f64 {
        let dt = self.time_step;
        if s >= END_STORES {
            let w = s - END_STORES;
            let (flow, outward) = self.end_flow[w];
            return if outward { dt * self.end_c[w] * flow } else { 0.0 };
        }
        let (e, forward, lost) = self.stir_lost[s];
        if lost == 0.0 {
            return 0.0;
        }
        if let Some(w) = self.radiating.iter().position(|&(r, _)| r == e) {
            let (flow, outward) = self.end_flow[w];
            return if outward == forward { dt * lost * flow } else { 0.0 };
        }
        let mean = 0.5 * (self.um[2 * e] + self.um[2 * e + 1]);
        if forward == (mean >= 0.0) {
            dt * lost * mean.abs() * mean * mean
        } else {
            0.0
        }
    }

    /**
        The jets' turbulence after a step (step_laid's; on several cores the main thread's, from what every part's step
        did): each jet's stores as its strikes left them -- all it drew on by the share of their energy its strikes
        kept (`struck`, as `jets_struck` gives it; a share whose strike was not made keeps its own) -- then each store
        fed what its jet's loss took (`fed`, erg, by store; a glottis's jet its share of what the glottis's edge's jet
        lost, `glottis`). -> all that was fed (erg). */
    /* A jet claims a disjoint fraction of a store at the start of the step.
    Sum those fractions' changes before touching the store. Multiplication
    in sequence would let a later jet act on another one's remainder. */
    pub(crate) fn jets_settle(&mut self, struck: &[[f64; 4]; JET_KINDS], fed: &mut [f64; STORES], glottis: f64) -> f64 {
        let mut remaining = [1.0; STORES];
        for n in 0..self.jet_terms.len() {
            let t = self.jet_terms[n];
            let s = struck[t.kind];
            if t.held > 0.0 && (s[0] != 0.0 || s[2] != 0.0) {
                let after = |i: usize| if s[2 * i] != 0.0 { s[2 * i + 1] } else { t.strikes[i].1 };
                let kept = (after(0) + after(1)) / t.held;
                for r in t.region.0..t.region.1 {
                    let (s, share) = self.regions[r];
                    if share == 1.0 {
                        remaining[s] = kept;
                    } else {
                        remaining[s] += share * (kept - 1.0);
                    }
                }
            }
            if t.glottal > 0.0 {
                fed[self.regions[t.region.0].0] += t.glottal * glottis;
            }
        }
        let mut total = 0.0;
        for ((k, &f), fraction) in self.stores.iter_mut().zip(fed.iter()).zip(remaining) {
            *k = *k * fraction + f;
            total += f;
        }
        if let Some(samples) = &mut self.trace.2 {
            let mut sample = JetSources {
                glottal_supply: fed[GLOTTIS_STORES..].iter().sum(),
                duct_supply: fed[..GLOTTIS_STORES].iter().sum(),
                ..JetSources::default()
            };
            sample.note(&self.jet_terms, struck, self.time_step);
            samples.push(sample);
        }
        total
    }

    /**
        What the glottis's edge's jet lost over the step it has just taken (erg), where its own step is the plain
        one: its joins' losses on its centred flow. */
    pub(crate) fn glottis_jet_lost(&self) -> f64 {
        let g = self.glottis_edge;
        let um = self.um[g];
        self.time_step * if um >= 0.0 { self.cpos[g] } else { self.cneg[g] } * um.abs() * um * um
    }

    /**
        The glottis's edge for a step (`lay`'s, on one core and on several): its two sections' inertance and 2.4's
        viscous law; and what its jet loses over its three joins (the trachea's last section into the lower, the
        lower into the upper, the upper into the pharynx), the flow's way: nothing where it narrows, what 2.4 does not
        recover where it widens (its glottis's 0.2 recovered past the glottal sections, its tract's 0.5 into the
        trachea) -- a quadratic resistance whichever way the flow goes, never a supply. And the terms as far as each
        section's middle, where the folds' masses take their pressures (glottis_split): the losses passed on the way
        there, and that section's own dynamic pressure, which the pressure on its walls is less by. */
    /*
        (to the lower section's middle: half its length, and the join from the trachea passed; to the upper's: the
        lower whole, half the upper, and the join between them passed too. Each a coefficient of the flow squared
        for the flow up and for the flow down, by which the pressure there is under the node's below: up, the
        losses passed coming up and the section's own dynamic pressure; down, the pressure the flow has yet to
        lose going down, given back, and its own dynamic pressure taken as before) */
    fn lay_glottis(&mut self, [below, above]: [f64; PAIR]) {
        let rho = AMBIENT_DENSITY_CGS;
        let ((l1, l2), (a1, a2)) = ((self.glottis.0[0], self.glottis.0[1]), (self.glottis.1[0], self.glottis.1[1]));
        let g = self.glottis_edge;
        self.mu[g] = rho * (l1 / a1 + l2 / a2);
        self.shared = if self.implicit_glottis { SHARED_COMPLIANCE * self.time_step * self.time_step / self.mu[g] } else { 0.0 };
        self.r[g] = l1 * viscous_per_length(a1) + l2 * viscous_per_length(a2);
        self.cpos[g] = 0.5 * rho * (lost_term(below, a1, TRACT_RECOVERY_COEFF) + lost_term(a1, a2, GLOTTIS_RECOVERY_COEFF) + lost_term(a2, above, GLOTTIS_RECOVERY_COEFF));
        self.cneg[g] = 0.5 * rho * (lost_term(above, a2, GLOTTIS_RECOVERY_COEFF) + lost_term(a2, a1, GLOTTIS_RECOVERY_COEFF) + lost_term(a1, below, TRACT_RECOVERY_COEFF));
        let (up_into_lower, down_from_lower) = (lost_term(below, a1, TRACT_RECOVERY_COEFF), lost_term(a1, below, TRACT_RECOVERY_COEFF));
        let (up_into_upper, down_from_upper) = (lost_term(a1, a2, GLOTTIS_RECOVERY_COEFF), lost_term(a2, a1, GLOTTIS_RECOVERY_COEFF));
        let lower = [rho * 0.5 * l1 / a1, 0.5 * l1 * viscous_per_length(a1), 0.5 * rho * (up_into_lower + 1.0 / (a1 * a1)), 0.5 * rho * (down_from_lower - 1.0 / (a1 * a1))];
        let upper = [
            lower[0] + rho * 0.5 * (l1 / a1 + l2 / a2),
            lower[1] + 0.5 * (l1 * viscous_per_length(a1) + l2 * viscous_per_length(a2)),
            0.5 * rho * (up_into_lower + up_into_upper + 1.0 / (a2 * a2)),
            0.5 * rho * (down_from_lower + down_from_upper - 1.0 / (a2 * a2)),
        ];
        self.glottis_split = [lower, upper];
        self.glottis_beside = [below, above];
    }

    /**
        The pressures about the folds (dPa), as the masses of a triangular glottis take them (2.4's four sections': the
        trachea's last, the glottis's lower and upper, the pharynx's first). VocalFork's glottis is one edge, without
        nodes of its own: the pressure at each of its sections' middles is what the edge's own equation, as the last step
        solved it, has there -- the pressure it took at the node below (its corrected pressure), less its inertance
        times the flow's change over the step, its viscous resistance and its Bernoulli drops on the step's centred flow,
        each as far as there (the drops' way the flow's: for a flow down, those it passes coming down, which give the
        pressure back as it widens into the trachea); all of the step's middle, as the equation is, never a flow of one
        time over an area of another. 2.4's network holds a pressure in each section, laid by the same terms; checked
        against it by examples/v24_glottis_pressures.rs (research/VOCALWIND_DEEPER_MODELS.md, 1.3). */
    /*
        (the step's flow at its start and its end are 2 um - u and u)

        (the two sections beside the glottis: their pressure on a wall less their own flow's dynamic pressure, as
        the glottis's two are -- a node's pressure being its flow's total pressure) */
    pub fn glottis_pressures(&self) -> [f64; 4] {
        let g = self.glottis_edge;
        let (u, um) = (self.u[g], self.um[g]);
        let rate = 2.0 * (u - um) / self.time_step;
        let below = self.pt[self.trachea_top];
        let at = |s: &[f64; 4]| below - s[0] * rate - s[1] * um - if um >= 0.0 { s[2] } else { s[3] } * um.abs() * um;
        let beside = |i: usize, area: f64| self.section_pressure(i) - 0.5 * AMBIENT_DENSITY_CGS * (um / area) * (um / area);
        [beside(tube::LAST_TRACHEA_SECTION, self.glottis_beside[0]), at(&self.glottis_split[0]), at(&self.glottis_split[1]), beside(tube::FIRST_PHARYNX_SECTION, self.glottis_beside[1])]
    }

    /**
        An edge's viscous branches (viscous_layer) this step: their resistance, centred as the edge's own
        (sum_i r_i kappa_i, kappa_i = (l_i/dt) / (l_i/dt + r_i/2)), and what their last flows add to its drive. */
    #[inline(always)]
    fn viscous_terms(&self, e: usize) -> (f64, f64) {
        let b = &self.branches[e / 2];
        if self.branch_flow {
            (b.psi, branches_drive_flow(&b.rk, &self.vflow[e]))
        } else {
            (b.psi, branches_drive(&b.rk, &self.vmom[e], &b.l))
        }
    }

    /**
        An edge's viscous branches stepped from its centred flow `um` (l_i dv_i/dt = r_i (um - v_i), centred): the
        losses they took over the step, over dt (each r_i (um - mean v_i)^2), where `LOSS` asks for them (0 where not). */
    #[inline(always)]
    fn viscous_step<const LOSS: bool>(&mut self, e: usize, um: f64) -> f64 {
        let b = &self.branches[e / 2];
        if self.branch_flow {
            branches_step_flow::<LOSS>(um, &b.r, &b.low_over_high, &b.r_over_high, &mut self.vflow[e])
        } else {
            branches_step::<LOSS>(um, &b.r, &b.l, &b.low, &b.high, &mut self.vmom[e], &mut self.vflow[e])
        }
    }

    /**
        What the thermal branches answer this step from the charges they hold: each share's h (its flux for the pressure
        v it sees is y v + h, h = -y (P0 + sum_i gh_i P_i / Gh)) and each node's, its shares' sum. */
    fn thermal_answers(&mut self) {
        self.node_h.iter_mut().for_each(|x| *x = 0.0);
        for (e, el) in self.elements.iter().enumerate() {
            for m in 0..3 {
                let share = 3 * e + m;
                let y = self.ty[share];
                if y == 0.0 {
                    continue;
                }
                let mut held = 0.0;
                for i in 0..DIFFUSIVE_N {
                    held += self.tgh[share][i] * self.ts[share][1 + i] / self.tci[share][1 + i];
                }
                self.th[share] = -y * (self.ts[share][0] / self.tci[share][0] + held / self.tsum[share]);
                self.node_h[el.nodes[m]] += self.th[share];
            }
        }
    }

    /**
        The thermal branches stepped by the implicit midpoint from the pressure each node's see, the mean of its
        corrected pressure at the step's start (`pt_start`) and end (`pt`): each share's flux q = y v + h charges its
        c_0, whose mean pressure P0m = P0 + dt q / 2c_0 leaves v - P0m across its conductance and its branches, each
        taking gh_i (v - P0m - P_i). Each node's flux (`node_flux`); the losses over the step, over dt
        (g_0 (v - P0m)^2 + sum q_i^2 / g_i), where `counted` (the account's: nothing else reads them, and an account
        begun on a model already stepping begins with this step's). */
    fn thermal_step(&mut self, counted: bool) -> f64 {
        let dt = self.time_step;
        self.ts_prev.copy_from_slice(&self.ts);
        self.node_flux.iter_mut().for_each(|x| *x = 0.0);
        let mut lost = 0.0;
        for (e, el) in self.elements.iter().enumerate() {
            for m in 0..3 {
                let share = 3 * e + m;
                let (c0, unit, y) = (self.tc0[share], self.tunit[share], self.ty[share]);
                if y == 0.0 {
                    continue;
                }
                let node = el.nodes[m];
                let v = 0.5 * (self.pt_start[node] + self.pt[node]);
                let q = y * v + self.th[share];
                let across = v - (self.ts[share][0] / c0 + 0.5 * dt * q / c0);
                if counted {
                    lost += unit * DIFFUSIVE_A0 * across * across;
                }
                self.ts[share][0] += dt * q;
                for i in 0..DIFFUSIVE_N {
                    let qi = self.tgh[share][i] * (across - self.ts[share][1 + i] / self.tci[share][1 + i]);
                    if counted {
                        lost += qi * qi * DIFFUSIVE_B[i] / (unit * DIFFUSIVE_A[i]);
                    }
                    self.ts[share][1 + i] += dt * qi;
                }
                self.node_flux[node] += q;
            }
        }
        lost
    }

    /// The thermal branches' storage for the charges they carry, at the compliances now (sum of charge^2 / 2 compliance).
    fn thermal_stored(&self, charges: &[[f64; THERMAL_N]]) -> f64 {
        let mut stored = 0.0;
        for share in 0..charges.len() {
            if self.ty[share] == 0.0 {
                continue;
            }
            for j in 0..THERMAL_N {
                stored += 0.5 * charges[share][j] * charges[share][j] / self.tci[share][j];
            }
        }
        stored
    }

    /**
        An end's radiation, solved with the last element's two flows (its end node holding no air): with d the element's
        coupling to its end, the end's pressure is R (d.u - u_L) (Kirchhoff's law: what the element sends out, the
        resistance and the inductance take), so that, centred,
          (2M_k/dt + R_k) u_k + R d_k (d.u - u_L) = 2M_k u_k-/dt - f_k     (the element's two)
          2L/dt u_L - R (d.u - u_L) = 2L u_L-/dt                           (the inductance)
        -- the resistance R [d; -1][d; -1]^T, symmetric and never negative: it only takes. The element's quadratic
        losses (its joins', and its jet's into the open air) are taken on its last flow's size (positive, so taking
        too). -> the losses (a step's, over dt). */
    /*
        (a jet's turbulence striking here, as an element's own step takes it (`Strike`): its push on the mean, half
        in each of the element's rows)

        (the joins' loss on the mean: c |m-| (u_0 + u_1) / 4 in each of the element's rows)

        (Gaussian elimination; the matrix symmetric and positive definite)

        (its losses' flow factor, for the turbulence they feed: `store_fed`) */
    fn radiate(&mut self, w: usize) -> f64 {
        let dt = self.time_step;
        let (e, _) = self.radiating[w];
        let viscous = self.viscous_layer;
        let idx = [2 * e, 2 * e + 1, self.radiation[w]];
        let res = self.resistance[w];
        let d = [D[0][2], D[1][2], -1.0];
        let mut a = [[0.0; 3]; 3];
        let mut b = [0.0; 3];
        let mut damping = [0.0; 3];
        let last_mean = 0.5 * (self.u[idx[0]] + self.u[idx[1]]);
        let joined = if last_mean >= 0.0 { self.jpos[e] } else { self.jneg[e] } * last_mean.abs();
        let [resists, pushes] = self.strike[e];
        for i in 0..3 {
            let (m, u0) = (self.mu[idx[i]], self.u[idx[i]]);
            let mut psi = 0.0;
            if i < 2 {
                let c = if u0 >= 0.0 { self.cpos[idx[i]] } else { self.cneg[idx[i]] };
                damping[i] = self.r[idx[i]] + c * u0.abs();
                b[i] = 2.0 * m * u0 / dt - self.force[idx[i]];
                if viscous {
                    let (p, drive) = self.viscous_terms(idx[i]);
                    psi = p;
                    b[i] += drive;
                }
                b[i] -= HALF * pushes;
            } else {
                b[i] = 2.0 * m * u0 / dt;
            }
            for j in 0..3 {
                a[i][j] = res * d[i] * d[j];
                if i < 2 && j < 2 {
                    a[i][j] += 0.25 * joined;
                    a[i][j] += HALF * resists;
                }
            }
            a[i][i] += 2.0 * m / dt + damping[i] + psi;
        }
        for col in 0..3 {
            for row in col + 1..3 {
                let f = a[row][col] / a[col][col];
                for k in col..3 {
                    a[row][k] -= f * a[col][k];
                }
                b[row] -= f * b[col];
            }
        }
        let mut um = [0.0; 3];
        for row in (0..3).rev() {
            let mut x = b[row];
            for k in row + 1..3 {
                x -= a[row][k] * um[k];
            }
            um[row] = x / a[row][row];
        }
        let through = d[0] * um[0] + d[1] * um[1] - um[2];
        self.end_pressure[w] = res * through;
        let mean = 0.5 * (um[0] + um[1]);
        self.end_flow[w] = (last_mean.abs() * mean * mean, last_mean >= 0.0);
        let mut losses = res * through * through + joined * mean * mean;
        for i in 0..3 {
            let u1 = 2.0 * um[i] - self.u[idx[i]];
            self.um[idx[i]] = um[i];
            self.u[idx[i]] = u1;
            self.pi[idx[i]] = self.mu[idx[i]] * u1;
            losses += damping[i] * um[i] * um[i];
            if i < 2 && viscous {
                losses += self.viscous_step::<true>(idx[i], um[i]);
            }
        }
        losses
    }

    /**
        B x: each edge's drive from the nodes' pressures `x` (an element's flow node, sum_m D[k][m] x_m; a lumped edge,
        its target's less its source's). */
    // (a wall: its own node's less its acoustic node's)
    fn apply_b(elements: &[Element], edges: &[Edge], walls: &Walls, fe: usize, x: &[f64], out: &mut [f64]) {
        let (flows, lumped) = out.split_at_mut(fe);
        for (out, el) in flows.chunks_exact_mut(2).zip(elements) {
            let [a, b, c] = el.nodes;
            let (xa, xb, xc) = (x[a], x[b], x[c]);
            for q in 0..2 {
                out[q] = D[q][0] * xa + D[q][1] * xb + D[q][2] * xc;
            }
        }
        let (lumped, wall_edges) = lumped.split_at_mut(walls.first);
        for (out, edge) in lumped.iter_mut().zip(edges) {
            *out = if edge.to == ATMOSPHERE { 0.0 } else { x[edge.to] } - x[edge.from];
        }
        for ((out, &from), &own) in wall_edges.iter_mut().zip(&walls.from).zip(&x[walls.acoustic..]) {
            *out = own - x[from];
        }
    }

    /// B^T y: each node's net inflow from the edges' flows `y`.
    /*
        (the walls, last as their edges are: each takes its flow from its acoustic node, and is the whole inflow of
        its own node, there added to 0 as every node's inflow is) */
    fn apply_bt(elements: &[Element], edges: &[Edge], walls: &Walls, fe: usize, y: &[f64], out: &mut [f64]) {
        let (out, wall_nodes) = out.split_at_mut(walls.acoustic);
        out.iter_mut().for_each(|x| *x = 0.0);
        for (e, el) in elements.iter().enumerate() {
            let (y0, y1) = (y[2 * e], y[2 * e + 1]);
            for m in 0..3 {
                out[el.nodes[m]] += D[0][m] * y0 + D[1][m] * y1;
            }
        }
        for (i, edge) in edges[..walls.first].iter().enumerate() {
            out[edge.from] -= y[fe + i];
            if edge.to != ATMOSPHERE {
                out[edge.to] += y[fe + i];
            }
        }
        for ((own, &from), &yw) in wall_nodes.iter_mut().zip(&walls.from).zip(&y[fe + walls.first..]) {
            out[from] -= yw;
            *own = 0.0 + yw;
        }
    }

    /**
        The pressures `x` corrected to fourth order in time: x - dt^2/12 D^-1 B^T M_u^-1 B x (the lungs' left out), D each
        node's implicit compliance (`own`: its M_p, with its thermal branches' dt y / 2 where it has them). */
    // (the glottis's two nodes together, where they share a compliance: the correction divides by theirs with it)
    fn correct(&mut self, from_q: bool) {
        let dt = self.time_step;
        let (q, mp) = (if from_q { &self.q } else { &self.q_prev }, &self.mp);
        for ((p, &q), &mp) in self.p.iter_mut().zip(q).zip(mp) {
            *p = q / mp;
        }
        self.p[LUNGS] = 0.0;
        for &(_, end) in &self.radiating {
            self.p[end] = 0.0;
        }
        Self::apply_b(&self.elements, &self.edges, &self.walls, self.fe_edges, &self.p, &mut self.tmp);
        for (t, &mu) in self.tmp.iter_mut().zip(&self.mu) {
            *t /= mu;
        }
        Self::apply_bt(&self.elements, &self.edges, &self.walls, self.fe_edges, &self.tmp, &mut self.acc);
        for (((pt, &p), &acc), &own) in self.pt.iter_mut().zip(&self.p).zip(&self.acc).zip(&self.own) {
            *pt = p - dt * dt / 12.0 * acc / own;
        }
        if self.shared > 0.0 {
            let (a, b) = (self.trachea_top, self.pharynx_bottom);
            let [xa, xb] = self.with_shared([self.acc[a], self.acc[b]]);
            self.pt[a] = self.p[a] - dt * dt / 12.0 * xa;
            self.pt[b] = self.p[b] - dt * dt / 12.0 * xb;
        }
        for &(_, end) in &self.radiating {
            self.pt[end] = 0.0;
        }
    }

    /**
        The glottis's two nodes' implicit compliances with the one they share (`shared`), inverted on what each would
        take alone: [below, above] -> the change of each one's pressure. (D_a + s, -s; -s, D_b + s) x = y. */
    fn with_shared(&self, [ya, yb]: [f64; 2]) -> [f64; 2] {
        let (da, db, s) = (self.own[self.trachea_top], self.own[self.pharynx_bottom], self.shared);
        let det = da * db + s * (da + db);
        [((db + s) * ya + s * yb) / det, (s * ya + (da + s) * yb) / det]
    }

    /**
        The energy E^(n-1/2) at the masses now: 1/2 U.M_u.U + 1/2 P^n.W.P^(n-1), W = D - dt^2/12 G (D each node's implicit
        compliance: M_p but where it has thermal branches); with the boundary layer, its viscous branches' kinetic
        energy, and its thermal branches' part (research/VOCALWIND_BOUNDARY_LAYER.md, E_F): their storage, the mean of
        now and a step before, less 1/2 Pt^n.(dt y / 2) Pt^(n-1) and dt/4 (Pt^n - Pt^(n-1)).q, Pt the corrected pressures
        and q the flux the branches last took. */
    /*
        (the corrected pressures now, kept in `pt_start` while those of a step before are made)

        (the compliance the glottis's two nodes share: the pressure across the edge now times its corrected one a
        step before, as each node's own compliance takes its pressure now times its corrected one before)

        (and the jets' turbulence; less what the held nodes' compliance holds of itself; and what the air cut off
        beside contacts holds) */
    fn energy(&mut self) -> f64 {
        let dt = self.time_step;
        let mut kinetic: f64 = self.pi.iter().zip(&self.mu).map(|(p, m)| 0.5 * p * p / m).sum();
        if self.viscous_layer {
            for e in 0..self.fe_edges {
                let (b, mom, v) = (&self.branches[e / 2], &self.vmom[e], &self.vflow[e]);
                kinetic += if self.branch_flow {
                    (0..DIFFUSIVE_N).map(|i| 0.5 * b.l[i] * v[i] * v[i]).sum::<f64>()
                } else {
                    (0..DIFFUSIVE_N).map(|i| 0.5 * mom[i] * mom[i] / b.l[i]).sum::<f64>()
                };
            }
        }
        let mut potential = 0.0;
        let thermal = self.thermal_live();
        if thermal {
            kinetic += 0.5 * (self.thermal_stored(&self.ts) + self.thermal_stored(&self.ts_prev));
            self.correct(true);
            self.pt_start.copy_from_slice(&self.pt);
        }
        self.correct(false);
        for n in 1..self.q.len() {
            potential += 0.5 * (self.q[n] / self.mp[n]) * self.own[n] * self.pt[n];
            if thermal {
                let now = self.pt_start[n];
                potential -= 0.25 * dt * self.node_y[n] * now * self.pt[n] + 0.25 * dt * (now - self.pt[n]) * self.node_flux[n];
            }
        }
        if self.shared > 0.0 {
            let (a, b) = (self.trachea_top, self.pharynx_bottom);
            potential += 0.5 * self.shared * (self.q[b] / self.mp[b] - self.q[a] / self.mp[a]) * (self.pt[b] - self.pt[a]);
        }
        kinetic + potential + self.stores.iter().sum::<f64>() - self.held_offset() + self.cut_holds()
    }


    /// One step from its tube's coefficients (the glottis's sections and the lungs' pressure set): the flows radiated.
    // (`lay`'s two parts, each counted on a sampled step where built to count: src/tally.rs)
    pub fn proceed_time_step_with(&mut self, k: &TubeCoefficients) -> Radiated {
        if self.is_sampled() {
            self.begin_sampled(k);
            return self.end_sampled(k);
        }
        let dt = self.time_step;
        let monitor = self.account.is_some();
        let before = if monitor && self.started { self.energy() } else { 0.0 };
        if let Some(probe) = self.probe.as_mut() {
            self.injected = probe.next(dt);
        }
        let counted = Bracket::begin();
        self.lay_tract(k);
        counted.end(Piece::LayTract, 0);
        let counted = Bracket::begin();
        self.lay_rest(k, Some(k));
        counted.end(Piece::LayRest, 0);
        self.step_laid(k, before)
    }

    /**
        A step begun for folds stepped as one body with the air (research/VOCALWIND_DEEPER_MODELS.md, 1.10, *The
        exchange made exact*): the tract laid, the glottis's edge not yet, and what the folds' step needs of the air
        as it stands (`GlottisAir`). The folds take their step from it; their glottis's sections at the middle of
        their move are then set (set_glottis_sections) and the step ended (`end_exchange`). The edge's momentum is
        held as its inertance changes (the air's velocity standing), which is what makes the air's energy a function
        of the folds' place; with the thermal half of the boundary layer, its part as the corrected pressures at the two
        nodes move with the edge's inertance (`GlottisAir::heat`). */
    /*
        (the noise stepped now, from the last step's flows and the glottis as last laid, a step behind where
        `lay` steps it, and its jets laid with it: the walls' noise pushes within the glottis, on the flow the folds'
        step finds)

        (the correction's terms at the glottis's two nodes with the edge as last laid, and its own part taken out) */
    pub fn begin_exchange(&mut self, k: &TubeCoefficients) -> GlottisAir {
        if self.is_sampled() {
            return self.begin_sampled(k);
        }
        let dt = self.time_step;
        let monitor = self.account.is_some();
        self.exchange_before = if monitor && self.started { self.energy() } else { 0.0 };
        if let Some(probe) = self.probe.as_mut() {
            self.injected = probe.next(dt);
        }
        self.lay_tract(k);
        self.noise.step_noise(k);
        self.jets_decayed = Some(self.lay_jets(k));
        self.correct(true);
        let (a, b, g) = (self.trachea_top, self.pharynx_bottom, self.glottis_edge);
        let (w, d) = (1.0 / self.mu[g], self.p[b] - self.p[a]);
        let thermal = self.thermal_live();
        let mut air = GlottisAir {
            dt,
            own: [self.own[a], self.own[b]],
            now: [self.p[a], self.p[b]],
            changed: (self.q[b] - self.q_prev[b]) / self.mp[b] - (self.q[a] - self.q_prev[a]) / self.mp[a],
            rest: [self.acc[a] + w * d, self.acc[b] - w * d],
            momentum: self.pi[g],
            share: if self.implicit_glottis { SHARED_COMPLIANCE } else { 0.0 },
            laid: w,
            moved: self.shared_moved,
            beside: facing(k)[0],
            recovered: [TRACT_RECOVERY_COEFF, GLOTTIS_RECOVERY_COEFF],
            thermal: if thermal { [self.node_y[a], self.node_y[b]] } else { [0.0; 2] },
            taken: if thermal { self.glottis_taken } else { [0.0; 2] },
            warmed: 0.0,
            struck: on_an_edge(self.glottis_strike, dt),
            nodes: None,
        };
        air.warmed = air.heat(air.corrected(w));
        air
    }

    /**
        The step `begin_exchange` began, ended: the glottis's edge laid from its sections as the folds have set them,
        the air they displaced over the step taken from the node below and the node above (`sunk`, cm^3), the edge's
        own step as the folds' step made it (`edge`), and the step taken. `books`: the folds' own energy now, what
        their damping took, what the muscles gave the folds and through them the air, what the air gave the folds,
        including work left by the nonlinear iteration, then that work separately, what the edge's losses took
        beyond the air's side of them, and what the squeezed
        air took as it was laid again, this step (erg) -- into the account, where one is kept. */
    /*
        (the noise stepped already, as the step began)

        (what the air's volumes and geometry gave this step beyond what the folds took of it, the edge's
        losses took through the folds' walls, and the muscles gave through them: the tract's own) */
    pub fn end_exchange(&mut self, k: &TubeCoefficients, sunk: [f64; 2], edge: GlottisStep, books: [f64; 8]) -> Radiated {
        self.exchange_sunk = Some(sunk);
        self.exchange_edge = Some(edge);
        let kept = self.account.as_ref().map(|a| (a.volumes, a.geometry));
        let radiated = if self.is_sampled() {
            self.end_sampled(k)
        } else {
            self.lay_rest(k, None);
            self.step_laid(k, self.exchange_before)
        };
        if let (Some(a), Some((volumes, geometry))) = (self.account.as_mut(), kept) {
            let [folds, lost, onto_folds, onto_air, exchanged, residual, lost_beyond, escaped] = books;
            let exchanged = exchanged - residual;
            let tract = a.volumes - volumes + a.geometry - geometry + exchanged + lost_beyond - onto_air;
            a.folds_residual += residual;
            a.positive_folds_residual += residual.max(0.);
            a.losses += lost_beyond;
            a.folds = folds;
            a.folds_lost += lost;
            a.muscles += onto_folds + onto_air;
            a.exchanged += exchanged;
            a.worst_folds_residual = a.worst_folds_residual.max(residual.abs());
            a.escaped += escaped;
            a.escaped_least = a.escaped_least.min(escaped);
            a.tract += tract;
            a.tract_most = a.tract_most.max(tract.abs());
            a.peak = a.peak.max((a.energy + folds).abs());
        }
        radiated
    }

    /**
        The flow at `i` of what the noise takes (`flows`, tds::TAKEN_FLOWS), cm^3/s: below NUM_SECTIONS, 2.4's branch
        current into that section -- its first element's mean, the glottis's into the glottis's sections and the
        pharynx, a sinus's its neck's --; then the radiation's, the resistance's and the inductance's at the mouth, then
        at the nostrils; then, from NUM_BRANCH_CURRENTS, each section's flow out through its exit face -- its last
        element's flux to its end node, as the radiation takes the lips' and the nostrils' (`D`), the glottis's sections
        the glottis's, a sinus its neck's: the air that passes through the section, its jets' speed over its area.
        (2.4's speed out of a section is its branch current out, the flow through its face; the branch current into the
        next section is its first element's mean here, which at a closure is the air the closing walls and the
        junction's node give up, not the air through the shut section.) */
    pub(crate) fn current(&self, i: usize) -> f64 {
        let glottis = |s: usize| s == tube::LOWER_GLOTTIS_SECTION || s == tube::UPPER_GLOTTIS_SECTION;
        if i >= NUM_BRANCH_CURRENTS {
            let s = i - NUM_BRANCH_CURRENTS;
            if glottis(s) {
                self.u[self.glottis_edge]
            } else if s >= tube::FIRST_SINUS_SECTION {
                self.u[self.neck[s - tube::FIRST_SINUS_SECTION]]
            } else {
                let e = 2 * self.last_element[s];
                D[0][2] * self.u[e] + D[1][2] * self.u[e + 1]
            }
        } else if i < NUM_SECTIONS {
            if glottis(i) || i == tube::FIRST_PHARYNX_SECTION {
                self.u[self.glottis_edge]
            } else if i >= tube::FIRST_SINUS_SECTION {
                self.u[self.neck[i - tube::FIRST_SINUS_SECTION]]
            } else {
                let e = 2 * self.first_element[i];
                0.5 * (self.u[e] + self.u[e + 1])
            }
        } else {
            let w = (i - NUM_SECTIONS) / 2;
            if (i - NUM_SECTIONS) % 2 == 0 {
                self.current(NUM_BRANCH_CURRENTS + [tube::LAST_MOUTH_SECTION, tube::LAST_NOSE_SECTION][w]) - self.u[self.radiation[w]]
            } else {
                self.u[self.radiation[w]]
            }
        }
    }

    /// All of `current` for a serial step. Each duct section gives its branch and its exit together.
    fn collect_flows(&mut self) {
        let (branch, out) = self.flows.split_at_mut(NUM_BRANCH_CURRENTS);
        let pairs = self.u.as_chunks::<PAIR>().0;
        let trachea = tube::FIRST_TRACHEA_SECTION..tube::FIRST_GLOTTIS_SECTION;
        let ducts = tube::FIRST_PHARYNX_SECTION..tube::FIRST_SINUS_SECTION;
        for s in trachea.chain(ducts) {
            let [a, b] = pairs[self.first_element[s]];
            let [c, d] = pairs[self.last_element[s]];
            branch[s] = HALF * (a + b);
            out[s] = D[0][2] * c + D[1][2] * d;
        }
        let glottis = self.u[self.glottis_edge];
        branch[tube::FIRST_GLOTTIS_SECTION..=tube::FIRST_PHARYNX_SECTION].fill(glottis);
        out[tube::FIRST_GLOTTIS_SECTION..tube::FIRST_PHARYNX_SECTION].fill(glottis);
        for (s, &neck) in (tube::FIRST_SINUS_SECTION..NUM_SECTIONS).zip(&self.neck) {
            (branch[s], out[s]) = (self.u[neck], self.u[neck]);
        }
        for (w, end) in [tube::LAST_MOUTH_SECTION, tube::LAST_NOSE_SECTION].into_iter().enumerate() {
            let flow = self.u[self.radiation[w]];
            let i = NUM_SECTIONS + PAIR * w;
            (branch[i], branch[i + 1]) = (out[end] - flow, flow);
        }
    }

    /**
        The air's velocity held where element `el` was laid anew (`held_by`): its momenta by its stretch, its viscous
        branches' flows by its widening and their momenta those flows' on the branches as now laid; and where a
        contact cut some of its passage off, the thermal layer's charges gone with the air they lay in. */
    fn hold_air(&mut self, el: usize) {
        self.relaid[el] = false;
        let [stretch, widening, moving, kept] = self.held_by[el];
        for e in [2 * el, PAIR * el + 1] {
            self.pi[e] *= stretch * moving;
            if self.viscous_layer {
                for i in 0..DIFFUSIVE_N {
                    self.vflow[e][i] *= widening * moving;
                    self.vmom[e][i] = self.branches[el].l[i] * self.vflow[e][i];
                }
            }
        }
        if kept != 1.0 {
            for share in 3 * el..TRIPLE * el + TRIPLE {
                for level in [&mut self.ts[share], &mut self.ts_prev[share]] {
                    level.iter_mut().for_each(|charge| *charge *= kept);
                }
            }
        }
    }

    /**
        A step once laid: the momenta held or put back, the pressures corrected, the flows and the contents stepped,
        the account kept; `before` the energy before it was laid. */
    /*
        (its parts each counted on a sampled step, where built to count: src/tally.rs)

        (the glottis's edge's momentum stands as it is where it is laid anew: its velocity held too)

        (an element shorter than the step carries is refused before it is stepped: its energy would no longer
        be bounded below, and what follows no longer the model's)

        The jets' turbulence for the step (`jets_terms`, from the noise as `lay` stepped it), laid on the elements it
        strikes; what of it decayed as the step began a loss, no part of the geometry's work.

        the flows the momenta now hold, and the pressures corrected

        (the corrected pressures a step before, at this step's coefficients: for the rest of the geometry's work)

        (the rest of the geometry's work: the last contents were made with the flows of the geometry then, not
        those the momenta hold now)

        (and what the shared compliance moved between the glottis's two nodes at the last step, less what this
        step's would have moved for the same contents)

        (The same with the thermal branches: the last step's half of the identity as this step's coefficients
        make it, less what it was -- for each node 1/2 Pt.(D dP - (dt y / 2) dPt - dt (B^T U - F)), dP and dPt
        the last step's changes of its pressure and its corrected pressure, U the flows the momenta now hold;
        the branches' storage's change over the last step, half; dt/4 dPt.q, q the flux they took; and their
        losses' half booked now. Nothing where the tube is still: research/VOCALWIND_BOUNDARY_LAYER.md, "A
        moving tract".)

        (the shared compliance's part of the two nodes' implicit compliances)

        each edge alone: M (U+ - U-) / dt = -force - R um - c |um| um, um the centred flow -- the pressures' drive
        and its own losses, nothing besides
        (what the jets' turbulence decayed as the step began is in neither energy the step's identity takes, e0 nor
        e1: booked beside the step's own losses)

        each element's two flows together: their mean m with its joins' loss c |m| m (half on each), their own
        terms each alone -- node k: beta um_k + c |m| m / 2 = g_k, so 2 beta m + c |m| m = g_0 + g_1

        (with the boundary layer, the viscous branches' centred resistance and drive, the same on both nodes)

        (a jet's turbulence striking here: its push on the mean, and what its share holds after -- `Strike`)

        (a jet's loss: its coefficient never negative, so the root is real)

        the two against each other, delta = (um_0 - um_1) / 2: beta delta = (g_0 - g_1) / 2, the joins' drop on
        the mean taking no part

        (the joins' loss on the mean)

        (the glottis's edge's own step, where the folds' step made it with theirs: taken as given; made here, what strikes
        within it pushes it)

        (a jet's loss: never negative, so the root is real)

        the jets' turbulence as its strikes left it, then fed what the jets' losses took this step: no loss yet, but
        kept (`jets_settle`, as the main thread settles it on several cores)

        the contents: q += dt (B^T U - F); a node with thermal branches' with them, its implicit compliance D taking
        D (P+ - P) = dt (B^T U - F - h - y Pt), Pt its corrected pressure and y Pt + h what its branches take of it

        (what the glottis's two nodes' branches took, for the folds' next step where they are one body with the air)

        (no node with thermal branches)

        (the glottis's two nodes together, where they share a compliance: what each would have taken alone, given to
        the two with the shared one between them)

        the thermal branches, from the mean of the corrected pressures before the step and after it (corrected at
        this step's coefficients: the next step's are its own); their losses half this step's, half the next's

        (e0 is at this step's masses: the geometry's change of them already in it; `rest` its other part)

        (the sinks laid again from 0 each step: this step's kept whole) */
    fn step_laid(&mut self, k: &TubeCoefficients, before: f64) -> Radiated {
        let dt = self.time_step;
        let monitor = self.account.is_some();
        let counted = Bracket::begin();
        for el in 0..self.relaid.len() {
            if !self.relaid[el] {
                continue;
            }
            let j = self.laid_j[el];
            assert!(j >= self.least_j, "section {}'s element is {:.4} cm long, shorter than a step of 1/{:.0} s carries ({:.4} cm): the tract asks {} steps a sample or more (oversampling=)", self.elements[el].section, 2.0 * j, self.rate_hz, 2.0 * self.least_j, ((self.least_j / j) * self.rate_hz / AUDIO_SAMPLING_RATE_HZ as f64).ceil());
            self.hold_air(el);
        }
        let decayed = self.jets_decayed.take().unwrap_or_else(|| self.lay_jets(k));
        let geometry = if monitor && self.started { self.energy() - before + decayed } else { 0.0 };
        let mut rest = 0.0;
        let e0 = if monitor { self.energy() } else { 0.0 };
        for ((u, &pi), &mu) in self.u.iter_mut().zip(&self.pi).zip(&self.mu) {
            *u = pi / mu;
        }
        counted.end(Piece::Held, 0);
        let counted = Bracket::begin();
        let thermal = self.thermal_live();
        if thermal && monitor && self.started {
            self.correct(false);
            self.pt_start.copy_from_slice(&self.pt);
        }
        self.correct(true);
        self.pt[LUNGS] = self.lungs;
        if monitor && self.started && !thermal {
            for e in 0..self.u.len() {
                self.tmp[e] = self.used[e] - self.u[e];
            }
            Self::apply_bt(&self.elements, &self.edges, &self.walls, self.fe_edges, &self.tmp, &mut self.acc);
            rest = 0.5 * dt * (1..self.pt.len()).map(|n| self.pt[n] * self.acc[n]).sum::<f64>();
            if self.implicit_glottis {
                let (a, b) = (self.trachea_top, self.pharynx_bottom);
                let changed = (self.q[b] - self.q_prev[b]) / self.mp[b] - (self.q[a] - self.q_prev[a]) / self.mp[a];
                rest -= 0.5 * (self.pt[b] - self.pt[a]) * (self.shared_moved - self.shared * changed);
            }
        }
        if monitor && self.started && thermal {
            Self::apply_bt(&self.elements, &self.edges, &self.walls, self.fe_edges, &self.u, &mut self.acc);
            rest = 0.5 * (self.thermal_stored(&self.ts) - self.thermal_stored(&self.ts_prev)) + 0.5 * dt * self.thermal_lost;
            for n in 1..self.pt.len() {
                let changed = self.pt[n] - self.pt_start[n];
                rest += 0.5 * self.pt[n] * (self.own[n] / self.mp[n] * (self.q[n] - self.q_prev[n]) - 0.5 * dt * self.node_y[n] * changed - dt * (self.acc[n] - self.f_prev[n]))
                    + 0.25 * dt * changed * self.node_flux[n];
            }
            if self.shared > 0.0 {
                let (a, b) = (self.trachea_top, self.pharynx_bottom);
                let changed = (self.q[b] - self.q_prev[b]) / self.mp[b] - (self.q[a] - self.q_prev[a]) / self.mp[a];
                rest += 0.5 * self.shared * changed * (self.pt[b] - self.pt[a]);
            }
        }
        counted.end(Piece::Correct, 0);
        let counted = Bracket::begin();
        Self::apply_b(&self.elements, &self.edges, &self.walls, self.fe_edges, &self.pt, &mut self.force);
        self.press_walls();
        counted.end(Piece::Force, 0);
        let counted = Bracket::begin();
        let decayed = if monitor && self.started { decayed } else { 0.0 };
        let mut losses = 0.0;
        for el in 0..self.jpos.len() {
            let (e0, e1) = (2 * el, 2 * el + 1);
            if self.in_block[e0] {
                continue;
            }
            let ((psi, h0), (_, h1)) = if self.viscous_layer { (self.viscous_terms(e0), self.viscous_terms(e1)) } else { ((0.0, 0.0), (0.0, 0.0)) };
            let (m, beta) = (self.mu[e0], 2.0 * self.mu[e0] / dt + self.r[e0] + psi);
            let g0 = 2.0 * m * self.u[e0] / dt - self.force[e0] + h0;
            let g1 = 2.0 * m * self.u[e1] / dt - self.force[e1] + h1;
            let sum = g0 + g1;
            let [resists, pushes] = self.strike[el];
            let (with, drive) = (beta + resists, sum - pushes);
            let c = if drive >= 0.0 { self.jpos[el] } else { self.jneg[el] };
            let mean = centred(drive, with, self.jpos[el], self.jneg[el]);
            let half_drop = 0.5 * c * mean.abs() * mean;
            let delta = 0.5 * (g0 - g1) / beta;
            for (e, sign) in [(e0, 1.0), (e1, -1.0)] {
                let um = mean + sign * delta;
                let u1 = 2.0 * um - self.u[e];
                self.um[e] = um;
                self.pi[e] = m * u1;
                if self.viscous_layer {
                    if monitor {
                        losses += dt * self.viscous_step::<true>(e, um);
                    } else {
                        self.viscous_step::<false>(e, um);
                    }
                }
                if monitor {
                    losses += dt * self.r[e] * um * um;
                }
                self.u[e] = u1;
            }
            if monitor {
                losses += dt * 2.0 * half_drop * mean;
            }
        }
        counted.end(Piece::Elements, 0);
        let counted = Bracket::begin();
        let given = self.exchange_edge.take().map(|edge| (self.glottis_edge, edge));
        for e in self.fe_edges..self.u.len() {
            if self.in_block[e] {
                continue;
            }
            if let Some((_, edge)) = given.filter(|g| g.0 == e) {
                self.um[e] = edge.centred;
                self.pi[e] = edge.momentum;
                self.u[e] = edge.momentum / self.mu[e];
                if monitor {
                    losses += edge.lost;
                }
                continue;
            }
            let (m, u0) = (self.mu[e], self.u[e]);
            let [resists, pushes] = if e == self.glottis_edge { on_an_edge(self.glottis_strike, dt) } else { [0.0; PAIR] };
            let g = TWO * m * u0 / dt - (self.force[e] + pushes);
            let beta = TWO * m / dt + (self.r[e] + resists);
            let c = if g >= 0.0 { self.cpos[e] } else { self.cneg[e] };
            let um = 2.0 * g / (beta + (beta * beta + 4.0 * c * g.abs()).sqrt());
            self.um[e] = um;
            let u1 = 2.0 * um - u0;
            self.pi[e] = m * u1;
            if monitor {
                losses += dt * (self.r[e] + c * um.abs()) * um * um;
            }
            self.u[e] = u1;
        }
        for w in 0..2 {
            losses += dt * self.radiate(w);
        }
        self.glottis_jet = given.map_or_else(|| self.glottis_jet_lost(), |(_, edge)| edge.jet);
        let struck = self.jets_struck(&self.jet_terms, |_| true, |e| self.element_flowed(e));
        let mut fed = [0.0; STORES];
        for (s, f) in fed[..GLOTTIS_STORES].iter_mut().enumerate() {
            *f += self.store_fed(s);
        }
        losses -= self.jets_settle(&struck, &mut fed, self.glottis_jet);
        counted.end(Piece::Lumped, 0);
        let counted = Bracket::begin();
        let mut volumes = 0.0;
        Self::apply_bt(&self.elements, &self.edges, &self.walls, self.fe_edges, &self.u, &mut self.acc);
        std::mem::swap(&mut self.q, &mut self.q_prev);
        for &(_, end) in &self.radiating {
            self.acc[end] = 0.0;
            self.f[end] = 0.0;
        }
        if thermal {
            self.thermal_answers();
        }
        if thermal {
            for n in 1..self.q.len() {
                let inflow = self.acc[n] - self.f[n];
                self.q[n] = self.q_prev[n]
                    + if self.node_y[n] > 0.0 { self.mp[n] * dt * (inflow - self.node_h[n] - self.node_y[n] * self.pt[n]) / self.own[n] } else { dt * inflow };
            }
            self.glottis_taken = [self.trachea_top, self.pharynx_bottom].map(|n| if self.node_y[n] > 0.0 { self.node_h[n] + self.node_y[n] * self.pt[n] } else { 0.0 });
        } else {
            for (((q, &q0), &acc), &f) in self.q[1..].iter_mut().zip(&self.q_prev[1..]).zip(&self.acc[1..]).zip(&self.f[1..]) {
                *q = q0 + dt * (acc - f);
            }
        }
        if self.implicit_glottis {
            let (a, b) = (self.trachea_top, self.pharynx_bottom);
            let alone = [a, b].map(|n| self.own[n] * (self.q[n] - self.q_prev[n]) / self.mp[n]);
            let [da, db] = self.with_shared(alone);
            self.q[a] = self.q_prev[a] + self.mp[a] * da;
            self.q[b] = self.q_prev[b] + self.mp[b] * db;
            self.shared_moved = self.shared * (db - da);
        }
        if monitor {
            for n in 1..self.q.len() {
                volumes -= 0.5 * dt * self.pt[n] * (self.f[n] + self.f_prev[n]);
            }
        }
        let mut thermal_lost = 0.0;
        if thermal {
            self.pt_start.copy_from_slice(&self.pt);
            self.correct(true);
            thermal_lost = self.thermal_step(monitor);
            losses += 0.5 * dt * (thermal_lost + self.thermal_lost);
        }
        self.thermal_lost = thermal_lost;
        if monitor {
            let lungs: f64 = self.elements.iter().enumerate().filter(|(_, el)| el.nodes[0] == LUNGS).map(|(e, _)| -dt * self.lungs * (D[0][0] * self.um[2 * e] + D[1][0] * self.um[2 * e + 1])).sum();
            let e1 = self.energy();
            let muscles = self.muscles_gave();
            let a = self.account.as_mut().unwrap();
            let residual = e1 - e0 - rest + losses - lungs - volumes - muscles;
            if !self.started { a.initial_air = e0; }
            a.air_residual += residual;
            a.energy = e1;
            a.losses += losses + decayed;
            a.lungs += lungs;
            a.volumes += volumes + muscles;
            a.geometry += geometry + rest;
            a.recounted += std::mem::take(&mut self.recounted);
            a.peak = a.peak.max(e1.abs());
            a.worst_residual = a.worst_residual.max(residual.abs());
        }
        if monitor {
            let (held, cut) = (self.walls_hold(), self.cut_holds());
            let a = self.account.as_mut().unwrap();
            a.held = held;
            a.held_most = a.held_most.max(held);
            a.cut = cut;
            a.cut_most = a.cut_most.max(cut);
        }
        self.used.copy_from_slice(&self.u);
        std::mem::swap(&mut self.f_prev, &mut self.f);
        self.started = true;
        counted.end(Piece::Nodes, 0);
        let skin = if self.noise.options.radiation_from_skin { self.skin_walls.iter().fold(0.0, |skin, &e| skin + self.u[e]) } else { 0.0 };
        self.pass_on(k, skin)
    }

    /**
        What follows a step however it was taken (`step_laid`; a sample-long one's, `end_sampled`): the joins'
        recovery and the flows the noise takes, the flows radiated (`skin`: the walls'), the trace. */
    /*
        the recovered pressures, toward what the joins' flows now ask, as the jet reattaches

        (the jet's flow: through the narrower section, whence it issues -- its element's mean, never its two
        nodes' extrapolation, which its internal mode would swell; nor the wider side's, which the recovery
        itself drives, so that a recovery taken from it would feed itself, without bound where a closing
        constriction makes its coefficient enormous. At a branch, the branch's own flow.)

        (its coefficient and its jet's length as this step's `lay` kept them)

        (at the speed of the jet now, or -- where it has slowed or stopped -- of the jet whose recovery is
        still held, its fluid passing the reattachment on: no jet, no recovery, once its last has passed)

        the flows the noise takes: 2.4's branch currents, then each section's out through its exit face (`current`)

        (the tract's least passage above the glottis and the velic port, and the way each one's sound and
        the glottis's goes to the lips and to the nostrils: from the middle of its section, or from the
        glottis, through the sections between -- the nose's way branching at the pharynx's end -- and none,
        NaN, where a section on it is shut)

        (a shut passage's sound leaves its closure's two faces: toward the lips from its frontmost shut
        section, toward the velum from its rearmost) */
    fn pass_on(&mut self, k: &TubeCoefficients, skin: f64) -> Radiated {
        let dt = self.time_step;
        let counted = Bracket::begin();
        for (n, jn) in self.joins.iter_mut().enumerate() {
            let flow_at = |s: &Side| -> f64 {
                if s.count == 1 {
                    self.u[s.edge]
                } else {
                    0.5 * (self.u[s.edge] + self.u[s.edge + 1])
                }
            };
            let ([au, ad], c, fraction) = (self.join_faces[n], self.join_c[n], self.join_back[n]);
            let flow = if jn.branch || ad < au { flow_at(&jn.down) } else { flow_at(&jn.up) };
            let an = au.min(ad);
            let length = if self.reattachment { self.join_length[n] } else { 0.0 };
            reattach(&mut jn.lagged, dt, length, an, ad > au, fraction * c, flow);
        }
        counted.end(Piece::Joins, 0);
        let counted = Bracket::begin();
        self.collect_flows();
        self.noise.take_flows(&self.flows, self.openings);
        let (mouth, nostrils) = (self.flows[NUM_BRANCH_CURRENTS + tube::LAST_MOUTH_SECTION], self.flows[NUM_BRANCH_CURRENTS + tube::LAST_NOSE_SECTION]);
        counted.end(Piece::Flows, 0);
        if self.trace.2.is_some() {
            let mut until = k.incisor_pos_cm - ORAL_TAP_CM;
            let oral = (tube::FIRST_PHARYNX_SECTION..=tube::LAST_MOUTH_SECTION)
                .find(|&i| {
                    until -= k.length[i];
                    until < 0.
                })
                .filter(|&i| i >= tube::FIRST_MOUTH_SECTION && k.area[i] > MIN_AREA_CM2)
                .map(|i| self.section_pressure(i));
            let below = (k.area[tube::LAST_PHARYNX_SECTION] > MIN_AREA_CM2)
                .then(|| self.section_pressure(tube::LAST_PHARYNX_SECTION));
            if let Some(sample) = self.trace.2.as_mut().and_then(|samples| samples.last_mut()) {
                sample.below_velum = below;
                sample.oral = oral;
                sample.nostrils = nostrils;
                sample.nasal_areas_cm2 = tube::NASAL_APERTURES.map(|s| k.area[s]);
                sample.mouth = mouth;
                sample.tongue_jets(k);
            }
        }
        let open = (tube::FIRST_PHARYNX_SECTION..=tube::LAST_MOUTH_SECTION).filter(|&i| k.area[i] > MIN_AREA_CM2);
        let thinnest = if matches!(self.trace.0, Some(Sink::Breath(_))) { open.map(|i| self.section_pressure(i)).fold(f64::INFINITY, f64::min) } else { 0.0 };
        match self.trace.0.as_mut() {
            None => {}
            Some(Sink::File(_)) => {
                self.trace.write_step(k, TraceStep {
                    areas: self.glottis.1,
                    flow: self.u[self.glottis_edge],
                    out: mouth + nostrils + skin,
                    jet: self.noise.breath_now(),
                    contact: self.folds_contact_cm2,
                    turbulence: self.stores[..GLOTTIS_STORES].iter().sum(),
                    pressures: [self.p[self.trachea_top], self.p[self.pharynx_bottom]],
                });
            }
            Some(Sink::Pulses { flow, contact }) => {
                flow.push(self.u[self.glottis_edge]);
                contact.push(self.folds_contact_cm2);
            }
            Some(Sink::Breath(kept)) => {
                let (least, _, front) = narrowest(k);
                kept.push(Breath {
                    flow: self.u[self.glottis_edge],
                    out: mouth + nostrils + skin,
                    under: self.p[self.trachea_top],
                    over: self.p[self.pharynx_bottom],
                    gap: self.glottis.1[0].min(self.glottis.1[1]),
                    contact: self.folds_contact_cm2,
                    least: k.area[least],
                    from_lips_cm: HALF * k.length[front] + k.length[front + 1..=tube::LAST_MOUTH_SECTION].iter().sum::<f64>(),
                    thinnest,
                    port: k.area[tube::FIRST_NOSE_SECTION],
                });
            }
        }
        Radiated { mouth, nostrils, skin, total: mouth + nostrils + skin }
    }

    /**
        The network's highest frequency (rad/s) for the step's geometry `k` (power iteration on M_p^-1/2 B^T M_u^-1 B
        M_p^-1/2, the lungs' node held): every mode's w dt must stay under 2 sqrt 3. */
    pub fn highest_frequency(&mut self, k: &TubeCoefficients) -> f64 {
        let started = self.started;
        self.started = false;
        self.lay(k, None);
        self.started = started;
        let n = self.mp.len();
        if self.shared > 0.0 {
            return self.highest_frequency_shared();
        }
        let mut x: Vec<f64> = (0..n).map(|i| if i == LUNGS { 0.0 } else { 1.0 + 0.37 * ((i * 7919) % 101) as f64 / 101.0 }).collect();
        let mut y = vec![0.0; n];
        let mut lambda = 0.0;
        for _ in 0..400 {
            let norm = x.iter().map(|v| v * v).sum::<f64>().sqrt();
            x.iter_mut().for_each(|v| *v /= norm);
            for i in 0..n {
                self.p[i] = if i == LUNGS { 0.0 } else { x[i] / self.mp[i].sqrt() };
            }
            Self::apply_b(&self.elements, &self.edges, &self.walls, self.fe_edges, &self.p, &mut self.tmp);
            for e in 0..self.tmp.len() {
                self.tmp[e] /= self.mu[e];
            }
            Self::apply_bt(&self.elements, &self.edges, &self.walls, self.fe_edges, &self.tmp, &mut y);
            for i in 0..n {
                y[i] = if i == LUNGS { 0.0 } else { y[i] / self.mp[i].sqrt() };
            }
            lambda = x.iter().zip(&y).map(|(a, b)| a * b).sum::<f64>();
            std::mem::swap(&mut x, &mut y);
        }
        self.acc.copy_from_slice(&x);
        self.p.iter_mut().for_each(|v| *v = 0.0);
        lambda.max(0.0).sqrt()
    }

    /**
        The same with the compliance the glottis's two nodes share (`implicit_glottis`), as laid: the largest w^2 of
        K x = w^2 M' x, M' the nodes' compliances with the shared one, by the power iteration x <- M'^-1 K x and its
        Rayleigh quotient x.K x / x.M' x. */
    fn highest_frequency_shared(&mut self) -> f64 {
        let (n, a, b, shared) = (self.mp.len(), self.trachea_top, self.pharynx_bottom, self.shared);
        let det = self.mp[a] * self.mp[b] + shared * (self.mp[a] + self.mp[b]);
        let mut x: Vec<f64> = (0..n).map(|i| if i == LUNGS { 0.0 } else { 1.0 + 0.37 * ((i * 7919) % 101) as f64 / 101.0 }).collect();
        let mut z = vec![0.0; n];
        let mut lambda = 0.0;
        for _ in 0..400 {
            let norm = x.iter().map(|v| v * v).sum::<f64>().sqrt();
            x.iter_mut().for_each(|v| *v /= norm);
            self.p.copy_from_slice(&x);
            self.p[LUNGS] = 0.0;
            Self::apply_b(&self.elements, &self.edges, &self.walls, self.fe_edges, &self.p, &mut self.tmp);
            for e in 0..self.tmp.len() {
                self.tmp[e] /= self.mu[e];
            }
            Self::apply_bt(&self.elements, &self.edges, &self.walls, self.fe_edges, &self.tmp, &mut z);
            z[LUNGS] = 0.0;
            let stiff: f64 = x.iter().zip(&z).map(|(p, q)| p * q).sum();
            let between = x[b] - x[a];
            let held: f64 = (0..n).map(|i| self.mp[i] * x[i] * x[i]).sum::<f64>() + shared * between * between;
            lambda = stiff / held;
            let (za, zb) = (z[a], z[b]);
            for i in 0..n {
                x[i] = if i == LUNGS { 0.0 } else { z[i] / self.mp[i] };
            }
            x[a] = ((self.mp[b] + shared) * za + shared * zb) / det;
            x[b] = (shared * za + (self.mp[a] + shared) * zb) / det;
        }
        self.acc.copy_from_slice(&x);
        self.p.iter_mut().for_each(|v| *v = 0.0);
        lambda.max(0.0).sqrt()
    }

    /**
        Where the network's highest mode lives (for diagnosis): the node it is largest at, that node's section (or
        what else it is), and the mode's frequency (Hz). */
    // (the power iteration's vector is left in p, scaled by M_p^-1/2: undo it)
    pub fn highest_mode(&mut self, k: &TubeCoefficients, glottis_lengths_cm: &[f64; 2]) -> (usize, String, f64) {
        self.glottis = (*glottis_lengths_cm, [WIDEST_GLOTTIS_CM2; 2]);
        let w = self.highest_frequency(k);
        let n = self.mp.len();
        let mut best = (0, 0.0f64);
        for i in 1..n {
            let x = (self.acc[i]).abs();
            if x > best.1 {
                best = (i, x);
            }
        }
        let node = best.0;
        let what = if let Some(el) = self.elements.iter().find(|el| el.nodes.contains(&node)) {
            format!("section {} (element node {})", el.section, el.nodes.iter().position(|&x| x == node).unwrap())
        } else if let Some(c) = self.cavity.iter().position(|&x| x == node) {
            format!("sinus cavity {c}")
        } else {
            format!("a wall's spring (of node {})", self.edges.iter().find(|e| e.to == node).map_or(0, |e| e.from))
        };
        (node, what, w / (2.0 * PI))
    }

    /**
        The fewest steps a 48-kHz sample whose step keeps every mode of the network for `k` within the corrected leapfrog's
        limit (STEP_MARGIN of it), the glottis's sections of `glottis_lengths_cm` at their widest (WIDEST_GLOTTIS_CM2,
        where its inertance is least): the rate the physics asks for this tube. Its motion is left at rest. */
    /*
        (the highest frequency is the masses' and the compliances', which the rate leaves as they are: found at the
        first rate, each rate's step held to it) */
    pub fn steps_needed(&mut self, k: &TubeCoefficients, glottis_lengths_cm: &[f64; 2]) -> usize {
        let limit = STEP_MARGIN * 2.0 * 3f64.sqrt();
        let mut found = 64;
        let mut highest = None;
        for n in 1..64 {
            self.set_rate(AUDIO_SAMPLING_RATE_HZ as f64 * n as f64);
            self.glottis = (*glottis_lengths_cm, [WIDEST_GLOTTIS_CM2; 2]);
            let w = *highest.get_or_insert_with(|| self.highest_frequency(k));
            assert!(w.is_finite(), "the network's highest frequency is not finite");
            if w * self.time_step <= limit {
                found = n;
                break;
            }
        }
        self.reset_motion();
        found
    }
}

/**
    An opening's radiation in OpenWInD's Pade form (physical_radiation.py taylor_to_pade; acoustics/radiation.json): a
    mass and a resistance in parallel, L = rho delta r / A and R = (rho c / A) delta^2 / betaC, r the equivalent radius of
    `area` (cm^2) -> (R, L), as tds.rs `radiation` gives 2.4's piston's. */
pub fn pade_radiation(area: f64, delta: f64, beta_c: f64) -> (f64, f64) {
    use super::constants::{AMBIENT_DENSITY_CGS, SOUND_VELOCITY_CGS};
    let a = area.max(MIN_AREA_CM2);
    let r = (a / PI).sqrt();
    ((AMBIENT_DENSITY_CGS * SOUND_VELOCITY_CGS / a) * delta * delta / beta_c, AMBIENT_DENSITY_CGS * delta * r / a)
}

/**
    A radiation category by its name in acoustics/radiation.json -> its (delta, betaC); `2.4` (or `piston24`) None, 2.4's
    own piston as the coefficients carry it. */
pub fn radiation_category(name: &str) -> Option<(f64, f64)> {
    if name == "2.4" {
        return None;
    }
    let table: serde_json::Value = serde_json::from_str(include_str!("../../acoustics/radiation.json")).expect("acoustics/radiation.json");
    let c = table["categories"].get(name).unwrap_or_else(|| panic!("radiation={name}: 2.4 or one of acoustics/radiation.json's categories"));
    Some((c["delta"].as_f64().expect("its delta"), c["betaC"].as_f64().expect("its betaC")))
}

/**
    The walls' tissue by its name in acoustics/tract.json (`walls.tissues`), or by a number, the walls' own resonance over
    2.4's -> the factors on 2.4's mass, damping and stiffness per unit area. A resonance r raised by lighter walls, the
    mass and the damping each 1/r^2 of 2.4's, so that the walls' own resonance keeps its width (damping over mass), the
    stiffness kept (Fant 1972's women: r 1.14); a rigid wall's mass its `massFactor` times 2.4's; `2.4` 2.4's own. */
pub fn tissue_factors(name: &str) -> (f64, f64, f64) {
    let raised = |r: f64| {
        assert!(r > 0.0 && r.is_finite(), "tissue={name}: a resonance over 2.4's walls' must be positive");
        let s = 1.0 / (r * r);
        (s, s, 1.0)
    };
    if name == "2.4" {
        return (1.0, 1.0, 1.0);
    }
    if let Ok(r) = name.parse::<f64>() {
        return raised(r);
    }
    let table: serde_json::Value = serde_json::from_str(include_str!("../../acoustics/tract.json")).expect("acoustics/tract.json");
    let t = table["walls"]["tissues"].get(name).unwrap_or_else(|| panic!("tissue={name}: 2.4, a number or one of acoustics/tract.json's walls.tissues"));
    match t["massFactor"].as_f64() {
        Some(m) => (m, 1.0, 1.0),
        None => raised(t["wallResonance"].as_f64().unwrap_or_else(|| panic!("tissue={name}: its wallResonance or its massFactor"))),
    }
}

/**
    The factor a tissue (`tissue_factors`' names and numbers) puts on the sinuses' measured walls' mass: a rigid
    tissue's `massFactor`, so that every wall of a printed replica is hard; 1 for any other -- a voice type's tissue, or a
    resonance's number, is the soft tissue round the ducts, which the sinuses' bone and mucosa are not
    (acoustics/tract.json, `sinusWalls`). */
pub fn sinus_mass_factor(name: &str) -> f64 {
    if name == "2.4" || name.parse::<f64>().is_ok() {
        return 1.0;
    }
    let table: serde_json::Value = serde_json::from_str(include_str!("../../acoustics/tract.json")).expect("acoustics/tract.json");
    let t = table["walls"]["tissues"].get(name).unwrap_or_else(|| panic!("tissue={name}: 2.4, a number or one of acoustics/tract.json's walls.tissues"));
    t["massFactor"].as_f64().unwrap_or(1.0)
}

/**
    The greatest pressure each wall presses on the air with (dPa), by what bounds its section: the tongue at the
    mouth's back and at its front (its sections between by their place: `PassiveModel::section_press`), the lower
    lip, the lower incisors, any other wall, and the velum at the nose's first sections (acoustics/tract.json
    `walls.strength`). */
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Strength {
    pub tongue_back: f64,
    pub tongue_front: f64,
    pub lower_lip: f64,
    pub lower_incisors: f64,
    pub other: f64,
    pub velum: f64,
}

/**
    A yielding wall's motion carried as its surface changes by the factor `by` (research/VOCALWIND_DEEPER_MODELS.md, 7,
    "Nothing presses without limit"; 5 December 2026, bound the force on each wall): node `n`'s
    wall, its edge `e` and its spring's node `to`. A wall's spring holds the volume its surface is pushed out by, and
    its edge that volume's flow; its mass, its damping and its stiffness are per unit of its surface. Laid again on
    another surface with that volume held, the spring would be pressed by the surface's shrinking alone -- its
    pressure the volume's over the surface, without limit as a section shuts -- and with its momentum held, its
    motion multiplied by the surface's growth. So the surface that leaves the air takes its own with it: where the
    surface shrinks, what is left keeps its displacement and its velocity (the spring's contents, now and a step
    before, and the flow they were last made with, by the factor; the momentum, a velocity's, as it is), and the
    room the surface that left had made is the air's no longer -- given back to the node's content at each step, as
    air its walls displace; the node's own wall's limit then holds what that presses (`PassiveModel::hold_wall`).
    And the surface that comes to the air comes at rest at its scored place: where the surface grows, the volume
    displaced and its flow stand (the momentum over the factor), shared with the new. Either way the spring's
    pressure and the wall's velocity are never raised by a lay, and the wall's own energy only falls by it -- in the
    account's `geometry`; the contents move together with the flow they were made with, so the step's identity
    stands. */
#[inline]
pub(crate) fn carry_wall(by: f64, n: usize, to: usize, e: usize, q: &mut [f64], q_prev: &mut [f64], used: &mut [f64], pi: &mut [f64]) {
    if by < 1.0 {
        for content in [q, q_prev] {
            let back = (1.0 - by) * content[to];
            content[to] -= back;
            content[n] += back;
        }
        used[e] *= by;
    } else {
        pi[e] /= by;
    }
}

/**
    A wall's motion carried as what faces its passage's air of the whole it bounds changes by the factor `by`, the
    whole's surface standing (`PassiveModel::cut_vented`): node `n`'s wall, its edge `e` and its spring's node `to`. A wall's
    patches yield each to the air it faces. Where the share falls -- the air beside the passage taking some of the
    passage's, or the passage narrowing under air kept beside it -- the patches that now face the air beside the
    passage keep their place, and the room they had made goes with the air that changed hands: out of the spring's
    contents, now and a step before, and of the flow they were last made with, by the factor, and into no content
    of the passage's. (Given back to the node, as a surface leaving the air gives its room back -- `carry_wall` --,
    it would be air pressed into the passage by a line's moving.) The node's content a step before moves by what
    the two differ, so that the wall's edge's flow, by the factor too, is still what its contents were made with.
    Where the share grows, the patches that come to the passage's air come at rest at their scored place, as
    `carry_wall` has them. Either way the spring's pressure and the wall's velocity are never raised by it, and the
    wall's own energy only falls. */
#[inline]
pub(crate) fn carry_share(by: f64, n: usize, to: usize, e: usize, q: &mut [f64], q_prev: &mut [f64], used: &mut [f64], pi: &mut [f64]) {
    if by < 1.0 {
        let (back, back_prev) = ((1.0 - by) * q[to], (1.0 - by) * q_prev[to]);
        q[to] -= back;
        q_prev[to] -= back_prev;
        q_prev[n] += back_prev - back;
        used[e] *= by;
    } else {
        pi[e] /= by;
    }
}

/**
    A wall's motion carried as the surface that faces its passage's air goes from `was` to `surface`, `turned` of
    that change patches turned to its passage's air from the air beside it (from its passage's air, where
    negative: `PassiveModel::surf_turned`), `again` of it what its planes' own motion made (`PassiveModel::
    surf_again`) and the rest its walls' own, for one core's step and a part's of several: first as its walls' own
    surface changed, each part at the share it faced its passage's air with (`carry_wall`), then as its planes
    laid it anew (`count_wall_again`), then as patches turned (`carry_share`). Where nothing turned and no plane
    moved -- wherever nothing lies beside a passage, on a posture held -- this is `carry_wall` alone, to the bit;
    and a wall none of whose own patches turn or move is not touched, whatever the air beside a neighbouring part
    of its node does. */
/*
    (what it would face had no patch turned, and that had no plane moved besides)

    (none of its own left to count on: the change as patches turned -- their room gone with them, or
    come at rest)

    (what it would face had no patch turned) */
#[inline]
#[allow(clippy::too_many_arguments)]
pub(crate) fn carry_surface(surface: f64, was: f64, turned: f64, again: f64, n: usize, to: usize, e: usize, q: &mut [f64], q_prev: &mut [f64], used: &mut [f64], pi: &mut [f64]) {
    if again != 0.0 {
        let counted = surface - turned;
        let own = counted - again;
        if own > 0.0 && counted > 0.0 {
            if own != was {
                carry_wall(own / was, n, to, e, q, q_prev, used, pi);
            }
            count_wall_again(counted / own, n, to, e, q, q_prev, used);
            if surface != counted {
                carry_share(surface / counted, n, to, e, q, q_prev, used, pi);
            }
        } else {
            carry_share(surface / was, n, to, e, q, q_prev, used, pi);
        }
        return;
    }
    if turned == 0.0 {
        carry_wall(surface / was, n, to, e, q, q_prev, used, pi);
        return;
    }
    let own = surface - turned;
    if own > 0.0 {
        if own != was {
            carry_wall(own / was, n, to, e, q, q_prev, used, pi);
        }
        if surface != own {
            carry_share(surface / own, n, to, e, q, q_prev, used, pi);
        }
    } else {
        carry_share(surface / was, n, to, e, q, q_prev, used, pi);
    }
}

/**
    A wall whose tissue gives `by` times what it did, its surface standing (research/VOCALWIND_DEEPER_MODELS.md, 7, *A wall
    gives as its tissue was measured to*): the content of its spring, its node `to`. A muscle that tenses takes hold of the
    tissue where it stands: what it adds presses on nothing until the wall moves on, so the spring's pressure is what it was,
    its content by the factor, now and a step before by the same air -- the flow between the two as it was. One that slackens
    lets go, and the pressure falls with it, the wall where it stood. Either way what the wall holds only falls: what a muscle
    does here gives the air nothing. */
#[inline]
pub(crate) fn carry_tension(by: f64, to: usize, q: &mut [f64], q_prev: &mut [f64]) {
    if by < 1.0 {
        let back = (1.0 - by) * q[to];
        q[to] -= back;
        q_prev[to] -= back;
    }
}

/**
    A wall counted again as its planes' own motion makes its surface `by` times what it was (`PassiveModel::
    surf_again`): node `n`'s wall, its edge `e` and its spring's node `to`. More of the same wall or less, as it
    stood: its displacement and its velocity as they were -- the spring's contents, now and a step before, and
    the flow they were last made with, by the factor; its momentum, a velocity's, as it is -- and nothing to the
    node or from it, so that the spring's pressure stands with the air's. The node's content a step before moves
    by what the two contents' difference changed by, so that the wall's edge's flow is still what its contents
    were made with (as `carry_share`). The wall's own energy goes by the factor: no pressure of its spring's and
    no velocity is raised by it. */
#[inline]
pub(crate) fn count_wall_again(by: f64, n: usize, to: usize, e: usize, q: &mut [f64], q_prev: &mut [f64], used: &mut [f64]) {
    let made = q[to] - q_prev[to];
    q[to] *= by;
    q_prev[to] *= by;
    used[e] *= by;
    q_prev[n] += (by - 1.0) * made;
}

/**
    Of a part's wall's circumference `circ` (cm) round a whole of `whole` cm^2, what its planes' own motion made,
    `planes` cm^2 of the whole (`PassiveModel::surf_again`): the circumference less the equal-area circle's round
    the whole without it. */
#[inline]
pub(crate) fn surface_again(circ: f64, whole: f64, planes: f64) -> f64 {
    circ - 2.0 * (PI * (whole - planes).max(0.0)).sqrt()
}

/**
    The cubic step's two coefficients: S(t) = t^2 (3 - 2 t), the polynomial of least degree that goes from 0 to 1
    as t does with no slope at either end (Hermite's). */
const CUBIC_STEP: [f64; 2] = [3.0, 2.0];

/**
    Of a wall's motion, the share that falls on the air beside its passage, that air being `beside` of the whole
    between the walls (`PassiveModel::cut_vented`): the cubic step of it. Next to nothing where little lies beside
    the passage -- the square of that little, so that a passage with a sliver cut off beside it is displaced as
    one with none --, all but the square of the passage's own share where the passage is nearly shut, and half
    where the two are equal. */
#[inline]
pub(crate) fn beside_share(beside: f64) -> f64 {
    cubic_step(beside)
}

/// The cubic step of `t`, from 0 at 0 to 1 at 1 (`CUBIC_STEP`).
#[inline]
pub(crate) fn cubic_step(t: f64) -> f64 {
    t * t * (CUBIC_STEP[0] - CUBIC_STEP[1] * t)
}

/**
    Of a part's whole area's change as it is laid again, what falls on the air beside its passage (cm^2): of its
    walls' motion (`PassiveModel::cut_vented`), and of its planes' own, `planes` cm^2 of the change
    (`PassiveModel::again`). The walls' motion is the change of the two together less the planes'; each falls on
    the air beside the passage by `beside_share` of how much of the whole that air is, taken between what the part
    was laid with and what it is laid with now. Nothing where nothing lies beside it, before or now; and where no
    plane has moved, the walls' as it was, to the bit. */
#[inline]
pub(crate) fn vented_area(passage_was: f64, passage: f64, beside_was: f64, beside: f64, planes: f64) -> (f64, f64) {
    if beside_was == 0.0 && beside == 0.0 {
        return (0.0, 0.0);
    }
    let (was, now) = (passage_was + beside_was, passage + beside);
    let share = beside_share((beside_was + beside) / (was + now));
    (((now - was) - planes) * share, planes * share)
}

/**
    What an element's air is held by as its planes' own motion makes some of its passage, or takes it
    (`PassiveModel::held_by`'s third and fourth; `PassiveModel::again`): `planes` cm^2 of its whole's change, of
    which the passage's is what does not fall to the air beside it (`vented_area`). Counted in, that air brings no
    momentum: the share of the passage that was moving is its room before over that room with what is counted in,
    so that the flow through the element stands and its speed falls -- a growth counted on the room it grows from
    -- and it is air as the passage's is, warmed as that is: the thermal layer's charges go by the room's growth,
    the pressures they stand at as they were (held as they were on a layer grown larger they would stand at lower
    ones, and draw on the air until they had risen: air taken by the planes' motion). Counted out, it leaves with
    its own speed and with the thermal layer's charges that lay in it: the share kept is the passage's room now
    over that room with what was counted out -- a shrinking on the room it leaves. All of it moving and all of it
    kept where no plane has moved, to the bit. So neither a flow, a speed nor a pressure is ever raised by the
    planes' own motion, and the air's moving energy only falls by it: a flow kept through a passage the planes
    narrow would make speed, and energy with it, without bound -- a plane come upon a closure. */
#[inline]
pub(crate) fn recounted_shares(passage_was: f64, passage: f64, beside_was: f64, beside: f64, planes: f64) -> (f64, f64) {
    let counted = planes - vented_area(passage_was, passage, beside_was, beside, planes).1;
    if counted > 0.0 {
        (passage_was / (passage_was + counted), (passage_was + counted) / passage_was)
    } else if counted < 0.0 {
        (1.0, passage / (passage - counted))
    } else {
        (1.0, 1.0)
    }
}

/**
    Of a node's content, what is counted in with `again` cm^3 of its passage's volume (out, where negative), its volume
    `stood` before anything changed it and `vol` now (`count_again`). */
#[inline]
pub(crate) fn counted_share(again: f64, stood: f64, vol: f64) -> f64 {
    if again < 0.0 {
        again / (vol - again)
    } else if stood > 0.0 {
        again / stood
    } else {
        0.0
    }
}

/**
    `PassiveModel::count_again`'s work at node `n`, for one core's step and a part's of several: `again` cm^3 of
    its passage's volume counted again (out, where negative), its volume `stood` before anything changed it and
    `vol` now, and the pressure its wall holds it at where the wall is at its strength's limit (`held_at`; 0 where
    it stands). The air counted in or out is at the node's own pressure, so that the pressure stands: a growth
    counted on the room it grows from, a shrinking on the room it leaves -- each exact where the planes alone
    changed the volume, and neither ever more than the node holds, whatever its walls did beside. The content a
    step before moves by the same amount, so that the step's identity stands as it is, as where a contact cuts
    (`pass_air`). Under a held wall the pressure is the wall's and the node's content is not touched: the air the
    node and its wall hold between them is more by what is counted in, at the wall's pressure -- what the content
    carries over it less by as much (`hold`) --, so that the air the wall has taken stands, and its release comes
    when it would have. What was counted in (cm^3 of air at rest's density; out, where negative). */
#[inline]
#[allow(clippy::too_many_arguments)]
pub(crate) fn count_again(n: usize, again: f64, stood: f64, vol: f64, held_at: f64, q: &mut [f64], q_prev: &mut [f64], hold: &mut [f64]) -> f64 {
    if held_at != 0.0 {
        let by = held_at * again / (AMBIENT_DENSITY_CGS * SOUND_VELOCITY_CGS * SOUND_VELOCITY_CGS);
        hold[n] -= by;
        return by;
    }
    let by = q[n] * counted_share(again, stood, vol);
    q[n] += by;
    q_prev[n] += by;
    by
}

/**
    The air beside node `n`'s passage counted again, its planes' own motion having made `again` cm^3 of its volume
    (taken it, where negative: `PassiveModel::cut_again`), `was` before: its content by its volume's change, so
    that its pressure stands; none where it held none, and none left where none of it is. Its volume after, never
    under nothing. */
#[inline]
pub(crate) fn count_beside_again(n: usize, again: f64, was: f64, cut_q: &mut [f64]) -> f64 {
    let now = was + again;
    if now <= 0.0 {
        cut_q[n] = 0.0;
        0.0
    } else {
        if was > 0.0 {
            cut_q[n] += cut_q[n] * (again / was);
        }
        now
    }
}

/**
    Of a part of a wall's surface, the share that faces its passage's air (`PassiveModel::surf`): what
    `beside_share` leaves, the air beside the passage being so much of the whole between the walls; all of it
    where nothing lies beside the passage, to the bit. */
#[inline]
pub(crate) fn facing_share(passage: f64, beside: f64) -> f64 {
    if beside == 0.0 {
        1.0
    } else {
        1.0 - beside_share(beside / (passage + beside))
    }
}

/**
    What its walls vented of the air beside node `n`'s passage as its air was last summed, or drew in
    (`PassiveModel::cut_vented`), for one core's step and a part's of several: `vented` cm^3 come to it (gone from
    it, where negative), its volume before `was`. That air is no air of the tube's and trades with none of it: what
    leaves takes its share of the content the air beside the passage holds, out of the account -- its pressure
    standing, its energy less by that share --, and what comes brings none -- the content it holds then over a
    larger volume, its energy less again. A loss either way, never a gain. */
#[inline]
pub(crate) fn vent_air(n: usize, vented: f64, was: f64, cut_q: &mut [f64]) {
    if vented < 0.0 {
        if -vented >= was {
            cut_q[n] = 0.0;
        } else {
            cut_q[n] -= cut_q[n] * (-vented / was);
        }
    }
}

/**
    `PassiveModel::pass_air`'s work at node `n`, for one core's step and a part's of several: `passed` cm^3 of its
    passage's volume gone to its cut-off air (come back, where negative), its passage's volume now `vol`, its
    cut-off air's before `was`, and whether its wall is held at its strength's limit. */
/*
    (the content of `passed` cm^3 at the node's pressure: a held wall's node's over its held compliance, its
    air's own at that pressure) */
#[inline]
pub(crate) fn pass_air(n: usize, passed: f64, vol: f64, was: f64, held: bool, q: &mut [f64], q_prev: &mut [f64], cut_q: &mut [f64]) {
    let by = if passed > 0.0 {
        let share = if held { passed / (AMBIENT_DENSITY_CGS * SOUND_VELOCITY_CGS * SOUND_VELOCITY_CGS * WALL_HELD_COMPLIANCE) } else { passed / (vol + passed) };
        -share * q[n]
    } else if -passed >= was {
        cut_q[n]
    } else {
        cut_q[n] * (-passed / was)
    };
    cut_q[n] -= by;
    q[n] += by;
    q_prev[n] += by;
}

/**
    The share of an element's passage kept where a contact cuts some of it off: `passed` cm^2 of the `was` cm^2 it
    was last laid with gone to the air cut off beside it; all of it where none goes (`PassiveModel::held_by`). */
#[inline]
pub(crate) fn kept_share(was: f64, passed: f64) -> f64 {
    if passed > 0.0 {
        ((was - passed) / was).max(0.0)
    } else {
        1.0
    }
}

/**
    The share of an element's passage, `area` cm^2 as now laid, whose air was moving before cut-off air was let
    back into it -- `back` cm^2 of it; all of it where a contact cut more off, or nothing passed
    (`PassiveModel::held_by`): the air let back was at rest, and the passage's momentum is shared with it. */
#[inline]
pub(crate) fn moving_share(area: f64, back: f64) -> f64 {
    if back > 0.0 {
        ((area - back) / area).max(0.0)
    } else {
        1.0
    }
}

/**
    What passed between an element's passage and the air cut off beside it as both are laid again (cm^2; to the air
    beside it positive, back from it negative): what the one lost of what the other gained, the lesser of the two --
    and nothing where both grew or both shrank, or either stood. The rest of either's change is its walls' own
    motion: air its walls press out from beside a passage, or draw in there, is no air let back into the passage or
    cut off from it (`PassiveModel::held_by`'s third and fourth). Taken for air let back, every change of the air
    beside a passage took its share of the passage's momentum: where the air under a tongue's tip moves with the
    tongue, frame after frame, the flow over it lost that share each time -- and through a shut passage all of it. */
#[inline]
pub(crate) fn passed_between(passage_was: f64, passage: f64, beside_was: f64, beside: f64) -> f64 {
    let (lost, gained) = (passage_was - passage, beside - beside_was);
    if lost > 0.0 && gained > 0.0 {
        lost.min(gained)
    } else if lost < 0.0 && gained < 0.0 {
        lost.max(gained)
    } else {
        0.0
    }
}

/**
    What a moving node's wall is to do as a step is laid (`PassiveModel::wall_turn`): stand at its scored place; be
    seized at its limit, with the pressure it then holds; stay held; hold another pressure, its limit having moved;
    or be released, back at its scored place. */
#[derive(Clone, Copy, Debug, PartialEq)]
enum Turn {
    Stand,
    Seize(f64),
    Stay,
    Move(f64),
    Release,
}

/**
    A section that can hold air in as it moves (PassiveModel::hold_wall).
    The pharynx, mouth, velic port, nasal isthmus and external nares have
    moving walls. Use the general wall limit at both nasal apertures. */
fn wall_moves(section: usize) -> bool {
    (tube::FIRST_PHARYNX_SECTION..=tube::LAST_MOUTH_SECTION).contains(&section)
        || (tube::FIRST_NOSE_SECTION..tube::FIRST_NOSE_SECTION + tube::VELIC_PORT_SECTIONS).contains(&section)
        || tube::NASAL_APERTURES.contains(&section)
}

/**
    The walls `Strength` names, and the two a strength is measured for, men and women (acoustics/tract.json,
    `walls.strength.measured`). */
const STRENGTH_WALLS: usize = 6;
const SEXES_MEASURED: usize = 2;

/**
    acoustics/tract.json's `walls.strength` as `wall_strength` reads it: each wall's measure, men's and women's (kPa;
    the walls in `Strength`'s order), and every tissue's walls' resonance over 2.4's (a rigid wall's, with none of
    its own, men's). */
struct StrengthTable {
    walls: [[f64; SEXES_MEASURED]; STRENGTH_WALLS],
    tissues: Vec<(String, f64)>,
    men: f64,
    women: f64,
}

/**
    The walls' strength for a tissue (`tissue_factors`' names and numbers): each wall's measure as acoustics/tract.json
    `walls.strength.walls` names it, that measure's mean over the studies held -- each study's mean weighed by its
    people, men's and women's apart (`measured.rows`) -- and between men's and women's as the tissue's walls' resonance
    lies between theirs (`walls.tissues`: men's at men's and below, women's at women's and above; 2.4's walls and a
    rigid wall, men's). */
pub fn wall_strength(tissue: &str) -> Strength {
    static TABLE: std::sync::OnceLock<StrengthTable> = std::sync::OnceLock::new();
    let t = TABLE.get_or_init(|| {
        let table: serde_json::Value = serde_json::from_str(include_str!("../../acoustics/tract.json")).expect("acoustics/tract.json");
        let strength = &table["walls"]["strength"];
        let mean = |site: &str, sex: &str| -> f64 {
            let (mut sum, mut people) = (0.0, 0.0);
            for row in strength["measured"]["rows"].as_array().expect("acoustics/tract.json walls.strength.measured.rows") {
                if row[0] == site && row[1] == sex {
                    let n = row[4].as_f64().expect("a measured row's people");
                    sum += n * row[2].as_f64().expect("a measured row's mean");
                    people += n;
                }
            }
            assert!(people > 0.0, "acoustics/tract.json walls.strength: no {sex}'s {site} measured");
            sum / people
        };
        let wall = |name: &str, key: &str| -> [f64; SEXES_MEASURED] {
            let site = strength["walls"][name][key].as_str().unwrap_or_else(|| panic!("acoustics/tract.json walls.strength.walls.{name}.{key}: a measure's name"));
            [mean(site, "men"), mean(site, "women")]
        };
        let tissues = &table["walls"]["tissues"];
        let resonance = |name: &str| tissues[name]["wallResonance"].as_f64().unwrap_or_else(|| panic!("acoustics/tract.json walls.tissues.{name}.wallResonance"));
        let (men, women) = (resonance("men"), resonance("women"));
        StrengthTable {
            walls: [wall("tongue", "back"), wall("tongue", "front"), wall("lowerLip", "site"), wall("lowerIncisors", "site"), wall("other", "site"), wall("velum", "site")],
            tissues: tissues.as_object().expect("walls.tissues").iter().filter(|(_, v)| v.is_object()).map(|(name, v)| (name.clone(), v["wallResonance"].as_f64().unwrap_or(men))).collect(),
            men,
            women,
        }
    });
    let resonance = if tissue == "2.4" {
        t.men
    } else if let Ok(r) = tissue.parse::<f64>() {
        assert!(r > 0.0 && r.is_finite(), "tissue={tissue}: a resonance over 2.4's walls' must be positive");
        r
    } else {
        t.tissues.iter().find(|(name, _)| name == tissue).unwrap_or_else(|| panic!("tissue={tissue}: 2.4, a number or one of acoustics/tract.json's walls.tissues")).1
    };
    let women = ((resonance - t.men) / (t.women - t.men)).clamp(0.0, 1.0);
    let of = |w: [f64; SEXES_MEASURED]| (w[0] + women * (w[1] - w[0])) * crate::constants::DPA_PER_KPA;
    let [tongue_back, tongue_front, lower_lip, lower_incisors, other, velum] = t.walls.map(of);
    Strength { tongue_back, tongue_front, lower_lip, lower_incisors, other, velum }
}

#[cfg(test)]
mod tests {
    use super::*;

    /**
        A share's closed form is the implicit midpoint's: for a pressure v seen over a step, the flux y v + h and the
        branches' new charges solve c_0 (P0+ - P0)/dt = q, c_i (P_i+ - P_i)/dt = g_i (v - P0m - P_im),
        q = g_0 (v - P0m) + sum_i g_i (v - P0m - P_im), m the means -- from a wide duct's share to a closure's, whose
        fastest branch relaxes 1e5 times in a step.
        The engine's names (PassiveModel::acoustics): vocalwind the passive core as it sings, vocalfork the same core with
        2.4's loss laws unless a losses= is said, and neither 2.4's own network.
        The radiation's categories (acoustics/radiation.json, OpenWInD's Pade form): the planar piston's gives 2.4's own
        resistance and inertance at every opening, to rounding; the unflanged pipe's its smaller end correction and, below
        kr 1, half its resistance; radiation= reaches the model, and 2.4 asks for 2.4's own. */
    // (Below kr 1 the resistance a mass and a resistance in parallel present is (omega L)^2 / R.)
    #[test]
    fn the_radiations_categories() {
        let piston = radiation_category("piston").expect("piston");
        let unflanged = radiation_category("unflanged").expect("unflanged");
        for area in [0.15, 0.8, 2.5, 6.0] {
            let (r24, l24) = super::super::tds::radiation_at(area);
            let (r, l) = pade_radiation(area, piston.0, piston.1);
            assert!((r / r24 - 1.0).abs() < 1e-12 && (l / l24 - 1.0).abs() < 1e-12, "{area} cm2: {r} {l} against 2.4's {r24} {l24}");
            let (ru, lu) = pade_radiation(area, unflanged.0, unflanged.1);
            assert!((lu / l - 0.6133 / piston.0).abs() < 1e-12);
            assert!(((lu * lu / ru) / (l * l / r) - 0.5).abs() < 1e-3, "{area}: {}", (lu * lu / ru) / (l * l / r));
        }
        assert_eq!(radiation_category("2.4"), None);
        let (sp, _) = crate::v24::speaker::Speaker::read(&crate::blend::Voices::read(&crate::blend::voices_file()).unwrap().file(&crate::blend::synthesis_home(), "JD2").unwrap())
            .map(|s| (s, ())).unwrap_or_else(|e| panic!("{e}"));
        let (mut model, _) = PassiveModel::for_speaker(&sp.tract, &sp.glottis, TdsModel::new().options);
        assert_eq!(model.radiation_law, None);
        model.take_switches(&["radiation=unflanged".to_string()]);
        assert_eq!(model.radiation_law, Some(unflanged));
    }

    /// JD2's network (for_speaker) laid on its shape `shape`, and that shape's tube's coefficients.
    fn jd2_laid(shape: &str) -> (PassiveModel, TubeCoefficients) {
        let sp = crate::v24::speaker::Speaker::read(&crate::blend::Voices::read(&crate::blend::voices_file()).unwrap().file(&crate::blend::synthesis_home(), "JD2").unwrap()).unwrap_or_else(|e| panic!("{e}"));
        let options = TdsModel::new().options;
        let (mut model, _) = PassiveModel::for_speaker(&sp.tract, &sp.glottis, options);
        let mut t = sp.tract.clone();
        let p = t.shape(shape).expect("a shape");
        t.calculate(&p);
        let mut tube = Tube::new();
        tube.set_from_tract(&t.tube());
        let mut tds = TdsModel::new();
        tds.options = options;
        tds.set_tube(&tube, false);
        let mut k = TubeCoefficients::default();
        tds.tube_coefficients(&mut k);
        model.lay_tract(&k);
        (model, k)
    }

    /**
        The walls' tissues (acoustics/tract.json walls.tissues): men's 2.4's own, exactly; a woman's walls' resonance 1.14
        times 2.4's, their mass and damping 1/1.14^2 of it and their stiffness kept, by her name or her number alike;
        rigid walls 10^12 times as heavy. tissue= and sinuswalls=, asked of a network already laid, reach every wall at
        its next lay though no node's air has changed -- a duct's wall its tissue's, a sinus's as measured
        (`sinusWalls`), which only a rigid tissue reaches, or under sinuswalls=2.4 the ducts'. (Before 22 November 2026
        a wall whose node's air stood kept the tissue it was laid with: a body's nose and sinuses sang on 2.4's walls
        whatever its tissue.) */
    /*
        (JD2's network laid on its /a/, asked a tissue and laid again on the same tube: every wall's mass, damping
        and spring as that tissue gives them) */
    #[test]
    fn the_walls_tissues() {
        assert_eq!(tissue_factors("2.4"), (1.0, 1.0, 1.0));
        assert_eq!(tissue_factors("men"), (1.0, 1.0, 1.0));
        let s = 1.0 / (1.14 * 1.14);
        assert_eq!(tissue_factors("women"), (s, s, 1.0));
        assert_eq!(tissue_factors("1.14"), tissue_factors("women"));
        assert_eq!(tissue_factors("rigid"), (1e12, 1.0, 1.0));
        assert_eq!([sinus_mass_factor("2.4"), sinus_mass_factor("men"), sinus_mass_factor("women"), sinus_mass_factor("1.14"), sinus_mass_factor("rigid")], [1.0, 1.0, 1.0, 1.0, 1e12]);
        let mut model = PassiveModel::new(&Tube::new(), TdsModel::new().options);
        assert_eq!(model.wall_tissue, (1.0, 1.0, 1.0));
        model.wall_laid.iter_mut().for_each(|b| *b = 0);
        model.take_switches(&["tissue=women".to_string()]);
        assert_eq!(model.wall_tissue, (s, s, 1.0));
        assert!(model.wall_laid.iter().all(|&b| b == u64::MAX));
        let (mut model, k) = jd2_laid("a");
        for (asked, duct, sinus) in [
            ("tissue=women", (s, s, 1.0), (SINUS_WALL_MASS_PER_UNIT_AREA_CGS, SINUS_WALL_DAMPING_PER_UNIT_AREA_CGS)),
            ("tissue=rigid", (1e12, 1.0, 1.0), (SINUS_WALL_MASS_PER_UNIT_AREA_CGS * 1e12, SINUS_WALL_DAMPING_PER_UNIT_AREA_CGS)),
            ("sinuswalls=2.4", (1e12, 1.0, 1.0), (WALL_MASS_PER_UNIT_AREA_CGS * 1e12, WALL_DAMPING_PER_UNIT_AREA_CGS)),
            ("tissue=men", (1.0, 1.0, 1.0), (WALL_MASS_PER_UNIT_AREA_CGS, WALL_DAMPING_PER_UNIT_AREA_CGS)),
            ("sinuswalls=measured", (1.0, 1.0, 1.0), (SINUS_WALL_MASS_PER_UNIT_AREA_CGS, SINUS_WALL_DAMPING_PER_UNIT_AREA_CGS)),
        ] {
            model.take_switches(&[asked.to_string()]);
            model.lay_tract(&k);
            let (mut ducts, mut sinuses) = (0, 0);
            for n in 0..model.wall_edge.len() {
                let e = model.wall_edge[n];
                if e == NONE {
                    continue;
                }
                let surface = model.surf[n].max(MIN_AREA_CM2);
                let to = model.edges[e - model.fe_edges].to;
                let ((mass, damping), stiffness) = if model.cavity.contains(&n) {
                    sinuses += 1;
                    let stiffness = if model.sinus_walls_measured { SINUS_WALL_STIFFNESS_PER_UNIT_AREA_CGS } else { WALL_STIFFNESS_PER_UNIT_AREA_CGS };
                    (sinus, stiffness)
                } else {
                    ducts += 1;
                    ((WALL_MASS_PER_UNIT_AREA_CGS * duct.0, WALL_DAMPING_PER_UNIT_AREA_CGS * duct.1), WALL_STIFFNESS_PER_UNIT_AREA_CGS * duct.2)
                };
                let near = |x: f64, y: f64| (x / y - 1.0).abs() < 1e-14;
                assert!(near(model.mu[e], mass / surface) && near(model.r[e], damping / surface) && near(model.mp[to], surface / stiffness), "{asked}: node {n}'s wall {} {} {} against {} {} {}", model.mu[e], model.r[e], model.mp[to], mass / surface, damping / surface, surface / stiffness);
            }
            assert!(ducts > 100 && sinuses == tube::NUM_SINUS_SECTIONS, "{asked}: {ducts} ducts' walls, {sinuses} sinuses'");
        }
    }

    /**
        The sinuses' walls as measured (acoustics/tract.json `sinusWalls`: J. Dang & K. Honda 1996): each sinus's zero --
        where its branch's impedance vanishes, on the engine's own laid network: its neck's mass and resistance, its
        cavity's compliance, its wall's mass, damping and spring -- within 2% of the antiresonance they measured, and as
        wide as theirs, 100 to 200 Hz. On the ducts' walls (sinuswalls=2.4, 2.4's time-domain network's) up to 4% off and
        narrower than any they measured. */
    // (their Table VII's order, 2.4's: the sphenoidal's large and small cavities, the maxillary, the frontal; Hz)
    #[test]
    fn the_sinuses_zeros_where_they_were_measured() {
        const MEASURED_HZ: [f64; tube::NUM_SINUS_SECTIONS] = [1300.0, 1700.0, 550.0, 750.0];
        const MEASURED_WIDTHS_HZ: (f64, f64) = (100.0, 200.0);
        const WITHIN: f64 = 0.02;
        let zeros = |model: &PassiveModel| -> Vec<(f64, f64)> {
            (0..tube::NUM_SINUS_SECTIONS)
                .map(|n| {
                    let (neck, cavity) = (model.neck[n], model.cavity[n]);
                    let wall = model.wall_edge[cavity];
                    let spring = model.edges[wall - model.fe_edges].to;
                    let branch = |s: frequency::Complex| {
                        let wall = s * model.mu[wall] + frequency::Complex::new(model.r[wall], 0.0) + (s * model.mp[spring]).recip();
                        s * model.mu[neck] + frequency::Complex::new(model.r[neck], 0.0) + (s * model.mp[cavity] + wall.recip()).recip()
                    };
                    let zero = frequency::pole(branch, frequency::Complex::resonance(MEASURED_HZ[n], MEASURED_WIDTHS_HZ.0)).expect("a zero");
                    zero.frequency_and_bandwidth()
                })
                .collect()
        };
        let (mut model, k) = jd2_laid("a");
        let measured = zeros(&model);
        for (n, &(hz, width)) in measured.iter().enumerate() {
            assert!((hz / MEASURED_HZ[n] - 1.0).abs() < WITHIN && width >= MEASURED_WIDTHS_HZ.0 && width <= MEASURED_WIDTHS_HZ.1, "sinus {n}: {hz:.0} Hz, {width:.0} wide, against {} measured, {:?} wide; all {measured:?}", MEASURED_HZ[n], MEASURED_WIDTHS_HZ);
        }
        model.take_switches(&["sinuswalls=2.4".to_string()]);
        model.lay_tract(&k);
        let ducts = zeros(&model);
        assert!(ducts.iter().all(|&(_, width)| width < MEASURED_WIDTHS_HZ.0), "on the ducts' walls {ducts:?}");
        println!("the sinuses' zeros (Hz, width): as measured {measured:?}; on the ducts' walls {ducts:?}");
    }

    #[test]
    fn the_engines_names() {
        let asked = |v: &[&str]| PassiveModel::acoustics(&v.iter().map(|s| s.to_string()).collect::<Vec<_>>());
        let said = |v: &[&str]| Some(v.iter().map(|s| s.to_string()).collect::<Vec<_>>());
        assert_eq!(asked(&["acoustics=vocalwind", "cores=2"]), said(&["acoustics=vocalwind", "cores=2"]));
        assert_eq!(asked(&["acoustics=vocalfork", "cores=2"]), said(&["losses=2.4", "acoustics=vocalfork", "cores=2"]));
        assert_eq!(asked(&["acoustics=vocalfork", "losses=zk"]), said(&["acoustics=vocalfork", "losses=zk"]));
        assert_eq!(asked(&["version=2.4", "acoustics=2.4"]), None);
        assert_eq!(asked(&["version=2.4"]), None);
    }

    /*
        (the share laid as `lay` lays one, on the model's first element's middle node)

        what it holds, and the pressure it sees

        the midpoint's equations, each to rounding against its own terms */
    #[test]
    fn a_shares_closed_form_is_the_implicit_midpoints() {
        let template = Tube::new();
        let mut model = PassiveModel::new(&template, TdsModel::new().options);
        model.thermal_layer = true;
        model.set_rate(240_000.0);
        let dt = model.time_step;
        let stiffness = AMBIENT_DENSITY_CGS * SOUND_VELOCITY_CGS * SOUND_VELOCITY_CGS;
        let diffusivity = HEAT_CONDUCTION_CGS / (AMBIENT_DENSITY_CGS * SPECIFIC_HEAT_CGS);
        for (area, length) in [(4.0, 0.1), (0.05, 0.13), (MIN_AREA_CM2, 0.08)] {
            let (c0, unit) = ((ADIABATIC_CONSTANT - 1.0) * area * length / stiffness, PI * diffusivity * (ADIABATIC_CONSTANT - 1.0) * length / stiffness);
            let share = 1;
            let node = model.elements[0].nodes[1];
            model.tc0.iter_mut().for_each(|x| *x = 0.0);
            model.ty.iter_mut().for_each(|x| *x = 0.0);
            model.tc0[share] = c0;
            model.tunit[share] = unit;
            (model.tgh[share], model.tci[share], model.tsum[share], model.ty[share]) = thermal_share(c0, unit, dt);
            assert!(0.5 * dt * model.ty[share] < c0, "dt y / 2 under the share's c_0");
            let held: [f64; THERMAL_N] = std::array::from_fn(|j| (0.3 + 0.17 * j as f64) * if j % 2 == 0 { 1.0 } else { -1.0 });
            for j in 0..THERMAL_N {
                model.ts[share][j] = held[j] * if j == 0 { c0 } else { c0 * DIFFUSIVE_A[j - 1] };
            }
            let v = 0.77;
            model.pt_start[node] = v;
            model.pt[node] = v;
            model.thermal_answers();
            let before = model.ts[share];
            let lost = model.thermal_step(true);
            let q = model.node_flux[node];
            assert!((q - (model.ty[share] * v + model.th[share])).abs() <= 1e-12 * q.abs());
            let c = |j: usize| if j == 0 { c0 } else { c0 * DIFFUSIVE_A[j - 1] };
            let mean = |j: usize| 0.5 * (before[j] + model.ts[share][j]) / c(j);
            let (g0, across) = (unit * DIFFUSIVE_A0, v - mean(0));
            let mut flux = g0 * across;
            let mut loss = g0 * across * across;
            for i in 0..DIFFUSIVE_N {
                let g = unit * DIFFUSIVE_A[i] / DIFFUSIVE_B[i];
                let qi = g * (across - mean(1 + i));
                let stepped = (model.ts[share][1 + i] - before[1 + i]) / dt;
                assert!((stepped - qi).abs() <= 1e-9 * (stepped.abs() + g * (across.abs() + mean(1 + i).abs())), "branch {i} of area {area}: {stepped} against {qi}");
                flux += stepped;
                loss += stepped * stepped / g;
            }
            assert!((flux - q).abs() <= 1e-9 * q.abs(), "area {area}: the flux {q} against its branches' {flux}");
            assert!(((model.ts[share][0] - before[0]) / dt - q).abs() <= 1e-12 * q.abs());
            assert!((lost - loss).abs() <= 1e-9 * loss, "area {area}: the losses {lost} against {loss}");
        }
    }

    /**
        Nothing gives the air energy but the breath and the walls (research/VOCAL_TRACT_PASSIVE_CORE.md, "One
        mechanism"). A tube driven hard -- the lungs at 16,000 dPa through a glottis held wide, three sections of the
        mouth shut and opened again within 50 ms, their noise on -- sounds a finite flow at every step; what its losses
        have taken never falls from one step to the next; its identity holds to rounding with no term but the lungs',
        the walls' and the losses'; and it never holds more than the lungs and the walls gave. */
    // (shut over the first 15 ms, held shut, opened over the last 15: half a cosine each way)
    #[test]
    fn nothing_gives_but_the_breath_and_the_walls() {
        let mut tube = Tube::new();
        let mut tds = TdsModel::new();
        let mut k = TubeCoefficients::default();
        tds.set_tube(&tube, false);
        tds.tube_coefficients(&mut k);
        let mut model = PassiveModel::new(&tube, TdsModel::new().options);
        let glottis = ([0.15, 0.15], [0.4, 0.4]);
        let steps = model.steps_needed(&k, &glottis.0);
        let rate = AUDIO_SAMPLING_RATE_HZ as f64 * steps as f64;
        model.set_rate(rate);
        tds.set_rate(rate);
        model.account = Some(Box::default());
        model.set_glottis_sections(&glottis.0, &glottis.1);
        model.set_pressure_source(16_000.0, tube::FIRST_TRACHEA_SECTION as i32);
        let (shut, wide) = (tube::FIRST_MOUTH_SECTION + 20, tube.section[tube::FIRST_MOUTH_SECTION + 20].area_cm2);
        let n = (0.05 * rate) as usize;
        let (mut lost, mut most) = (0.0, 0.0f64);
        for i in 0..n {
            let t = i as f64 / n as f64;
            let open = if t < 0.3 { 0.5 * (1.0 + (PI * t / 0.3).cos()) } else if t < 0.7 { 0.0 } else { 0.5 * (1.0 - (PI * (t - 0.7) / 0.3).cos()) };
            for section in tube.section[shut..shut + 3].iter_mut() {
                section.area_cm2 = (wide * open).max(tube::MIN_AREA_CM2);
                section.volume_cm3 = section.area_cm2 * section.length_cm;
            }
            tds.set_tube(&tube, false);
            tds.tube_coefficients(&mut k);
            let sounded = model.proceed_time_step_with(&k).total;
            assert!(sounded.is_finite(), "step {i}: the flow radiated {sounded}");
            let a = model.account.as_ref().unwrap();
            assert!(a.losses >= lost, "step {i}: the losses gave {:.3e} erg", lost - a.losses);
            assert!(a.energy <= (a.lungs + a.volumes + a.geometry) * (1.0 + 1e-9) + 1e-6, "step {i}: it holds {:.6e} erg where the lungs and the walls have given {:.6e}", a.energy, a.lungs + a.volumes + a.geometry);
            lost = a.losses;
            most = most.max(sounded.abs());
        }
        let a = model.account.as_ref().unwrap();
        assert!(most > 100.0, "a flow sounded: {most:.1} cm3/s at the most");
        assert!(a.worst_residual <= 1e-9 * a.peak, "the identity's worst residual a step {:.2e} of its peak", a.worst_residual / a.peak);
        assert!(a.losses > 0.5 * a.lungs && a.lungs > 0.0, "the lungs gave {:.3e} erg, the losses took {:.3e}", a.lungs, a.losses);
    }

    /**
        A jet's noise is the breath's own energy, handed on: through a held constriction the jet's turbulence is fed,
        strikes and decays, never under nothing, and the identity holds with it in the energy -- what its push gives
        the air its store gives up, exactly, whatever the noise's sample. */
    // (the tongue's: a fricative's constriction, its jet striking the teeth a centimetre on)
    #[test]
    fn a_jets_noise_is_the_breaths_own() {
        let mut tube = Tube::new();
        let narrow = tube::FIRST_MOUTH_SECTION + 20;
        for section in tube.section[narrow..narrow + 3].iter_mut() {
            section.area_cm2 = 0.08;
            section.volume_cm3 = section.area_cm2 * section.length_cm;
            section.articulator = tube::Articulator::Tongue;
        }
        let end = tube.section[narrow + 2];
        tube.incisor_pos_cm = end.pos_cm + end.length_cm + 1.0;
        tube.tongue_tip_side_elevation = 1.0;
        let mut tds = TdsModel::new();
        let mut k = TubeCoefficients::default();
        tds.set_tube(&tube, false);
        tds.tube_coefficients(&mut k);
        let mut model = PassiveModel::new(&tube, TdsModel::new().options);
        let glottis = ([0.15, 0.15], [0.3, 0.3]);
        let rate = AUDIO_SAMPLING_RATE_HZ as f64 * model.steps_needed(&k, &glottis.0) as f64;
        model.set_rate(rate);
        model.account = Some(Box::default());
        model.set_glottis_sections(&glottis.0, &glottis.1);
        model.set_pressure_source(8_000.0, tube::FIRST_TRACHEA_SECTION as i32);
        let (mut held, mut struck, mut lost) = (0.0f64, 0usize, 0.0);
        for i in 0..(0.04 * rate) as usize {
            model.proceed_time_step_with(&k);
            assert!(model.stores.iter().all(|v| v.is_finite() && *v >= 0.0), "step {i}: the jets' turbulence {:?} erg", model.stores);
            let a = model.account.as_ref().unwrap();
            assert!(a.losses >= lost, "step {i}: the losses gave {:.3e} erg", lost - a.losses);
            lost = a.losses;
            held = held.max(model.stores.iter().sum());
            struck += model.struck_list.len();
        }
        let a = model.account.as_ref().unwrap();
        assert!(struck > 0 && held > 0.0, "a jet's turbulence struck ({struck} element-steps), holding {held:.3e} erg at the most");
        assert!(a.worst_residual <= 1e-9 * a.peak, "the identity's worst residual a step {:.2e} of its peak", a.worst_residual / a.peak);
    }

    #[test]
    fn the_narrowest_tongue_jet_is_separate_from_the_lips() {
        let mut k = TubeCoefficients::default();
        let mut sample = JetSources::default();
        sample.tongue_jets(&k);
        assert!(sample.passages.iter().all(Option::is_none));
        let front = tube::LAST_MOUTH_SECTION;
        let back = tube::FIRST_PHARYNX_SECTION;
        k.length[back..=front].fill(0.5);
        k.incisor_pos_cm = (front - back) as f64 * 0.5;
        k.num_constrictions = 3;
        for (i, g) in k.constriction[..3].iter_mut().enumerate() {
            g.narrowest = front - i;
            g.diameter = 0.25;
            g.strike_count = 1;
            g.kind = if i == 0 { LIPS_JET } else { crate::v24::tds::TONGUE_JETS[i - 1] };
            g.on_teeth = 0.5 * i as f64;
            g.struck = 1.5;
            g.grown = 1.25;
        }
        k.area[front] = 0.04;
        k.area[front - 1] = 0.13;
        k.area[front - 2] = 0.11;
        sample.outward = [11., 21.];
        sample.tongue_jets(&k);
        let g = sample.passages[0].unwrap();
        assert_eq!(sample.outward, [21., 11.]);
        assert_eq!(sample.passages[1].unwrap().area_cm2, 0.13);
        assert_eq!([g.behind_incisors_cm, g.to_lips_cm, g.area_cm2, g.struck_cm2, g.on_teeth, g.grown], [0.75, 1.25, 0.11, 1.5, 1., 1.25]);
        k.constriction[2].strike_count = 0;
        sample.tongue_jets(&k);
        assert_eq!(sample.passages[0].unwrap().on_teeth, 0.5);
        assert!(sample.passages[1].is_none());
        k.constriction[1].diameter = 0.;
        sample.tongue_jets(&k);
        assert!(sample.passages.iter().all(Option::is_none));
    }

    #[test]
    fn jets_sharing_a_store_take_only_their_own_work() {
        let mut model = PassiveModel::new(&Tube::new(), TdsModel::new().options);
        model.stores[0] = 1.0;
        let mut struck = [[0.0; 4]; JET_KINDS];
        for (kind, s) in struck.iter_mut().enumerate().take(PAIR) {
            model.regions.push((0, 0.5));
            model.jet_terms.push(JetTerm { kind, held: 0.5, region: (kind, kind + 1), ..JetTerm::NO_TERM });
            *s = [1.0, 0.25, 0.0, 0.0];
        }
        let mut fed = [0.0; STORES];
        fed[0] = 0.125;
        assert_eq!(model.jets_settle(&struck, &mut fed, 0.0), 0.125);
        assert_eq!(model.stores[0], 0.625);
    }

    /**
        The air's velocity stands as an element is laid anew: its momenta go by its length's stretch, so that its
        flow goes as its area and its speed not at all -- no speed made of a closing constriction (the flow held,
        2.4's way, made it sixty-fold as an area closed to its sixtieth). */
    // (the section narrowed to a sixtieth and longer by a tenth, and laid: before any pressure has acted on it)
    #[test]
    fn the_airs_velocity_stands_as_a_wall_moves() {
        let mut tube = Tube::new();
        let mut tds = TdsModel::new();
        let mut k = TubeCoefficients::default();
        tds.set_tube(&tube, false);
        tds.tube_coefficients(&mut k);
        let mut model = PassiveModel::new(&tube, TdsModel::new().options);
        let glottis = ([0.15, 0.15], [0.2, 0.2]);
        let rate = AUDIO_SAMPLING_RATE_HZ as f64 * model.steps_needed(&k, &glottis.0) as f64;
        model.set_rate(rate);
        tds.set_rate(rate);
        model.take_switches(&["noise=0".into()]);
        model.set_glottis_sections(&glottis.0, &glottis.1);
        model.set_pressure_source(8_000.0, tube::FIRST_TRACHEA_SECTION as i32);
        for _ in 0..(0.02 * rate) as usize {
            model.proceed_time_step_with(&k);
        }
        let section = tube::FIRST_MOUTH_SECTION + 20;
        let e = model.first_element[section];
        let (flow, area) = (0.5 * (model.u[2 * e] + model.u[2 * e + 1]), k.area[section]);
        assert!(flow > 50.0, "a flow through the mouth: {flow:.1} cm3/s");
        tube.section[section].area_cm2 = area / 60.0;
        tube.section[section].length_cm *= 1.1;
        tds.set_tube(&tube, false);
        tds.tube_coefficients(&mut k);
        model.lay(&k, None);
        let [stretch, widening, moving, _] = model.held_by[e];
        assert!((stretch - 1.1).abs() < 1e-12 && (widening - 1.0 / 60.0).abs() < 1e-12 && moving == 1.0, "held by its stretch {stretch} and its widening {widening}, all of it moving ({moving})");
        for q in 0..2 {
            let held = model.pi[2 * e + q] * stretch / model.mu[2 * e + q];
            let was = model.u[2 * e + q];
            assert!((held / (area / 60.0) - was / area).abs() < 1e-9 * (was / area).abs(), "its speed {:.3} cm/s, then {:.3}", was / area, held / (area / 60.0));
        }
    }

    /**
        The air a wall displaces is counted: a section narrowed sinks at its nodes the volume its walls took from
        it, and nothing where only its length is laid out anew. */
    /*
        (longer alone: the line laid out anew)

        (then narrower by a quarter) */
    #[test]
    fn the_air_a_wall_displaces_is_counted() {
        let mut tube = Tube::new();
        let mut tds = TdsModel::new();
        let mut k = TubeCoefficients::default();
        tds.set_tube(&tube, false);
        tds.tube_coefficients(&mut k);
        let mut model = PassiveModel::new(&tube, TdsModel::new().options);
        let glottis = ([0.15, 0.15], [0.2, 0.2]);
        let rate = AUDIO_SAMPLING_RATE_HZ as f64 * model.steps_needed(&k, &glottis.0) as f64;
        model.set_rate(rate);
        tds.set_rate(rate);
        model.set_glottis_sections(&glottis.0, &glottis.1);
        model.proceed_time_step_with(&k);
        let section = tube::FIRST_MOUTH_SECTION + 20;
        let (area, length) = (k.area[section], k.length[section]);
        tube.section[section].length_cm = 1.2 * length;
        tds.set_tube(&tube, false);
        tds.tube_coefficients(&mut k);
        model.lay_tract(&k);
        assert!(model.moved.iter().all(|v| v.abs() < 1e-12), "a longer section displaces nothing: {:?}", model.moved.iter().cloned().fold(0.0f64, |m, v| m.max(v.abs())));
        tube.section[section].area_cm2 = 0.75 * area;
        tds.set_tube(&tube, false);
        tds.tube_coefficients(&mut k);
        model.lay_tract(&k);
        let displaced: f64 = model.moved.iter().sum();
        assert!((displaced + 0.25 * area * 1.2 * length).abs() < 1e-9, "its walls took {:.6} cm3 of its {:.6}", -displaced, area * 1.2 * length);
    }

    #[test]
    fn nasal_apertures_pay_for_the_air_they_displace() {
        let mut tube = Tube::new();
        let mut tds = TdsModel::new();
        let mut k = TubeCoefficients::default();
        tds.set_tube(&tube, false);
        tds.tube_coefficients(&mut k);
        let mut model = PassiveModel::new(&tube, tds.options);
        let glottis = ([0.15, 0.15], [0.2, 0.2]);
        let rate = AUDIO_SAMPLING_RATE_HZ as f64 * model.steps_needed(&k, &glottis.0) as f64;
        model.set_rate(rate);
        tds.set_rate(rate);
        model.account = Some(Box::default());
        model.set_glottis_sections(&glottis.0, &glottis.1);
        assert_eq!(model.proceed_time_step_with(&k).total, 0.);
        let n = (0.02 * rate) as usize;
        for section in tube::NASAL_APERTURES {
            assert_eq!(model.section_press(&k, section), Some(model.strength.other));
            let rest = tube.section[section].area_cm2;
            let mut peak = 0.0_f64;
            let mut losses = model.account.as_ref().unwrap().losses;
            for i in 1..=n {
                let s = &mut tube.section[section];
                let t = PI * i as f64 / n as f64;
                s.area_cm2 = rest * (1. - HALF * t.sin().powi(2));
                s.volume_cm3 = s.area_cm2 * s.length_cm;
                tds.set_tube(&tube, false);
                tds.tube_coefficients(&mut k);
                let out = model.proceed_time_step_with(&k);
                assert!(out.nostrils.is_finite());
                peak = peak.max(out.nostrils.abs());
                let a = model.account.as_ref().unwrap();
                assert!(a.lungs == 0. && a.losses >= losses);
                assert!(a.energy <= (a.volumes + a.geometry) * (1. + 1e-9) + 1e-6);
                losses = a.losses;
            }
            let a = model.account.as_ref().unwrap();
            println!("aperture {section} rest {rest:.3} cm², peak {peak:.5} cm³/s, cumulative wall and geometry {:.8} erg, losses {:.8}, stored {:.8}, worst step {:.3e}",
                a.volumes + a.geometry, a.losses, a.energy, a.worst_residual);
            assert!(peak > 0. && a.losses > 0. && a.worst_residual <= 1e-9 * a.peak);
        }
    }

    /**
        A surfaces' factor a unit in its last place from the last lays every element again, bit for bit as a model
        given it from the first: its key, which takes the factor but for its last five bits, does not keep them. */
    #[test]
    fn a_surfaces_factor_a_unit_away_lays_every_element_again() {
        let template = Tube::new();
        let mut k = TubeCoefficients::default();
        let mut tds = TdsModel::new();
        tds.set_tube(&template, false);
        tds.tube_coefficients(&mut k);
        let mut model = PassiveModel::new(&template, TdsModel::new().options);
        model.lay(&k, None);
        let next = format!("surfaces={}", f64::from_bits(model.surfaces.to_bits() + 1));
        model.take_switches(std::slice::from_ref(&next));
        model.lay(&k, None);
        assert!(model.fresh.iter().all(|&fresh| fresh), "{next}: every element laid again");
        let mut given = PassiveModel::new(&template, TdsModel::new().options);
        given.take_switches(std::slice::from_ref(&next));
        given.lay(&k, None);
        for e in 0..model.elements.len() {
            assert_eq!(model.r[2 * e].to_bits(), given.r[2 * e].to_bits(), "element {e}");
            for i in 0..DIFFUSIVE_N {
                assert_eq!([model.branches[e].r[i].to_bits(), model.branches[e].l[i].to_bits()], [given.branches[e].r[i].to_bits(), given.branches[e].l[i].to_bits()], "element {e}, branch {i}");
            }
        }
    }

    /**
        The fitted law's size and scale are 2.4's two laws: U a_0 its DC law, the resistance as the frequency goes to
        nought, and 2 U sqrt(tau) its AC law's K (K sqrt(j w), R_ac (A_ref / A) sqrt(f) in its real part), from a
        closure's area to a wide mouth's -- the scale held at the representation's reach in a section wider than some
        3 cm^2, and the elements laid with them but the nose's, whose losses are its own measured wall's (`wall_of`). */
    // (2.4's shut fossa's inlet has its resistance added: `lay`)
    #[test]
    fn the_fitted_laws_size_and_scale_are_24s_laws() {
        for area in [0.01, 0.15, 1.0, 2.9, 4.0, 12.0] {
            let (u, tau) = fitted_scale(area);
            let dc = DC_R0 * (REF_AREA_CM2 / area).powf(DC_EXPONENT);
            let k = AC_R0 * REF_AREA_CM2 / area / PI.sqrt();
            assert!((2.0 * u * tau.sqrt() / k - 1.0).abs() < 1e-12, "area {area}");
            if tau < FITTED_TAU_MOST {
                assert!((u * DIFFUSIVE_A0 / dc - 1.0).abs() < 1e-12, "area {area}");
            } else {
                assert!(area > 2.9 && u * DIFFUSIVE_A0 > dc, "area {area}");
            }
        }
        let template = Tube::new();
        let mut model = PassiveModel::new(&template, TdsModel::new().options);
        model.take_switches(&["losses=fitted".into()]);
        assert!(model.viscous_layer && model.fitted_law && !model.thermal_layer);
        let mut k = TubeCoefficients::default();
        let mut tds = TdsModel::new();
        tds.set_tube(&template, false);
        tds.tube_coefficients(&mut k);
        model.lay(&k, None);
        for (e, el) in model.elements.iter().enumerate() {
            let a = k.area[el.section].max(MIN_AREA_CM2);
            let j = k.length[el.section] / el.parts as f64 / 2.0;
            let (u, tau) = fitted_scale(a);
            if wall_of(&k, el.section, model.own_circumference, model.viscous_layer).1 {
                continue;
            }
            if model.laid[e] != [u64::MAX; LAID_KEYS] {
                assert!((model.r[2 * e] / (j * u * DIFFUSIVE_A0) - 1.0).abs() < 1e-12);
            }
            for i in 0..DIFFUSIVE_N {
                assert!((model.branches[e].r[i] / (j * u * DIFFUSIVE_A[i] / DIFFUSIVE_B[i]) - 1.0).abs() < 1e-12);
                assert!((model.branches[e].l[i] / (j * u * DIFFUSIVE_A[i] * tau) - 1.0).abs() < 1e-12);
            }
        }
    }

    /**
        The walls' strengths' tests' tube: Tube::new()'s, stepped at the rate its physics asks with its account kept
        and its noise off, the lungs at `lungs` dPa under a glottis held open; a run of seven sections of the mouth
        the tongue's (`run`, its first), which the tests move; `bounded` false, walls of no limit -- the scored wall
        as it was until 5 December 2026, for comparison. It keeps what its steps show of the limit: each moving
        node's pressure against its wall's as the step before was laid (`side`, signed) and its volume then
        (`stood`); the most any was laid at (`once`); the most one stood past its wall's on one side on two steps
        running, beyond what its volume grew by between them (`twice`: the lesser of the two over that growth -- a
        node is held from its second step past its limit, both its contents against the compliance of the step
        being laid, `PassiveModel::wall_turn`, so that a node whose volume has grown may stand past it by as much);
        and the volume the run's walls have swept (`swept`, cm^3: every section's change, either way). `every`: how
        many steps each tube it is given stands for, one but where it is stepped a sample at a time; `left` those of the last still to come. */
    #[derive(Clone)]
    pub(in crate::v24::passive) struct Pressed {
        tube: Tube,
        tds: TdsModel,
        k: TubeCoefficients,
        model: PassiveModel,
        rate: f64,
        every: usize,
        left: usize,
        run: usize,
        wide: Vec<f64>,
        side: Vec<f64>,
        stood: Vec<f64>,
        once: f64,
        twice: f64,
        swept: f64,
    }

    const RUN: usize = 7;
    const RUN_FIRST: usize = tube::FIRST_MOUTH_SECTION + 12;
    /// A squeeze's length (s), and the margin about the times its walls stand still (ms).
    const SQUEEZE_S: f64 = 0.040;
    const STILL_MARGIN_MS: f64 = 0.05;
    /**
        How far past its wall's strength a held node is laid: what its compliance lets it rise by as it takes the
        air its wall gives way to (acoustics/tract.json walls.strength.held: 100 dPa a cm^3, of 450,000). */
    const HELD_PAST: f64 = 2e-3;

    impl Pressed {
        pub fn new(lungs: f64, bounded: bool) -> Pressed {
            let mut tube = Tube::new();
            for section in tube.section[RUN_FIRST..RUN_FIRST + RUN].iter_mut() {
                section.articulator = tube::Articulator::Tongue;
            }
            Pressed::on(tube, lungs, bounded)
        }

        /// The same on a tube given, a speaker's own among them.
        fn on(tube: Tube, lungs: f64, bounded: bool) -> Pressed {
            let run = RUN_FIRST;
            let wide = tube.section[run..run + RUN].iter().map(|s| s.area_cm2).collect();
            let mut tds = TdsModel::new();
            let mut k = TubeCoefficients::default();
            tds.set_tube(&tube, false);
            tds.tube_coefficients(&mut k);
            let mut model = PassiveModel::new(&tube, TdsModel::new().options);
            let glottis = ([0.15, 0.15], [0.2, 0.2]);
            let rate = AUDIO_SAMPLING_RATE_HZ as f64 * model.steps_needed(&k, &glottis.0) as f64;
            model.set_rate(rate);
            tds.set_rate(rate);
            model.take_switches(&["noise=0".into()]);
            model.account = Some(Box::default());
            model.set_glottis_sections(&glottis.0, &glottis.1);
            model.set_pressure_source(lungs, tube::FIRST_TRACHEA_SECTION as i32);
            if !bounded {
                let none = f64::INFINITY;
                model.strength = Strength { tongue_back: none, tongue_front: none, lower_lip: none, lower_incisors: none, other: none, velum: none };
                model.press_stale = true;
            }
            let (side, stood) = (vec![0.0; model.q.len()], vec![0.0; model.q.len()]);
            Pressed { tube, tds, k, model, rate, every: 1, left: 0, run, wide, side, stood, once: 0.0, twice: 0.0, swept: 0.0 }
        }

        /// The same stepped a sample at a time (`PassiveModel::set_sampled`), each tube laid for `every` steps.
        pub fn sampled(mut self, every: usize) -> Pressed {
            self.rate = AUDIO_SAMPLING_RATE_HZ as f64;
            self.model.set_rate(self.rate);
            self.tds.set_rate(self.rate);
            self.model.set_sampled(true);
            self.every = every;
            self
        }

        /// The run's section `i` at `open` of its width (never under the least area), its volume with it.
        fn set(&mut self, i: usize, open: f64) {
            let section = &mut self.tube.section[self.run + i];
            let was = section.volume_cm3;
            section.area_cm2 = (self.wide[i] * open).max(tube::MIN_AREA_CM2);
            section.volume_cm3 = section.area_cm2 * section.length_cm;
            self.swept += (section.volume_cm3 - was).abs();
        }

        /// The run's section `i` with `share` of its width cut off beside its passage, its walls where they were.
        fn cut(&mut self, i: usize, share: f64) {
            let section = &mut self.tube.section[self.run + i];
            section.area_cm2 = self.wide[i] * (1.0 - share);
            section.volume_cm3 = section.area_cm2 * section.length_cm;
            section.cut_off_cm2 = self.wide[i] * share;
        }

        /**
            The run's section `i` with a tongue's tip risen across `share` of its width (its passage never under
            the least area): what its passage has lost lies under the tip, the air under the tongue's own top
            (`Section::under_cm2`). */
        fn tip(&mut self, i: usize, share: f64) {
            let section = &mut self.tube.section[self.run + i];
            section.area_cm2 = (self.wide[i] * (1.0 - share)).max(tube::MIN_AREA_CM2);
            section.volume_cm3 = section.area_cm2 * section.length_cm;
            section.cut_off_cm2 = self.wide[i] - section.area_cm2;
            section.under_cm2 = section.cut_off_cm2;
        }

        /**
            The run's section `i` at `open` of its width by its cutting planes' own motion, its tissue standing: the
            passage's change added to what the planes have made of its whole (`Section::anew_cm2`). */
        fn count(&mut self, i: usize, open: f64) {
            let section = &mut self.tube.section[self.run + i];
            let was = section.area_cm2;
            section.area_cm2 = (self.wide[i] * open).max(tube::MIN_AREA_CM2);
            section.volume_cm3 = section.area_cm2 * section.length_cm;
            section.anew_cm2 += section.area_cm2 - was;
        }

        /// What the air cut off beside the passages holds: its volume, and its content whichever its sign (cm^3 both).
        fn cut_off(&self) -> (f64, f64) {
            let m = &self.model;
            (m.cut_vol.iter().sum(), m.cut_q.iter().map(|q| q.abs()).sum())
        }

        /**
            A step with the tube as set: the flow radiated; the account's identity and its ceiling held; and what
            the step was laid with, against the walls' strengths, kept. */
        fn step(&mut self) -> f64 {
            if self.left == 0 {
                self.tds.set_tube(&self.tube, false);
                self.tds.tube_coefficients(&mut self.k);
            }
            self.k.stands = if self.left == 0 { self.every } else { 0 };
            self.left = if self.left == 0 { self.every } else { self.left } - 1;
            let sounded = self.model.proceed_time_step_with(&self.k).total;
            assert!(sounded.is_finite(), "the flow radiated {sounded}");
            let a = self.model.account.as_ref().unwrap();
            assert!(a.energy <= (a.lungs + a.volumes + a.geometry) * (1.0 + 1e-9) + 1e-6, "it holds {:.6e} erg where the lungs and the walls have given {:.6e}", a.energy, a.lungs + a.volumes + a.geometry);
            for &n in &self.model.pressed {
                let (of, volume) = (self.model.p[n] / self.model.press[n], self.model.vol[n]);
                self.once = self.once.max(of.abs());
                if of * self.side[n] > 0.0 {
                    let grew = if self.stood[n] > 0.0 { (volume / self.stood[n]).max(1.0) } else { 1.0 };
                    self.twice = self.twice.max(of.abs().min(self.side[n].abs()) / grew);
                }
                self.side[n] = of;
                self.stood[n] = volume;
            }
            sounded
        }

        /**
            The moving nodes' pressures as the last step was laid (dPa; the account's last energy leaves them in `p`:
            the contents the step began with over its compliances): the greatest and the least. */
        fn pressures(&self) -> (f64, f64) {
            let m = &self.model;
            m.pressed.iter().fold((f64::MIN, f64::MAX), |(most, least), &n| (most.max(m.p[n]), least.min(m.p[n])))
        }
    }

    /// Half a cosine from 1 to 0 as `t` goes from `from` to `to`: 1 before, 0 after.
    fn closing(t: f64, from: f64, to: f64) -> f64 {
        0.5 * (1.0 + (PI * ((t - from) / (to - from)).clamp(0.0, 1.0)).cos())
    }

    /**
        What a squeeze showed (`squeeze`): its tube; the most its moving nodes were pressed to (dPa); the most its
        walls stood off their score (cm^3) and held (erg); the walls' work at the most (erg), and the most it came to
        of their strength over the volume they had swept; with the walls standing still, the energy's greatest rise
        in a step and the walls' work's rises summed (erg); the energy's peak. */
    struct Squeezed {
        p: Pressed,
        most: f64,
        stood_off: f64,
        held: f64,
        work: f64,
        over: f64,
        rise: f64,
        rises: f64,
        peak: f64,
    }

    /**
        Seven sections of the mouth squeezed on the air between them: the two outer shut within 5 ms, then the five
        between them shut on the air left there within 5 ms, held 5 ms, all opened again within 10 ms and left open
        15 ms; the lungs at `lungs` dPa. The identity held to rounding throughout. */
    // (the walls standing still: shut, from 10 to 15 ms, and open, from 25 ms -- a margin about each)
    fn squeeze(mut p: Pressed) -> Squeezed {
        let strength = wall_strength("men");
        let strongest = strength.tongue_back.max(strength.tongue_front);
        let n = (SQUEEZE_S * p.rate) as usize;
        let (mut most, mut stood_off, mut held, mut work_most, mut over, mut rise, mut rises) = (0.0f64, 0.0f64, 0.0f64, 0.0f64, 0.0f64, 0.0f64, 0.0f64);
        let mut was = (0.0f64, 0.0f64);
        for i in 0..n {
            let t = 1e3 * i as f64 / p.rate;
            for s in 0..RUN {
                let outer = s == 0 || s == RUN - 1;
                p.set(s, if t < 15.0 { if outer { closing(t, 0.0, 5.0) } else { closing(t, 5.0, 10.0) } } else { 1.0 - closing(t, 15.0, 25.0) });
            }
            p.step();
            most = most.max(p.pressures().0);
            stood_off = stood_off.max(p.model.walls_yield().0);
            let a = p.model.account.as_ref().unwrap();
            let (energy, work) = (a.energy, a.volumes + a.geometry);
            held = held.max(a.held);
            work_most = work_most.max(work);
            over = over.max(work / (strongest * p.swept));
            if (t > 10.0 + STILL_MARGIN_MS && t < 15.0 - STILL_MARGIN_MS) || t > 25.0 + STILL_MARGIN_MS {
                rise = rise.max(energy - was.0);
                rises += (work - was.1).max(0.0);
            }
            was = (energy, work);
        }
        let a = p.model.account.as_ref().unwrap().clone();
        assert!(a.worst_residual <= 1e-9 * a.peak, "the identity's worst residual a step {:.2e} of its peak", a.worst_residual / a.peak);
        Squeezed { p, most, stood_off, held, work: work_most, over, rise, rises, peak: a.peak }
    }

    /**
        A wall shut on air that cannot leave presses it no harder than its articulator presses (research/
        VOCALWIND_DEEPER_MODELS.md, 7, "Walls pressed by a bounded force"; 5 December 2026, bound wall
        forces). With walls of no limit -- the scored wall as it was -- the air shut in is
        pressed to many times what a tongue presses with, past the air's own stiffness. With the walls' strength, at
        the lungs' nothing, 8,000 and 24,000 dPa: the air is pressed to its wall's strength and no node stands past
        it on two steps running; the walls stand off their score meanwhile, holding the air's work, and their whole
        work is no more than their strength over the volume they swept, a thousandth of the scored wall's; no energy
        comes of the limit itself -- with the walls standing still their work rises by next to nothing, and with the
        lungs giving nothing the energy never rises --; and once the air has room the walls are back at their score
        to the bit. */
    // (and back at their score: no yield left, each node's compliance its scored volume's to the bit)
    #[test]
    fn a_wall_shut_on_air_presses_no_harder_than_its_articulator() {
        let strength = wall_strength("men");
        let (weakest, strongest) = (strength.tongue_back.min(strength.tongue_front), strength.tongue_back.max(strength.tongue_front));
        let stiffness = AMBIENT_DENSITY_CGS * SOUND_VELOCITY_CGS * SOUND_VELOCITY_CGS;
        let free = squeeze(Pressed::new(8_000.0, false));
        assert!(free.most > 3.0 * strongest && free.stood_off == 0.0, "walls of no limit press the air shut in to {:.3e} dPa, a tongue's {strongest:.3e}", free.most);
        for lungs in [0.0, 8_000.0, 24_000.0] {
            let s = squeeze(Pressed::new(lungs, true));
            assert!(s.p.twice <= 1.0 + HELD_PAST, "the lungs at {lungs}: a node stood at {} of its wall's strength on two steps running", s.p.twice);
            assert!(s.most > 0.99 * weakest, "the lungs at {lungs}: the air shut in pressed to its wall's limit: {:.3e} dPa at the most", s.most);
            assert!(s.stood_off > 0.1 && s.held > 0.0, "the lungs at {lungs}: the walls stood off their score by {:.3e} cm3 at the most, holding {:.3e} erg", s.stood_off, s.held);
            assert!(s.over <= 1.0, "the lungs at {lungs}: the walls' work came to {} of their strength over the volume they had swept", s.over);
            assert!(s.work < 1e-3 * free.work, "the lungs at {lungs}: the walls' work {:.3e} erg at the most, the scored wall's {:.3e}", s.work, free.work);
            assert!(s.rises <= 1e-6 * s.work, "the lungs at {lungs}: with the walls still their work rose by {:.3e} erg in all, of {:.3e}", s.rises, s.work);
            if lungs == 0.0 {
                assert!(s.rise <= 1e-9 * s.peak, "nothing given, the walls still, the energy rose by {:.3e} erg in a step", s.rise);
            }
            let m = &s.p.model;
            assert_eq!(m.walls_yield(), (0.0, 0.0));
            assert_eq!(m.account.as_ref().unwrap().held, 0.0);
            for &n in &m.pressed {
                assert_eq!(m.mp[n].to_bits(), (m.vol[n] / stiffness).to_bits(), "node {n}'s compliance");
                assert_eq!((m.hold[n], m.held_at[n]), (0.0, 0.0), "node {n} held");
            }
        }
    }

    /**
        Walls thrown about at random stay in the account (5 December 2026, eliminate instability at its source so
        the safety mechanism can be removed). The run's seven sections each
        thrown again and again to shut, to a slit or wide open, within 1 to 4 ms a throw, for 130 ms, then all left
        wide for 20 ms; four seeds, the lungs giving nothing, at 8,000 dPa and at a loud singer's 24,000. Every
        step's flow is finite and its energy no more than the lungs and the walls have given (`Pressed::step`); the
        identity holds to rounding; the throws take the walls to their limit, and the walls' whole work is at every
        step under their strength over the volume they have swept; the walls end at their score; and once they stand
        still, with the lungs giving nothing, the energy never rises. (A node here may be laid past its wall's
        strength on two steps running: where a wall's surface leaving takes the room it had made, `carry_wall`, both
        of the node's contents move as the step is laid.) */
    /*
        (each section's throw: from, to, begun, over)

        (the walls still: the last throw begun before THROWN_MS and the one to wide after it are both over) */
    #[test]
    fn walls_thrown_about_at_random_stay_in_the_account() {
        for (seed, lungs) in [(1, 0.0), (2, 24_000.0), (3, 8_000.0), (4, 0.0)] {
            thrown(Pressed::new(lungs, true), seed, lungs);
        }
    }

    /// `walls_thrown_about_at_random_stay_in_the_account`'s throws of a tube's walls, under the lungs' `lungs` dPa, and its judgement of them.
    pub(in crate::v24::passive) fn thrown(mut p: Pressed, seed: u32, lungs: f64) {
        const THROWN_MS: f64 = 130.0;
        const LEFT_MS: f64 = 20.0;
        const THROW_MS: (f64, f64) = (1.0, 4.0);
        const SLIT: f64 = 0.03;
        let strength = wall_strength("men");
        let strongest = strength.tongue_back.max(strength.tongue_front);
        let mut rng = crate::rng::Mt19937::new(seed);
        let mut throws = [(1.0f64, 1.0f64, 0.0f64, 0.0f64); RUN];
        let n = (1e-3 * (THROWN_MS + LEFT_MS) * p.rate) as usize;
        let (mut was, mut rise, mut stood_off, mut over) = (0.0f64, 0.0f64, 0.0f64, 0.0f64);
        for i in 0..n {
            let t = 1e3 * i as f64 / p.rate;
            for s in 0..RUN {
                if t >= throws[s].3 {
                    let to = if t < THROWN_MS { [0.0, 0.0, SLIT, 1.0][(4.0 * rng.canonical()) as usize] } else { 1.0 };
                    throws[s] = (throws[s].1, to, t, t + THROW_MS.0 + (THROW_MS.1 - THROW_MS.0) * rng.canonical());
                }
                let (from, to, begun, over) = throws[s];
                p.set(s, to + (from - to) * closing(t, begun, over));
            }
            p.step();
            stood_off = stood_off.max(p.model.walls_yield().0);
            let a = p.model.account.as_ref().unwrap();
            let energy = a.energy;
            over = over.max((a.volumes + a.geometry) / (strongest * p.swept));
            if t > THROWN_MS + 2.0 * THROW_MS.1 + STILL_MARGIN_MS {
                rise = rise.max(energy - was);
            }
            was = energy;
        }
        let a = p.model.account.as_ref().unwrap().clone();
        assert!(a.worst_residual <= 1e-9 * a.peak, "seed {seed}: the identity's worst residual a step {:.2e} of its peak", a.worst_residual / a.peak);
        assert!(stood_off > 0.1, "seed {seed}: the throws took the walls to their limit: stood off by {stood_off:.3e} cm3 at the most");
        assert!(over <= 1.0, "seed {seed}: the walls' work came to {over} of their strength over the volume they had swept");
        assert_eq!(p.model.walls_yield(), (0.0, 0.0), "seed {seed}");
        if lungs == 0.0 {
            assert!(rise <= 1e-9 * a.peak, "seed {seed}: nothing given, the walls still, the energy rose by {rise:.3e} erg in a step");
        }
    }

    /**
        A wall's own motion goes with its surface (`carry_wall`; 5 December 2026, apply finite force
        limits). The rule itself: a surface shrunk to a quarter keeps a quarter of its spring's contents, now
        and a step before, and of the flow they were made with, its momentum as it was, the rest of the room the
        air's again at each step; grown fourfold, its contents and their flow stand, its momentum a quarter. And in
        the tube: a section of the mouth narrowed to its least area within 5 ms under the lungs' 8,000 dPa, held and
        opened again, its walls' surface shrinking some hundredfold -- no wall's spring is ever pressed harder than
        the air has pressed its node (until 5 December 2026 a spring's contents stood as its surface shrank, and it
        pressed back with the air's pressure times the surface's shrinking). */
    #[test]
    fn a_walls_own_motion_goes_with_its_surface() {
        const SPRING_PAST: f64 = 0.01;
        let (mut q, mut q_prev, mut used, mut pi) = (vec![5.0, 2.0], vec![4.0, 1.0], vec![0.0, 0.0, 8.0], vec![0.0, 0.0, 3.0]);
        carry_wall(0.25, 0, 1, 2, &mut q, &mut q_prev, &mut used, &mut pi);
        assert_eq!((q[1], q_prev[1], used[2], pi[2]), (0.5, 0.25, 2.0, 3.0));
        assert_eq!((q[0], q_prev[0]), (6.5, 4.75));
        carry_wall(4.0, 0, 1, 2, &mut q, &mut q_prev, &mut used, &mut pi);
        assert_eq!((q[1], q_prev[1], used[2], pi[2]), (0.5, 0.25, 2.0, 0.75));
        assert_eq!((q[0], q_prev[0]), (6.5, 4.75));
        let mut p = Pressed::new(8_000.0, true);
        let n = (0.030 * p.rate) as usize;
        let mut pressed_most = vec![0.0f64; p.model.q.len()];
        let (mut least_surface, mut widest_surface, mut spring_most) = (f64::MAX, 0.0f64, 0.0f64);
        let middle = p.model.elements[p.model.first_element[p.run + 3]].nodes[1];
        for i in 0..n {
            let t = 1e3 * i as f64 / p.rate;
            p.set(3, if t < 15.0 { closing(t, 5.0, 10.0) } else { 1.0 - closing(t, 15.0, 20.0) });
            p.step();
            let m = &p.model;
            least_surface = least_surface.min(m.surf[middle]);
            widest_surface = widest_surface.max(m.surf[middle]);
            for &n in &m.pressed {
                if m.wall_edge[n] == NONE {
                    continue;
                }
                let to = m.edges[m.wall_edge[n] - m.fe_edges].to;
                pressed_most[n] = pressed_most[n].max((m.q[n] / m.mp[n]).abs());
                let spring = (m.q[to] / m.mp[to]).abs();
                spring_most = spring_most.max(spring);
                assert!(spring <= pressed_most[n] * (1.0 + SPRING_PAST), "at {t:.3} ms node {n}'s wall's spring presses with {spring:.4e} dPa, the air has pressed it with {:.4e} at the most", pressed_most[n]);
            }
        }
        assert!(widest_surface > 50.0 * least_surface, "the section's walls' surface from {widest_surface} to {least_surface} cm2");
        assert!(spring_most > 1_000.0, "the walls' springs were pressed: {spring_most} dPa at the most");
    }

    /**
        The lungs press no harder than a person's breath (5 December 2026, bound the applied
        force; acoustics/tract.json `lungs`): asked the greatest number there is, they hold a trumpet
        player's greatest, 25 kPa; asked as far under nothing, as much under it; a pressure that is no number leaves
        theirs as it stood. And the seven sections squeezed on their air with the lungs asked so: every step finite
        and in the account (`Pressed::step`), no node past its wall's strength on two steps running. */
    #[test]
    fn the_lungs_press_no_harder_than_a_persons_breath() {
        let most = LUNGS_GREATEST_KPA * crate::constants::DPA_PER_KPA;
        let trachea = tube::FIRST_TRACHEA_SECTION as i32;
        let mut p = Pressed::new(f64::MAX, true);
        assert_eq!(p.model.lungs, most);
        for none in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            p.model.set_pressure_source(none, trachea);
            assert_eq!(p.model.lungs, most, "{none} asked");
        }
        p.model.set_pressure_source(-f64::MAX, trachea);
        assert_eq!(p.model.lungs, -LUNGS_PULL_OF_PRESS * most);
        p.model.set_pressure_source(8_000.0, trachea);
        assert_eq!(p.model.lungs, 8_000.0);
        let s = squeeze(Pressed::new(f64::MAX, true));
        assert!(s.p.twice <= 1.0 + HELD_PAST, "a node stood at {} of its wall's strength on two steps running", s.p.twice);
        assert!(s.most.is_finite() && s.stood_off > 0.0, "the greatest pressure {} dPa, the walls stood off {} cm3", s.most, s.stood_off);
    }

    /**
        A wall opened over air that cannot come in pulls it no harder than its articulator pulls. The two outer
        sections shut and the five between them narrow at rest; the five opened wide within 3 ms and held 5 ms, the
        outer two then opened within 5 ms. With walls of no limit the air between is thinned almost to nothing, at
        the air's own stiffness; with the walls' strength no moving node stands past its wall's pull on two steps
        running, the walls' opening held back meanwhile and at its score again once the air has come in. */
    #[test]
    fn a_wall_opened_on_shut_air_pulls_no_harder_than_its_articulator() {
        const NARROW_CM2: f64 = 0.02;
        let open_up = |bounded: bool| {
            let mut p = Pressed::new(0.0, bounded);
            for s in 0..RUN {
                let outer = s == 0 || s == RUN - 1;
                p.set(s, if outer { 0.0 } else { NARROW_CM2 / p.wide[s] });
            }
            let n = (0.030 * p.rate) as usize;
            let (mut least, mut held_back) = (0.0f64, 0.0f64);
            for i in 0..n {
                let t = 1e3 * i as f64 / p.rate;
                for s in 0..RUN {
                    let outer = s == 0 || s == RUN - 1;
                    let narrow = NARROW_CM2 / p.wide[s];
                    p.set(s, if outer { 1.0 - closing(t, 10.0, 15.0) } else { narrow + (1.0 - narrow) * (1.0 - closing(t, 2.0, 5.0)) });
                }
                p.step();
                least = least.min(p.pressures().1);
                held_back = held_back.max(p.model.walls_yield().1);
            }
            let a = p.model.account.as_ref().unwrap().clone();
            assert!(a.worst_residual <= 1e-9 * a.peak.max(1.0), "bounded {bounded}: the identity's worst residual a step {:.2e} erg, its peak {:.2e}", a.worst_residual, a.peak);
            (p, least, held_back)
        };
        let strength = wall_strength("men");
        let pull = WALL_PULL_OF_PRESS * strength.tongue_back.max(strength.tongue_front);
        let (_, least, _) = open_up(false);
        assert!(least < -2.0 * pull, "walls of no limit thin the air shut in to {least:.3e} dPa, a tongue's pull {pull:.3e}");
        let (p, least, held_back) = open_up(true);
        assert!(p.twice <= 1.0 + HELD_PAST, "a node stood at {} of what its wall pulls with on two steps running", p.twice);
        assert!(least < -0.99 * WALL_PULL_OF_PRESS * strength.tongue_back.min(strength.tongue_front), "the air shut in thinned to its wall's limit: {least:.3e} dPa at the least");
        assert!(held_back > 0.01, "the walls' opening held back by {held_back:.3e} cm3 at the most");
        assert_eq!(p.model.walls_yield(), (0.0, 0.0));
    }

    /**
        Not a bit changes where no wall is at its limit: a section of the mouth narrowed to a fricative's passage and
        opened again within 20 ms, the lungs at 8,000 dPa, sounds the same flow at every step with the walls'
        strength and with walls of no limit, and leaves every content and momentum the same. */
    #[test]
    fn not_a_bit_changes_where_no_wall_is_at_its_limit() {
        const PASSAGE: f64 = 0.03;
        let (mut with, mut without) = (Pressed::new(8_000.0, true), Pressed::new(8_000.0, false));
        let n = (0.030 * with.rate) as usize;
        for i in 0..n {
            let t = 1e3 * i as f64 / with.rate;
            let open = PASSAGE + (1.0 - PASSAGE) * if t < 10.0 { closing(t, 0.0, 10.0) } else { 1.0 - closing(t, 10.0, 20.0) };
            with.set(3, open);
            without.set(3, open);
            let (a, b) = (with.step(), without.step());
            assert_eq!(a.to_bits(), b.to_bits(), "step {i}: {a} with the walls' strength, {b} without");
            assert_eq!(with.model.walls_yield(), (0.0, 0.0), "step {i}");
        }
        let bits = |v: &[f64]| v.iter().map(|x| x.to_bits()).collect::<Vec<_>>();
        assert_eq!(bits(&with.model.q), bits(&without.model.q));
        assert_eq!(bits(&with.model.pi), bits(&without.model.pi));
        assert_eq!(with.model.account.as_ref().unwrap().held, 0.0);
    }

    /**
        What a contact cuts off displaces no air (research/VOCALWIND_DEEPER_MODELS.md, 7, *What a contact cuts
        off*; 5 December 2026, implement the second design before the first). The lungs at 8,000 dPa and
        the flow steady, three sections of the mouth lose two fifths of their passage within 2 ms, stand so 8 ms and
        have it back within 2 ms -- once as walls that close on the air and open again, once as a contact's cut, the
        walls where they were and what is cut off kept beside the passage. The walls' closing sends out the air they
        sweep: the flow at the lips leaves its steady value by more than that value. The cut sweeps none: the flow
        leaves it by under a fiftieth (the passage is narrower, and its air's speed stood: the narrowing's own
        doing), the walls do no work, and the identity holds to rounding. The air cut off is at each node what was
        there -- so much volume, at a pressure the node's own had while it was cut -- and is all let back: nothing of
        it left, to the bit.

        The most a cut's flow may leave its steady value by, and the least a wall's is to, of that value
        (measured: 0.013 and 1.8, narrowing; 0.006 and 2.2, widening). */
    /*
        -> the flow steady before; its greatest departure from that as the passages narrow and stand, and from
        where it stood then as they widen and stand

        (each node's own pressure, least and greatest, as each step of the cutting found it)

        (cut off: the volume the passages lost, at each node at a pressure its own had meanwhile) */
    #[test]
    fn what_a_contact_cuts_off_displaces_no_air() {
        const LUNGS_DPA: f64 = 8000.0;
        const SHARE: f64 = 0.4;
        const SETTLE_MS: f64 = 60.0;
        const CUT_MS: f64 = 2.0;
        const HOLD_MS: f64 = 8.0;
        const CUT: std::ops::Range<usize> = 2..5;
        const CUT_LEAVES: f64 = 0.02;
        const WALLS_LEAVE: f64 = 1.0;
        let stiffness = AMBIENT_DENSITY_CGS * SOUND_VELOCITY_CGS * SOUND_VELOCITY_CGS;
        let run = |cut: bool| {
            let mut p = Pressed::new(LUNGS_DPA, true);
            let mut steady = 0.0;
            for _ in 0..(1e-3 * SETTLE_MS * p.rate) as usize {
                steady = p.step();
            }
            let work = p.model.account.as_ref().unwrap().volumes;
            let cut_volume: f64 = CUT.map(|s| SHARE * p.wide[s] * p.tube.section[p.run + s].length_cm).sum();
            let nodes = p.model.q.len();
            let n = (1e-3 * (CUT_MS + HOLD_MS) * p.rate) as usize;
            let (mut narrowing, mut widening, mut narrowed) = (0.0f64, 0.0f64, 0.0f64);
            let mut own = vec![(f64::MAX, f64::MIN); nodes];
            for back in [false, true] {
                for i in 0..n {
                    let t = 1e3 * i as f64 / p.rate;
                    let share = SHARE * if back { closing(t, 0.0, CUT_MS) } else { 1.0 - closing(t, 0.0, CUT_MS) };
                    for s in CUT {
                        if cut {
                            p.cut(s, share);
                        } else {
                            p.set(s, 1.0 - share);
                        }
                    }
                    if !back && t <= CUT_MS {
                        for n in 1..nodes {
                            if p.model.vol[n] > 0.0 {
                                let pressure = stiffness * p.model.q[n] / p.model.vol[n];
                                own[n] = (own[n].0.min(pressure), own[n].1.max(pressure));
                            }
                        }
                    }
                    let flow = p.step();
                    if back {
                        widening = widening.max((flow - narrowed).abs());
                    } else {
                        narrowing = narrowing.max((flow - steady).abs());
                    }
                    if !back && i == n - 1 {
                        narrowed = flow;
                    }
                }
                if cut && !back {
                    let (volume, content) = p.cut_off();
                    assert!((volume - cut_volume).abs() <= 1e-9 * cut_volume, "{volume} cm3 cut off where the passages lost {cut_volume}");
                    assert!(content > 0.0);
                    for n in 1..nodes {
                        if p.model.cut_vol[n] > 0.0 {
                            let pressure = stiffness * p.model.cut_q[n] / p.model.cut_vol[n];
                            let room = 1e-9 * (own[n].1 - own[n].0);
                            assert!(pressure >= own[n].0 - room && pressure <= own[n].1 + room, "node {n}'s cut-off air at {pressure} dPa, its own between {} and {} while it was cut", own[n].0, own[n].1);
                        }
                    }
                }
            }
            let a = p.model.account.as_ref().unwrap().clone();
            assert!(a.worst_residual <= 1e-9 * a.peak, "cut {cut}: the identity's worst residual a step {:.2e} of its peak", a.worst_residual / a.peak);
            assert_eq!(p.cut_off(), (0.0, 0.0), "cut {cut}: air left cut off");
            if cut {
                assert!((a.volumes - work).abs() <= 1e-9 * a.peak, "the walls stood, and did {:.3e} erg of work", a.volumes - work);
            }
            eprintln!("cut {cut}: the flow steady at {steady:.1} cm3/s leaves it by {narrowing:.2} narrowing and {widening:.2} widening; the walls' work {:.3e} erg", a.volumes - work);
            (steady, narrowing, widening)
        };
        let (steady, narrowing, widening) = run(false);
        assert!(narrowing >= WALLS_LEAVE * steady && widening >= WALLS_LEAVE * steady, "walls that close on {SHARE} of three sections were to send out more than the steady flow, {steady}: {narrowing} and {widening} cm3/s");
        let (steady, narrowing, widening) = run(true);
        assert!(narrowing <= CUT_LEAVES * steady && widening <= CUT_LEAVES * steady, "a cut of {SHARE} of three sections moved the flow at the lips, {steady} cm3/s, by {narrowing} and {widening}");
    }

    /**
        Air cut off and let back makes no energy (research/VOCALWIND_DEEPER_MODELS.md, 7, *What a contact cuts
        off*; 5 December 2026, eliminate runaways and the resulting need for a safety
        mechanism). At a quiet, a common and a loud singer's breath -- the flow steady,
        or the run's last section shut on it and the air behind it still at the breath's pressure -- the run's
        sections have a share of their passage, any up to four fifths and a third of the times none, cut off or let
        back at one step, each some four times a millisecond for 80 ms: harder than any frame lays it, the walls
        standing throughout. With 2.4's laws for the ducts' losses as VocalWind takes them, and with the boundary
        layer's own, its thermal half on. Where the air moves no laying of a step makes energy, to rounding: the air
        cut off leaves with what it holds and its own speed, the air let back shares the passage's momentum, the
        thermal layer's charges go with the air they lie in (held whole on a layer grown smaller they made 49 erg
        in a laying, of the still air's 1.3e6 at the loud breath) and the walls -- their surface the whole's -- are
        not touched (on the passage's a cut took their yielded room from them: 172 erg in a laying, and a node at
        46,000 dPa). They lose it. Where the air is still one term is left, and it is the step's own: the leapfrog
        holds an element's moving energy as the product of its flows half a step apart, and a cut takes its share
        of that product -- a loss, but in the one step where the element's flow turns round: the product is then
        negative and the cut gains its share of it, at most the element's inertance times the square of its flow's
        change in a step, over 8. Measured: one cut of 351 at the loud breath, 3.7e-5 erg where its share of the
        product comes to 3.8e-5 (the same cut a step later, and at any other length of step, loses), 3e-11 of the
        energy held. A rejoining has the like where its node's pressure passes its cut-off air's. Neither is
        proved under any bound but its own (research/VOCALWIND_DEEPER_MODELS.md, 7, "What is proved, and what is
        measured"; research/RESEARCH_BACKLOG.md, *A wall's turn at its limit is measured lossy, not proved so*).
        The walls do no work; the identity holds to rounding; and all let back, nothing is left cut off.

        The most a laying may make, of the energy's peak: a rounding where the air moves; in still air a cut's
        share of its element's flows' product in the step that flow turns round (measured, 3e-11 at the most). */
    // (the run's sections that are cut: all, or all but its last, shut on the breath)
    #[test]
    fn air_cut_off_and_let_back_makes_no_energy() {
        const SETTLE_MS: f64 = 60.0;
        const THROWN_MS: f64 = 80.0;
        const EVERY_MS: f64 = 0.25;
        const MOST: f64 = 0.8;
        const SHUT_MS: f64 = 5.0;
        const MADE: [f64; 2] = [1e-12, 1e-9];
        for (losses, shut) in [("", false), ("losses=zk", false), ("", true), ("losses=zk", true)] {
            for (seed, lungs) in [(1u32, 8_000.0), (2, 24_000.0), (3, 2_000.0)] {
                let mut p = Pressed::new(lungs, true);
                if !losses.is_empty() {
                    p.model.take_switches(&[losses.into()]);
                    assert!(p.model.thermal_live());
                }
                let run = if shut { RUN - 1 } else { RUN };
                for i in 0..(1e-3 * SETTLE_MS * p.rate) as usize {
                    if shut {
                        p.set(RUN - 1, closing(1e3 * i as f64 / p.rate, 0.0, SHUT_MS));
                    }
                    p.step();
                }
                let mut rng = crate::rng::Mt19937::new(seed);
                let began = p.model.account.as_ref().unwrap().clone();
                let (mut made, mut held_then, mut lost, mut cuts, mut most_cut) = (0.0f64, 0.0f64, 0.0f64, 0, 0.0f64);
                let mut was = began.geometry;
                let chance = 1e3 / (EVERY_MS * p.rate);
                for _ in 0..(1e-3 * THROWN_MS * p.rate) as usize {
                    if rng.canonical() < chance {
                        let s = (run as f64 * rng.canonical()) as usize;
                        p.cut(s, if rng.canonical() < 1.0 / 3.0 { 0.0 } else { MOST * rng.canonical() });
                        cuts += 1;
                    }
                    p.step();
                    let a = p.model.account.as_ref().unwrap();
                    let laid = a.geometry - was;
                    was = a.geometry;
                    if laid > made {
                        (made, held_then) = (laid, a.energy);
                    }
                    lost -= laid.min(0.0);
                    most_cut = most_cut.max(p.cut_off().0);
                }
                for s in 0..run {
                    p.cut(s, 0.0);
                }
                p.step();
                let a = p.model.account.as_ref().unwrap().clone();
                eprintln!("{losses} shut {shut} seed {seed}, the lungs at {lungs} dPa: {cuts} cuts, {most_cut:.2} cm3 cut off at the most; the layings lost {lost:.3e} erg, and the most one made {made:.2e} erg of {held_then:.3e} held");
                assert!(cuts > 200 && most_cut > 1.0);
                assert!(made <= MADE[shut as usize] * a.peak, "{losses} shut {shut} seed {seed}: a laying made {made:.3e} erg, of {held_then:.3e} held");
                assert!(lost > 0.0);
                assert!((a.volumes - began.volumes).abs() <= 1e-9 * a.peak, "{losses} seed {seed}: the walls stood, and did {:.3e} erg of work", a.volumes - began.volumes);
                assert!(a.worst_residual <= 1e-9 * a.peak, "{losses} seed {seed}: the identity's worst residual a step {:.2e} of its peak", a.worst_residual / a.peak);
                assert_eq!(p.cut_off(), (0.0, 0.0), "{losses} seed {seed}: air left cut off");
                assert_eq!(p.model.walls_yield(), (0.0, 0.0), "{losses} seed {seed}");
            }
        }
    }

    /**
        A tongue's side crossing VocalTractLab's rule leaves no pulse at the lips -- design one's own "solved when"
        (research/VOCALWIND_DEEPER_MODELS.md, 7, *What a contact cuts off*) -- on a speaker's tract as the voice
        lays it. JD2's postures whose passage is open are taken by their least passage, the narrowest and the
        widest by turns (his lip-and-teeth fricatives' 0.15 cm2 and his open vowels), and under each the tongue's
        sides alone go through their range until a section's passage leaps with every whole standing: a contact's
        cut, found by halving to a 200,000th of the range. The engine -- the breath at 8,000 dPa under an open
        glottis, its flow settled on the tube before the leap -- is taken to the tube after it within one frame of
        the voice's, and its flow at the lips set against a still run's from the same state: once as the passage's leap
        with as much more cut off beside it, every whole held to what it was before the leap -- the geometry's own move by up
        to 1e-4 cm2 across it, whose work is of the size of a small cut's --, and once with the same
        passages and nothing said cut off, the leap then the walls' closing, as every leap was until 5 December
        2026. As the walls' closing, the air swept sends the flow past anywhere it comes to rest by more than a
        hundredth of itself (measured, 10 and 12 percent, and 250 of a passage shut: the tick heard). As a cut it leaves by under a
        thousandth; the walls do none of the work (measured, under 1e-8 erg); and
        the account's identity holds to rounding.

        The tongue's tip meeting a cutting plane is tried the same way, under JD2's two o's: the plane has the
        tip's top for the tongue's from the instant it meets the tip's end, and the passage leaps by all the air
        under the tip (1.0 and 2.3 cm2) with the tongue standing still. The whole keeps that air
        (`sections::tongue_stacks`), and the flow at the lips leaves its rest by under a thousandth (measured, 4 in
        10,000); as the walls' closing -- as it was until the whole kept it -- by 43 and by 124 percent of itself, the
        largest tick of all.

        The steps of the tongue's sides across their range, and how often a step with a leap in it is halved; a
        passage's leap, and how far a whole may move across one and be said to stand (cm2: the sides' own
        motion in the last of the halvings moves one by under a tenth of that; ten times as far, and what the
        walls truly move is of the size a cut is held to); and how many cuts are tried. (Three: fewer postures have
        one since every edge is found where it lies. A fourth, of 0.06 cm2 in an open vowel, has its walls do 0.04 erg
        where their closing does 0.12, both of the size of what the walls truly move there.)

        The flow's settling before; the time it is watched after the frame; and the last of that, over which
        where it has come to rest is taken (ms).

        The most a cut may send the flow past where it comes to rest, and the least the walls' closing is to, of
        the flow before; and the most of the walls' work then that a cut's walls may do.

        The tongue's tip meeting a cutting plane: how many are tried; a passage's leap of the tip's size, and how
        far a whole may move across one (cm2); and the most one may send the flow past where it comes to rest,
        of the flow before. */
    /*
        (mended, as every voice that sounds is)

        (the speaker's postures whose passage is open -- one shut has no flow at the lips to show a pulse in -- by
        their least passage: the narrowest and the widest by turns, a fricative's slit and an open vowel)

        (each: the posture's name, the tube before the leap and after it, and the section whose passage leaps -- the
        first leap of over `least` cm2 under each posture across which no whole moves by more than `stands`)

        (the section whose passage changed most in this step)

        -> the flow at the lips before; the furthest it goes, against a still run's from the same state, past the
        span from nothing to where it comes to rest, as the tube goes from one to the other within a frame and
        stands; and the walls' work more than the still run's

        The tongue's tip meeting a cutting plane: the passage's leap is the air under the tip, which the whole keeps
        (`sections::tongue_stacks`), and no wall's motion either. */
    #[test]
    fn a_tongues_side_crossing_the_rule_leaves_no_pulse_at_the_lips() {
        use crate::v24::tract::{NUM_PARAMS, TS1, TS2, TS3};
        let file = crate::blend::Voices::read(&crate::blend::voices_file()).unwrap().file(&crate::blend::synthesis_home(), "JD2").unwrap();
        if !std::path::Path::new(&file).exists() {
            eprintln!("skipped: {file} is not there");
            return;
        }
        let speaker = crate::v24::speaker::Speaker::read(&file).unwrap();
        const LUNGS_DPA: f64 = 8000.0;
        const STEPS: usize = 48;
        const HALVINGS: usize = 16;
        const LEAP_CM2: f64 = 0.05;
        const STANDS_CM2: f64 = 1e-4;
        const CUTS: usize = 3;
        const SETTLE_MS: f64 = 40.0;
        const HOLD_MS: f64 = 20.0;
        const REST_MS: f64 = 1.0;
        const CUT_LEAVES: f64 = 1e-3;
        const WALLS_LEAVE: f64 = 1e-2;
        const CUT_WORKS: f64 = 1e-6;
        const TIPS: usize = 1;
        const TIP_LEAP_CM2: f64 = 1.0;
        const TIP_STANDS_CM2: f64 = 0.05;
        const TIP_LEAVES: f64 = 1e-3;
        let mut tract = speaker.tract.clone();
        tract.mended = true;
        let shapes = tract.shapes.clone();
        let lay = |tract: &mut VocalTract, params: &[f64; NUM_PARAMS], share: f64| -> Tube {
            let mut params = params.to_vec();
            for side in [TS1, TS2, TS3] {
                params[side] = tract.param[side].min + share * (tract.param[side].max - tract.param[side].min);
            }
            tract.calculate(&params);
            let mut tube = Tube::new();
            tube.set_from_tract(&tract.tube());
            tube
        };
        let mouth = tube::FIRST_PHARYNX_SECTION..tube::FIRST_PHARYNX_SECTION + tube::NUM_PHARYNX_MOUTH_SECTIONS;
        let whole = |t: &Tube, k: usize| t.section[k].area_cm2 + t.section[k].cut_off_cm2;
        let least = |t: &Tube| mouth.clone().map(|k| t.section[k].area_cm2).fold(f64::MAX, f64::min);
        let mut open: Vec<(f64, usize)> = (0..shapes.len()).map(|k| (least(&lay(&mut tract, &shapes[k].1, 0.0)), k)).filter(|&(least, _)| least > MIN_AREA_CM2).collect();
        open.sort_by(|a, b| a.0.total_cmp(&b.0));
        let order: Vec<usize> = (0..open.len()).map(|k| if k % 2 == 0 { open[k / 2].1 } else { open[open.len() - 1 - k / 2].1 }).collect();
        let seek = |tract: &mut VocalTract, least: f64, stands: f64, count: usize| -> Vec<(String, Tube, Tube, usize)> {
            let mut found: Vec<(String, Tube, Tube, usize)> = Vec::new();
            'postures: for (name, params) in order.iter().map(|&k| &shapes[k]) {
                if found.len() == count {
                    break;
                }
                let mut was = lay(tract, params, 0.0);
                for step in 1..=STEPS {
                    let now = lay(tract, params, step as f64 / STEPS as f64);
                    let (mut i, mut most) = (0, 0.0f64);
                    for k in mouth.clone() {
                        let by = (now.section[k].area_cm2 - was.section[k].area_cm2).abs();
                        if by > most {
                            (i, most) = (k, by);
                        }
                    }
                    if most > LEAP_CM2.min(least) {
                        let (mut a, mut b) = ((step - 1) as f64 / STEPS as f64, step as f64 / STEPS as f64);
                        let (mut at_a, mut at_b) = (was.clone(), now.clone());
                        for _ in 0..HALVINGS {
                            let mid = (a + b) / 2.0;
                            let at_mid = lay(tract, params, mid);
                            if (at_mid.section[i].area_cm2 - at_a.section[i].area_cm2).abs() >= (at_b.section[i].area_cm2 - at_mid.section[i].area_cm2).abs() {
                                (b, at_b) = (mid, at_mid);
                            } else {
                                (a, at_a) = (mid, at_mid);
                            }
                        }
                        let leap = (at_b.section[i].area_cm2 - at_a.section[i].area_cm2).abs();
                        let stood = mouth.clone().map(|k| (whole(&at_b, k) - whole(&at_a, k)).abs()).fold(0.0f64, f64::max);
                        if leap > least && stood <= stands {
                            found.push((name.clone(), at_a, at_b, i));
                            continue 'postures;
                        }
                    }
                    was = now;
                }
            }
            found
        };
        let found = seek(&mut tract, LEAP_CM2, STANDS_CM2, CUTS);
        assert_eq!(found.len(), CUTS, "contacts' cuts under the speaker's open postures");
        let run = |a: &Tube, b: &Tube| -> (f64, f64, f64) {
            let mut p = Pressed::on(a.clone(), LUNGS_DPA, true);
            let mut steady = 0.0;
            for _ in 0..(1e-3 * SETTLE_MS * p.rate) as usize {
                steady = p.step();
            }
            let mut still = p.clone();
            let ramp = crate::stream::FRAME * (p.rate / AUDIO_SAMPLING_RATE_HZ as f64).round() as usize;
            let (hold, rest) = ((1e-3 * HOLD_MS * p.rate) as usize, (1e-3 * REST_MS * p.rate) as usize);
            let mut left = Vec::with_capacity(ramp + hold);
            for i in 0..ramp + hold {
                if i < ramp {
                    p.tube.interpolate(a, b, (i + 1) as f64 / ramp as f64, true);
                }
                left.push(p.step() - still.step());
            }
            let rests = left[left.len() - rest..].iter().sum::<f64>() / rest as f64;
            let (least, most) = left.iter().fold((f64::MAX, f64::MIN), |(least, most), &f| (least.min(f), most.max(f)));
            let (account, stood) = (p.model.account.as_ref().unwrap(), still.model.account.as_ref().unwrap());
            assert!(account.worst_residual <= 1e-9 * account.peak, "the identity's worst residual a step {:.2e} of its peak", account.worst_residual / account.peak);
            (steady, (most - rests.max(0.0)).max(rests.min(0.0) - least), account.volumes - stood.volumes)
        };
        let walls = |t: &Tube| {
            let mut t = t.clone();
            t.section.iter_mut().for_each(|s| s.cut_off_cm2 = 0.0);
            t
        };
        let alone = |a: &Tube, b: &Tube| {
            let mut t = b.clone();
            mouth.clone().for_each(|k| t.section[k].cut_off_cm2 = (whole(a, k) - b.section[k].area_cm2).max(0.0));
            t
        };
        for (name, a, b, i) in &found {
            let (steady, cut, cut_work) = run(a, &alone(a, b));
            let (_, wall, wall_work) = run(&walls(a), &walls(b));
            eprintln!("{name}: a section's passage {:.3} to {:.3} cm2, the air beside it {:.3} to {:.3}; the flow at the lips {steady:.1} cm3/s, sent past its rest by {cut:.3} as a cut and by {wall:.2} as the walls' closing; the walls' work {cut_work:.2e} and {wall_work:.2e} erg", a.section[*i].area_cm2, b.section[*i].area_cm2, a.section[*i].cut_off_cm2, b.section[*i].cut_off_cm2);
            assert!(cut <= CUT_LEAVES * steady, "{name}: a contact's cut sent the flow at the lips, {steady} cm3/s, {cut} past where it came to rest");
            assert!(wall >= WALLS_LEAVE * steady, "{name}: the same leap as the walls' closing was to send the flow, {steady} cm3/s, more than {wall} past its rest");
            assert!(cut_work.abs() <= CUT_WORKS * wall_work.abs(), "{name}: the walls' work at a cut {cut_work} erg, as their closing {wall_work}");
        }
        let tips = seek(&mut tract, TIP_LEAP_CM2, TIP_STANDS_CM2, TIPS);
        assert_eq!(tips.len(), TIPS, "the tongue's tip meeting a cutting plane under the speaker's open postures");
        for (name, a, b, i) in &tips {
            let (steady, cut, _) = run(a, b);
            let (_, wall, _) = run(&walls(a), &walls(b));
            eprintln!("{name}, the tongue's tip: a section's passage {:.3} to {:.3} cm2, the air beside it {:.3} to {:.3}; the flow at the lips {steady:.1} cm3/s, sent past its rest by {cut:.3} with that air kept and by {wall:.2} as the walls' closing", a.section[*i].area_cm2, b.section[*i].area_cm2, a.section[*i].cut_off_cm2, b.section[*i].cut_off_cm2);
            assert!(cut <= TIP_LEAVES * steady, "{name}: the tongue's tip meeting a cutting plane sent the flow at the lips, {steady} cm3/s, {cut} past where it came to rest");
            assert!(wall >= WALLS_LEAVE * steady, "{name}: the same leap as the walls' closing was to send the flow, {steady} cm3/s, more than {wall} past its rest");
        }
    }

    /**
        A tense wall takes in less of the air shut in behind a closure than a slack one, so that less goes on through the
        glottis; and tensing or slackening it under that air gives the air nothing (`carry_tension`): the identity holds
        to rounding, the walls' motion's work is nil, and what the laying anew gave is less than nothing. Stepped at the
        rate the physics asks, and a sample at a time. */
    #[test]
    fn a_tense_wall_takes_in_less_and_tensing_gives_nothing() {
        const LUNGS_DPA: f64 = 8000.0;
        const SHUT_S: f64 = 0.080;
        const TURNS_S: f64 = 0.016;
        const TENSE: f64 = -0.7;
        const SLACK: f64 = 1.5;
        for sampled in [false, true] {
            let shut = |gives: &dyn Fn(f64) -> f64| {
                let mut p = Pressed::new(LUNGS_DPA, true);
                p = if sampled { p.sampled(1) } else { p };
                (0..RUN).for_each(|i| p.set(i, 0.0));
                for step in 0..(SHUT_S * p.rate) as usize {
                    let gives = gives(step as f64 / p.rate);
                    p.tube.section[tube::FIRST_PHARYNX_SECTION..RUN_FIRST].iter_mut().for_each(|s| s.gives_more = gives);
                    p.step();
                }
                p.model.account.take().unwrap()
            };
            let [tense, own, slack] = [TENSE, 0.0, SLACK].map(|gives| shut(&|_| gives).lungs / LUNGS_DPA);
            eprintln!("sampled {sampled}: {tense:.2} cm3 through the glottis behind a closure with tense walls, {own:.2} with VocalTractLab's, {slack:.2} with slack");
            assert!(tense < 0.9 * own && own < 0.9 * slack, "{tense} cm3 taken in tense, {own} as VocalTractLab's, {slack} slack");
            let turning = shut(&|t| TENSE + (SLACK - TENSE) * closing((t % TURNS_S - 0.5 * TURNS_S).abs(), 0.0, 0.5 * TURNS_S));
            assert!(turning.worst_residual <= 1e-9 * turning.peak, "the identity's worst residual a step {:.2e} of its peak", turning.worst_residual / turning.peak);
            assert!(turning.volumes.abs() <= 1e-9 * turning.peak, "the walls stood, and did {:.3e} erg of work", turning.volumes);
            assert!(turning.geometry < 0.0, "tensing and slackening gave the air {:.3e} erg", turning.geometry);
        }
    }

    /**
        Muscles that press some of the walls in on air shut in from both sides bring it to the pressure they press with, but
        for what the air and the walls beside the larynx yield, each by how far it gives; let go, they leave it as it was;
        and all they give is counted (`press_walls`): the identity holds to rounding, with nothing given by the lungs.
        Stepped at the rate the physics asks, and a sample at a time. */
    #[test]
    fn muscles_that_press_the_walls_in_press_the_air_and_are_counted() {
        const PRESS_DPA: f64 = 29_400.0;
        const EACH_S: f64 = 0.120;
        let mut by_each = None;
        for sampled in [false, true] {
            let mut p = Pressed::new(0.0, true);
            p = if sampled { p.sampled(1) } else { p };
            p.model.set_glottis_sections(&[0.15, 0.15], &[tube::MIN_AREA_CM2; 2]);
            (0..RUN).for_each(|i| p.set(i, 0.0));
            let hold = |p: &mut Pressed, presses: bool| {
                for step in 0..(EACH_S * p.rate) as usize {
                    let left = closing(step as f64 / p.rate, 0.0, 0.25 * EACH_S);
                    let by = PRESS_DPA * if presses { 1.0 - left } else { left };
                    p.tube.section[tube::FIRST_PHARYNX_SECTION..RUN_FIRST].iter_mut().for_each(|s| s.pressed_in_dpa = by);
                    p.step();
                }
                p.model.p[p.model.pharynx_bottom]
            };
            let air = hold(&mut p, true);
            let m = &p.model;
            let presses = |e: usize| (m.wall_pressed[e], m.mp[m.edges[e].to]);
            let shut_in: f64 = (0..m.p.len()).filter(|&n| m.p[n] > HALF * air).map(|n| m.mp[n]).sum();
            let (by, gives) = (m.walls.first..m.walls.first + m.walls.from.len()).map(presses).filter(|(dpa, _)| *dpa > 0.0).fold((0.0, shut_in), |(by, gives), (dpa, c)| (by + dpa * c, gives + c));
            let by_each = *by_each.get_or_insert(by / gives);
            let let_go = hold(&mut p, false);
            let a = p.model.account.take().unwrap();
            eprintln!("sampled {sampled}: pressed, the air comes to {air:.0} dPa, {by_each:.0} by what each wall gives; let go, to {let_go:.0}; {:.0} erg given, {:.0} lost, {:.0} held", a.volumes, a.losses, a.energy);
            assert!((air - by_each).abs() < 0.01 * PRESS_DPA && let_go.abs() < 0.01 * PRESS_DPA, "pressed to {air} for {by_each}, let go to {let_go} dPa");
            assert!(a.worst_residual <= 1e-9 * a.peak, "the identity's worst residual a step {:.2e} of its peak", a.worst_residual / a.peak);
            assert!(a.volumes > 0.0 && a.lungs.abs() <= 1e-9 * a.peak, "the muscles gave {:.3e} erg, the lungs {:.3e}", a.volumes, a.lungs);
        }
    }

    /**
        Air let in, through a passage a twentieth of its section wide, to what muscles have drawn out between it and a mouth shut behind,
        hisses there: its jet's turbulence is what it lost itself on its own way in, none of the shut way's behind it, and its push has
        nine tenths of the size its law asks (reckoned over that way too, what it should have lost came to a thousand times what
        it had, and it pushed a thousandth as hard); all of it the muscles' giving, the identity held to rounding. */
    #[test]
    fn what_muscles_draw_in_hisses_by_what_it_has_lost() {
        const PULL_DPA: f64 = -98_000.0;
        const DRAWN_S: f64 = 0.080;
        const LET_IN_S: f64 = 0.012;
        const LEAK: f64 = 0.05;
        let (back, front) = (RUN_FIRST, RUN_FIRST + RUN - 1);
        let own: Vec<usize> = (back + 1..front).filter_map(stirred_after).collect();
        let let_in = |noise: &str| -> (Vec<f64>, Vec<f64>) {
            let mut p = Pressed::new(0.0, true).sampled(1);
            p.model.take_switches(&["hisses=measured".into(), noise.into()]);
            p.tds.set_hisses(p.model.noise.options.hisses);
            p.model.set_glottis_sections(&[0.15, 0.15], &[tube::MIN_AREA_CM2; 2]);
            [0, RUN - 1].into_iter().for_each(|i| p.set(i, 0.0));
            let (mut heard, mut shares) = (Vec::new(), Vec::new());
            for step in 0..((DRAWN_S + LET_IN_S) * p.rate) as usize {
                let t = step as f64 / p.rate;
                let by = PULL_DPA * (1.0 - closing(t, 0.0, HALF * DRAWN_S));
                p.tube.section[back + 1..front].iter_mut().for_each(|s| s.pressed_in_dpa = by);
                if t >= DRAWN_S {
                    p.set(RUN - 1, LEAK);
                }
                let out = p.step();
                if t < DRAWN_S {
                    continue;
                }
                heard.push(out);
                let let_in = p.model.noise.jets_now().iter().filter(|jet| draws_in(jet.kind) && jet.narrowest == front);
                for (jet, term) in let_in.filter_map(|jet| Some((jet, p.model.jet_terms.iter().find(|term| term.kind == jet.kind && term.held > 0.0)?))) {
                    assert!(p.model.regions[term.region.0..term.region.1].iter().all(|(s, _)| own.contains(s)), "{:?} of {own:?}", &p.model.regions[term.region.0..term.region.1]);
                    shares.push(if jet.sample == 0.0 { 1.0 } else { TWO * term.gamma * term.held / jet.sample });
                }
            }
            let a = p.model.account.as_ref().unwrap();
            assert!(a.worst_residual <= 1e-9 * a.peak, "the identity's worst residual a step {:.2e} of its peak", a.worst_residual / a.peak);
            assert!(a.volumes > 0.0 && a.lungs.abs() <= 1e-9 * a.peak, "the muscles gave {:.3e} erg, the lungs {:.3e}", a.volumes, a.lungs);
            (heard, shares)
        };
        let [(hissed, shares), (still, _)] = ["noise=1", "noise=0"].map(let_in);
        let rough = |x: &mut dyn Iterator<Item = f64>| x.map(|v| v * v).sum::<f64>().sqrt();
        let hiss = rough(&mut hissed.iter().zip(&still).map(|(a, b)| a - b));
        let whole = shares.iter().sum::<f64>() / shares.len() as f64;
        eprintln!("the hiss {hiss:.1} of the pop's {:.1}; {} jets' pushes {whole:.3} of what is asked", rough(&mut still.iter().copied()), shares.len());
        assert!(whole > 0.9 && hiss > 0.0);
    }

    /**
        A passage shares its momentum with the air it takes back, and with no other (`passed_between`). Beside a
        passage with a flow through it lies air a contact cut off. What its walls then press out of that air, the
        passage as wide as it was, is no air let back into the passage as passage: the passage's momentum and its
        thermal layer's charges stand, and the walls have displaced the passage's share of that volume
        (`PassiveModel::cut_vented`: all of it but what `beside_share` gives the air beside it). (Taken for air let back, every
        change of the air beside a passage took its share of the passage's momentum: where the air under a tongue's
        tip moves with the tongue, frame after frame, the flow over it lost that share each time.) Let back by the
        contact -- the passage wider by what the air beside it lost -- it is at rest, and the passage's momentum is
        shared with it; and where the passage gains less than the air beside it loses, with what the passage gained. */
    /*
        -> the section laid with its passage and the air beside it at these shares of its width: what its air is
        held by, and the volume its walls displaced at its nodes; then stepped

        -> what its walls displace of its passage's air as the whole between them changes by `by` of its width,
        the air beside its passage `beside` of its width before and now, of wholes `wholes`

        (two fifths of it cut off beside it, the walls where they were)

        (its walls press half of that air out, the passage as wide as it was)

        (and take as much back in)

        (the contact lets half of it back: the passage wider by what the air beside it lost)

        (the passage wider by less than the air beside it loses: the rest its walls pressed out)

        (and cut off again while its walls draw more in beside it: the passage's loss is what was cut) */
    #[test]
    fn a_passage_shares_its_momentum_with_the_air_it_takes_back_alone() {
        let mut tube = Tube::new();
        let mut tds = TdsModel::new();
        let mut k = TubeCoefficients::default();
        tds.set_tube(&tube, false);
        tds.tube_coefficients(&mut k);
        let mut model = PassiveModel::new(&tube, TdsModel::new().options);
        let glottis = ([0.15, 0.15], [0.2, 0.2]);
        let rate = AUDIO_SAMPLING_RATE_HZ as f64 * model.steps_needed(&k, &glottis.0) as f64;
        model.set_rate(rate);
        tds.set_rate(rate);
        model.take_switches(&["noise=0".into()]);
        model.set_glottis_sections(&glottis.0, &glottis.1);
        model.set_pressure_source(8_000.0, tube::FIRST_TRACHEA_SECTION as i32);
        for _ in 0..(0.02 * rate) as usize {
            model.proceed_time_step_with(&k);
        }
        let section = tube::FIRST_MOUTH_SECTION + 20;
        let e = model.first_element[section];
        let (area, length) = (k.area[section], k.length[section]);
        let mut lay = |model: &mut PassiveModel, passage: f64, beside: f64| -> ([f64; HELD_BY], f64) {
            tube.section[section].area_cm2 = passage * area;
            tube.section[section].volume_cm3 = passage * area * length;
            tube.section[section].cut_off_cm2 = beside * area;
            tds.set_tube(&tube, false);
            tds.tube_coefficients(&mut k);
            model.lay_tract(&k);
            let (by, moved) = (model.held_by[e], model.elements[e].nodes.iter().map(|&n| model.moved[n]).sum::<f64>());
            model.lay_rest(&k, Some(&k));
            model.step_laid(&k, 0.0);
            (by, moved)
        };
        let near = |a: f64, b: f64| (a - b).abs() <= 1e-12 * b.abs().max(1.0);
        let passages = |by: f64, beside: [f64; 2], wholes: [f64; 2]| by * (1.0 - beside_share((beside[0] + beside[1]) / (wholes[0] + wholes[1]))) * area * length;
        let ([_, widening, moving, kept], moved) = lay(&mut model, 0.6, 0.4);
        assert!(near(widening, 0.6) && moving == 1.0 && near(kept, 0.6) && moved.abs() <= 1e-12 * area * length, "cut off: its widening {widening}, moving {moving}, kept {kept}; its walls displaced {moved:e} cm3");
        let ([_, widening, moving, kept], moved) = lay(&mut model, 0.6, 0.2);
        assert!(widening == 1.0 && moving == 1.0 && kept == 1.0, "pressed out by its walls: its widening {widening}, moving {moving}, kept {kept}");
        assert!(near(moved, passages(-0.2, [0.4, 0.2], [1.0, 0.8])), "pressed out by its walls: they displaced {moved} cm3 of {}", -0.2 * area * length);
        assert!(moved < -0.14 * area * length && moved > -0.16 * area * length, "pressed out by its walls: the passage's share of {} cm3, {moved}", -0.2 * area * length);
        let ([_, _, moving, kept], moved) = lay(&mut model, 0.6, 0.4);
        assert!(moving == 1.0 && kept == 1.0 && near(moved, passages(0.2, [0.2, 0.4], [0.8, 1.0])), "drawn in by its walls: moving {moving}, kept {kept}; they displaced {moved} cm3");
        let ([_, widening, moving, kept], moved) = lay(&mut model, 0.8, 0.2);
        assert!(near(widening, 0.8 / 0.6) && near(moving, 0.6 / 0.8) && kept == 1.0 && moved.abs() <= 1e-12 * area * length, "let back: its widening {widening}, moving {moving}, kept {kept}; its walls displaced {moved:e} cm3");
        let ([_, _, moving, kept], moved) = lay(&mut model, 0.9, 0.0);
        assert!(near(moving, 0.8 / 0.9) && kept == 1.0 && near(moved, passages(-0.1, [0.2, 0.0], [1.0, 0.9])), "let back and pressed out: moving {moving}, kept {kept}; its walls displaced {moved} cm3");
        let ([_, _, moving, kept], moved) = lay(&mut model, 0.6, 0.5);
        assert!(moving == 1.0 && near(kept, 0.6 / 0.9) && near(moved, passages(0.2, [0.0, 0.5], [0.9, 1.1])), "cut off and drawn in: moving {moving}, kept {kept}; its walls displaced {moved} cm3");
    }

    /**
        A wall's motion is shared with the air beside its passage (`PassiveModel::cut_vented`; research/
        VOCALWIND_DEEPER_MODELS.md, 7, *A wall's motion falls on the whole's air*). The law: with nothing beside a
        passage nothing of its walls' motion falls elsewhere and its wall is all its own, to the bit; a line moved
        between the two, the whole standing, is no wall's motion; the two equal, each takes half; a sliver beside an
        open passage, a hundredth of the whole, takes under three parts in 10,000 of the walls' motion; and a
        passage shut beside air takes as little of it -- under a thousandth of the air it holds, where the whole's
        change, pressed whole into it as it was until 6 December 2026, was over a thousand times that air. And a
        wall's motion carried as its share of the whole changes (`carry_share`, `carry_surface`): a share fallen to
        a quarter keeps a quarter of its spring's contents and of the flow they were made with, its momentum as it
        was, as a surface shrunk does -- but the room that leaves is the passage's no longer, and its node's content
        now stands; grown fourfold, its contents stand and its momentum is a quarter. The surfaces one, the carrying
        is `carry_wall`'s own to the bit. */
    /*
        -> what falls on the air beside a passage of its walls' motion, no plane having moved

        (a sliver beside an open passage whose walls take the whole from 1 to 2 cm2)

        (a passage shut beside air that grows by half: what is pressed into it, of the air it holds)

        (the share's own carrying)

        (a surface from 4 to 1 cm2 -- none of it turned: `carry_wall`'s own; all of it turned: the share's
        alone; its walls' own taking it to 2 and patches turned from there: both in turn -- and from 1 to 4, its
        walls' own to 2 and patches turned to it from there) */
    #[test]
    fn a_walls_motion_is_shared_with_the_air_beside_its_passage() {
        let vented_area = |passage_was: f64, passage: f64, beside_was: f64, beside: f64| super::vented_area(passage_was, passage, beside_was, beside, 0.0).0;
        assert_eq!(vented_area(2.0, 1.5, 0.0, 0.0), 0.0);
        assert_eq!(facing_share(1.5, 0.0), 1.0);
        assert_eq!(vented_area(2.0, 1.5, 0.25, 0.75), 0.0);
        assert_eq!(vented_area(0.25, 1.25, 1.5, 0.5), 0.0);
        assert_eq!(vented_area(1.0, 1.5, 1.0, 1.5), 0.5);
        assert_eq!(facing_share(1.5, 1.5), 0.5);
        let sliver = vented_area(0.99, 1.98, 0.01, 0.02);
        assert!(sliver > 0.0 && sliver < 3e-4, "a sliver's share of its walls' motion {sliver}");
        let (beside, grown) = (0.5, 0.75);
        let pressed = (grown - beside) - vented_area(MIN_AREA_CM2, MIN_AREA_CM2, beside, grown);
        assert!(pressed >= 0.0 && pressed < 1e-3 * MIN_AREA_CM2, "a shut passage's share of its walls' motion {pressed:e} cm2, of its own {MIN_AREA_CM2}");
        assert!(grown - beside > 1e3 * MIN_AREA_CM2);
        assert!(facing_share(MIN_AREA_CM2, beside) < 1e-6);
        let state = || (vec![5.0, 2.0], vec![4.0, 1.0], vec![0.0, 0.0, 8.0], vec![0.0, 0.0, 3.0]);
        let (mut q, mut q_prev, mut used, mut pi) = state();
        carry_share(0.25, 0, 1, 2, &mut q, &mut q_prev, &mut used, &mut pi);
        assert_eq!((q[1], q_prev[1], used[2], pi[2]), (0.5, 0.25, 2.0, 3.0));
        assert_eq!((q[0], q_prev[0]), (5.0, 3.25));
        carry_share(4.0, 0, 1, 2, &mut q, &mut q_prev, &mut used, &mut pi);
        assert_eq!((q[1], q_prev[1], used[2], pi[2]), (0.5, 0.25, 2.0, 0.75));
        assert_eq!((q[0], q_prev[0]), (5.0, 3.25));
        for (surface, was, turned, wall, share) in [(1.0, 4.0, 0.0, 0.25, 1.0), (1.0, 4.0, -3.0, 1.0, 0.25), (1.0, 4.0, -1.0, 0.5, 0.5), (4.0, 1.0, 2.0, 2.0, 2.0)] {
            let (mut q, mut q_prev, mut used, mut pi) = state();
            carry_surface(surface, was, turned, 0.0, 0, 1, 2, &mut q, &mut q_prev, &mut used, &mut pi);
            let (mut q2, mut q2_prev, mut used2, mut pi2) = state();
            if wall != 1.0 {
                carry_wall(wall, 0, 1, 2, &mut q2, &mut q2_prev, &mut used2, &mut pi2);
            }
            if share != 1.0 {
                carry_share(share, 0, 1, 2, &mut q2, &mut q2_prev, &mut used2, &mut pi2);
            }
            assert_eq!((q, q_prev, used, pi), (q2, q2_prev, used2, pi2), "a surface from {was} to {surface}, {turned} of it turned");
        }
    }

    /**
        Walls that move air beside a shut passage press next to nothing into the passage (`PassiveModel::
        cut_vented`; 5 December 2026, apply finite force limits). Five sections of the
        mouth are shut on the breath at 8,000 dPa within 5 ms -- a closure, as an [n]'s --, and beside the three
        between lies air a contact has cut off, a third of their width: as beside a tongue held to the palate (not
        the air under the tongue's own top, whose walls move the air in front of the tip:
        `what_a_tips_room_displaces_is_sent_in_front_of_it`).
        That air is then doubled and halved again, within a frame of the voice's each way, eight times: what the
        tract's geometry does as the tongue moves on through a closure. Pressed whole into the passages, as it was
        until 6 December 2026, each doubling was many times the air a shut passage holds (asserted: the case is one
        where that rule must fail), the walls stood at the tongue's strength through the closure, and their letting
        go was a click of the model's. Shared by the law, no wall leaves its score, the shut passages' air moves by
        under a fiftieth of the weakest wall's strength (measured, 380 dPa of 452,000: what it moves by with
        nothing thrown), and the account's identity holds to rounding. And the same with the three passages a slit,
        forty times the tube's least area, shut in between the two beside them -- nearly shut, as a closure's first
        and last milliseconds have them: the law gives a slit the square of its share, thrice, and its air, sealed,
        moves by 6,200 dPa at the most, a seventieth of that strength.

        The least a doubling is to be of the air its passage holds, for the case to be one the whole's change
        pressed into the passage must fail on; and the most the shut passages' air may move by, of the weakest
        wall's strength. */
    /*
        -> the run laid: SHUT's sections at `open` of their width, POCKETS' never under `slit` times the
        least area, and `beside` of their width beside POCKETS' passages */
    #[test]
    fn walls_that_move_air_beside_a_shut_passage_press_next_to_nothing_into_it() {
        const LUNGS_DPA: f64 = 8000.0;
        const SHUT_MS: f64 = 5.0;
        const SETTLE_MS: f64 = 20.0;
        const THROWS: usize = 8;
        const BESIDE: f64 = 1.0 / 3.0;
        const SLIT: f64 = 40.0;
        const SHUT: std::ops::Range<usize> = 1..6;
        const POCKETS: std::ops::Range<usize> = 2..5;
        const WHOLE_PRESSES: f64 = 50.0;
        const MOVES: f64 = 0.02;
        let strength = wall_strength("men");
        let weakest = strength.tongue_back.min(strength.tongue_front);
        for slit in [1.0, SLIT] {
            let mut p = Pressed::new(LUNGS_DPA, true);
            let lay = |p: &mut Pressed, open: f64, beside: f64| {
                for s in SHUT {
                    let (pocket, wide) = (POCKETS.contains(&s), p.wide[s]);
                    let section = &mut p.tube.section[p.run + s];
                    section.area_cm2 = (wide * open).max(if pocket { slit * MIN_AREA_CM2 } else { MIN_AREA_CM2 });
                    section.volume_cm3 = section.area_cm2 * section.length_cm;
                    section.cut_off_cm2 = if pocket { wide * beside } else { 0.0 };
                }
            };
            let frame_ms = 1e3 * crate::stream::FRAME as f64 / AUDIO_SAMPLING_RATE_HZ as f64;
            let nodes: Vec<usize> = POCKETS.flat_map(|s| p.model.first_element[p.run + s]..=p.model.last_element[p.run + s]).flat_map(|e| p.model.elements[e].nodes).collect();
            for i in 0..(1e-3 * SETTLE_MS * p.rate) as usize {
                let open = closing(1e3 * i as f64 / p.rate, 0.0, SHUT_MS);
                lay(&mut p, open, BESIDE);
                p.step();
            }
            let whole_presses = POCKETS.map(|s| BESIDE * p.wide[s] / p.tube.section[p.run + s].area_cm2).fold(f64::MAX, f64::min);
            assert!(whole_presses >= WHOLE_PRESSES, "slit {slit}: a doubling of the air beside a passage is {whole_presses} times the air the passage holds");
            let stood: Vec<f64> = nodes.iter().map(|&n| p.model.p[n]).collect();
            let (mut moves, mut stood_off, mut held, mut vented) = (0.0f64, 0.0f64, 0.0f64, 0.0f64);
            for i in 0..(1e-3 * 2.0 * THROWS as f64 * frame_ms * p.rate) as usize {
                let t = 1e3 * i as f64 / p.rate;
                let (throw, within) = ((t / frame_ms) as usize, t % frame_ms);
                let doubled = if throw % 2 == 0 { 1.0 - closing(within, 0.0, frame_ms) } else { closing(within, 0.0, frame_ms) };
                lay(&mut p, 0.0, BESIDE * (1.0 + doubled));
                p.step();
                for (k, &n) in nodes.iter().enumerate() {
                    moves = moves.max((p.model.p[n] - stood[k]).abs());
                    vented = vented.max(p.model.cut_vented[n].abs());
                }
                stood_off = stood_off.max(p.model.walls_yield().0);
                held = held.max(p.model.account.as_ref().unwrap().held);
            }
            let a = p.model.account.as_ref().unwrap().clone();
            eprintln!("slit {slit}: a doubling {whole_presses:.0} times the air its passage holds; the shut passages' air moved by {moves:.3e} dPa at the most, of the weakest wall's {weakest:.3e}; the walls stood off their score by {stood_off:.3e} cm3; {vented:.3e} cm3 a step fell on the air beside a node at the most");
            assert!(vented > 0.0, "slit {slit}: nothing of the walls' motion fell on the air beside the passages");
            assert_eq!((stood_off, held), (0.0, 0.0), "slit {slit}: a wall left its score");
            assert!(moves <= MOVES * weakest, "slit {slit}: the shut passages' air moved by {moves:.3e} dPa, of the weakest wall's {weakest:.3e}");
            assert!(a.worst_residual <= 1e-9 * a.peak, "slit {slit}: the identity's worst residual a step {:.2e} of its peak", a.worst_residual / a.peak);
        }
    }

    /**
        What the tongue's tip displaces goes in front of it, at the reader (research/VOCALWIND_DEEPER_MODELS.md, 7,
        under that name; 5 December 2026, adopt and revise these designs where doing so improves the physics). Three
        sections of the mouth shut over the air under a tongue's top, as under a tip held to the palate, the first
        with half as much again beside it that is not the tongue's. The tube's coefficients are what they are with
        that air not said to be the tongue's, to the bit -- no area is touched --, and a first reading sends
        nothing. Then, on one reader: the middle section's room pressed by a quarter, what the core's law has fall
        on the air beside its passage (`vented_area`: all but a millionth of the motion, the passage shut) is sent
        to the passages in front of the closure, all but a millionth of it to the first -- nothing to a shut one,
        nothing behind --; read again as it stands, nothing more, to the bit; the first's room pressed, by how much
        of the air beside its passage is the tongue's; the same change made by the planes' own motion, nothing; a
        tip that falls, its room's loss its passage's gain, nothing; a room behind a passage half of whose whole
        lies under the tongue leaves half of what it sends there and the rest in front; and begun again
        (`TdsModel::forget_sent`), nothing is sent of a tube's first reading.

        The air under the tongue's top in each shut section (cm^2), and the first's that is not the tongue's;
        what a room's walls press out of it, and the planes then add (binary fractions, their sums exact).

        A rounding's room in a sum of what is sent, of the volume displaced; and how near its law's share a
        wide passage's is. */
    /*
        (a room's walls pressing `by` of its air out)

        (the same tube, its air beside the passages none of it said to be the tongue's)

        (the middle one's room pressed: its walls' own motion)

        (read again as it stands)

        (the first's room pressed, with air beside its passage that is not the tongue's)

        (the middle one's room given back by its planes' own motion)

        (and its tip fallen by as much: its room's loss its passage's gain)

        (a passage half of whose whole lies under the tongue, in front of a room pressed)

        (begun again) */
    #[test]
    fn what_a_tips_room_displaces_is_sent_in_front_of_it() {
        const FIRST: usize = RUN_FIRST;
        const SHUT: usize = 3;
        const ROOM_CM2: f64 = 0.5;
        const OTHER_CM2: f64 = 0.25;
        const PRESSED_CM2: f64 = 0.125;
        const ROUNDING: f64 = 1e-12;
        const WITHIN: f64 = 1e-6;
        let shut_over = |tube: &mut Tube, s: usize, room: f64, other: f64| {
            let section = &mut tube.section[s];
            section.area_cm2 = MIN_AREA_CM2;
            section.volume_cm3 = section.area_cm2 * section.length_cm;
            section.cut_off_cm2 = room + other;
            section.under_cm2 = room;
        };
        let read = |tds: &mut TdsModel, tube: &Tube| {
            tds.set_tube(tube, false);
            let mut k = TubeCoefficients::default();
            tds.tube_coefficients(&mut k);
            k
        };
        let press = |tube: &mut Tube, s: usize, by: f64| {
            tube.section[s].cut_off_cm2 -= by;
            tube.section[s].under_cm2 -= by;
        };
        let sum = |k: &TubeCoefficients| k.sent.iter().sum::<f64>();
        let mut tube = Tube::new();
        shut_over(&mut tube, FIRST, ROOM_CM2, OTHER_CM2);
        for s in FIRST + 1..FIRST + SHUT {
            shut_over(&mut tube, s, ROOM_CM2, 0.0);
        }
        let length = tube.section[FIRST + 1].length_cm;
        assert_eq!(tube.section[FIRST].length_cm, length, "the run's sections' lengths");
        let mut unsaid = tube.clone();
        for section in unsaid.section.iter_mut() {
            section.under_cm2 = 0.0;
        }
        let other = read(&mut TdsModel::new(), &unsaid);
        let mut core = TdsModel::new();
        let first = read(&mut core, &tube);
        for s in 0..tube::NUM_SECTIONS {
            assert!(first.area[s] == other.area[s] && first.volume[s] == other.volume[s] && first.shape[s] == other.shape[s] && first.length[s] == other.length[s], "section {s}: its passage is not the tube's");
            assert!(first.cut_off[s] == other.cut_off[s] && first.anew[s] == other.anew[s], "section {s}: the air beside its passage is not the tube's");
            assert!(first.sent[s] == 0.0 && other.sent[s] == 0.0, "section {s}: sent {} at a first reading", first.sent[s]);
        }
        press(&mut tube, FIRST + 1, PRESSED_CM2);
        let pressed = read(&mut core, &tube);
        let (walls, _) = vented_area(MIN_AREA_CM2, MIN_AREA_CM2, ROOM_CM2, ROOM_CM2 - PRESSED_CM2, 0.0);
        let displaced = walls * length;
        assert!((walls / -PRESSED_CM2 - 1.0).abs() <= WITHIN, "of {PRESSED_CM2} cm2 pressed out beside a shut passage the law has {walls} fall on that air");
        assert!((sum(&pressed) - displaced).abs() <= ROUNDING * displaced.abs(), "{} cm3 sent of {displaced} displaced", sum(&pressed));
        for s in 0..FIRST + SHUT {
            assert_eq!(pressed.sent[s], 0.0, "section {s}, behind the room or shut, is sent {}", pressed.sent[s]);
        }
        assert!((pressed.sent[FIRST + SHUT] / displaced - 1.0).abs() <= WITHIN, "the first passage in front of the closure is sent {} of the {displaced} cm3 displaced", pressed.sent[FIRST + SHUT]);
        let again = read(&mut core, &tube);
        assert!(again.sent == pressed.sent, "a posture held is sent more");
        press(&mut tube, FIRST, PRESSED_CM2);
        let shared = read(&mut core, &tube);
        let (walls, _) = vented_area(MIN_AREA_CM2, MIN_AREA_CM2, ROOM_CM2 + OTHER_CM2, ROOM_CM2 + OTHER_CM2 - PRESSED_CM2, 0.0);
        let tongues = walls * ((ROOM_CM2 + (ROOM_CM2 - PRESSED_CM2)) / ((ROOM_CM2 + OTHER_CM2) + (ROOM_CM2 + OTHER_CM2 - PRESSED_CM2))) * length;
        assert!((sum(&shared) - sum(&again) - tongues).abs() <= ROUNDING * tongues.abs(), "{} cm3 sent of the {tongues} that fell on the tongue's air", sum(&shared) - sum(&again));
        let section = &mut tube.section[FIRST + 1];
        section.cut_off_cm2 += PRESSED_CM2;
        section.under_cm2 += PRESSED_CM2;
        section.anew_cm2 += PRESSED_CM2;
        let counted = read(&mut core, &tube);
        assert!((sum(&counted) - sum(&shared)).abs() <= ROUNDING * displaced.abs(), "the planes' own motion sent {} cm3", sum(&counted) - sum(&shared));
        let section = &mut tube.section[FIRST + 1];
        section.area_cm2 += PRESSED_CM2;
        section.volume_cm3 = section.area_cm2 * section.length_cm;
        section.cut_off_cm2 -= PRESSED_CM2;
        section.under_cm2 -= PRESSED_CM2;
        let fallen = read(&mut core, &tube);
        assert!((sum(&fallen) - sum(&counted)).abs() <= ROUNDING * displaced.abs(), "a tip's fall sent {} cm3", sum(&fallen) - sum(&counted));
        let mut half = Tube::new();
        shut_over(&mut half, FIRST, ROOM_CM2, 0.0);
        half.section[FIRST + 1].cut_off_cm2 = half.section[FIRST + 1].area_cm2;
        half.section[FIRST + 1].under_cm2 = half.section[FIRST + 1].area_cm2;
        let mut core = TdsModel::new();
        read(&mut core, &half);
        press(&mut half, FIRST, PRESSED_CM2);
        let halved = read(&mut core, &half);
        for s in [FIRST + 1, FIRST + 2] {
            assert!((halved.sent[s] / displaced - HALF).abs() <= WITHIN, "section {s} is sent {} of the {displaced} cm3 displaced behind a passage half under the tongue", halved.sent[s]);
        }
        core.forget_sent();
        press(&mut half, FIRST, PRESSED_CM2);
        let begun = read(&mut core, &half);
        assert!(begun.sent.iter().all(|&sent| sent == 0.0), "a tube's first reading sent air");
    }

    /**
        A tip's room pressed under a closure leaves by the lips (the same plan, *What the tongue's tip displaces
        goes in front of it*: the test parked with the engine's redirect, research/shut-pocket-parked/, restated).
        The lungs giving nothing, two sections' tips rise to a closure within 2 ms -- each passage shut, what it
        lost the room under its tip, no air displaced --, and the walls of the front one's room press five sixths
        of its air out within 5 ms. What it loses leaves by the lips, to the volume; no wall comes to its limit,
        and the air is pressed to under a hundredth of the tongue's strength. Drawn back in, the same. And the rear
        one's room, a shut passage in front of it, the same: no room is shut in. The tips lowered, nothing is left
        beside the passages, and the account's identity holds to rounding. (Pressed whole into the shut node, as
        the engine stood on 5 December 2026, the same room sent 1.25265 cm^3 out, pressed that node's air to
        1.985e7 dPa and left a wall 0.10 cm^3 off its score: research/shut-pocket-parked/. Left to the law alone,
        as it stood on 6 December, next to none of it left by the lips: `nothing_changes_hands_as_a_closure_is_let_go`
        measures that.)

        The run's sections whose tips rise to the closure, the rear and the front. The share of its room a
        pressing leaves; how near the volume that left by the lips is to be to the volume the room lost; and
        the most the air may be pressed to, of the tongue's strength. */
    /*
        (the closure made within CUT_MS, or let go: both tips risen, or lowered)

        The walls of the room under the run's section `i`'s tip moved, its share of the section's width from
        `from` to `to` within PRESS_MS, and held: the volume radiated meanwhile (cm^3), the most the air was
        pressed to (dPa) and the most the walls stood off their score or were held back (cm^3). */
    #[test]
    fn a_tips_room_pressed_under_a_closure_leaves_by_the_lips() {
        const SETTLE_MS: f64 = 5.0;
        const CUT_MS: f64 = 2.0;
        const PRESS_MS: f64 = 5.0;
        const HOLD_MS: f64 = 10.0;
        const REAR: usize = 1;
        const AT: usize = 2;
        const LEFT: f64 = 1.0 / 6.0;
        const VOLUME_WITHIN: f64 = 0.02;
        const PRESSED_UNDER: f64 = 1e-2;
        let strength = wall_strength("men");
        let weakest = strength.tongue_back.min(strength.tongue_front);
        let ms = |p: &Pressed, t: f64| (1e-3 * t * p.rate) as usize;
        let close = |p: &mut Pressed, back: bool| {
            let n = ms(p, CUT_MS);
            for k in 0..=n {
                let share = if k == n { 0.0 } else { closing(1e3 * k as f64 / p.rate, 0.0, CUT_MS) };
                for i in [REAR, AT] {
                    p.tip(i, if back { share } else { 1.0 - share });
                }
                p.step();
            }
        };
        let press = |p: &mut Pressed, i: usize, from: f64, to: f64| -> (f64, f64, f64) {
            let (mut out, mut most, mut off) = (0.0, 0.0f64, 0.0f64);
            for k in 0..ms(p, PRESS_MS + HOLD_MS) {
                let share = to + (from - to) * closing(1e3 * k as f64 / p.rate, 0.0, PRESS_MS);
                let section = &mut p.tube.section[p.run + i];
                section.cut_off_cm2 = p.wide[i] * share;
                section.under_cm2 = section.cut_off_cm2;
                out += p.step() / p.rate;
                let (high, low) = p.pressures();
                most = most.max(high.abs()).max(low.abs());
                let (stood_off, back) = p.model.walls_yield();
                off = off.max(stood_off).max(back);
            }
            (out, most, off)
        };
        let mut p = Pressed::new(0.0, true);
        let lost = |p: &Pressed, i: usize| (1.0 - LEFT) * p.wide[i] * p.tube.section[p.run + i].length_cm;
        for _ in 0..ms(&p, SETTLE_MS) {
            p.step();
        }
        close(&mut p, false);
        for (i, name) in [(AT, "the front room"), (REAR, "the rear room")] {
            let room = lost(&p, i);
            let (out, most, off) = press(&mut p, i, 1.0, LEFT);
            println!("{name} pressed out: {out:.5} cm3 by the lips of the {room:.5} it lost; the air pressed to {most:.3e} dPa at the most ({:.2e} of the tongue's strength); the walls off their score by {off:.3e} cm3", most / weakest);
            assert_eq!(off, 0.0, "{name} pressed out: a wall stood off its score by {off:.3e} cm3");
            assert!((out - room).abs() <= VOLUME_WITHIN * room, "{name} lost {room:.5} cm3 and {out:.5} left by the lips");
            assert!(most <= PRESSED_UNDER * weakest, "{name} pressed out: the air pressed to {most:.3e} dPa, the tongue's strength {weakest:.3e}");
            let (back, most, off) = press(&mut p, i, LEFT, 1.0);
            println!("{name} drawn back: {back:.5} cm3 by the lips; the air pressed to {most:.3e} dPa at the most; the walls off their score by {off:.3e} cm3");
            assert_eq!(off, 0.0, "{name} drawn back: a wall stood off its score by {off:.3e} cm3");
            assert!((back + room).abs() <= VOLUME_WITHIN * room, "{name} took {room:.5} cm3 back and {:.5} came in by the lips", -back);
            assert!(most <= PRESSED_UNDER * weakest, "{name} drawn back: the air pressed to {most:.3e} dPa, the tongue's strength {weakest:.3e}");
        }
        close(&mut p, true);
        assert_eq!(p.cut_off(), (0.0, 0.0), "air left cut off");
        let a = p.model.account.as_ref().unwrap().clone();
        assert!(a.worst_residual <= 1e-9 * a.peak, "the identity's worst residual a step {:.2e} of its peak", a.worst_residual / a.peak);
    }

    /**
        Nothing changes hands as a closure is let go (the same plan, "The click it answers"). Built as first
        approved -- *Under a closure the pocket is the passage* --, the room under a tip was the passage in front
        of it only while the passage over the tip stood shut: as the tip let go of the readings' first [n], what
        the room's walls were sending by the lips, 8 cm^3/s, was cut off within 0.2 ms, a click of the model's in
        two readings of three. Here the lungs give nothing, a tip rises to a closure, and its room's walls then
        press its air out at a steady rate: by the lips, that rate. While they press on, the passage over the tip
        opens to sixteen times the tube's least area within 0.2 ms -- by its planes' own motion, which displaces
        nothing, so that the room's air is all that moves --, and the flow at the lips stays what it is with the
        passage left shut. (Cut off, it would fall by the whole rate.)

        The run's section whose tip rises; the rate its room's walls press its air out at (cm^3/s); how far
        the passage over the tip opens, in the tube's least area's; how near that rate the flow at the lips
        is to stand before, over its last millisecond; and the most the flow may be apart from the flow with
        the passage left shut, of that rate. */
    /*
        -> a step with the room's walls having pressed for `t` ms: their speed rising to the rate within
        START_MS, half a cosine, and steady after; the flow radiated

        (the passage over the tip opened by its planes, against the same with it left shut) */
    #[test]
    fn nothing_changes_hands_as_a_closure_is_let_go() {
        const SETTLE_MS: f64 = 5.0;
        const CUT_MS: f64 = 2.0;
        const START_MS: f64 = 5.0;
        const STEADY_MS: f64 = 5.0;
        const OPEN_MS: f64 = 0.2;
        const AFTER_MS: f64 = 5.0;
        const AT: usize = 2;
        const RATE_CM3_S: f64 = 60.0;
        const OPENED: f64 = 16.0;
        const MEAN_MS: f64 = 1.0;
        const STEADY_WITHIN: f64 = 0.05;
        const APART: f64 = 0.05;
        let ms = |p: &Pressed, t: f64| (1e-3 * t * p.rate) as usize;
        let mut p = Pressed::new(0.0, true);
        for _ in 0..ms(&p, SETTLE_MS) {
            p.step();
        }
        let n = ms(&p, CUT_MS);
        for k in 0..=n {
            p.tip(AT, if k == n { 1.0 } else { 1.0 - closing(1e3 * k as f64 / p.rate, 0.0, CUT_MS) });
            p.step();
        }
        let room = p.tube.section[p.run + AT].cut_off_cm2;
        let pressing = |p: &mut Pressed, t: f64| -> f64 {
            let within = t.min(START_MS);
            let pressed = 1e-3 * RATE_CM3_S * (HALF * (within - START_MS / PI * (PI * within / START_MS).sin()) + (t - within));
            let section = &mut p.tube.section[p.run + AT];
            section.cut_off_cm2 = room - pressed / section.length_cm;
            section.under_cm2 = section.cut_off_cm2;
            p.step()
        };
        let before = ms(&p, START_MS + STEADY_MS);
        let mean_over = ms(&p, MEAN_MS);
        let mut steady = 0.0;
        for k in 0..before {
            let t = 1e3 * k as f64 / p.rate;
            let flow = pressing(&mut p, t);
            if k >= before - mean_over {
                steady += flow / mean_over as f64;
            }
        }
        println!("the room's walls pressing {RATE_CM3_S} cm3/s: {steady:.3} cm3/s by the lips over the last {MEAN_MS} ms");
        assert!((steady / RATE_CM3_S - 1.0).abs() <= STEADY_WITHIN, "the room's walls press {RATE_CM3_S} cm3/s out and {steady} leaves by the lips");
        let mut shut = p.clone();
        let mut apart = 0.0f64;
        for k in before..before + ms(&p, OPEN_MS + AFTER_MS) {
            let t = 1e3 * k as f64 / p.rate;
            let open = MIN_AREA_CM2 * (1.0 + (OPENED - 1.0) * (1.0 - closing(t - 1e3 * before as f64 / p.rate, 0.0, OPEN_MS)));
            let wide = p.wide[AT];
            p.count(AT, open / wide);
            apart = apart.max((pressing(&mut p, t) - pressing(&mut shut, t)).abs());
        }
        println!("the passage over the tip opened to {OPENED} times the least area within {OPEN_MS} ms: the flow at the lips {:.2e} of the rate apart from the flow with it shut, at the most", apart / RATE_CM3_S);
        assert!(p.tube.section[p.run + AT].area_cm2 >= OPENED * MIN_AREA_CM2 * (1.0 - STEADY_WITHIN), "the passage over the tip stands at {} cm2", p.tube.section[p.run + AT].area_cm2);
        assert!(apart <= APART * RATE_CM3_S, "the flow at the lips went {apart} cm3/s apart as the passage over the tip opened, of {RATE_CM3_S}");
        let a = p.model.account.as_ref().unwrap().clone();
        assert!(a.worst_residual <= 1e-9 * a.peak, "the identity's worst residual a step {:.2e} of its peak", a.worst_residual / a.peak);
    }

    /**
        What a tip's room sends presses no harder than tissue (5 December 2026, apply finite force
        limits; the same plan). The lungs giving nothing, a tip rises to a closure, a contact shuts the
        passage two sections in front of it, and the room's walls press five sixths of its air into the one
        section shut in between, a quarter of its width open: more than its air can take at the tongue's strength
        (asserted: with walls of no
        limit it is pressed past it, the case one where the limit must act: measured, to 7.94e5 dPa). With the
        walls' strength no node stands past its wall's on two steps running, the walls stand off their score
        meanwhile (measured: the air at 4.83e5 dPa at the most, the walls 0.119 cm^3 off their score), every step
        is finite and in the account (`Pressed::step`), and the identity holds to rounding.

        The run's section whose tip rises, the one shut in between and the one a contact shuts in front of
        it; the share of its width the one between stands open at; the share of its room the pressing leaves. */
    /*
        -> the run after the pressing, the most its moving nodes were pressed to (dPa) and the most its walls
        stood off their score (cm^3) */
    #[test]
    fn what_a_tips_room_sends_presses_no_harder_than_tissue() {
        const SETTLE_MS: f64 = 5.0;
        const CUT_MS: f64 = 2.0;
        const PRESS_MS: f64 = 5.0;
        const HOLD_MS: f64 = 10.0;
        const AT: usize = 2;
        const BETWEEN: usize = 3;
        const FRONT: usize = 4;
        const NARROW: f64 = 0.25;
        const LEFT: f64 = 1.0 / 6.0;
        let pressed = |bounded: bool| {
            let mut p = Pressed::new(0.0, bounded);
            let ms = |p: &Pressed, t: f64| (1e-3 * t * p.rate) as usize;
            p.set(BETWEEN, NARROW);
            for _ in 0..ms(&p, SETTLE_MS) {
                p.step();
            }
            let n = ms(&p, CUT_MS);
            for k in 0..=n {
                let share = if k == n { 1.0 } else { 1.0 - closing(1e3 * k as f64 / p.rate, 0.0, CUT_MS) };
                p.tip(AT, share);
                let section = &mut p.tube.section[p.run + FRONT];
                section.area_cm2 = (p.wide[FRONT] * (1.0 - share)).max(tube::MIN_AREA_CM2);
                section.volume_cm3 = section.area_cm2 * section.length_cm;
                section.cut_off_cm2 = p.wide[FRONT] - section.area_cm2;
                p.step();
            }
            let (mut most, mut off) = (0.0f64, 0.0f64);
            for k in 0..ms(&p, PRESS_MS + HOLD_MS) {
                let share = LEFT + (1.0 - LEFT) * closing(1e3 * k as f64 / p.rate, 0.0, PRESS_MS);
                let section = &mut p.tube.section[p.run + AT];
                section.cut_off_cm2 = p.wide[AT] * share;
                section.under_cm2 = section.cut_off_cm2;
                p.step();
                let (high, low) = p.pressures();
                most = most.max(high.abs()).max(low.abs());
                off = off.max(p.model.walls_yield().0);
            }
            (p, most, off)
        };
        let strength = wall_strength("men");
        let strongest = strength.tongue_back.max(strength.tongue_front);
        let (_, free, _) = pressed(false);
        assert!(free > strongest, "with walls of no limit the room's air presses the shut mouth's to {free:.3e} dPa, the tongue's strength {strongest:.3e}: the case shows nothing");
        let (p, most, off) = pressed(true);
        println!("a room pressed into a mouth shut in front: its air pressed to {free:.3e} dPa with walls of no limit, to {most:.3e} with the tongue's strength of {strongest:.3e}; a node at {:.4} of its wall's strength on two steps running at the most; the walls off their score by {off:.3e} cm3", p.twice);
        assert!(p.twice <= 1.0 + HELD_PAST, "a node stood at {} of its wall's strength on two steps running", p.twice);
        assert!(off > 0.0, "no wall stood off its score: the limit did not act");
        let a = p.model.account.as_ref().unwrap().clone();
        assert!(a.worst_residual <= 1e-9 * a.peak, "the identity's worst residual a step {:.2e} of its peak", a.worst_residual / a.peak);
    }

    /**
        The planes' own motion displaces no air (research/VOCALWIND_DEEPER_MODELS.md, 7, *The planes move and the
        tissue stands*; 5 December 2026, adopt changes where they improve the physics).
        The breath at 8,000 dPa under an open glottis and its flow steady, three sections of the mouth lose two
        fifths of their passage within 2 ms, stand, and have it back: once by their walls' closing, and once by
        their cutting planes' own motion, the tissue standing (`Section::anew_cm2`). The walls' closing sends out
        the air they sweep: the flow at the lips leaves its steady value by more than that value (measured, 1.8
        and 2.2 times it). The planes' sweeps none: the flow leaves it by under a fiftieth (measured, 0.013
        narrowing and 0.006 widening: the passage is narrower, and its air's speed stood -- the narrowing's own
        doing, as where a contact cuts), the walls do no work, and the identity holds to rounding.

        The most the planes' motion may take the flow from its steady value by, and the least the walls' is
        to, of that value. */
    /*
        -> the flow steady before; its greatest departure from that as the passages narrow and stand, and from
        where it stood then as they widen and stand */
    #[test]
    fn the_planes_own_motion_displaces_no_air() {
        const LUNGS_DPA: f64 = 8000.0;
        const SHARE: f64 = 0.4;
        const SETTLE_MS: f64 = 60.0;
        const MOVE_MS: f64 = 2.0;
        const HOLD_MS: f64 = 8.0;
        const MOVED: std::ops::Range<usize> = 2..5;
        const PLANES_LEAVE: f64 = 0.02;
        const WALLS_LEAVE: f64 = 1.0;
        let run = |planes: bool| {
            let mut p = Pressed::new(LUNGS_DPA, true);
            let mut steady = 0.0;
            for _ in 0..(1e-3 * SETTLE_MS * p.rate) as usize {
                steady = p.step();
            }
            let began = p.model.account.as_ref().unwrap().clone();
            let n = (1e-3 * (MOVE_MS + HOLD_MS) * p.rate) as usize;
            let (mut narrowing, mut widening, mut narrowed) = (0.0f64, 0.0f64, 0.0f64);
            for back in [false, true] {
                for i in 0..n {
                    let t = 1e3 * i as f64 / p.rate;
                    let share = SHARE * if back { closing(t, 0.0, MOVE_MS) } else { 1.0 - closing(t, 0.0, MOVE_MS) };
                    for s in MOVED {
                        if planes {
                            p.count(s, 1.0 - share);
                        } else {
                            p.set(s, 1.0 - share);
                        }
                    }
                    let flow = p.step();
                    if back {
                        widening = widening.max((flow - narrowed).abs());
                    } else {
                        narrowing = narrowing.max((flow - steady).abs());
                    }
                    if !back && i == n - 1 {
                        narrowed = flow;
                    }
                }
            }
            let a = p.model.account.as_ref().unwrap().clone();
            assert!(a.worst_residual <= 1e-9 * a.peak, "planes {planes}: the identity's worst residual a step {:.2e} of its peak", a.worst_residual / a.peak);
            if planes {
                assert!((a.volumes - began.volumes).abs() <= 1e-9 * a.peak, "the walls stood, and did {:.3e} erg of work", a.volumes - began.volumes);
            } else {
                assert_eq!(a.recounted, began.recounted, "no plane moved, and air was counted again");
            }
            eprintln!("planes {planes}: the flow steady at {steady:.1} cm3/s leaves it by {narrowing:.2} narrowing and {widening:.2} widening; the walls' work {:.3e} erg, the recount's {:.3e}", a.volumes - began.volumes, a.recounted - began.recounted);
            (steady, narrowing, widening)
        };
        let (steady, narrowing, widening) = run(false);
        assert!(narrowing >= WALLS_LEAVE * steady && widening >= WALLS_LEAVE * steady, "walls that close on {SHARE} of three sections were to send out more than the steady flow, {steady}: {narrowing} and {widening} cm3/s");
        let (steady, narrowing, widening) = run(true);
        assert!(narrowing <= PLANES_LEAVE * steady && widening <= PLANES_LEAVE * steady, "planes that took {SHARE} of three sections moved the flow at the lips, {steady} cm3/s, by {narrowing} and {widening}");
    }

    /**
        Air the planes count again stands at its pressure, with its walls and its warmth (research/
        VOCALWIND_DEEPER_MODELS.md, 7, *The planes move and the tissue stands*). The run's last section shut on
        the breath at 8,000 dPa and the air behind it come to rest there, five sections behind the closure are
        taken to half as wide again, to three fifths and back to their own width, each within 2 ms and held: by
        their planes' own motion, and by their walls', beside a run in which nothing moves. With 2.4's laws for
        the ducts' losses as VocalWind takes them, and with the boundary layer's own, its thermal half on. The
        planes moving, no node's pressure behind the closure leaves the still run's by a 100,000th of the breath's
        (measured, 8 in 10 million, and 3 in a million with the thermal layer); the walls moving as far take it
        past the breath's own (measured, ten times it). What the recount gives the energy is half the pressure
        squared times the volume counted in, over rho c^2, to a thousandth (measured, within 5 in 100,000); the
        walls do no work, none leaves its score, and the identity holds to rounding. Counted otherwise it fails,
        each tried: the walls' springs carried as a wall's own surface is (`carry_wall`), the room the planes took
        from them is pressed into the air (the recount at three fifths gave 356 erg where 132 are due); the
        thermal layer's charges held as they were, the layer draws on the air it is counted wider under (the
        pressure leaves by 1.9 in 10,000).

        The widths the moved sections are taken to in turn, of their own.

        A node behind the closure: its air at this much of the breath's pressure or more, at rest.

        The most a node's pressure behind the closure may leave the still run's by, of the breath's, the planes
        moving; the least it is to, the walls moving; and how near the recount's energy is to be to half the
        pressure squared times the volume counted in, over rho c^2. */
    #[test]
    fn air_the_planes_count_again_stands_at_its_pressure() {
        const LUNGS_DPA: f64 = 8000.0;
        const SETTLE_MS: f64 = 400.0;
        const SHUT_MS: f64 = 5.0;
        const MOVE_MS: f64 = 2.0;
        const HOLD_MS: f64 = 20.0;
        const MOVED: std::ops::Range<usize> = 0..5;
        const WIDTHS: [f64; 3] = [1.5, 0.6, 1.0];
        const BEHIND: f64 = 0.9;
        const STANDS: f64 = 1e-5;
        const LEAVES: f64 = 1.0;
        const RECOUNTED: f64 = 1e-3;
        let stiffness = AMBIENT_DENSITY_CGS * SOUND_VELOCITY_CGS * SOUND_VELOCITY_CGS;
        for losses in ["", "losses=zk"] {
            let mut still = Pressed::new(LUNGS_DPA, true);
            if !losses.is_empty() {
                still.model.take_switches(&[losses.into()]);
                assert!(still.model.thermal_live());
            }
            for i in 0..(1e-3 * SETTLE_MS * still.rate) as usize {
                still.set(RUN - 1, closing(1e3 * i as f64 / still.rate, 0.0, SHUT_MS));
                still.step();
            }
            let behind: Vec<usize> = still.model.pressed.iter().copied().filter(|&n| still.model.p[n] > BEHIND * LUNGS_DPA).collect();
            assert!(behind.len() > 2 * MOVED.len(), "{} nodes behind the closure", behind.len());
            let at_rest = behind.iter().map(|&n| still.model.p[n]).sum::<f64>() / behind.len() as f64;
            let steps = (1e-3 * (MOVE_MS + HOLD_MS) * still.rate) as usize;
            let mut leaves = [0.0f64; 2];
            for (w, planes) in [true, false].into_iter().enumerate() {
                let (mut moved, mut rest) = (still.clone(), still.clone());
                let began = moved.model.account.as_ref().unwrap().clone();
                let mut from = 1.0;
                for to in WIDTHS {
                    let recounted = moved.model.account.as_ref().unwrap().recounted;
                    for i in 0..steps {
                        let open = to + (from - to) * closing(1e3 * i as f64 / moved.rate, 0.0, MOVE_MS);
                        for s in MOVED {
                            if planes {
                                moved.count(s, open);
                            } else {
                                moved.set(s, open);
                            }
                        }
                        moved.step();
                        rest.step();
                        for &n in &behind {
                            leaves[w] = leaves[w].max((moved.model.p[n] - rest.model.p[n]).abs() / LUNGS_DPA);
                        }
                    }
                    if planes {
                        let counted: f64 = MOVED.map(|s| (to - from) * moved.wide[s] * moved.tube.section[moved.run + s].length_cm).sum();
                        let (gave, due) = (moved.model.account.as_ref().unwrap().recounted - recounted, 0.5 * at_rest * at_rest * counted / stiffness);
                        eprintln!("{losses} to {to} of their width: {counted:.3} cm3 counted in at {at_rest:.1} dPa, the recount's {gave:.4e} erg where half p^2 dV / rho c^2 is {due:.4e}");
                        assert!((gave - due).abs() <= RECOUNTED * due.abs(), "{losses} to {to}: the recount gave {gave:.4e} erg, and {counted} cm3 at {at_rest} dPa hold {due:.4e}");
                    }
                    from = to;
                }
                let a = moved.model.account.as_ref().unwrap().clone();
                assert!(a.worst_residual <= 1e-9 * a.peak, "{losses} planes {planes}: the identity's worst residual a step {:.2e} of its peak", a.worst_residual / a.peak);
                if planes {
                    assert!((a.volumes - began.volumes).abs() <= 1e-9 * a.peak, "{losses}: the walls stood, and did {:.3e} erg of work", a.volumes - began.volumes);
                    assert_eq!(moved.model.walls_yield(), rest.model.walls_yield(), "{losses}: a wall left its score");
                }
            }
            eprintln!("{losses}: {} nodes behind the closure at {at_rest:.2} dPa; their pressure left the still run's by {:.3e} of the breath's as the planes moved, and by {:.3e} as the walls did", behind.len(), leaves[0], leaves[1]);
            assert!(leaves[0] <= STANDS, "{losses}: the air behind the closure left its pressure by {:.3e} of the breath's as the planes moved", leaves[0]);
            assert!(leaves[1] >= LEAVES, "{losses}: walls that moved as far were to move the air behind the closure, and moved it by {:.3e} of the breath's", leaves[1]);
        }
    }

    /**
        The lips get what the walls swept, whatever the planes did (research/VOCALWIND_DEEPER_MODELS.md, 7, *The
        planes move and the tissue stands*). The air at rest under a shut glottis, three sections of the mouth
        have their walls close on 15 percent of their passage within 2 ms: alone, with their planes taking a
        quarter of it besides, and with their planes giving as much. All the air the walls swept leaves by the
        lips, and no more or less for the planes' part, to two thousandths (measured, 2 in 10,000 over with the
        walls alone, 3 under and 7 over with the planes: the air counted in or out while the walls' closing
        presses it is so much more or less of it to leave); and the planes' part alone sends nothing out.

        How near the air sent out is to be to the air the walls swept, of it; and the most the planes alone may
        send out, of what they counted. */
    // -> the air sent out at the lips (cm^3), what the walls swept, and what the planes counted out
    #[test]
    fn the_lips_get_what_the_walls_swept_whatever_the_planes_did() {
        const MOVE_MS: f64 = 2.0;
        const REST_MS: f64 = 80.0;
        const MOVED: std::ops::Range<usize> = 2..5;
        const WALLS: f64 = 0.15;
        const PLANES: f64 = 0.25;
        const SENT: f64 = 2e-3;
        const ALONE: f64 = 1e-9;
        let run = |walls: f64, planes: f64| -> (f64, f64, f64) {
            let mut p = Pressed::new(0.0, true);
            p.model.set_glottis_sections(&[0.15, 0.15], &[0.0, 0.0]);
            let mut sent = 0.0;
            for i in 0..(1e-3 * (MOVE_MS + REST_MS) * p.rate) as usize {
                let done = 1.0 - closing(1e3 * i as f64 / p.rate, 0.0, MOVE_MS);
                for s in MOVED {
                    let wide = p.wide[s];
                    let section = &mut p.tube.section[p.run + s];
                    section.area_cm2 = wide * (1.0 - (walls + planes) * done);
                    section.volume_cm3 = section.area_cm2 * section.length_cm;
                    section.anew_cm2 = -wide * planes * done;
                }
                sent += p.step() / p.rate;
            }
            let swept = |share: f64| MOVED.map(|s| share * p.wide[s] * p.tube.section[p.run + s].length_cm).sum::<f64>();
            let a = p.model.account.as_ref().unwrap();
            assert!(a.peak == 0.0 || a.worst_residual <= 1e-9 * a.peak, "walls {walls}, planes {planes}: the identity's worst residual a step {:.2e} of its peak", a.worst_residual / a.peak);
            eprintln!("walls {walls}, planes {planes}: {sent:.6} cm3 sent out at the lips, {:.6} swept by the walls, {:.6} counted out by the planes", swept(walls), swept(planes));
            (sent, swept(walls), swept(planes))
        };
        for planes in [0.0, PLANES, -PLANES] {
            let (sent, swept, _) = run(WALLS, planes);
            assert!((sent - swept).abs() <= SENT * swept, "planes {planes}: {sent} cm3 sent out where the walls swept {swept}");
        }
        for planes in [PLANES, -PLANES] {
            let (sent, _, counted) = run(0.0, planes);
            assert!(sent.abs() <= ALONE * counted.abs(), "the planes alone, {planes}: {sent:e} cm3 sent out, of {counted} counted");
        }
    }

    /**
        The planes' own motion's arithmetic (research/VOCALWIND_DEEPER_MODELS.md, 7, *The planes move and the
        tissue stands*). Of a whole's change the planes' part falls on the air beside the passage by the share
        the walls' does (`vented_area`). A node's air is counted in on the room it grows from and out on the room
        it leaves, its pressure standing, its content a step before moved alike, and what the energy has by it
        half the pressure squared times the volume, over rho c^2; under a held wall its content stands and the
        air its wall has taken with it (`count_again`). The air beside a passage goes by its volume
        (`count_beside_again`). An element's flow stands where its passage is counted wider and its speed where
        narrower, the thermal layer's charges going by the room (`recounted_shares`). And a wall is more of the
        same wall or less: its displacement, its velocity and its spring's pressure as they were, nothing given
        to its node (`count_wall_again`; `carry_surface`, its walls' own change first). */
    /*
        (a node's air, its walls standing: counted in, counted out, and counted in to many times its room)

        (under a held wall)

        (the air beside a passage)

        (a wall: half as much again of it)

        (a surface from 4 to 6 cm2, 2 of it the planes': that alone; from 4 to 3, 1 of it the planes': its
        walls' own to 2, then the planes'; and with patches turned besides) */
    #[test]
    fn air_and_walls_are_counted_again_as_they_stood() {
        let stiffness = AMBIENT_DENSITY_CGS * SOUND_VELOCITY_CGS * SOUND_VELOCITY_CGS;
        assert_eq!(vented_area(2.0, 1.5, 0.0, 0.0, -0.25), (0.0, 0.0));
        assert_eq!(vented_area(1.0, 1.5, 1.0, 1.5, 0.0), (0.5, 0.0));
        let (walls, planes) = vented_area(1.0, 1.5, 1.0, 1.5, 0.6);
        assert!((walls - 0.2).abs() < 1e-15 && (planes - 0.3).abs() < 1e-15, "of a whole's change of 1 cm2, 0.6 the planes', half beside the passage: {walls} and {planes}");
        assert_eq!(recounted_shares(2.0, 3.0, 0.0, 0.0, 0.0), (1.0, 1.0));
        assert_eq!(recounted_shares(2.0, 3.0, 0.0, 0.0, 1.0), (2.0 / 3.0, 1.5));
        assert_eq!(recounted_shares(3.0, 2.0, 0.0, 0.0, -1.0), (1.0, 2.0 / 3.0));
        let (moving, kept) = recounted_shares(1.0, 1.5, 1.0, 1.5, 0.6);
        assert!((moving - 1.0 / 1.3).abs() < 1e-15 && (kept - 1.3).abs() < 1e-15, "{moving} and {kept}");
        for (stood, again) in [(2.0, 0.5), (2.0, -0.5), (0.25, 3.0)] {
            let (vol, held) = (stood + again, 3e-3);
            let (mut q, mut q_prev, mut hold) = (vec![0.0, held], vec![0.0, 2e-3], vec![0.0, 0.0]);
            let by = count_again(1, again, stood, vol, 0.0, &mut q, &mut q_prev, &mut hold);
            let (pressure, now) = (stiffness * held / stood, stiffness * q[1] / vol);
            assert!((now - pressure).abs() <= 1e-14 * pressure, "{again} cm3 counted into {stood}: its pressure from {pressure} to {now}");
            assert!(((q[1] - q_prev[1]) - 1e-3).abs() <= 1e-17 && hold[1] == 0.0);
            let (gave, due) = (0.5 * stiffness * by * by / again, 0.5 * pressure * pressure * again / stiffness);
            assert!((gave - due).abs() <= 1e-12 * due.abs(), "{again} cm3 counted into {stood}: {gave} erg, where it holds {due}");
        }
        let (at, stood, again) = (30_000.0, 2.0, 0.5);
        let (mut q, mut q_prev, mut hold) = (vec![0.0, 0.9], vec![0.0, 0.8], vec![0.0, 0.3]);
        let taken = |q: &[f64], hold: &[f64], vol: f64| q[1] - hold[1] - at * vol / stiffness;
        let before = taken(&q, &hold, stood);
        let by = count_again(1, again, stood, stood + again, at, &mut q, &mut q_prev, &mut hold);
        assert_eq!((q[1], q_prev[1], by), (0.9, 0.8, at * again / stiffness));
        assert!((taken(&q, &hold, stood + again) - before).abs() <= 1e-15, "a held wall's taken air from {before} to {}", taken(&q, &hold, stood + again));
        let mut cut_q = vec![0.0, 4e-3];
        assert_eq!((count_beside_again(1, 0.5, 1.0, &mut cut_q), cut_q[1]), (1.5, 6e-3));
        assert_eq!((count_beside_again(1, -1.5, 1.5, &mut cut_q), cut_q[1]), (0.0, 0.0));
        let state = || (vec![5.0, 2.0], vec![4.0, 1.0], vec![0.0, 0.0, 8.0], vec![0.0, 0.0, 3.0]);
        let (mut q, mut q_prev, mut used, pi) = state();
        count_wall_again(1.5, 0, 1, 2, &mut q, &mut q_prev, &mut used);
        assert_eq!((q[1], q_prev[1], used[2], pi[2]), (3.0, 1.5, 12.0, 3.0));
        assert_eq!((q[0], q_prev[0]), (5.0, 4.5));
        for (surface, was, turned, again) in [(6.0, 4.0, 0.0, 2.0), (3.0, 4.0, 0.0, 1.0), (2.0, 4.0, -1.0, 1.0)] {
            let (mut q, mut q_prev, mut used, mut pi) = state();
            carry_surface(surface, was, turned, again, 0, 1, 2, &mut q, &mut q_prev, &mut used, &mut pi);
            let (mut q2, mut q2_prev, mut used2, mut pi2) = state();
            let (counted, own) = (surface - turned, surface - turned - again);
            if own != was {
                carry_wall(own / was, 0, 1, 2, &mut q2, &mut q2_prev, &mut used2, &mut pi2);
            }
            count_wall_again(counted / own, 0, 1, 2, &mut q2, &mut q2_prev, &mut used2);
            if surface != counted {
                carry_share(surface / counted, 0, 1, 2, &mut q2, &mut q2_prev, &mut used2, &mut pi2);
            }
            assert_eq!((q, q_prev, used, pi), (q2, q2_prev, used2, pi2), "a surface from {was} to {surface}, {turned} turned and {again} the planes'");
        }
        let circ = 2.0 * (PI * 3.0).sqrt();
        assert_eq!(surface_again(circ, 3.0, 0.0), 0.0);
        assert!(surface_again(circ, 3.0, 1.0) > 0.0 && surface_again(circ, 3.0, -1.0) < 0.0);
        assert_eq!(surface_again(circ, 3.0, 3.0), circ);
    }

    /**
        The walls' strengths (acoustics/tract.json walls.strength): each wall's measure the mean of the studies held,
        each weighed by its people -- the tongue's front between its two studies' means, men's and women's --; women's
        no more than men's; a blended body's between them as its walls' resonance lies between theirs; 2.4's walls
        men's; tissue= reaches the model. A section's is its articulator's: the tongue's from its back measure in the
        pharynx and at the mouth's first section to its front measure at its last; the velic port's the velum's; a
        section whose walls stand, none. And a node's the least of its moving sections'. */
    /*
        (a section's: by its articulator and its place)

        (a node's: the least of its moving sections' -- where the lower lip's section meets the incisors', the lip's) */
    #[test]
    fn the_walls_strengths() {
        let kpa = crate::constants::DPA_PER_KPA;
        let (men, women) = (wall_strength("men"), wall_strength("women"));
        assert!(men.tongue_front > 47.31 * kpa && men.tongue_front < 57.5 * kpa, "men's tongue's front {} kPa", men.tongue_front / kpa);
        assert!(women.tongue_front > 41.22 * kpa && women.tongue_front < 56.5 * kpa, "women's tongue's front {} kPa", women.tongue_front / kpa);
        assert!((men.lower_lip / kpa - 33.8).abs() < 1e-9 && (women.lower_lip / kpa - 22.4).abs() < 1e-9, "the lips' one study's own");
        for (m, w) in [(men.tongue_back, women.tongue_back), (men.tongue_front, women.tongue_front), (men.lower_lip, women.lower_lip), (men.lower_incisors, women.lower_incisors), (men.other, women.other), (men.velum, women.velum)] {
            assert!(w <= m && w > 20.0 * kpa && m < 60.0 * kpa, "women's {} kPa, men's {}", w / kpa, m / kpa);
        }
        assert_eq!(wall_strength("2.4"), men);
        assert_eq!(wall_strength("rigid"), men);
        assert_eq!(wall_strength("1.14"), women);
        let between = wall_strength("1.07");
        assert!((between.lower_lip - 0.5 * (men.lower_lip + women.lower_lip)).abs() < 1e-6 * men.lower_lip);
        assert_eq!(wall_strength("0.9"), men);
        assert_eq!(wall_strength("1.3"), women);
        let (mut model, mut k) = jd2_laid("a");
        assert_eq!(model.strength, men);
        model.take_switches(&["tissue=women".into()]);
        assert_eq!(model.strength, women);
        k.articulator[tube::FIRST_PHARYNX_SECTION + 3] = tube::Articulator::Tongue;
        k.articulator[tube::FIRST_MOUTH_SECTION] = tube::Articulator::Tongue;
        k.articulator[tube::LAST_MOUTH_SECTION] = tube::Articulator::Tongue;
        k.articulator[tube::LAST_MOUTH_SECTION - 1] = tube::Articulator::LowerLip;
        k.articulator[tube::LAST_MOUTH_SECTION - 2] = tube::Articulator::LowerIncisors;
        k.articulator[tube::FIRST_PHARYNX_SECTION] = tube::Articulator::Other;
        assert_eq!(model.section_press(&k, tube::FIRST_PHARYNX_SECTION + 3), Some(women.tongue_back));
        assert_eq!(model.section_press(&k, tube::FIRST_MOUTH_SECTION), Some(women.tongue_back));
        assert!((model.section_press(&k, tube::LAST_MOUTH_SECTION).unwrap() / women.tongue_front - 1.0).abs() < 1e-12);
        assert_eq!(model.section_press(&k, tube::LAST_MOUTH_SECTION - 1), Some(women.lower_lip));
        assert_eq!(model.section_press(&k, tube::LAST_MOUTH_SECTION - 2), Some(women.lower_incisors));
        assert_eq!(model.section_press(&k, tube::FIRST_PHARYNX_SECTION), Some(women.other));
        assert_eq!(model.section_press(&k, tube::FIRST_NOSE_SECTION + tube::VELIC_PORT_SECTIONS - 1), Some(women.velum));
        for still in [tube::FIRST_TRACHEA_SECTION, tube::FIRST_NOSE_SECTION + tube::VELIC_PORT_SECTIONS, tube::FIRST_FOSSA_SECTION, tube::FIRST_SINUS_SECTION] {
            assert_eq!(model.section_press(&k, still), None, "section {still}'s walls stand");
        }
        model.lay_tract(&k);
        let between = model.elements[model.last_element[tube::LAST_MOUTH_SECTION - 2]].nodes[2];
        assert_eq!(model.press[between], women.lower_lip.min(women.lower_incisors));
        assert!(model.pressed.iter().all(|&n| model.press[n].is_finite() && model.press[n] > 0.0));
        assert!(!model.pressed.contains(&LUNGS) && !model.pressed.contains(&model.radiating[0].1), "the lungs' node and the lips' end are no wall's");
    }
}
