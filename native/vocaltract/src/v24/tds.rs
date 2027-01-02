/*
    VocalTractLab 2.4's tube in the time domain (TdsModel.cpp of 5 December 2025), as tds.rs is 2.3's: each section a
    lumped element -- its air's inertance and compliance; its losses by 2.4's law, a resistance per unit length from a DC
    and an AC term of its area (the larger), the sinuses' by Poiseuille's raised fifteenfold; its soft walls from their
    mass, damping and stiffness per unit area of its surface; the pressure recovered past a widening (a fifth at the
    glottis, half elsewhere); noise sources at the glottis, the velic port, up to two tongue constrictions and the lips;
    the radiation at the mouth and nostrils, and the walls' own flow, radiated from the skin -- discretized implicitly
    (theta 0.5) and solved each sample for its branch currents by a Cholesky factorization in an envelope. Where 2.4
    changed nothing of 2.3's, its code is 2.3's port's. Every expression in the C++'s order; its constriction log, never
    heard, and a filter object built per noise source per sample, are not made (its coefficients are computed, again
    only when its cutoff changes). */
use super::constants::*;
use super::solve::{Dd, EnvelopeCholesky, System, TreeCholesky};
use super::tube::{self, Articulator, Tube, NUM_SECTIONS};
use crate::iir::{second_order_lowpass, IirFilter};
use crate::chance::Chance;
use crate::rng::{Mt19937, NormalDistribution};
use super::jet::{self, Blown, Hiss, HissLaw, Jet, JetLaw};
use musebots_registry::{
    arithmetic::{HALF, PAIR},
    transducer::{Drive, Port},
    units::{CM_PER_M, DPA_PER_KPA, PA_PER_KPA},
};

mod feedback;

pub(super) const DPA_PER_PA: f64 = DPA_PER_KPA / PA_PER_KPA;
pub(super) const CM3_PER_M3: f64 = CM_PER_M * CM_PER_M * CM_PER_M;

// (2.4's noise sources and its own constants, acoustics/tract.json "noise" and "tds".)
include!(concat!(env!("OUT_DIR"), "/tract-v24-tds.rs"));

pub const NUM_BRANCH_CURRENTS: usize = NUM_SECTIONS + 4;
/**
    The flows a model of another kind gives this one's noise a step (`take_flows`): its branch currents, then each
    section's flow out through its exit face, which a jet's speed is (src/v24/passive.rs `current`). */
pub const TAKEN_FLOWS: usize = NUM_BRANCH_CURRENTS + NUM_SECTIONS;
const MAX_ENVELOPE_COLUMNS: usize = 66;
const MAX_ENVELOPE_ROWS: usize = 10;
const MAX_CONSTRICTIONS: usize = 8;
mod noise;
use noise::{jet_level, noise_sample, NoiseSource, PerRate};
pub const THETA1: f64 = 1.0 - THETA;
/**
    2.4's glottal noise: its gain (a factor of 1 on its 0.2e-6), its cutoff (Hz), and every source's rise (s).
    The lips' dipole's place among the noise sources (after every section's two). */
const LIPS_SOURCE: usize = 2 * NUM_SECTIONS;

/// A section's dipole's place among the noise sources: each section's two in turn, its monopole's, then its dipole's.
const fn dipole_source(section: usize) -> usize {
    2 * section + 1
}
const N: usize = NUM_BRANCH_CURRENTS;

/// How the radiated sound is filtered (the synthesizer's; the model only says which).
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Radiation {
    Simple,
    PistonSphere,
    HeadTorso,
}

/**
    `soft_contacts`: Movements slowed near a closure (setTube's filtering).

    `radiation_from_skin`: The walls' flow radiated from the skin.

    `bound_noise_velocity`: The speed a constriction's noise is figured from held under sound's, where 2.4 takes its smoothed flow over its
    area as they are: a glottis closing within a few steps under a strong flow pairs the flow of before with the area
    of after -- speeds a hundred times sound's, noise as their cube, and the tract run away to NaN
    (docs/VOCAL_TRACT.md, "Found in reading"). The noise's law is a subsonic jet's; no jet of 2.4's examples comes
    near it, and they are its own sample for sample with it. On by default (12 November 2026, enable this
    correction by default); off, 2.4 as it is, as its parity checks run it.

    `hisses`: The mouth's and the nose's jets' noise by their own law (src/v24/jet.rs HissLaw), none, 2.4's rule: a jet strikes the
    teeth with its whole noise from a distance of its own diameter on, nearer by the share it is of it, and past them or far
    from them the walls, whether it is a fricative's or a closure's let go -- 2.4 has the second a duller source of its own,
    told by the tongue tip's sides, where what is heard of a [t] as it opens is an [s]'s jet through a passage that widens.
    The passive core's.

    `jet_sources`: A constriction's noise its jet's own: one source a jet, the same through the steps wherever its constriction
    lies, put into the sections' sources where the jet strikes -- 2.4's obstacle, were the constriction's ends
    where its area crosses 2.4's bound (`constrictions`), so that it moves with the tube -- as the passive core
    takes its noise (`noise_as_jets`). 2.4 gives each section a source of its own, level and filter, and stops
    one at once when its constriction's obstacle passes to the next section: a step in a pressure source in the
    middle of its noise, a click each section the tongue's tip passes (docs/VOCAL_TRACT.md, "Found in reading").
    Off, 2.4 as it is, as its parity checks run it; on wherever VocalTractLab's bugs are mended
    (`Synthesizer::new`).

    `noise_seed`: Whose noise its jets by their own laws draw (src/chance.rs; passive.rs `chance=`): two voices side by side are each
    given their own.

    `shapes_every`: One of its frames in so many has its shape laid, those between lie between them (live.rs GeometryPool::every;
    passive.rs `shapes=`): none said, as many as its step asks (synth.rs Synthesizer::set_oversampling).

    `laid_most`: The most samples a tube stands for, where a step is one (v24::synth::Stepper `most`; none: LAID_MOST's).

    `flesh_per_s`: How fast what its frames ask of its walls is come to, by the walls' own weight (1/s; v24::flesh,
    `tissue::muscled_per_s`): 0, laid where it is asked (passive.rs `flesh=laid`). VocalFork's; 2.4's own network lays it.

    `aspiration_gain`: The glottis's breath noise asked otherwise than 2.4 makes it, a trial's (passive.rs `aspiration=`): its
    constriction's noise gain a factor on 2.4's 0.2e-6, its second-order low-pass's cutoff (Hz; 2.4's 1 kHz), and
    the rise every noise source takes toward its target (s; 2.4's 3 ms, a period of a man's voice). 2.4's by
    default, to the sample: set apart only to find what makes a held voice's top cleaner than a singer's
    (research/RESEARCH_BACKLOG.md, Voice, "Held notes sung together sound as if aliased").

    `breath`: The glottis's breath noise by its jet's own laws (src/v24/jet.rs; passive.rs `breath=jet`) in the rule's place:
    none, 2.4's rule, to the sample.

    `recover_at_branches`: The pressure recovered past a sudden widening at a junction with a side branch taken as Borda and Carnot's law has
    it -- 2r / (1 + r) of the Bernoulli pressure, r the narrower area over the wider: the whole where they meet, less
    the sharper the widening -- where 2.4 recovers the whole of it there whatever the flow does
    (TdsModel::prepareTimeStep: its widening's test, and its half, only where there is no branch). At the epilarynx's top,
    where the piriform fossa leaves it and it opens into the pharynx, the whole is a negative resistance growing with
    the flow, which under a strong one -- a glottis held wide open, 545 cm3/s through its 0.32 cm2 into the pharynx's
    2.8 -- with that short section's mass and compliance grows a mode near 24 kHz to NaN at 96 kHz and above (48 kHz,
    2.4's rate, bends it to about 15 kHz and damps it): examples/v24_open_glottis.rs; docs/VOCAL_TRACT.md, "Found in
    reading". There the law recovers about a fifth (r = 0.12): the mode is damped. Smooth in the areas, so that a
    widening turning into a narrowing steps nothing (2.4's half instead stepped the side branch's equation, where the
    upstream half's term also is: a click, prepare_time_step). Off by default: passive_bernoulli mends the mode
    it was made for, and every other the sweep found; with a smoothed recovery tried before it, it stepped the
    reading's "sehr" again (render audit).

    `passive_bernoulli`: Bernoulli's terms passive at the frequencies the tube's sections have their own modes. Each junction's pair, k (q_t -
    q_i) of the dynamic pressures q = rho u^2 / 2 a^2 of the section the flow enters and of the one it leaves, taken
    as its two parts: the lossless exchange, q_t - q_i, from each section's own q (its mean flow and its area
    together) low-passed at `bernoulli_cutoff_hz`, a source in each branch the junction feeds; and the jet's loss past
    a widening, (1 - k)(q_i - q_t), a resistance on the flow as it is, as 2.4 has it, its incremental resistance
    positive wherever it acts. Steady or slow, 2.4's pressures to the unit; above the cutoff only the loss acts at
    once, and it only takes energy. 2.4's pair, a negative resistance on the flow as it is wherever the flow widens,
    under a strong flow -- 16,000 dPa through a glottis held open or a fricative's narrowing -- drove the short
    sections' modes near 18-24 kHz to NaN at 144 and 192 kHz (68 of 16,272 cases; examples/v24_stability_sweep.rs;
    v24_open_glottis.rs: each from one junction's terms). A jet regains its pressure as it slows and mixes downstream,
    over several of its widths, which a 20 kHz swing does not give it time for; and the lumped tube models its band to
    about 10 kHz (its sections' error 40 cents at 10-11 kHz). Taken only faster than 48 kHz (`passive_bernoulli()`).
    On by default (13 November 2026, implement A first for a general solution to
    instabilities); off, 2.4 as it is, as its parity checks run
    it. docs/VOCALTRACTLAB_FIXES.md, 8.

    `bernoulli_cutoff_hz`: The cutoff (Hz) of the first-order low-pass each section's dynamic pressure is taken through for
    passive_bernoulli's exchange.

    `solver`: How each step's system is solved: 2.4's order (the default, its parity checks), the tube's own, or the reference
    in double-double for measurement (src/v24/solve.rs).

    `fork_trachea`: How finely VocalFork lays the trachea out (v24::passive::Trachea: one element to each of its sections, the
    default, or finer), read as its network is laid (`trachea=`: PassiveModel::layout_switches). 2.4's own network
    takes no notice of it.

    `still_sections`: Between two frames, each of a section's measures equal in both taken as it is (`Tube::interpolate`), where 2.4
    weighs the two -- (1 - r) x + r x, a unit in the last place off x at some ratios r, the section moved and its
    elements laid again though it is still. Off, 2.4's to the bit; on, a design for the owner (passive.rs `still=`;
    research/VOCAL_TRACT_REALTIME_PLAN.md, 7, "For the owner"), not anyone's default until they have seen it
    measured.

    `hold_glottis_momentum`: The glottis's air held as one body as its two sections are laid anew -- its momentum held, the flows of its
    three branches (`GLOTTIS_BRANCHES`) scaled alike by its sections' inertance, before over now -- as VocalFork's
    glottis, one edge, holds its momentum and with it the air's velocity (research/VOCAL_TRACT_PASSIVE_CORE.md, "One
    mechanism"), where 2.4 holds the flow, making speed and energy as an area closes. Off, 2.4 as it is, as its
    parity checks run it; on, 2.4's network, its glottis's sections nodes of their own, the reference VocalFork's
    pressures at the folds are checked against on like physics (examples/v24_glottis_pressures.rs). This network
    is 2.4's reference, not the voice's engine: the physics is VocalFork's, which counts the air the walls displace
    beside the hold. */
#[derive(Clone, Copy, Debug)]
pub struct Options {
    pub soft_walls: bool,
    pub soft_contacts: bool,
    pub generate_noise_sources: bool,
    pub radiation_from_skin: bool,
    pub piriform_fossa: bool,
    pub inner_length_corrections: bool,
    pub bound_noise_velocity: bool,
    pub jet_sources: bool,
    pub hisses: Option<HissLaw>,
    pub noise_seed: u64,
    pub flesh_per_s: f64,
    pub shapes_every: Option<u64>,
    pub laid_most: Option<usize>,
    pub aspiration_gain: f64,
    pub aspiration_cutoff_hz: f64,
    pub noise_rise_s: f64,
    pub breath: Option<JetLaw>,
    pub recover_at_branches: bool,
    pub passive_bernoulli: bool,
    pub bernoulli_cutoff_hz: f64,
    pub radiation: Radiation,
    pub solver: Solver,
    pub fork_trachea: crate::v24::passive::Trachea,
    pub still_sections: bool,
    pub hold_glottis_momentum: bool,
}

/// What the C++ seeds its noise's generator with; and, where none is asked, what a jet's own noise is drawn by.
const NOISE_SEED: u32 = 10;

/**
    The glottis's three branches, by the section each flows into (branch i flows into section i: `init_model`): the
    trachea's last section into the lower, the lower into the upper, the upper into the pharynx's first. */
const GLOTTIS_BRANCHES: [usize; 3] = [tube::LOWER_GLOTTIS_SECTION, tube::UPPER_GLOTTIS_SECTION, tube::FIRST_PHARYNX_SECTION];

/**
    The order a step's system is factorized in (research/VOCAL_TRACT_REALTIME_PLAN.md, 1).

    `Envelope`: 2.4's, every operation as it makes them.

    `Tree`: The tube's own, from the branches' ends inward: the same equations, rounded otherwise; not anyone's default until
    the owner has seen it measured.

    `Reference`: In double-double, refined: the truth the two are measured against. Some twenty times slower. */
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Solver {
    Envelope,
    Tree,
    Reference,
}

impl Default for Options {
    fn default() -> Self {
        Options { soft_walls: true, soft_contacts: true, generate_noise_sources: true, radiation_from_skin: true, piriform_fossa: true, inner_length_corrections: false, bound_noise_velocity: true, breath: None, aspiration_gain: ASPIRATION_GAIN_FACTOR, aspiration_cutoff_hz: ASPIRATION_CUTOFF_HZ, noise_rise_s: NOISE_RISE_S, recover_at_branches: false, passive_bernoulli: true, bernoulli_cutoff_hz: BERNOULLI_CUTOFF_HZ, radiation: Radiation::HeadTorso, solver: Solver::Envelope, fork_trachea: crate::v24::passive::Trachea::Sections, still_sections: false, hold_glottis_momentum: false, jet_sources: false, hisses: None, noise_seed: NOISE_SEED as u64, flesh_per_s: super::tissue::muscled_per_s(), shapes_every: None, laid_most: None }
    }
}


/**
    The jets whose noise a tube's constrictions make (`JetNoise::kind`): the glottis's, the velic port's, the
    tongue's narrowest place's and a second's, the lips'; what each of the mouth's three draws in, by as many after it
    (`drawn_in`); and the glottis's jet's walls' noise, where its breath is by its jet's own laws. */
pub const JET_KINDS: usize = 9;
pub const GLOTTIS_JET: usize = 0;
pub(crate) const VELIC_JET: usize = 1;
const TONGUE_JET: usize = 2;
const SECOND_TONGUE_JET: usize = 3;
pub(crate) const TONGUE_JETS: [usize; PAIR] = [TONGUE_JET, SECOND_TONGUE_JET];
pub const LIPS_JET: usize = 4;
const DRAWN_IN: usize = LIPS_JET + 1 - TONGUE_JET;
pub const GLOTTIS_WALL_JET: usize = LIPS_JET + DRAWN_IN + 1;

/// The jet of what is drawn in through the passage that lets this one out: the mouth's have one.
pub(crate) fn drawn_in(kind: usize) -> Option<usize> {
    (TONGUE_JET..=LIPS_JET).contains(&kind).then_some(kind + DRAWN_IN)
}

/// Whether a jet is one drawn in.
pub fn draws_in(kind: usize) -> bool {
    kind.checked_sub(DRAWN_IN).and_then(drawn_in) == Some(kind)
}

/**
    A jet's noise a step, for a model that keeps the energy a jet loses as its turbulence and lets that push on the
    air where it strikes (`TdsModel::noise_as_jets`, PassiveModel's `jets`): which jet; its constriction's
    narrowest section, whence it issues; the sections it strikes in, each with its share (2.4's obstacle -- the
    teeth, the wall past the constriction, the first of the nose past the velic port -- shared between the section
    it lies in and the next by where in the first it lies, the share past the mouth's last section that section's
    own: `ConstrictionGeometry::strikes`), `strike_count` of them; its pressure sample there by its level law (dPa);
    and the jet's speed as the law took it (cm/s, smoothed; its sign the flow's) with its section's area (cm^2). */
#[derive(Clone, Copy, Debug)]
pub struct JetNoise {
    pub kind: usize,
    pub narrowest: usize,
    pub strikes: [(usize, f64); 2],
    pub strike_count: usize,
    pub sample: f64,
    pub speed: f64,
    pub area: f64,
}

/// `strike_pos`: Where its jet strikes, where that is not 2.4's obstacle (`crossing`): a jet's, never 2.4's sources'. `ends`: Where a passage of the tongue's ends, and its jet issues (`crossing`). `begins`: Where what is drawn in through it issues, behind it.
#[derive(Clone, Copy, Debug)]
struct Constriction {
    first_section: i32,
    last_section: i32,
    narrowest_section: i32,
    obstacle_pos: f64,
    obstacle_section: i32,
    strike_pos: Option<f64>,
    begins: Option<(f64, f64)>,
    ends: f64,
    cutoff_freq: f64,
    gain: f64,
    articulator: Articulator,
}

impl Default for Constriction {
    fn default() -> Self {
        Constriction { first_section: -1, last_section: -1, narrowest_section: -1, obstacle_pos: 0.0, obstacle_section: -1, strike_pos: None, begins: None, ends: 0.0, cutoff_freq: 0.0, gain: 0.0, articulator: Articulator::Other }
    }
}

#[derive(Clone, Copy, Debug, Default)]
struct BranchCurrent {
    source_section: i32,
    target_section: i32,
    magnitude: f64,
    magnitude_rate: f64,
    noise_magnitude: f64,
}

/**
    `shape`: (its wall against its equal-area circle's, and a measured airway's wall's thickness and cartilage: carried for
    the passive core, no part of this model's coefficients)

    `cut_off`: (the air beside a contact, v24::tube::Section::cut_off_cm2: carried for the passive core as its shape is)

    `anew`: (its planes' own motion's sum, v24::tube::Section::anew_cm2: carried likewise)

    `under`: (of the air beside its passage, the air under the tongue's own top, v24::tube::Section::under_cm2: carried
    for what its walls displace, `TubeCoefficients::sent`) */
#[derive(Clone, Copy, Debug, Default)]
struct TubeSection {
    pos: f64,
    area: f64,
    length: f64,
    volume: f64,
    shape: f64,
    airway_wall: f64,
    airway_cartilage: f64,
    cut_off: f64,
    anew: f64,
    under: f64,
    gives_more: f64,
    pressed_in: f64,
    articulator: Articulator,
    pressure: f64,
    pressure_rate: f64,
    current_in: i32,
    current_out: [i32; 2],
    wall_current: f64,
    wall_current_rate: f64,
    wall_current_rate2: f64,
    l: f64,
    c: f64,
    r: [f64; 2],
    s: f64,
    alpha: f64,
    beta: f64,
    d: f64,
    e: f64,
}

/// Where a constriction's noise is put: a section's dipole source, or the one past the lips.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum NoiseTarget {
    Dipole(usize),
    Lips,
}

/**
    A constriction as the tube alone places it (TdsModel::constrictions): its narrowest section, its noise's gain before
    the taper by its area and its cutoff, and the sources it is put into with their shares (None: the whole of it).
    And as a jet (`JetNoise`): which it is, and the sections its turbulence strikes in with their shares -- its
    sources' own, the one past the lips the mouth's last section, taken with it where that is the other
    (`strike_count` of them); its passage's hydraulic diameter (cm), the tube's area where it strikes (cm^2), how much
    of it strikes the teeth there and how wide it has grown by then, as its own law takes them (jet::Blown); how far it stands
    from the teeth's edge (`apart_cm`: from its end, where it is behind them; less than nothing from where it begins, in front of
    them; nothing where it reaches them); and where what is drawn in through it strikes (`behind`). */
#[derive(Clone, Copy, Debug)]
pub struct ConstrictionGeometry {
    pub narrowest: usize,
    pub gain: f64,
    pub cutoff: f64,
    pub targets: [(NoiseTarget, Option<f64>); 2],
    pub num_targets: usize,
    pub kind: usize,
    pub strikes: [(usize, f64); 2],
    pub strike_count: usize,
    pub diameter: f64,
    pub struck: f64,
    pub on_teeth: f64,
    pub grown: f64,
    pub apart_cm: f64,
    pub behind: Behind,
}

/**
    Where what is drawn in through a passage strikes, on what stands across its way behind it (TdsModel::behind): in which
    sections, each with its share, the farther last (`strike_count` of them); the tube's area there (cm^2), how much of it
    that stops, and how wide it has grown by then. */
#[derive(Clone, Copy, Debug, Default)]
pub struct Behind {
    pub strikes: [(usize, f64); 2],
    pub strike_count: usize,
    pub struck: f64,
    pub stopped: f64,
    pub grown: f64,
}

impl Default for ConstrictionGeometry {
    fn default() -> Self {
        ConstrictionGeometry { narrowest: 0, gain: 0.0, cutoff: 0.0, targets: [(NoiseTarget::Lips, None); 2], num_targets: 0, kind: 0, strikes: [(0, 0.0); 2], strike_count: 0, diameter: 0.0, struck: 0.0, on_teeth: 0.0, grown: 1.0, apart_cm: 0.0, behind: Behind::default() }
    }
}

impl ConstrictionGeometry {
    /// Whether it is the tongue's or the lips' own, not the glottis's nor the nose's.
    pub fn in_mouth(&self) -> bool {
        matches!(self.kind, TONGUE_JET | SECOND_TONGUE_JET | LIPS_JET)
    }
}

/**
    What a step takes from its tube alone (TdsModel::tube_coefficients), made where the tube is interpolated -- on the
    acoustics' thread, or ahead on another (src/v24/pipeline.rs): every section's but the glottis's two.

    `length`: Each section's length and volume as the step takes them (the passive core's, src/v24/passive.rs; this model's own
    coefficients are made from them).

    `shape`: Each section's wall against its equal-area circle's (the passive core's boundary layer's, where it is asked
    to take it: PassiveModel::own_circumference); 1 where the tube has no shape for it.

    `airway_wall`: Where a section is a generation of the airways as measured, its wall's thickness (cm) and cartilage's share
    (the passive core's: v24::tube::airway_tree); 0 elsewhere.

    `sent`: What each passage of the tongue's tube has been sent of the air the walls of the room under the tongue's
    tip displace, summed since the tube was first read (cm^3; research/VOCALWIND_DEEPER_MODELS.md, 7, *What the
    tongue's tip displaces goes in front of it*). The passive core's: between two of its steps a passage's air
    is displaced by so much more as this has changed by (`PassiveModel::laid_s`). Of a section's walls' motion
    the core has a share fall on the air beside its passage, which leaves its account at rest
    (`passive::vented_area`). Of that, what falls on the air under the tongue's own top -- the room under a tip
    that overhangs, shut behind by the wall under the tip and open toward the lips at the foot of the tip's
    face -- is carried toward the lips and sent into the passages it comes to: each takes of what comes by how
    far it is open (`shut_share`'s rest) and by how little of its own whole lies under the tongue (the cubic
    step's rest) -- nothing where it is shut, so that nothing is pressed into a closure, next to nothing over
    the room itself, all at the first open passage in front of the tip. What passes the mouth's last section
    leaves the account as before. No area is touched, and a tip that only rises or falls, its passage's loss
    its room's gain, displaces nothing, as before. 2.4's own network reads none of it.

    `cut_off`: The air beside a contact in each section (cm^2; v24::tube::Section::cut_off_cm2): what lies between its walls
    beyond its open passage, `area`. The passive core's: its walls displace air by the two together, and what
    passes from one to the other is no wall's motion (PassiveModel::cut_q).

    `anew`: Of each section's whole between its walls -- `area` and `cut_off` together -- what its cutting planes' own
    motion has made of it, summed along the frames (cm^2; v24::tube::Section::anew_cm2). The passive core's:
    between two steps its change is no wall's motion, and the air in it is counted again where it lies
    (PassiveModel::again).

    `gives_more`: How much more each section's wall gives than 2.4's (v24::tube::Section::gives_more): the passive core's.

    `pressed_in`: How hard each section's muscles press its wall in (dPa; v24::tube::Section::pressed_in_dpa): the passive core's.

    `articulator`: The articulator bounding each section, as the tract's geometry names it (the passive core's: the strength its
    wall presses on the air with, PassiveModel::hold_wall).

    `radiation`: The radiation's resistance and inductance at the mouth and at the nostrils.

    `room`: Of the pressure a jet issuing from each section toward the lips would give back, what it has given by the time it
    meets the teeth, or past them the open air (`TdsModel::room`; the passive core's).

    `stands`: The steps this tube stands for, from the one it is given at: one, but where a step is a sample long, whose tube is
    laid every few (`Stepper::every`); none at a step it stood at already. */
#[derive(Clone, Debug)]
pub struct TubeCoefficients {
    pub area: [f64; NUM_SECTIONS],
    pub length: [f64; NUM_SECTIONS],
    pub volume: [f64; NUM_SECTIONS],
    pub shape: [f64; NUM_SECTIONS],
    pub airway_wall: [f64; NUM_SECTIONS],
    pub airway_cartilage: [f64; NUM_SECTIONS],
    pub sent: [f64; NUM_SECTIONS],
    pub cut_off: [f64; NUM_SECTIONS],
    pub anew: [f64; NUM_SECTIONS],
    pub gives_more: [f64; NUM_SECTIONS],
    pub pressed_in: [f64; NUM_SECTIONS],
    pub articulator: [Articulator; NUM_SECTIONS],
    pub l: [f64; NUM_SECTIONS],
    pub r: [f64; NUM_SECTIONS],
    pub alpha: [f64; NUM_SECTIONS],
    pub e: [f64; NUM_SECTIONS],
    pub wall: [[f64; 3]; NUM_SECTIONS],
    pub fossa_length: f64,
    pub incisor_pos_cm: f64,
    pub radiation: [(f64, f64); 2],
    pub room: [f64; NUM_SECTIONS],
    pub constriction: [ConstrictionGeometry; MAX_CONSTRICTIONS],
    pub num_constrictions: usize,
    pub stands: usize,
}

/**
    How shut a passage of `area` cm^2 stands (never under the tube's least): the cubic step of the least area over
    it -- 1 at the least area, a half at twice it, next to nothing where a flow passes (0.03 at ten times it). */
#[inline]
pub fn shut_share(area: f64) -> f64 {
    super::passive::cubic_step(MIN_AREA_CM2 / area)
}

/**
    A section of the tongue's tube as it was last read (`TdsModel::tube_coefficients`): its passage, the air beside
    it, of that the air under the tongue's own top, and its planes' own motion's sum (cm^2 each). */
#[derive(Clone, Copy, Debug, Default)]
struct Seen {
    area: f64,
    cut_off: f64,
    under: f64,
    anew: f64,
}

impl TubeCoefficients {
    /// The jets out of the mouth's narrow passages, the narrowest's first.
    pub fn jets_in_mouth(&self) -> Vec<ConstrictionGeometry> {
        let mut jets: Vec<ConstrictionGeometry> = self.constriction[..self.num_constrictions].iter().filter(|c| c.in_mouth()).copied().collect();
        jets.sort_by(|a, b| self.area[a.narrowest].total_cmp(&self.area[b.narrowest]));
        jets
    }

    /// One of them as a hiss's law takes it, at so fast a flow (cm3/s).
    pub fn blown(&self, jet: &ConstrictionGeometry, flow: f64) -> Blown {
        let area = self.area[jet.narrowest];
        Blown { speed: flow / area, area, diameter: jet.diameter, struck: jet.struck, on_teeth: jet.on_teeth, grown: jet.grown }
    }
}

impl Default for TubeCoefficients {
    fn default() -> Self {
        TubeCoefficients {
            area: [0.0; NUM_SECTIONS],
            length: [0.0; NUM_SECTIONS],
            volume: [0.0; NUM_SECTIONS],
            shape: [1.0; NUM_SECTIONS],
            airway_wall: [0.0; NUM_SECTIONS],
            airway_cartilage: [0.0; NUM_SECTIONS],
            sent: [0.0; NUM_SECTIONS],
            cut_off: [0.0; NUM_SECTIONS],
            anew: [0.0; NUM_SECTIONS],
            gives_more: [0.0; NUM_SECTIONS],
            pressed_in: [0.0; NUM_SECTIONS],
            articulator: [Articulator::Other; NUM_SECTIONS],
            l: [0.0; NUM_SECTIONS],
            r: [0.0; NUM_SECTIONS],
            alpha: [0.0; NUM_SECTIONS],
            e: [0.0; NUM_SECTIONS],
            wall: [[0.0; 3]; NUM_SECTIONS],
            fossa_length: 0.0,
            incisor_pos_cm: 0.0,
            radiation: [(0.0, 0.0); 2],
            room: [1.0; NUM_SECTIONS],
            constriction: [ConstrictionGeometry::default(); MAX_CONSTRICTIONS],
            num_constrictions: 0,
            stands: 1,
        }
    }
}

/**
    The acoustics' power balance above a cutoff, taken each step while it is asked (`TdsModel::monitor_power`): every
    section's pressure and flows, and the drops Bernoulli's terms make on them, measured about their own low-pass at the
    cutoff -- the fluctuations, whose energy a runaway is. The energy they store (each section's compliance's and
    inertances'), and the work done on them (erg) since it began, by Bernoulli's terms at each section and by the tube's
    viscous losses, positive where taken from them, negative where given to them: a term that gives, step on step, while
    the stored energy grows, is the one feeding it. Measurement only: what the model computes is untouched. (The walls,
    the radiation and the noise sources are not yet in it, nor the energy a moving tube's changing compliance and inertance
    carry: the balance is not closed, docs/VOCALTRACTLAB_FIXES.md.)

    `mean`: Each section's pressure, flow in and flow out, and Bernoulli's drops on its flows in and out, low-passed.

    `bernoulli`: This step's Bernoulli resistance on each section's outflow, on its inflow, and its inflow's source, as
    prepare_time_step lays them; its resistances before them.

    `stored`: The fluctuations' stored energy (erg) as of the last step.

    `bernoulli_absorbed`: Work (erg) done on them since the monitor began: by Bernoulli's terms at each section, and by the viscous losses. */
#[derive(Clone, Debug)]
pub struct PowerMonitor {
    pub cutoff_hz: f64,
    mean: Vec<[f64; 5]>,
    bernoulli: Vec<[f64; 3]>,
    before: Vec<[f64; 3]>,
    pub stored: f64,
    pub bernoulli_absorbed: Vec<f64>,
    pub viscous_absorbed: f64,
}

/// One sample's radiated flows (cm^3/s): at the mouth, at the nostrils, from the skin, and their sum.
#[derive(Clone, Copy, Debug, Default)]
pub struct Radiated {
    pub mouth: f64,
    pub nostrils: f64,
    pub skin: f64,
    pub total: f64,
}

/**
    `monopole`: Each section's noise sources (TubeSection's monopole and dipole in the C++), apart from the sections, which every
    step walks through.

    `awake`: The sources sounding after the last step, and those given a target this step, each by its place in the order
    2.4 takes them (a section's monopole 2i, its dipole 2i + 1, the lips' last): only these are taken each step, in
    that order -- a source silent and given no target is left as it is, as taking it would leave it.

    `system`: The system each step's currents are solved from, and its factorization (src/v24/solve.rs).

    `record_every`: Every `record_every` steps (0: never), the step's system kept in `recorded`, for measurement (examples/
    v24_solve_accuracy.rs): taken by whoever reads it.

    `rate_hz`: The rate it is stepped at (Hz): 2.4's 48 kHz, or a multiple of it (set_rate); every constant 2.4 ties to its
    48 kHz -- the transglottal pressure's filter, the areas' change limit, the noise's rise and level -- follows it.

    `dynamic`: Each section's dynamic pressure, rho u^2 / 2 a^2 of its mean flow and its area as last stepped, low-passed at
    `Options::bernoulli_cutoff_hz` (passive_bernoulli's exchange).

    `monitor`: The power balance, while it is asked for (monitor_power).

    `own`: The coefficients made here when the tube is set here (`proceed_time_step`); each section's last, kept with the
    bits of its area, length and volume and remade only when one changes; how often each.

    `seen`: The tongue's tube as it was last read (`tube_coefficients`); what each of its passages has been sent since
    the first reading of the air its tip's room's walls displace (cm^3, `TubeCoefficients::sent`); and whether
    there has been a first.

    `jet`: The glottis's jet's noise, where `Options::breath` asks it (made again at each reset); what it puts into each
    section's dipole this step, and the sections it put any into; the folds' length (cm; 0: not known), for the
    glottis's hydraulic diameter; and the glottis's least opening where it is not the lesser of its two sections'
    areas (cm^2: the folds' plate's narrowest height, `set_glottis_least`), until its sections are laid again.

    `jets`: The noise given as jets' (`noise_as_jets`, `jets_now`), as the passive core takes it; off, 2.4's sources.
    With it each section's speed out is kept, smoothed as 2.4 smooths its flows (cm/s); each jet has its own
    source, whichever section its constriction's narrowest is; and this step's jets are listed.

    `tongue_places`: The narrowest sections of the tongue's two jets as the tube was last laid (TONGUE_JET's, SECOND_TONGUE_JET's;
    None, that jet absent), so that each keeps its place as the two change rank (`constrictions`). */
#[derive(Clone)]
pub struct TdsModel {
    implant: Option<(usize, Drive)>,
    feedback: Option<feedback::Feedback>,
    pub options: Options,
    flow_source_amp: f64,
    flow_source_section: i32,
    pressure_source_amp: f64,
    pressure_source_section: i32,
    lips_dipole: NoiseSource,
    ts: Vec<TubeSection>,
    monopole: Vec<NoiseSource>,
    dipole: Vec<NoiseSource>,
    awake: Vec<usize>,
    targeted: Vec<usize>,
    take: Vec<usize>,
    bc: Vec<BranchCurrent>,
    system: System,
    cholesky: EnvelopeCholesky,
    tree: TreeCholesky,
    reference: Vec<Dd>,
    pub record_every: usize,
    pub recorded: Vec<System>,
    pub time_step: f64,
    pub rate_hz: f64,
    per_rate: PerRate,
    flow: Vec<f64>,
    dynamic: Vec<f64>,
    pub transglottal_pressure_filter: IirFilter,
    pub monitor: Option<Box<PowerMonitor>>,
    own: Option<Box<TubeCoefficients>>,
    cache: Vec<([u64; 3], SectionCoefficients)>,
    cache_for: Option<(u64, bool)>,
    pub cache_hits: u64,
    pub cache_misses: u64,
    seen: [Seen; tube::NUM_PHARYNX_MOUTH_SECTIONS],
    sent: [f64; tube::NUM_PHARYNX_MOUTH_SECTIONS],
    sent_begun: bool,
    position: i32,
    teeth_position: f64,
    tongue_tip_side_elevation: f64,
    rng: Mt19937,
    jet: Option<Box<Jet>>,
    jet_dipole: Vec<f64>,
    jet_placed: Vec<usize>,
    folds_length_cm: f64,
    glottis_least: Option<f64>,
    pub(crate) inhaling: bool,
    jets: bool,
    speed: Vec<f64>,
    jet_source: [NoiseSource; JET_KINDS - 1],
    hiss: Vec<Hiss>,
    jets_now: Vec<JetNoise>,
    tongue_places: [Option<usize>; 2],
}

impl Default for TdsModel {
    fn default() -> Self {
        TdsModel::new()
    }
}

impl TdsModel {
    pub fn new() -> TdsModel {
        let mut m = TdsModel {
            implant: None,
            feedback: None,
            options: Options::default(),
            flow_source_amp: 0.0,
            flow_source_section: -1,
            pressure_source_amp: 0.0,
            pressure_source_section: -1,
            lips_dipole: NoiseSource::default(),
            ts: vec![TubeSection::default(); NUM_SECTIONS],
            monopole: vec![NoiseSource::default(); NUM_SECTIONS],
            dipole: vec![NoiseSource::default(); NUM_SECTIONS],
            awake: Vec::with_capacity(LIPS_SOURCE + 1),
            targeted: Vec::with_capacity(LIPS_SOURCE + 1),
            take: Vec::with_capacity(2 * (LIPS_SOURCE + 1)),
            bc: vec![BranchCurrent::default(); N],
            system: System::new(1, &[false]),
            cholesky: EnvelopeCholesky::new(&System::new(1, &[false])),
            tree: TreeCholesky::new(&System::new(1, &[false])),
            reference: vec![Dd::ZERO; N],
            record_every: 0,
            recorded: Vec::new(),
            time_step: 0.0,
            rate_hz: AUDIO_SAMPLING_RATE_HZ as f64,
            per_rate: PerRate::default(),
            flow: vec![0.0; N],
            dynamic: vec![0.0; NUM_SECTIONS],
            monitor: None,
            transglottal_pressure_filter: IirFilter::default(),
            own: Some(Box::default()),
            cache: vec![([u64::MAX; 3], SectionCoefficients::default()); NUM_SECTIONS],
            cache_for: None,
            cache_hits: 0,
            cache_misses: 0,
            seen: [Seen::default(); tube::NUM_PHARYNX_MOUTH_SECTIONS],
            sent: [0.0; tube::NUM_PHARYNX_MOUTH_SECTIONS],
            sent_begun: false,
            position: 0,
            teeth_position: 0.0,
            tongue_tip_side_elevation: 0.0,
            rng: Mt19937::new(5489),
            jet: None,
            jet_dipole: vec![0.0; NUM_SECTIONS],
            jet_placed: Vec::new(),
            jets: false,
            speed: vec![0.0; NUM_SECTIONS],
            jet_source: [NoiseSource { cutoff_freq: 1.0, silent: true, ..NoiseSource::default() }; JET_KINDS - 1],
            hiss: Vec::new(),
            jets_now: Vec::with_capacity(JET_KINDS),
            tongue_places: [None; 2],
            folds_length_cm: 0.0,
            glottis_least: None,
            inhaling: false,
        };
        let t = Tube::new();
        m.set_tube(&t, false);
        m.init_model();
        m.reset_motion();
        m
    }

    /*
        (Two currents each out of the mouth and the nostrils, into free space: the radiation's resistance and inductance.)

        The matrix's pattern: two currents coupled where they share a section.

        (The C++ keeps at most MAX_ENVELOPE_COLUMNS of a row's envelope and MAX_ENVELOPE_ROWS of a column's; 2.4's
        tube reaches neither -- its longest row, the fossae's first, 65 columns; its fullest column 9 rows -- and each
        is whole.) */
    fn init_model(&mut self) {
        self.time_step = 1.0 / self.rate_hz;
        self.flow_source_section = -1;
        self.pressure_source_section = -1;
        for i in 0..NUM_SECTIONS {
            self.bc[i].source_section = i as i32 - 1;
            self.bc[i].target_section = i as i32;
        }
        self.bc[tube::FIRST_TRACHEA_SECTION].source_section = -1;
        self.bc[tube::FIRST_NOSE_SECTION].source_section = tube::LAST_PHARYNX_SECTION as i32;
        self.bc[tube::FIRST_FOSSA_SECTION].source_section = (tube::FIRST_PHARYNX_SECTION + tube::FOSSA_COUPLING_SECTION) as i32;
        for i in 0..tube::NUM_SINUS_SECTIONS {
            self.bc[tube::FIRST_SINUS_SECTION + i].source_section = (tube::FIRST_NOSE_SECTION + tube::SINUS_COUPLING_SECTION[i]) as i32;
        }
        for (k, from) in [(0, tube::LAST_MOUTH_SECTION), (1, tube::LAST_MOUTH_SECTION), (2, tube::LAST_NOSE_SECTION), (3, tube::LAST_NOSE_SECTION)] {
            self.bc[NUM_SECTIONS + k].source_section = from as i32;
            self.bc[NUM_SECTIONS + k].target_section = -1;
        }
        for ts in self.ts.iter_mut() {
            ts.current_in = -1;
            ts.current_out = [-1, -1];
        }
        for i in 0..N {
            let b = self.bc[i];
            if b.source_section != -1 {
                let ts = &mut self.ts[b.source_section as usize];
                if ts.current_out[0] == -1 {
                    ts.current_out[0] = i as i32;
                } else {
                    ts.current_out[1] = i as i32;
                }
            }
            if b.target_section != -1 {
                self.ts[b.target_section as usize].current_in = i as i32;
            }
        }
        let mut pattern = vec![false; N * N];
        for i in 0..N {
            let b = self.bc[i];
            for sec in [b.source_section, b.target_section] {
                if sec != -1 {
                    let ts = &self.ts[sec as usize];
                    for c in [ts.current_in, ts.current_out[0], ts.current_out[1]] {
                        if c != -1 {
                            pattern[i * N + c as usize] = true;
                        }
                    }
                }
            }
        }
        let first: Vec<usize> = (0..N).map(|i| (0..i).find(|&j| pattern[i * N + j]).unwrap_or(i)).collect();
        for i in 0..N {
            assert!(i - first[i] <= MAX_ENVELOPE_COLUMNS, "a row's envelope past the C++'s bound");
            assert!((i + 1..N).filter(|&r| first[r] <= i).count() <= MAX_ENVELOPE_ROWS, "a column's envelope past the C++'s bound");
        }
        self.system = System::new(N, &pattern);
        self.cholesky = EnvelopeCholesky::new(&self.system);
        self.tree = TreeCholesky::new(&self.system);
    }

    /**
        What the walls of the room under the tongue's tip have displaced begun again, as the stepper that steps the
        tube begins (`sent`; v24::synth::Stepper::start): the next reading is a first. */
    pub fn forget_sent(&mut self) {
        self.sent = [0.0; tube::NUM_PHARYNX_MOUTH_SECTIONS];
        self.sent_begun = false;
    }

    /// Every flow, pressure and source at rest, the noise's generator seeded again (as the C++).
    pub fn reset_motion(&mut self) {
        self.rng.seed(NOISE_SEED);
        for ts in self.ts.iter_mut() {
            ts.pressure = 0.0;
            ts.pressure_rate = 0.0;
            ts.wall_current = 0.0;
            ts.wall_current_rate = 0.0;
            ts.wall_current_rate2 = 0.0;
            ts.l = 0.0;
            ts.c = 0.0;
            ts.r = [0.0, 0.0];
            ts.s = 0.0;
            ts.alpha = 0.0;
            ts.beta = 0.0;
            ts.d = 0.0;
            ts.e = 0.0;
        }
        self.monopole.iter_mut().chain(self.dipole.iter_mut()).for_each(NoiseSource::reset);
        self.lips_dipole.reset();
        self.awake.clear();
        self.targeted.clear();
        self.jet_source.iter_mut().for_each(NoiseSource::reset);
        self.set_hisses(self.options.hisses);
        self.jets_now.clear();
        self.tongue_places = [None; 2];
        for b in self.bc.iter_mut() {
            b.magnitude = 0.0;
            b.magnitude_rate = 0.0;
            b.noise_magnitude = 0.0;
        }
        self.flow_source_amp = 0.0;
        self.implant = None;
        if let Some(controller) = self.feedback_mut() { controller.reset(); }
        self.pressure_source_amp = 0.0;
        self.position = 0;
        self.flow.iter_mut().for_each(|x| *x = 0.0);
        self.dynamic.iter_mut().for_each(|x| *x = 0.0);
        self.per_rate = PerRate::new(self.rate_hz, self.time_step, self.options.noise_rise_s);
        self.jet = self.options.breath.map(|law| Box::new(Jet::new(law, self.rate_hz)));
        self.jet_dipole.iter_mut().for_each(|x| *x = 0.0);
        self.speed.iter_mut().for_each(|x| *x = 0.0);
        self.jet_placed.clear();
        self.transglottal_pressure_filter.create_chebyshev(TRANSGLOTTAL_CUTOFF_HZ / self.rate_hz, false, TRANSGLOTTAL_POLES);
        self.transglottal_pressure_filter.reset_buffers(0.0);
    }

    /**
        Stepped at `rate_hz` from here on (its motion reset): 2.4's 48 kHz, or a multiple of it to keep its glottis's
        flow from aliasing (docs/VOCAL_TRACT.md, "What the high band holds"). */
    pub fn set_rate(&mut self, rate_hz: f64) {
        if rate_hz != self.rate_hz { self.feedback = None; }
        self.rate_hz = rate_hz;
        self.time_step = 1.0 / rate_hz;
        self.reset_motion();
    }

    /// The system the last step solved (its matrix and right-hand side), for measurement.
    pub fn system(&self) -> &System {
        &self.system
    }

    pub fn sample_index(&self) -> i32 {
        self.position
    }

    /**
        The tube's sections taken; with `filtering` and soft contacts, a pharynx, mouth or nose section's area moves at
        most 400 cm^2/s, and near zero no faster than a quartic curve allows (its closing slower than its opening). */
    // (the glottis's sections taken with the rest: its least opening theirs)
    pub fn set_tube(&mut self, tube: &Tube, filtering: bool) {
        const CLOSING_CURVE_FACTOR: f64 = 40e6;
        const OPENING_CURVE_FACTOR: f64 = 480e6;
        const MAX_AREA_CHANGE_RATE_CM2_S: f64 = 400.0;
        let constant_limit = MAX_AREA_CHANGE_RATE_CM2_S / self.rate_hz;
        self.glottis_least = None;
        for i in 0..NUM_SECTIONS {
            let source = &tube.section[i];
            let soft = self.options.soft_contacts
                && filtering
                && ((i >= tube::FIRST_PHARYNX_SECTION && i <= tube::LAST_MOUTH_SECTION) || (i >= tube::FIRST_NOSE_SECTION && i <= tube::LAST_NOSE_SECTION));
            let target = &mut self.ts[i];
            if soft {
                let old = target.area;
                let mut new = source.area_cm2;
                let mut delta = new - old;
                if delta > constant_limit {
                    delta = constant_limit;
                }
                if delta < -constant_limit {
                    delta = -constant_limit;
                }
                let curve = if new > old { OPENING_CURVE_FACTOR } else { CLOSING_CURVE_FACTOR };
                let t = (old / curve).sqrt().sqrt() + self.time_step;
                let limit = curve * t * t * t * t - old;
                if delta > limit {
                    delta = limit;
                }
                if delta < -limit {
                    delta = -limit;
                }
                new = old + delta;
                target.pos = source.pos_cm;
                target.area = new;
                target.length = source.length_cm;
                target.volume = source.length_cm * new;
            } else {
                target.pos = source.pos_cm;
                target.area = source.area_cm2;
                target.length = source.length_cm;
                target.volume = source.volume_cm3;
            }
            target.articulator = source.articulator;
            target.shape = source.shape;
            target.airway_wall = source.airway_wall_cm;
            target.airway_cartilage = source.airway_cartilage;
            target.cut_off = source.cut_off_cm2;
            target.anew = source.anew_cm2;
            target.under = source.under_cm2;
            target.gives_more = source.gives_more;
            target.pressed_in = source.pressed_in_dpa;
        }
        let (_, teeth, tts) = tube.aux_params();
        self.teeth_position = teeth;
        self.tongue_tip_side_elevation = tts;
    }

    /**
        The tube as the acoustics hold it (getTube): each section's place, area, length, volume and articulator -- with
        the port's own shape and airway wall, which 2.4's sections lack -- then the velic port's area as the first nose
        section holds it, the incisors and the tongue tip's sides (Tube::set_aux_params, which lays the port's four
        sections again). */
    pub fn get_tube(&self, tube: &mut Tube) {
        for i in 0..NUM_SECTIONS {
            let (source, target) = (&self.ts[i], &mut tube.section[i]);
            target.pos_cm = source.pos;
            target.area_cm2 = source.area;
            target.length_cm = source.length;
            target.volume_cm3 = source.volume;
            target.articulator = source.articulator;
            target.shape = source.shape;
            target.airway_wall_cm = source.airway_wall;
            target.airway_cartilage = source.airway_cartilage;
            target.cut_off_cm2 = source.cut_off;
            target.anew_cm2 = source.anew;
            target.under_cm2 = source.under;
            target.gives_more = source.gives_more;
            target.pressed_in_dpa = source.pressed_in;
        }
        let nasal_port_area_cm2 = self.ts[tube::FIRST_NOSE_SECTION].area;
        tube.set_aux_params(nasal_port_area_cm2, self.teeth_position, self.tongue_tip_side_elevation);
    }

    /** A finite pressure source attached to a moving section, held until
    replaced or removed. The legacy flow, lung and noise sources stay active.
    A closed section retains the solver's own minimum area and losses. */
    pub fn implant(&mut self, source: Option<(usize, Drive)>) -> Result<(), &'static str> {
        if source.is_some() && self.feedback.is_some() { return Err("feedback already installed"); }
        if source.is_some_and(|(i, _)| i >= NUM_SECTIONS) {
            return Err("unknown tract section");
        }
        self.implant = source;
        Ok(())
    }

    /** Pressure at the section centre (Pa) and flow out of its exit (m³/s).
    These are spatially distinct observations, not a power port. */
    pub fn probe(&self, section: usize) -> Option<[f64; PAIR]> {
        let ts = self.ts.get(section)?;
        Some([ts.pressure / DPA_PER_PA, self.current_out(section) / CM3_PER_M3])
    }

    /** The source's own flow into the section at its solved pressure.
    Read before setting the next command. */
    pub fn implant_port(&self) -> Option<Port> {
        let (i, source) = self.implant?;
        Some(source.at(self.ts[i].pressure / DPA_PER_PA))
    }

    pub fn set_flow_source(&mut self, flow_cm3_s: f64, section: i32) {
        self.flow_source_section = section;
        self.flow_source_amp = flow_cm3_s;
    }

    pub fn set_pressure_source(&mut self, pressure_dpa: f64, section: i32) {
        self.pressure_source_section = section;
        self.pressure_source_amp = pressure_dpa;
    }

    /// The flow out of section i at the last step (cm^3/s), for measurement.
    pub fn section_flow_out(&self, i: usize) -> f64 {
        self.current_out(i)
    }

    pub fn section_pressure(&self, i: usize) -> f64 {
        if i >= NUM_SECTIONS {
            0.0
        } else {
            self.ts[i].pressure
        }
    }

    fn current_in(&self, i: usize) -> f64 {
        let mut flow = 0.0;
        if i < NUM_SECTIONS && self.ts[i].current_in != -1 {
            flow += self.bc[self.ts[i].current_in as usize].magnitude;
        }
        flow
    }

    /**
        Whether Bernoulli's terms are taken passively (Options::passive_bernoulli): where they are asked so and the
        acoustics are stepped faster than 2.4's 48 kHz -- there each section's own modes are resolved, which 2.4's terms
        could feed. At 48 kHz itself, 2.4's own form, its coarse step damping them (none of the sweep's runaways was
        there); the exchange, taken from the step before, would not be stable at that step. */
    fn passive_bernoulli(&self) -> bool {
        self.options.passive_bernoulli && self.rate_hz > 1.5 * AUDIO_SAMPLING_RATE_HZ as f64
    }

    fn current_out(&self, i: usize) -> f64 {
        let mut flow = 0.0;
        if i < NUM_SECTIONS {
            let ts = &self.ts[i];
            if ts.current_out[0] != -1 {
                flow += self.bc[ts.current_out[0] as usize].magnitude;
            }
            if ts.current_out[1] != -1 {
                flow += self.bc[ts.current_out[1] as usize].magnitude;
            }
        }
        flow
    }

    /**
        The power balance taken from the next step on, about a low-pass at `cutoff_hz` (PowerMonitor); begun again if it was
        being taken. */
    pub fn monitor_power(&mut self, cutoff_hz: f64) {
        self.monitor = Some(Box::new(PowerMonitor {
            cutoff_hz,
            mean: vec![[0.0; 5]; NUM_SECTIONS],
            bernoulli: vec![[0.0; 3]; NUM_SECTIONS],
            before: vec![[0.0; 3]; NUM_SECTIONS],
            stored: 0.0,
            bernoulli_absorbed: vec![0.0; NUM_SECTIONS],
            viscous_absorbed: 0.0,
        }));
    }

    /**
        The step's power balance (PowerMonitor), from its flows and pressures as solved and the Bernoulli terms and
        resistances it was solved with: each section's outflow (the whole, through its outlet's half: its resistance r[1])
        and inflow (through the inlet's half of the branch into it: r[0], and the source s), each drop along its flow. */
    fn measure_power(&mut self) {
        let mut m = self.monitor.take().unwrap();
        let dt = self.time_step;
        let a = (-2.0 * PI * m.cutoff_hz * dt).exp();
        let compliance_per_volume = 1.0 / (AMBIENT_DENSITY_CGS * SOUND_VELOCITY_CGS * SOUND_VELOCITY_CGS);
        let mut stored = 0.0;
        for i in 0..NUM_SECTIONS {
            let ts = &self.ts[i];
            let (u_out, u_in) = (self.current_out(i), self.current_in(i));
            let b = m.bernoulli[i];
            let (drop_out, drop_in) = (b[0] * u_out, b[1] * u_in + b[2]);
            let now = [ts.pressure, u_in, u_out, drop_in, drop_out];
            let mean = &mut m.mean[i];
            let mut x = [0.0; 5];
            for k in 0..5 {
                mean[k] = (1.0 - a) * now[k] + a * mean[k];
                x[k] = now[k] - mean[k];
            }
            let [p, u_in, u_out, drop_in, drop_out] = x;
            stored += 0.5 * ts.volume * compliance_per_volume * p * p + 0.5 * ts.l * (u_in * u_in + u_out * u_out);
            m.bernoulli_absorbed[i] += dt * (drop_out * u_out + drop_in * u_in);
            m.viscous_absorbed += dt * ((ts.r[1] - b[0]) * u_out * u_out + (ts.r[0] - b[1]) * u_in * u_in);
        }
        m.stored = stored;
        self.monitor = Some(m);
    }

    /**
        For an acoustic model of another kind (src/v24/passive.rs), which takes its noise from this one: the flows of a
        step it made (TAKEN_FLOWS) -- branch current by branch current as this model's own would be, smoothed as the
        noise takes them (update_variables), then each section's flow out through its exit face --, the step counted.
        `glottis_cm2`: the glottis's two sections' areas as laid for that step (on the folds' plate, the openings at its
        margins: PassiveModel::set_glottis_openings) -- on several cores the next step's are set
        (`set_glottis_sections`) before this one's flows are taken. */
    /*
        (each section's speed out -- the air through its exit face this step over its area of this step --
        smoothed as the flows are: a jet's speed, never a flow of one time over an area of another, nor a flow
        beyond a section over its own area -- the next section's, which at a closure is the air its walls give up) */
    pub fn take_flows(&mut self, flows: &[f64], glottis_cm2: [f64; 2]) {
        assert_eq!(flows.len(), TAKEN_FLOWS, "the flows taken: the branch currents, then the sections' out");
        let c = self.per_rate.noise_filter_coeff;
        for (b, &u) in self.bc.iter_mut().zip(flows) {
            b.magnitude = u;
            b.noise_magnitude = (1.0 - c) * u + c * b.noise_magnitude;
        }
        if self.jets {
            for (i, (ts, speed)) in self.ts.iter().zip(self.speed.iter_mut()).enumerate() {
                let out = flows[NUM_BRANCH_CURRENTS + i];
                let area = if i == tube::LOWER_GLOTTIS_SECTION || i == tube::UPPER_GLOTTIS_SECTION { glottis_cm2[i - tube::LOWER_GLOTTIS_SECTION] } else { ts.area };
                *speed = (1.0 - c) * out / area.max(MIN_AREA_CM2) + c * *speed;
            }
        }
        self.position = self.position.wrapping_add(1);
    }

    /**
        Its noise given from here on as jets' (research/VOCAL_TRACT_PASSIVE_CORE.md, "One mechanism"): what a model
        that takes no source asks of this one (`jets_now`). Each constriction's level is then 2.4's law on the speed
        the engine has in it, whichever way it flows, and its sample one jet's own -- no source put into a section.
        Its motion is left as it is. */
    pub fn noise_as_jets(&mut self) {
        self.jets = true;
    }

    /// This step's jets and their noise (`noise_as_jets`; none otherwise, nor with the noise off).
    pub fn jets_now(&self) -> &[JetNoise] {
        &self.jets_now
    }

    /**
        Its steps as a model of another kind takes them: its noise sources stepped from the flows taken, as
        prepare_time_step steps them (calc_noise_sources), the tube's areas laid from `k` and the glottis's sections
        as set. */
    pub fn step_noise(&mut self, k: &TubeCoefficients) {
        if k.stands > 0 {
            for i in 0..NUM_SECTIONS {
                if i != tube::LOWER_GLOTTIS_SECTION && i != tube::UPPER_GLOTTIS_SECTION {
                    self.ts[i].area = k.area[i];
                }
            }
        }
        if !self.options.generate_noise_sources {
            self.jets_now.clear();
        } else if self.jets {
            self.calc_jets(k);
        } else {
            self.calc_noise_sources(k);
        }
    }

    /**
        A section's monopole (a flow, cm^3/s) and dipole (a pressure, dPa) as last stepped; the lips' dipole for
        `NUM_SECTIONS`. */
    pub fn noise_source(&self, i: usize) -> (f64, f64) {
        if i == NUM_SECTIONS {
            (0.0, self.lips_dipole.sample)
        } else if self.jet.is_some() {
            (self.monopole[i].sample, self.dipole[i].sample + self.jet_dipole[i])
        } else {
            (self.monopole[i].sample, self.dipole[i].sample)
        }
    }

    /**
        The glottis's two sections as the glottis lays them each step (Tube::set_glottis_sections, then set_tube's copy):
        for a step whose other sections' coefficients were made ahead (`proceed_time_step_with`). */
    pub fn set_glottis_sections(&mut self, lengths_cm: &[f64; 2], areas_cm2: &[f64; 2]) {
        for k in 0..2 {
            let ts = &mut self.ts[tube::LOWER_GLOTTIS_SECTION + k];
            ts.length = lengths_cm[k];
            ts.area = areas_cm2[k];
            if ts.area < tube::MIN_AREA_CM2 {
                ts.area = tube::MIN_AREA_CM2;
            }
            ts.volume = ts.area * ts.length;
            ts.articulator = Articulator::VocalFolds;
        }
        self.glottis_least = None;
    }

    /**
        The glottis's least opening (cm^2, held to the least the engine holds), after its sections, where it is not the
        lesser of their areas: the folds' plate's narrowest height, which may lie within it (src/v24/plate.rs). Its jet
        takes its speed there, and widens past it as its upper section is wider (`Jet::step`). */
    pub fn set_glottis_least(&mut self, cm2: f64) {
        self.glottis_least = Some(cm2.max(tube::MIN_AREA_CM2));
    }

    /// The glottis's least opening as laid (cm^2).
    fn least_opening(&self) -> f64 {
        self.glottis_least.unwrap_or_else(|| self.ts[tube::LOWER_GLOTTIS_SECTION].area.min(self.ts[tube::UPPER_GLOTTIS_SECTION].area))
    }

    /**
        The glottis's two sections' inertance as last laid (g/cm^4, each its half's: `section_coefficients`), by which
        hold_glottis_momentum holds its air's momentum. */
    fn glottis_inertance(&self) -> f64 {
        self.ts[tube::LOWER_GLOTTIS_SECTION].l + self.ts[tube::UPPER_GLOTTIS_SECTION].l
    }

    /// One sample: the network prepared, built, solved and advanced -> the flows radiated.
    pub fn proceed_time_step(&mut self) -> Radiated {
        let mut k = self.own.take().expect("prepared tube scratch");
        self.tube_coefficients(&mut k);
        let radiated = self.proceed_time_step_with(&k);
        self.own = Some(k);
        radiated
    }

    /**
        One sample from its tube's coefficients made already (by `tube_coefficients`, here or on another thread), the
        glottis's two sections set (`set_glottis_sections`): its system prepared, built, solved and advanced. */
    pub fn proceed_time_step_with(&mut self, k: &TubeCoefficients) -> Radiated {
        self.prepare_time_step(k);
        self.calc_matrix(&k.radiation);
        self.solve_cholesky();
        self.couple();
        if self.record_every > 0 && (self.position as u32 as usize) % self.record_every == 0 {
            self.recorded.push(self.system.clone());
        }
        self.update_variables();
        if self.monitor.is_some() {
            self.measure_power();
        }
        let mut mouth = 0.0;
        let ts = &self.ts[tube::LAST_MOUTH_SECTION];
        if ts.current_out[0] != -1 {
            mouth += self.bc[ts.current_out[0] as usize].magnitude;
        }
        if ts.current_out[1] != -1 {
            mouth += self.bc[ts.current_out[1] as usize].magnitude;
        }
        let mut nostrils = 0.0;
        let ts = &self.ts[tube::LAST_NOSE_SECTION];
        if ts.current_out[0] != -1 {
            nostrils += self.bc[ts.current_out[0] as usize].magnitude;
        }
        if ts.current_out[1] != -1 {
            nostrils += self.bc[ts.current_out[1] as usize].magnitude;
        }
        let mut skin = 0.0;
        if self.options.radiation_from_skin {
            for i in 0..tube::NUM_PHARYNX_MOUTH_SECTIONS {
                skin += self.ts[tube::FIRST_PHARYNX_SECTION + i].wall_current;
            }
            for i in 0..tube::NUM_NOSE_SECTIONS {
                skin += self.ts[tube::FIRST_NOSE_SECTION + i].wall_current;
            }
        }
        self.position = self.position.wrapping_add(1);
        Radiated { mouth, nostrils, skin, total: mouth + nostrils + skin }
    }

    /**
        What a step takes from its tube alone, every section's but the glottis's two (which follow the glottis each step):
        its area held above its floor, its inertance, compliance, losses, walls' terms and `e`; the radiation's resistance
        and inductance; and its constrictions' geometry -- where they are, the gain and cutoff of their noise, the sources
        it is put into. A section whose area, length and volume are those of the last step, bit for bit, keeps its
        coefficients (the trachea, the fossae, the sinuses and the nose past the velic port's four, which never move, and
        the tube between frames that hold it still): the same function of the same numbers, made once. And of the
        tongue's tube, what each passage has been sent of the air its tip's room's walls displace
        (`TubeCoefficients::sent`), which moves on with every reading. */
    /*
        (the tongue's tube: the pharynx's and the mouth's sections; and what is carried toward the lips along it
        of the air its tip's room's walls displaced since the tube was last read, cm^3:
        `TubeCoefficients::sent`)

        What the tongue's tip displaces goes in front of it: of what comes from behind, this section's
        passage is sent its share; and of its own walls' motion since the tube was last read, what the
        core's law has fall on the air beside its passage (`vented_area`: by the section's length as it
        now is, as the core takes it) and, of that, on the air under the tongue's own top, goes on toward
        the lips. None at a first reading, which has nothing before it. */
    pub fn tube_coefficients(&mut self, k: &mut TubeCoefficients) {
        let (dt, soft_walls) = (self.time_step, self.options.soft_walls);
        if self.cache_for != Some((dt.to_bits(), soft_walls)) {
            self.cache.iter_mut().for_each(|c| c.0 = [u64::MAX; 3]);
            self.cache_for = Some((dt.to_bits(), soft_walls));
        }
        let tongue = tube::FIRST_PHARYNX_SECTION..tube::FIRST_PHARYNX_SECTION + tube::NUM_PHARYNX_MOUTH_SECTIONS;
        let mut carried = 0.0;
        for i in 0..NUM_SECTIONS {
            if i == tube::LOWER_GLOTTIS_SECTION || i == tube::UPPER_GLOTTIS_SECTION {
                continue;
            }
            let ts = &mut self.ts[i];
            if ts.area < MIN_AREA_CM2 {
                ts.area = MIN_AREA_CM2;
            }
            if tongue.contains(&i) {
                let s = i - tongue.start;
                let cut_off = ts.cut_off.max(0.0);
                let under = ts.under.min(cut_off).max(0.0);
                if carried != 0.0 {
                    let takes = (1.0 - shut_share(ts.area)) * (1.0 - super::passive::cubic_step(under / (ts.area + cut_off)));
                    self.sent[s] += takes * carried;
                    carried -= takes * carried;
                }
                let seen = self.seen[s];
                if self.sent_begun && seen.under + under != 0.0 {
                    let (walls, _) = super::passive::vented_area(seen.area, ts.area, seen.cut_off, cut_off, ts.anew - seen.anew);
                    carried += walls * (seen.under + under) / (seen.cut_off + cut_off) * ts.length;
                }
                self.seen[s] = Seen { area: ts.area, cut_off, under, anew: ts.anew };
                k.sent[i] = self.sent[s];
            }
            let key = [ts.area.to_bits(), ts.length.to_bits(), ts.volume.to_bits()];
            let cached = &mut self.cache[i];
            if cached.0 != key {
                cached.1 = section_coefficients(i, ts.area, ts.length, ts.volume, dt, soft_walls);
                cached.0 = key;
                self.cache_misses += 1;
            } else {
                self.cache_hits += 1;
            }
            let c = &cached.1;
            k.area[i] = ts.area;
            k.length[i] = ts.length;
            k.volume[i] = ts.volume;
            k.shape[i] = ts.shape;
            k.airway_wall[i] = ts.airway_wall;
            k.airway_cartilage[i] = ts.airway_cartilage;
            k.cut_off[i] = ts.cut_off;
            k.anew[i] = ts.anew;
            k.gives_more[i] = ts.gives_more;
            k.pressed_in[i] = ts.pressed_in;
            k.articulator[i] = ts.articulator;
            k.l[i] = c.l;
            k.r[i] = c.r;
            k.alpha[i] = c.alpha;
            k.e[i] = c.e;
            k.wall[i] = c.wall;
        }
        self.sent_begun = true;
        k.fossa_length = self.ts[tube::FIRST_FOSSA_SECTION].length;
        k.incisor_pos_cm = self.teeth_position;
        k.radiation = [radiation(self.ts[tube::LAST_MOUTH_SECTION].area), radiation(self.ts[tube::LAST_NOSE_SECTION].area)];
        for i in tongue.start..tube::LAST_MOUTH_SECTION {
            k.room[i] = self.room(i);
        }
        k.num_constrictions = 0;
        if self.options.generate_noise_sources {
            self.constrictions(k);
        }
    }

    /**
        How much of what a jet gives back it has given by the time it meets the teeth, or, issuing past them, the open air,
        out of section `i` toward the lips. Its fluid gives it back as it travels: over each stretch of the way the share of what
        is left that the stretch is of its reattachment's length there (airflow.rs `reattach`, the way it has come in the place of
        the time it takes) -- so many heights of the step between its own radius and the duct's. So a widening within seven
        degrees gives back the most of it, as a diffuser does; a hiss's jet, a centimetre from the teeth, next to nothing; and where
        the duct is no wider than the jet it has it all. A lip passage issues at the lips even as the end of its section
        crosses the teeth during /v/. */
    fn room(&self, i: usize) -> f64 {
        let radius = |j: usize| (self.ts[j].area.max(MIN_AREA_CM2) / PI).sqrt();
        let end_of = |j: usize| self.ts[j].pos + self.ts[j].length;
        if self.ts[i + 1].area <= self.ts[i].area {
            return 1.0;
        }
        let at_teeth = self.ts[i].articulator != Articulator::LowerLip && end_of(i) < self.teeth_position;
        let met = if at_teeth { self.teeth_position } else { end_of(tube::LAST_MOUTH_SECTION) };
        let own = radius(i);
        let mut given = 0.0;
        for j in i + 1..=tube::LAST_MOUTH_SECTION {
            let (height, stretch) = (radius(j) - own, end_of(j).min(met) - self.ts[j].pos);
            if stretch <= 0.0 {
                break;
            }
            if height <= 0.0 {
                return 1.0;
            }
            given += stretch / (REATTACHMENT_STEP_HEIGHTS * height);
        }
        1.0 - (-given).exp()
    }

    /*
        (hold_glottis_momentum: the glottis's sections' inertance as last laid)

        (hold_glottis_momentum: the glottis's air's momentum, and the force on it the trapezoid carries, held as its
        sections are laid anew -- each of its branches' flow and rate by its inertance, before over now)

        Bernoulli's terms at each junction, the pressure recovered past a widening a fifth at the glottis, half
        elsewhere; passive_bernoulli's sources in each branch's own `s`, nothing else putting one there.

        (recover_at_branches: at a junction with a side branch, where 2.4 recovers the whole, a sudden widening
        recovers as Borda and Carnot's law has it, 2r / (1 + r) of the Bernoulli pressure for the ratio r of the
        narrower area to the wider: the whole where the two meet, and less the sharper the widening -- so that
        nothing steps where the areas cross, the upstream half's term being in both branches' equations
        (calc_matrix): 2.4's half there, switched on as the pharynx narrowed to the epilarynx's area in
        "sehr", stepped the fossa's branch: a click, by native/render-audit.)

        (passive_bernoulli: 2.4's pair k (q_t - q_i) -- the dynamic pressures, rho u^2 / 2 a^2, of the
        section the flow enters and of the one it leaves -- as its two parts. The lossless exchange, q_t -
        q_i, which telescopes along the tube (each section's q in the branch into it and, less, in each out
        of it): from each section's own q low-passed, a source in each branch the junction feeds (`s`, as
        a resistance's drop is), so that a section's compression at its own frequencies -- its inflow less
        its outflow, against which q exchanges power -- is not pumped by q's own swing there. And the jet's
        loss past a widening, (1 - k)(q_i - q_t): a resistance on the flow as it is, as 2.4 has it, and
        positive where it is any -- the glottis's own drop, four fifths of it, among them.) */
    fn prepare_time_step(&mut self, k: &TubeCoefficients) {
        let dt = self.time_step;
        let soft_walls = self.options.soft_walls;
        let held = self.options.hold_glottis_momentum.then(|| self.glottis_inertance());
        for i in 0..NUM_SECTIONS {
            let ts = &mut self.ts[i];
            if i == tube::LOWER_GLOTTIS_SECTION || i == tube::UPPER_GLOTTIS_SECTION {
                if ts.area < MIN_AREA_CM2 {
                    ts.area = MIN_AREA_CM2;
                }
                let c = section_coefficients(i, ts.area, ts.length, ts.volume, dt, soft_walls);
                ts.l = c.l;
                ts.r = [c.r, c.r];
                ts.alpha = c.alpha;
                ts.e = c.e;
                ts.beta = 0.0;
                continue;
            }
            ts.area = k.area[i];
            ts.l = k.l[i];
            ts.r = [k.r[i], k.r[i]];
            ts.alpha = k.alpha[i];
            ts.e = k.e[i];
            ts.beta = 0.0;
            if soft_walls {
                let w = &k.wall[i];
                ts.beta = ts.alpha * (ts.wall_current * w[0] + ts.wall_current_rate * w[1] + ts.wall_current_rate2 * w[2] * (THETA1 / THETA));
            }
        }
        if let Some(before) = held {
            let now = self.glottis_inertance();
            if before > 0.0 && now > 0.0 {
                let by = before / now;
                for b in GLOTTIS_BRANCHES {
                    self.bc[b].magnitude *= by;
                    self.bc[b].magnitude_rate *= by;
                }
            }
        }
        let passive = self.passive_bernoulli();
        if passive {
            self.ts.iter_mut().for_each(|ts| ts.s = 0.0);
        }
        if let Some(m) = self.monitor.as_mut() {
            for (b, ts) in m.before.iter_mut().zip(&self.ts) {
                *b = [ts.r[1], ts.r[0], ts.s];
            }
        }
        for i in 0..NUM_SECTIONS {
            if (i < tube::LAST_MOUTH_SECTION) || (i >= tube::FIRST_NOSE_SECTION && i < tube::LAST_NOSE_SECTION) || (i >= tube::FIRST_FOSSA_SECTION && i < tube::LAST_FOSSA_SECTION) {
                let a1 = self.ts[i].area;
                let u1 = self.current_out(i);
                let a2 = self.ts[i + 1].area;
                let u2 = self.current_in(i + 1);
                let mut a3 = MIN_AREA_CM2;
                let mut u3 = 0.0;
                let mut branch: i32 = -1;
                if self.ts[i].current_out[1] != -1 {
                    branch = self.bc[self.ts[i].current_out[1] as usize].target_section;
                    a3 = self.ts[branch as usize].area;
                    u3 = self.current_in(branch as usize);
                }
                let mut k = 1.0;
                let widening = (a1 > a2 && u1 < 0.0) || (a1 < a2 && u1 > 0.0);
                if branch == -1 && widening {
                    k = if i == tube::LOWER_GLOTTIS_SECTION || i == tube::UPPER_GLOTTIS_SECTION { GLOTTIS_RECOVERY_COEFF } else { TRACT_RECOVERY_COEFF };
                }
                if branch != -1 && self.options.recover_at_branches && widening {
                    let r = a1.min(a2) / a1.max(a2);
                    k = 2.0 * r / (1.0 + r);
                }
                if passive {
                    let q1 = self.dynamic[i];
                    self.ts[i + 1].s += self.dynamic[i + 1] - q1;
                    if branch != -1 {
                        self.ts[branch as usize].s += self.dynamic[branch as usize] - q1;
                    }
                    let loss = 1.0 - k;
                    if loss > 0.0 {
                        self.ts[i].r[1] += loss * 0.5 * u1 * AMBIENT_DENSITY_CGS / (a1 * a1);
                        self.ts[i + 1].r[0] -= loss * 0.5 * u2 * AMBIENT_DENSITY_CGS / (a2 * a2);
                        if branch != -1 {
                            self.ts[branch as usize].r[0] -= loss * 0.5 * u3 * AMBIENT_DENSITY_CGS / (a3 * a3);
                        }
                    }
                    continue;
                }
                self.ts[i].r[1] -= k * 0.5 * u1 * AMBIENT_DENSITY_CGS / (a1 * a1);
                self.ts[i + 1].r[0] += k * 0.5 * u2 * AMBIENT_DENSITY_CGS / (a2 * a2);
                if branch != -1 {
                    self.ts[branch as usize].r[0] += k * 0.5 * u3 * AMBIENT_DENSITY_CGS / (a3 * a3);
                }
            }
        }
        if let Some(m) = self.monitor.as_mut() {
            for ((b, before), ts) in m.bernoulli.iter_mut().zip(&m.before).zip(&self.ts) {
                *b = [ts.r[1] - before[0], ts.r[0] - before[1], ts.s - before[2]];
            }
        }
        if !self.options.piriform_fossa {
            self.ts[tube::FIRST_FOSSA_SECTION].r[0] = 8.0 * AIR_VISCOSITY_CGS * k.fossa_length * PI / (MIN_AREA_CM2 * MIN_AREA_CM2);
        }
        if self.options.generate_noise_sources {
            self.calc_noise_sources(k);
        }
        for i in 0..NUM_SECTIONS {
            let ts = &mut self.ts[i];
            let mut source_amp = self.monopole[i].sample;
            if i as i32 == self.flow_source_section {
                source_amp += self.flow_source_amp;
            }
            ts.d = ts.pressure + dt * THETA1 * ts.pressure_rate - ts.e * (ts.beta - source_amp);
        }
        if let Some((i, drive)) = self.implant {
            let ts = &mut self.ts[i];
            let (pa, impedance) = drive.parallel(ts.d / DPA_PER_PA, ts.e * CM3_PER_M3 / DPA_PER_PA);
            ts.d = pa * DPA_PER_PA;
            ts.e = impedance * DPA_PER_PA / CM3_PER_M3;
        }
    }

    /*
        A constriction grown from its narrowest section while its sections are within MAX_DELTA_AREA of it and of its
        articulator, then trimmed by one at each end. */
    fn grow(&self, c: &mut Constriction, max_area: f64, art: Articulator, first: usize, last: usize) {
        while self.ts[c.first_section as usize].area < max_area && self.ts[c.first_section as usize].articulator == art && c.first_section > first as i32 {
            c.first_section -= 1;
        }
        while self.ts[c.last_section as usize].area < max_area && self.ts[c.last_section as usize].articulator == art && c.last_section < last as i32 {
            c.last_section += 1;
        }
    }

    /**
        Where the tube's area, a line between its sections' middles, rises through `max_area` from section `inside`
        (under it) to its neighbour `outside` -- a constriction's end as the tube moves, which 2.4 takes at its last
        section's edge, a section at a time -- and the sections' length there, by the same share (cm). Where the
        neighbour is no wider (a constriction ended by its articulator or the duct's end), their edge, as 2.4's. */
    fn crossing(&self, inside: usize, outside: usize, max_area: f64) -> (f64, f64) {
        let (a, b) = (&self.ts[inside], &self.ts[outside]);
        let share = if b.area > a.area { ((max_area - a.area) / (b.area - a.area)).clamp(0.0, 1.0) } else { 0.5 };
        let (x, y) = (a.pos + 0.5 * a.length, b.pos + 0.5 * b.length);
        (x + share * (y - x), a.length + share * (b.length - a.length))
    }

    /**
        Where what comes out of a passage of the tongue's strikes: the teeth, in 2.4, where they are near, and it is told
        whether they are; else half a section past it. By a jet's own law (jet::HissLaw) always the teeth, however far: how
        much of it comes so far is the law's (jet::reaches); or what stands in its way before them (`thrown`). */
    fn aimed(&self, c: &mut Constriction, max_area: f64) -> bool {
        const MAX_TEETH_DISTANCE: f64 = 2.5;
        let (last, next) = (&self.ts[c.last_section as usize], &self.ts[c.last_section as usize + 1]);
        let (ends, length) = self.crossing(c.last_section as usize, c.last_section as usize + 1, max_area);
        let near = self.teeth_position - last.pos - last.length < MAX_TEETH_DISTANCE;
        (c.obstacle_pos, c.strike_pos) = if near { (self.teeth_position, None) } else { (next.pos + HALF * next.length, Some(ends + HALF * length)) };
        c.ends = ends;
        let first = c.first_section as usize;
        let (begins, before) = self.crossing(first, first - 1, max_area);
        c.begins = Some((begins, before));
        near
    }

    /**
        What comes out of a passage of the tongue's goes on to the teeth, or is stopped on its way by the next passage before them,
        the tongue's own or the one the lower lip leaves on them: as much of it goes through that as is no wider, and becomes that
        one's own jet; the rest pushes on the wall about it, over the mouth's width behind it. -> Where it strikes (cm), the two taken
        by how much of it each has; and how much of it strikes the teeth. */
    fn thrown(&self, c: &Constriction, others: &[Constriction]) -> (f64, f64) {
        let teeth = self.teeth_position;
        let before = |next: &&Constriction| next.narrowest_section > c.narrowest_section && next.begins.is_some_and(|(begins, _)| begins <= teeth);
        let Some(next) = others.iter().filter(before).min_by_key(|next| next.narrowest_section) else { return (teeth, 1.0) };
        let wall = next.begins.map_or(teeth, |(begins, _)| begins.max(c.ends));
        let area = self.ts[c.narrowest_section as usize].area.max(MIN_AREA_CM2);
        let grown = jet::grown((wall - c.ends) / self.diameter(c), self.wide(c.ends, wall) / area);
        let through = (self.ts[next.narrowest_section as usize].area / (area * grown * grown)).min(1.0);
        (wall + through * (teeth - wall), through)
    }

    /**
        How what is drawn in through a passage of the mouth is stopped, `begins` where it issues behind it, in a section
        `before` long: by the tube's narrowest place there, whole where that is shut -- the tongue's back, which shuts in
        the air a click lets in to -- and by as much as it narrows it where it is not; the farther on the wider and slower, as
        an outward jet is that strikes the teeth. What that does to the air is laid just behind the passage: people's
        dental clicks hiss beside their vowels as loud as jets on teeth make ours (languages/phones.json miller-shah-2009),
        and of a force laid as far in as what stops them next to nothing would come out by so narrow a way. */
    fn behind(&self, c: &Constriction, (begins, before): (f64, f64), placed: impl Fn(f64) -> Option<(usize, f64)>) -> Behind {
        let first = c.first_section as usize;
        let narrower = |a: usize, b: usize| if self.ts[b].area <= self.ts[a].area { b } else { a };
        let Some(stop) = (tube::FIRST_PHARYNX_SECTION..first).reduce(narrower) else { return Behind::default() };
        let least = self.ts[stop].area;
        let stands = self.crossing(stop, stop + 1, least + MAX_DELTA_AREA).0.min(begins);
        let (diameter, area) = (self.diameter(c), self.ts[c.narrowest_section as usize].area.max(MIN_AREA_CM2));
        let (along, wide) = ((begins - stands) / diameter, self.wide(stands, begins));
        let Some((at, share)) = placed((begins - HALF * before).max(stands)) else { return Behind::default() };
        let two = at > tube::FIRST_PHARYNX_SECTION;
        let strikes = if two { [(at, share), (at - 1, 1.0 - share)] } else { [(at, 1.0), (at, 0.0)] };
        Behind {
            strikes,
            strike_count: 1 + usize::from(two),
            struck: strikes.iter().map(|&(at, share)| share * self.ts[at].area).sum(),
            stopped: jet::reaches(along, wide / area) * (1.0 - (least / wide.max(least).max(MIN_AREA_CM2)).min(1.0)),
            grown: jet::grown(along, wide / area),
        }
    }

    /// A passage's hydraulic diameter where it is narrowest (cm): its own wall against that of a circle as wide.
    fn diameter(&self, c: &Constriction) -> f64 {
        let passage = &self.ts[c.narrowest_section as usize];
        (4.0 * passage.area.max(MIN_AREA_CM2) / PI).sqrt() / passage.shape.max(1.0)
    }

    /// How wide the mouth is between two places in the mean (cm^2); at the first of them where the second is not past it.
    fn wide(&self, from: f64, until: f64) -> f64 {
        let mouth = &self.ts[tube::FIRST_PHARYNX_SECTION..=tube::LAST_MOUTH_SECTION];
        let within = |s: &TubeSection| ((s.pos + s.length).min(until) - s.pos.max(from)).max(0.0);
        let (length, volume) = mouth.iter().fold((0.0, 0.0), |(length, volume), s| (length + within(s), volume + within(s) * s.area));
        if length > 0.0 { volume / length } else { mouth.iter().find(|s| s.pos + s.length >= from).map_or(0.0, |s| s.area) }
    }

    /// How wide the mouth is between two places to a force spread evenly along them (cm^2): on each part the air's pressure is that part's force over its width, so the mean is of one over the width.
    fn pushed_over(&self, from: f64, until: f64) -> f64 {
        let mouth = &self.ts[tube::FIRST_PHARYNX_SECTION..=tube::LAST_MOUTH_SECTION];
        let within = |s: &TubeSection| ((s.pos + s.length).min(until) - s.pos.max(from)).max(0.0);
        let (length, over) = mouth.iter().fold((0.0, 0.0), |(length, over), s| (length + within(s), over + within(s) / s.area.max(MIN_AREA_CM2)));
        if length > 0.0 { length / over } else { self.wide(from, until) }
    }

    /*
        The constrictions of the tube as it stands (calcNoiseSources' part that depends on the tube alone): the glottis,
        always; the velic port, always; the tongue's narrowest place under 1 cm^2 and a second apart from it; the lips,
        where narrower than a tongue constriction at the teeth. Each its narrowest section, its noise's gain (before the
        taper by its area, which for the glottis's moves each step) and cutoff, and the sources at its obstacle its noise is
        put into, with their shares.
          As jets (`noise_as_jets`), each strikes where 2.4's obstacle would lie were the constriction's ends where its
        area crosses 2.4's bound (`crossing`) -- half a section past the tongue's end, the middle of the lips' -- so that
        a strike moves with the tube, never a section at once as the constriction gains or loses one; and the tongue's
        two jets keep their places (`tongue_places`) where 2.4 names them by rank, so that a closure passing through the
        other constriction's area does not carry each one's noise to the other's place. 2.4's own sources are as its.

        The glottis, always.

        The velic port, always (2.4: its noise as a closure there is released).

        The tongue's narrowest place under 1 cm^2.

        A second tongue constriction, apart from the first.

        The lips, where narrower than a tongue constriction at the teeth.

        The tongue's jets by their places: the kind whose jet lay nearer a constriction's narrowest section when the
        tube was last laid takes it -- of two, the pairing nearer in all -- and 2.4's ranks where none lay.

        Each constriction's gain and cutoff, and the sources at its obstacle.

        (A labiodental fricative where the teeth are near closed; a bilabial plosive's burst where not.)

        (Against the teeth: a fricative's noise where the tongue's sides are raised, a plosive's where not,
        weaker the farther the jet from the teeth.)

        (a place in the duct, held within the lips: the section it lies in and how far along it)

        (as a jet, where it strikes: both sections by their shares; the one past the lips is the
        mouth's last, so that where the strike lies in that section, it takes the whole)

        (2.4's own sources at its obstacle, both sections by their shares, the lips' for the one past
        them; where a constriction's noise is its jet's own, `Options::jet_sources`, at its strike)

        (by a jet's own law, `Options::hisses`: its passage's hydraulic diameter, its section's own wall against its
        equal-area circle's; and how wide the tube is where it strikes, which its force pushes over: its own passage, from
        end to end (`pushed_over`), where it strikes within that, as a lip's on the teeth does or a tongue's that ends at them, and what lies
        past it by as much as it goes on past. Taken of the sections that one point lies between, a slot as short as one of them
        was pushed over the open lips too, and made by the same lip on the same teeth a tenth to all of its pressure, by where the
        sections' edges fell) */
    fn constrictions(&mut self, k: &mut TubeCoefficients) {
        let mut found = [Constriction::default(); MAX_CONSTRICTIONS];
        let mut count = 0;
        let mut kinds = [GLOTTIS_JET; MAX_CONSTRICTIONS];
        let mut c = Constriction { first_section: tube::LOWER_GLOTTIS_SECTION as i32, last_section: tube::UPPER_GLOTTIS_SECTION as i32, narrowest_section: tube::UPPER_GLOTTIS_SECTION as i32, obstacle_pos: 1.5, articulator: Articulator::VocalFolds, ..Constriction::default() };
        found[count] = c;
        count += 1;
        c = Constriction { first_section: tube::FIRST_NOSE_SECTION as i32, last_section: tube::FIRST_NOSE_SECTION as i32, narrowest_section: tube::FIRST_NOSE_SECTION as i32, obstacle_pos: self.ts[tube::FIRST_NOSE_SECTION].pos + 1.5, articulator: Articulator::Other, ..Constriction::default() };
        kinds[count] = VELIC_JET;
        found[count] = c;
        count += 1;
        let mut min_tongue_area_for_teeth = 1000000.0;
        let mut min_tongue_area = 1000000.0;
        let mut min_tongue_section: i32 = -1;
        for i in tube::FIRST_PHARYNX_SECTION..=tube::LAST_MOUTH_SECTION {
            if self.ts[i].articulator == Articulator::Tongue && self.ts[i].area < min_tongue_area {
                min_tongue_area = self.ts[i].area;
                min_tongue_section = i as i32;
            }
        }
        if min_tongue_area < MAX_CONSTRICTION_AREA {
            let mut c = Constriction { first_section: min_tongue_section, last_section: min_tongue_section, narrowest_section: min_tongue_section, articulator: Articulator::Tongue, ..Constriction::default() };
            self.grow(&mut c, min_tongue_area + MAX_DELTA_AREA, Articulator::Tongue, tube::FIRST_PHARYNX_SECTION, tube::LAST_MOUTH_SECTION);
            c.first_section += 1;
            c.last_section -= 1;
            if self.aimed(&mut c, min_tongue_area + MAX_DELTA_AREA) {
                min_tongue_area_for_teeth = self.ts[c.narrowest_section as usize].area;
            }
            kinds[count] = TONGUE_JET;
            found[count] = c;
            count += 1;
        }
        if count > 0 && found[count - 1].articulator == Articulator::Tongue {
            let prev = found[count - 1];
            min_tongue_area = 1000000.0;
            min_tongue_section = -1;
            for i in tube::FIRST_PHARYNX_SECTION..=tube::LAST_MOUTH_SECTION {
                if self.ts[i].articulator == Articulator::Tongue && self.ts[i].area < min_tongue_area && ((i as i32) < prev.first_section || (i as i32) > prev.last_section) {
                    min_tongue_area = self.ts[i].area;
                    min_tongue_section = i as i32;
                }
            }
            if min_tongue_area < MAX_CONSTRICTION_AREA {
                let mut c = Constriction { narrowest_section: min_tongue_section, first_section: min_tongue_section, last_section: min_tongue_section, articulator: Articulator::Tongue, ..Constriction::default() };
                self.grow(&mut c, min_tongue_area + MAX_DELTA_AREA, Articulator::Tongue, tube::FIRST_PHARYNX_SECTION, tube::LAST_MOUTH_SECTION);
                c.first_section += 1;
                c.last_section -= 1;
                if c.first_section > prev.last_section + 1 || c.last_section < prev.first_section - 1 {
                    if self.aimed(&mut c, min_tongue_area + MAX_DELTA_AREA) {
                        min_tongue_area_for_teeth = self.ts[c.narrowest_section as usize].area;
                    }
                    kinds[count] = SECOND_TONGUE_JET;
                    found[count] = c;
                    count += 1;
                }
            }
        }
        let mut min_lip_area = 1000000.0;
        let mut min_lip_section: i32 = -1;
        for i in tube::FIRST_MOUTH_SECTION..=tube::LAST_MOUTH_SECTION {
            if self.ts[i].articulator == Articulator::LowerLip && self.ts[i].area < min_lip_area {
                min_lip_area = self.ts[i].area;
                min_lip_section = i as i32;
            }
        }
        if min_lip_area < MAX_CONSTRICTION_AREA && min_lip_area < min_tongue_area_for_teeth {
            let mut c = Constriction { first_section: min_lip_section, last_section: min_lip_section, narrowest_section: min_lip_section, articulator: Articulator::LowerLip, ..Constriction::default() };
            let max_area = min_lip_area + MAX_DELTA_AREA;
            self.grow(&mut c, max_area, Articulator::LowerLip, tube::FIRST_MOUTH_SECTION, tube::LAST_MOUTH_SECTION);
            c.first_section += 1;
            let trimmed = self.ts[c.last_section as usize].area >= max_area;
            if trimmed {
                c.last_section -= 1;
            }
            let (f, l) = (&self.ts[c.first_section as usize], &self.ts[c.last_section as usize]);
            c.obstacle_pos = 0.5 * (f.pos + l.pos + l.length);
            let (first, last) = (c.first_section as usize, c.last_section as usize);
            let (start, before) = self.crossing(first, first - 1, max_area);
            c.begins = Some((start, before));
            let end = if trimmed { self.crossing(last, last + 1, max_area).0 } else { l.pos + l.length };
            c.ends = end;
            c.strike_pos = Some(0.5 * (start + end));
            kinds[count] = LIPS_JET;
            found[count] = c;
            count += 1;
        }
        let (mut tongue, mut tongues) = ([0; 2], 0);
        for n in 0..count {
            if kinds[n] == TONGUE_JET || kinds[n] == SECOND_TONGUE_JET {
                tongue[tongues] = n;
                tongues += 1;
            }
        }
        let at = |n: usize| found[n].narrowest_section as usize;
        let [first_place, second_place] = self.tongue_places;
        match tongue[..tongues] {
            [a] => {
                kinds[a] = match (first_place, second_place) {
                    (Some(p), Some(q)) if at(a).abs_diff(q) < at(a).abs_diff(p) => SECOND_TONGUE_JET,
                    (None, Some(_)) => SECOND_TONGUE_JET,
                    _ => TONGUE_JET,
                }
            }
            [a, b] => {
                let swapped = match (first_place, second_place) {
                    (Some(p), Some(q)) => at(a).abs_diff(q) + at(b).abs_diff(p) < at(a).abs_diff(p) + at(b).abs_diff(q),
                    (Some(p), None) => at(b).abs_diff(p) < at(a).abs_diff(p),
                    (None, Some(q)) => at(a).abs_diff(q) < at(b).abs_diff(q),
                    (None, None) => false,
                };
                if swapped {
                    (kinds[a], kinds[b]) = (SECOND_TONGUE_JET, TONGUE_JET);
                }
            }
            _ => {}
        }
        self.tongue_places = TONGUE_JETS.map(|kind| tongue[..tongues].iter().copied().find(|&n| kinds[n] == kind).map(at));
        let mut goes = [(self.teeth_position, 1.0, 1.0); MAX_CONSTRICTIONS];
        for &n in tongue[..tongues].iter().filter(|_| self.options.hisses.is_some()) {
            let c = found[n];
            let (until, through) = self.thrown(&c, &found[..count]);
            let middle = HALF * (c.begins.map_or(c.ends, |(begins, _)| begins) + c.ends);
            let past = ((until - c.ends) / self.diameter(&c)).clamp(0.0, 1.0);
            goes[n] = (until, through, past);
            found[n].strike_pos = Some(middle + past * (until - middle));
        }
        (0..count).filter(|&n| kinds[n] == LIPS_JET).for_each(|n| goes[n].2 = 0.0);
        for (n, mut c) in found[..count].iter().copied().enumerate() {
            c.cutoff_freq = DEFAULT_NOISE_CUTOFF_HZ;
            c.gain = 0.0;
            if c.articulator == Articulator::LowerLip {
                let ([gain_f, gain_p], [cutoff_f, cutoff_p]) = (LOWER_LIP_GAINS, LOWER_LIP_CUTOFFS_HZ);
                let mut area_at_teeth = 1000000.0;
                for i in tube::FIRST_MOUTH_SECTION..=tube::LAST_MOUTH_SECTION {
                    if self.teeth_position >= self.ts[i].pos && self.teeth_position <= self.ts[i].pos + self.ts[i].length {
                        area_at_teeth = self.ts[i].area;
                    }
                }
                let mut d = (-(area_at_teeth - CRITICAL_CONSTRICTION_AREA_CM2) / CONSTRICTION_FALL_CM2).exp();
                if d > 1.0 {
                    d = 1.0;
                }
                c.gain = d * gain_f + (1.0 - d) * gain_p;
                c.cutoff_freq = d * cutoff_f + (1.0 - d) * cutoff_p;
            } else if c.articulator == Articulator::VocalFolds {
                c.gain = ASPIRATION_GAIN * self.options.aspiration_gain;
                c.cutoff_freq = self.options.aspiration_cutoff_hz;
            } else if c.first_section == tube::FIRST_NOSE_SECTION as i32 {
                [c.gain, c.cutoff_freq] = NOSE_NOISE;
            } else if (c.obstacle_pos - self.teeth_position).abs() < TEETH_TOLERANCE_CM {
                let last = &self.ts[c.last_section as usize];
                let jet_pos = last.pos + last.length;
                let distance = (c.obstacle_pos - jet_pos).abs();
                let gain_fricatives = TEETH_FRICATIVE[0] * (-distance / REF_DISTANCE_CM).exp();
                let cutoff_fricatives = TEETH_FRICATIVE[1] * (-distance / REF_DISTANCE_CM).exp();
                let gain_plosives = TEETH_PLOSIVE[0] * (-distance / REF_DISTANCE_CM).exp();
                let cutoff_plosives = TEETH_PLOSIVE[1] * (-distance / REF_DISTANCE_CM).exp();
                let mut d = self.tongue_tip_side_elevation;
                if d < 0.0 {
                    d = 0.0;
                }
                if d > 1.0 {
                    d = 1.0;
                }
                c.gain = d * gain_fricatives + (1.0 - d) * gain_plosives;
                c.cutoff_freq = d * cutoff_fricatives + (1.0 - d) * cutoff_plosives;
                if self.tongue_tip_side_elevation < 0.0 {
                    let mut factor = (self.tongue_tip_side_elevation - REF_ELEVATION) / -REF_ELEVATION;
                    if factor < 0.0 {
                        factor = 0.0;
                    }
                    if factor > 1.0 {
                        factor = 1.0;
                    }
                    c.gain *= factor;
                }
            } else {
                [c.gain, c.cutoff_freq] = OTHER_NOISE;
            }
            if c.cutoff_freq > NOISE_CUTOFF_BOUNDS_HZ[1] {
                c.cutoff_freq = NOISE_CUTOFF_BOUNDS_HZ[1];
            }
            if c.cutoff_freq < NOISE_CUTOFF_BOUNDS_HZ[0] {
                c.cutoff_freq = NOISE_CUTOFF_BOUNDS_HZ[0];
            }
            let g = &mut k.constriction[n];
            *g = ConstrictionGeometry { narrowest: c.narrowest_section as usize, gain: c.gain, cutoff: c.cutoff_freq, targets: [(NoiseTarget::Lips, None); 2], num_targets: 0, kind: kinds[n], strikes: [(0, 0.0); 2], strike_count: 0, ..ConstrictionGeometry::default() };
            if c.first_section == tube::FIRST_NOSE_SECTION as i32 {
                g.targets[0] = (NoiseTarget::Dipole(tube::FIRST_NOSE_SECTION + 1), None);
                g.num_targets = 1;
                g.strikes[0] = (tube::FIRST_NOSE_SECTION + 1, 1.0);
                g.strike_count = 1;
            } else {
                let lm = &self.ts[tube::LAST_MOUTH_SECTION];
                let placed = |mut x: f64| -> Option<(usize, f64)> {
                    if x >= lm.pos + lm.length {
                        x = lm.pos + OBSTACLE_SHARE * lm.length;
                    }
                    (tube::FIRST_PHARYNX_SECTION..=tube::LAST_MOUTH_SECTION).find(|&i| self.ts[i].pos <= x && self.ts[i].pos + self.ts[i].length >= x).map(|i| (i, (x - self.ts[i].pos) / self.ts[i].length))
                };
                if let Some((os, downstream_factor)) = placed(c.obstacle_pos) {
                    c.obstacle_section = os as i32;
                    let (ss, downstream) = c.strike_pos.and_then(placed).unwrap_or((os, downstream_factor));
                    let (at, down) = if self.options.jet_sources { (ss, downstream) } else { (os, downstream_factor) };
                    let upstream_factor = 1.0 - down;
                    g.targets[0] = (NoiseTarget::Dipole(at), Some(upstream_factor));
                    g.targets[1] = (if at < tube::LAST_MOUTH_SECTION { NoiseTarget::Dipole(at + 1) } else { NoiseTarget::Lips }, Some(down));
                    g.num_targets = 2;
                    if ss < tube::LAST_MOUTH_SECTION {
                        g.strikes = [(ss, 1.0 - downstream), (ss + 1, downstream)];
                        g.strike_count = 2;
                    } else {
                        g.strikes[0] = (ss, 1.0);
                        g.strike_count = 1;
                    }
                }
                if let Some(begins) = c.begins {
                    g.behind = self.behind(&c, begins, placed);
                }
            }
        }
        if self.options.hisses.is_some() {
            for ((c, g), (until, through, past)) in found[..count].iter().zip(&mut k.constriction).zip(goes) {
                let area = self.ts[c.narrowest_section as usize].area.max(MIN_AREA_CM2);
                g.diameter = self.diameter(c);
                let mouth = self.wide(c.ends, until);
                let there: f64 = g.strikes[..g.strike_count].iter().map(|&(at, share)| share * self.ts[at].area).sum();
                let within = c.begins.map_or(there, |(begins, _)| self.pushed_over(begins, c.ends));
                g.struck = through * (within + past * (there - within)) + (1.0 - through) * mouth;
                let (along, wide) = ((until - c.ends) / g.diameter, mouth / area);
                (g.on_teeth, g.grown) = if c.articulator == Articulator::Tongue { (jet::reaches(along, wide), jet::grown(along, wide)) } else { (0.0, 1.0) };
                g.apart_cm = c.begins.map_or(0.0, |(begins, _)| (self.teeth_position - c.ends).max((self.teeth_position - begins).min(0.0)));
            }
        }
        k.num_constrictions = count;
    }

    /*
        Each constriction's flow and speed, its noise's amplitude by its gain (tapered by its area), and its noise put into
        the sources at its obstacle (calcNoiseSources' part that follows the flows); then every source's next sample. */
    /**
        The glottis's breath noise by its jet's own laws (src/v24/jet.rs), or by 2.4's rule again (None); its jet made
        at once, at rest. */
    pub fn set_breath(&mut self, law: Option<JetLaw>) {
        self.options.breath = law;
        self.jet = law.map(|law| Box::new(Jet::new(law, self.rate_hz)));
    }

    /// The mouth's and the nose's jets' noise by their own law (src/v24/jet.rs HissLaw), or by 2.4's rule again (None); each jet's at rest.
    pub fn set_hisses(&mut self, law: Option<HissLaw>) {
        self.options.hisses = law;
        self.hiss = law.map_or_else(Vec::new, |law| vec![Hiss::new(law, self.rate_hz); JET_KINDS - 1]);
    }

    /// The folds' length as the glottis has it this step (cm), for the jet's laws.
    pub fn set_folds_length(&mut self, cm: f64) {
        self.folds_length_cm = cm;
    }

    /**
        The jet's two noise pressures as last stepped (dPa: its mixing noise's, its walls'), nothing by 2.4's rule; for
        a trace (PassiveModel::trace). */
    pub fn breath_now(&self) -> (f64, f64) {
        self.jet.as_ref().map_or((0.0, 0.0), |jet| (jet.mixing, jet.wall))
    }

    /**
        The glottis's breath noise asked otherwise (Options::aspiration_gain and its fellows), its rise's per-step
        constant made again at once. */
    pub fn set_aspiration(&mut self, gain: f64, cutoff_hz: f64, rise_s: f64) {
        self.options.aspiration_gain = gain;
        self.options.aspiration_cutoff_hz = cutoff_hz;
        self.options.noise_rise_s = rise_s;
        self.per_rate = PerRate::new(self.rate_hz, self.time_step, rise_s);
    }

    /*
        (Every target zero but where one is given now: those given last step made zero. Where a constriction's
        noise is its jet's own, `Options::jet_sources`: what its jet put into the sections' sources last step
        taken out, and each jet's level nothing but where its constriction is now.)

        (the glottis's breath by its jet's own laws, where asked: 2.4's rule then gives it none)

        (its jet's one source at that level: the same source through the steps, wherever it lies)

        The glottis's breath by its jet's own laws, where asked: stepped from the flow up through the glottis as last
        stepped -- as it is, not smoothed: the laws are the jet's own -- its least opening and its upper section's
        area; its mixing noise put where 2.4 puts the glottis's noise (the sections at its obstacle, by their
        shares), its walls' noise across the tube's first section above the folds.

        Each jet's one source stepped, and its sample put into the sections' sources where it strikes, by
        their shares: what two jets put into one section adds.

        Each source sounding or given a target, in 2.4's order: the pharynx's to the nose's monopole and dipole by
        section, then the lips'. */
    fn calc_noise_sources(&mut self, k: &TubeCoefficients) {
        let jets = self.options.jet_sources;
        for &id in &self.targeted {
            let s = match id {
                LIPS_SOURCE => &mut self.lips_dipole,
                _ if id % 2 == 1 => &mut self.dipole[id / 2],
                _ => &mut self.monopole[id / 2],
            };
            if jets {
                s.sample = 0.0;
            } else {
                s.target_amp_1khz = 0.0;
            }
        }
        self.targeted.clear();
        if jets {
            for s in self.jet_source.iter_mut() {
                s.target_amp_1khz = 0.0;
            }
        }
        for g in &k.constriction[..k.num_constrictions] {
            let ts = &self.ts[g.narrowest];
            let mut area = ts.area;
            if area < MIN_AREA_CM2 {
                area = MIN_AREA_CM2;
            }
            let mut flow = 0.0;
            if ts.current_out[0] != -1 {
                flow += self.bc[ts.current_out[0] as usize].noise_magnitude;
            }
            if ts.current_out[1] != -1 {
                flow += self.bc[ts.current_out[1] as usize].noise_magnitude;
            }
            if flow < 0.0 {
                flow = 0.0;
            }
            let mut velocity = flow / area;
            if self.options.bound_noise_velocity && velocity > SOUND_VELOCITY_CGS {
                velocity = SOUND_VELOCITY_CGS;
            }
            let mut gain = g.gain;
            if area >= TAPER_START_AREA {
                let d = (area - TAPER_START_AREA) / (MAX_CONSTRICTION_AREA - TAPER_START_AREA);
                gain *= 1.0 - d;
            }
            let by_jet = self.jet.is_some() && g.narrowest == tube::UPPER_GLOTTIS_SECTION;
            let full_amp = if by_jet { 0.0 } else { gain * velocity.abs() * velocity * velocity * area.sqrt() };
            if jets {
                if g.num_targets != 0 {
                    let s = &mut self.jet_source[g.kind];
                    s.target_amp_1khz = full_amp;
                    s.is_first_order = false;
                    s.cutoff_freq = g.cutoff;
                }
                continue;
            }
            for &(target, share) in &g.targets[..g.num_targets] {
                let s = match target {
                    NoiseTarget::Dipole(i) => {
                        self.targeted.push(dipole_source(i));
                        &mut self.dipole[i]
                    }
                    NoiseTarget::Lips => {
                        self.targeted.push(LIPS_SOURCE);
                        &mut self.lips_dipole
                    }
                };
                s.target_amp_1khz = match share {
                    Some(f) => f * full_amp,
                    None => full_amp,
                };
                s.is_first_order = false;
                s.cutoff_freq = g.cutoff;
            }
        }
        for &i in &self.jet_placed {
            self.jet_dipole[i] = 0.0;
        }
        self.jet_placed.clear();
        let least = self.least_opening();
        if let Some(jet) = self.jet.as_mut() {
            let upper = &self.ts[tube::UPPER_GLOTTIS_SECTION];
            let mut flow = 0.0;
            for &c in &upper.current_out {
                if c != -1 {
                    flow += self.bc[c as usize].magnitude;
                }
            }
            jet.step(flow, least, upper.area, self.folds_length_cm, self.ts[tube::FIRST_PHARYNX_SECTION].area, self.rng.polar_pair());
            if let Some(g) = k.constriction[..k.num_constrictions].iter().find(|g| g.narrowest == tube::UPPER_GLOTTIS_SECTION) {
                for &(target, share) in &g.targets[..g.num_targets] {
                    if let NoiseTarget::Dipole(i) = target {
                        self.jet_dipole[i] += share.unwrap_or(1.0) * jet.mixing;
                        self.jet_placed.push(i);
                    }
                }
            }
            self.jet_dipole[tube::UPPER_GLOTTIS_SECTION] += jet.wall;
            self.jet_placed.push(tube::UPPER_GLOTTIS_SECTION);
        }
        const MIN_MONOPOLE_AMP: f64 = 0.001;
        const MIN_DIPOLE_AMP: f64 = 0.001;
        let (dt, position) = (self.time_step, self.position);
        if jets {
            for s in self.jet_source.iter_mut() {
                if s.target_amp_1khz > 0.0 || !s.silent {
                    noise_sample(s, MIN_DIPOLE_AMP, dt, &self.per_rate, position, &mut self.rng);
                }
            }
            for g in &k.constriction[..k.num_constrictions] {
                let sample = self.jet_source[g.kind].sample;
                for &(target, share) in &g.targets[..g.num_targets] {
                    let (id, s) = match target {
                        NoiseTarget::Dipole(i) => (dipole_source(i), &mut self.dipole[i]),
                        NoiseTarget::Lips => (LIPS_SOURCE, &mut self.lips_dipole),
                    };
                    s.sample += match share {
                        Some(f) => f * sample,
                        None => sample,
                    };
                    self.targeted.push(id);
                }
            }
            return;
        }
        let mut take = std::mem::take(&mut self.take);
        take.clear();
        for &id in self.awake.iter().chain(&self.targeted) {
            if (id == LIPS_SOURCE || (tube::FIRST_PHARYNX_SECTION..=tube::LAST_NOSE_SECTION).contains(&(id / 2))) && !take.contains(&id) {
                take.push(id);
            }
        }
        take.sort_unstable();
        self.awake.clear();
        for &id in &take {
            let s = match id {
                LIPS_SOURCE => &mut self.lips_dipole,
                _ if id % 2 == 1 => &mut self.dipole[id / 2],
                _ => &mut self.monopole[id / 2],
            };
            let threshold = if id % 2 == 0 && id != LIPS_SOURCE { MIN_MONOPOLE_AMP } else { MIN_DIPOLE_AMP };
            noise_sample(s, threshold, dt, &self.per_rate, position, &mut self.rng);
            if !s.silent {
                self.awake.push(id);
            }
        }
        self.take = take;
    }

    /// Discard the former jet's spectral state when the breath reverses.
    pub(crate) fn turn_breath(&mut self, inward: bool) {
        self.inhaling = inward;
        if let Some(jet) = &mut self.jet { jet.reset(); }
    }

    /** For inhalation the jet leaves by the lower margin and enters
    the top of the trachea. The jet
    law takes flow toward its exit, and the energy exchange takes signed flow. */
    fn breath_exit(&self) -> (f64, usize, usize) {
        if self.inhaling {
            (-self.current_in(tube::LOWER_GLOTTIS_SECTION), tube::LOWER_GLOTTIS_SECTION, tube::LAST_TRACHEA_SECTION)
        } else {
            (self.current_out(tube::UPPER_GLOTTIS_SECTION), tube::UPPER_GLOTTIS_SECTION, tube::FIRST_PHARYNX_SECTION)
        }
    }

    /**
        The noise as jets' (`noise_as_jets`): each constriction's level by 2.4's law -- its gain, tapered by its
        area, on the cube of the speed the engine has in its narrowest section, what flows out and what is drawn in each a
        jet's of its own that strikes where it goes (`drawn_in`; a jet's turbulence is its speed's) -- its sample one jet's own source's, and the glottis's by its jet's own laws
        where asked (its mixing noise the glottis's jet's, its walls' a jet's of its own, striking within the glottis, no
        section of the tube), the others' by theirs (`Options::hisses`). -> `jets_now`. Both directions of a mouth
        passage leave the list at MAX_CONSTRICTION_AREA: the strike is tapered there even when the hiss still holds
        power from earlier steps. */
    /*
        (the glottis's breath by its jet's own laws, where asked: 2.4's rule then gives it none)

        (a source is off only where its level is nothing: 2.4's threshold, a level of its own, is never passed by
        a level rising from nothing over the first of 3 ms' steps where it is stepped five times as fast) */
    fn calc_jets(&mut self, k: &TubeCoefficients) {
        let (chance, step) = (Chance::new(self.options.noise_seed), self.position as u32);
        let mut present: [Option<(usize, [(usize, f64); 2], usize, f64, f64)>; JET_KINDS] = [None; JET_KINDS];
        let mut blown = [Blown::default(); JET_KINDS - 1];
        for s in self.jet_source.iter_mut() {
            s.target_amp_1khz = 0.0;
        }
        for g in &k.constriction[..k.num_constrictions] {
            if g.num_targets == 0 {
                continue;
            }
            let area = self.ts[g.narrowest].area.max(MIN_AREA_CM2);
            let speed = self.speed[g.narrowest];
            let within = drawn_in(g.kind);
            let out = Blown { speed: if within.is_some() { speed.max(0.0) } else { speed }, area, diameter: g.diameter, struck: g.struck, on_teeth: g.on_teeth, grown: g.grown };
            let back = Blown { speed: speed.min(0.0), struck: g.behind.struck, on_teeth: g.behind.stopped, grown: g.behind.grown, ..out };
            let by_jet = if g.kind == GLOTTIS_JET { self.jet.is_some() } else { self.options.hisses.is_some() };
            for (kind, jet, strikes, strike_count) in [Some((g.kind, out, g.strikes, g.strike_count)), within.map(|kind| (kind, back, g.behind.strikes, g.behind.strike_count))].into_iter().flatten() {
                let mut velocity = jet.speed.abs();
                if self.options.bound_noise_velocity {
                    velocity = velocity.min(SOUND_VELOCITY_CGS);
                }
                if kind != GLOTTIS_JET {
                    blown[kind] = jet;
                }
                let s = &mut self.jet_source[kind];
                s.target_amp_1khz = if by_jet { 0.0 } else { jet_level(g.gain, velocity, area) };
                s.is_first_order = false;
                s.cutoff_freq = g.cutoff;
                present[kind] = Some((g.narrowest, strikes, strike_count, jet.speed, area));
            }
        }
        if self.jet.is_some() {
            let least = self.least_opening();
            let (flow, exit, downstream) = self.breath_exit();
            let opening = self.ts[exit].area;
            if self.inhaling {
                present[GLOTTIS_JET] = Some((exit, [(downstream, 1.0), (downstream, 0.0)], 1, self.speed[exit], opening.max(MIN_AREA_CM2)));
            }
            if let Some(jet) = self.jet.as_mut() {
                jet.step(flow, least, opening, self.folds_length_cm, self.ts[downstream].area, chance.pair(GLOTTIS_JET, step));
            }
        }
        let (dt, position) = (self.time_step, self.position);
        for s in self.jet_source.iter_mut() {
            if s.target_amp_1khz > 0.0 || !s.silent {
                noise_sample(s, f64::MIN_POSITIVE, dt, &self.per_rate, position, &mut self.rng);
            }
        }
        for (kind, (hiss, jet)) in self.hiss.iter_mut().zip(&blown).enumerate().skip(GLOTTIS_JET + 1) {
            hiss.step(jet, || chance.pair(kind, step));
        }
        self.jets_now.clear();
        for kind in 0..JET_KINDS - 1 {
            let Some((narrowest, strikes, strike_count, speed, area)) = present[kind] else { continue };
            let hiss = self.hiss.get(kind).map_or(0.0, |hiss| {
                if drawn_in(kind).is_some() || draws_in(kind) { noise::taper(hiss.sample, area) } else { hiss.sample }
            });
            let mut sample = self.jet_source[kind].sample + hiss;
            if let Some(jet) = self.jet.as_ref().filter(|_| kind == GLOTTIS_JET) {
                sample += jet.mixing;
            }
            self.jets_now.push(JetNoise { kind, narrowest, strikes, strike_count, sample, speed, area });
        }
        if let (Some(jet), Some((narrowest, _, _, speed, area))) = (self.jet.as_ref(), present[GLOTTIS_JET]) {
            self.jets_now.push(JetNoise { kind: GLOTTIS_WALL_JET, narrowest, strikes: [(0, 0.0); 2], strike_count: 0, sample: jet.wall, speed, area });
        }
    }

    /*
        (Row i's column j written where the system keeps it.)

        Into free space: the radiation's resistance and inductance, two currents in parallel. */
    fn calc_matrix(&mut self, radiation: &[(f64, f64); 2]) {
        let dt = self.time_step;
        let (sections, currents, dipole) = (&self.ts, &self.bc, &self.dipole);
        let jet_dipole = self.jet.is_some().then_some(&self.jet_dipole);
        let system = &mut self.system;
        let (lips_dipole, pressure_source_section, pressure_source_amp) = (self.lips_dipole.sample, self.pressure_source_section, self.pressure_source_amp);
        let inner_length_corrections = self.options.inner_length_corrections;
        for x in system.rhs.iter_mut() {
            *x = 0.0;
        }
        macro_rules! matrix {
            ($i:expr, $j:expr) => {
                *system.entry($i, $j)
            };
        }
        for i in 0..N {
            let bc = &currents[i];
            let source = if bc.source_section != -1 { Some(&sections[bc.source_section as usize]) } else { None };
            let target = if bc.target_section != -1 { Some(&sections[bc.target_section as usize]) } else { None };
            match (source, target) {
                (None, None) => return,
                (Some(s), None) => {
                    if s.current_out[0] == -1 || s.current_out[1] == -1 {
                        return;
                    }
                    let resistance_current = s.current_out[0] as usize;
                    let inductivity_current = s.current_out[1] as usize;
                    let ur = currents[resistance_current].magnitude;
                    let ul = currents[inductivity_current].magnitude;
                    let ur_rate = currents[resistance_current].magnitude_rate;
                    let ul_rate = currents[inductivity_current].magnitude_rate;
                    let la = s.l;
                    let ra = s.r[1];
                    let src = -lips_dipole;
                    let (r_rad, l_rad) = if bc.source_section == tube::LAST_MOUTH_SECTION as i32 { radiation[0] } else { radiation[1] };
                    let (f, g, h);
                    if i == resistance_current {
                        f = la / (dt * THETA) + ra + r_rad;
                        g = la / (dt * THETA) + ra;
                        h = -(la / (dt * THETA)) * (ur + ul) - (la * (THETA1 / THETA)) * (ur_rate + ul_rate) + src;
                    } else if i == inductivity_current {
                        let lab = la + l_rad;
                        f = la / (dt * THETA) + ra;
                        g = lab / (dt * THETA) + ra;
                        h = -(1.0 / (dt * THETA)) * (la * ur + lab * ul) - (THETA1 / THETA) * (la * ur_rate + lab * ul_rate) + src;
                    } else {
                        return;
                    }
                    if s.current_in != -1 {
                        matrix!(i, s.current_in as usize) = s.e;
                    }
                    matrix!(i, resistance_current) = -s.e - f;
                    matrix!(i, inductivity_current) = -s.e - g;
                    system.rhs[i] = h - s.d;
                }
                (source, Some(t)) => {
                    let lb = t.l;
                    let rb = t.r[0];
                    let (la, ra) = match source {
                        Some(s) => (s.l, s.r[1]),
                        None => (0.0, 0.0),
                    };
                    let mut lab = la + lb;
                    let rab = ra + rb;
                    let mut branching_off: i32 = -1;
                    if let Some(s) = source {
                        branching_off = if s.current_out[0] == i as i32 { s.current_out[1] } else { s.current_out[0] };
                    }
                    let mut src = t.s;
                    src -= dipole[bc.target_section as usize].sample;
                    if let Some(jet) = jet_dipole {
                        src -= jet[bc.target_section as usize];
                    }
                    if bc.target_section == pressure_source_section {
                        src -= pressure_source_amp;
                    }
                    if branching_off != -1 {
                        let s = source.unwrap();
                        let ub = bc.magnitude;
                        let ub_rate = bc.magnitude_rate;
                        let ud = currents[branching_off as usize].magnitude;
                        let ud_rate = currents[branching_off as usize].magnitude_rate;
                        let f = lab / (dt * THETA) + rab;
                        let g = la / (dt * THETA) + ra;
                        let h = -(1.0 / (dt * THETA)) * (lab * ub + la * ud) - (THETA1 / THETA) * (lab * ub_rate + la * ud_rate) + src;
                        matrix!(i, branching_off as usize) = -s.e - g;
                        if s.current_in != -1 {
                            matrix!(i, s.current_in as usize) = s.e;
                        }
                        matrix!(i, i) = -t.e - s.e - f;
                        if t.current_out[0] != -1 {
                            matrix!(i, t.current_out[0] as usize) = t.e;
                        }
                        if t.current_out[1] != -1 {
                            matrix!(i, t.current_out[1] as usize) = t.e;
                        }
                        system.rhs[i] = h + t.d - s.d;
                    } else {
                        let u = bc.magnitude;
                        let u_rate = bc.magnitude_rate;
                        if inner_length_corrections && bc.source_section >= tube::FIRST_PHARYNX_SECTION as i32 && bc.target_section <= tube::LAST_MOUTH_SECTION as i32 {
                            lab += junction_inductance(sections[bc.source_section as usize].area, sections[bc.target_section as usize].area);
                        }
                        let g = lab / (dt * THETA) + rab;
                        let h = -u_rate * lab * (THETA1 / THETA) - (lab * u) / (dt * THETA) + src;
                        if let Some(s) = source {
                            if s.current_in != -1 {
                                matrix!(i, s.current_in as usize) = s.e;
                            }
                        }
                        matrix!(i, i) = -t.e - g;
                        if let Some(s) = source {
                            matrix!(i, i) -= s.e;
                        }
                        if t.current_out[0] != -1 {
                            matrix!(i, t.current_out[0] as usize) = t.e;
                        }
                        if t.current_out[1] != -1 {
                            matrix!(i, t.current_out[1] as usize) = t.e;
                        }
                        system.rhs[i] = h + t.d;
                        if let Some(s) = source {
                            system.rhs[i] -= s.d;
                        }
                    }
                }
            }
        }
    }

    /*
        (Each section's dynamic pressure, its mean flow and its area together, low-passed: passive_bernoulli's exchange.
        A smoothed flow over the area as it is now would pair a closing glottis's flow of before with its area of
        after.) */
    fn update_variables(&mut self) {
        let dt = self.time_step;
        let noise_filter_coeff = self.per_rate.noise_filter_coeff;
        let recovery_coeff = (-2.0 * PI * self.options.bernoulli_cutoff_hz * dt).exp();
        for i in 0..N {
            let b = &mut self.bc[i];
            let old = b.magnitude;
            b.magnitude = self.flow[i];
            b.magnitude_rate = (b.magnitude - old) / (dt * THETA) - (THETA1 / THETA) * b.magnitude_rate;
            b.noise_magnitude = (1.0 - noise_filter_coeff) * b.magnitude + noise_filter_coeff * b.noise_magnitude;
        }
        if self.passive_bernoulli() {
            for i in 0..NUM_SECTIONS {
                let (a, u) = (self.ts[i].area, 0.5 * (self.current_out(i) + self.current_in(i)));
                let q = 0.5 * AMBIENT_DENSITY_CGS * u * u / (a * a);
                self.dynamic[i] = (1.0 - recovery_coeff) * q + recovery_coeff * self.dynamic[i];
            }
        }
        for i in 0..NUM_SECTIONS {
            let net_flow = self.current_in(i) - self.current_out(i);
            let ts = &mut self.ts[i];
            let old_pressure = ts.pressure;
            ts.pressure = ts.d + ts.e * net_flow;
            ts.pressure_rate = (ts.pressure - old_pressure) / (dt * THETA) - ts.pressure_rate * (THETA1 / THETA);
            let old_current = ts.wall_current;
            let old_current_rate = ts.wall_current_rate;
            ts.wall_current = ts.pressure_rate * ts.alpha + ts.beta;
            ts.wall_current_rate = (ts.wall_current - old_current) / (dt * THETA) - old_current_rate * (THETA1 / THETA);
            ts.wall_current_rate2 = (ts.wall_current_rate - old_current_rate) / (dt * THETA) - ts.wall_current_rate2 * (THETA1 / THETA);
        }
    }

    fn solve_cholesky(&mut self) {
        match self.options.solver {
            Solver::Envelope => self.cholesky.solve(&self.system, &mut self.flow),
            Solver::Tree => self.tree.solve(&self.system, &mut self.flow),
            Solver::Reference => {
                self.tree.negative_pivots += self.tree.solve_reference(&self.system, &mut self.flow, &mut self.reference);
            }
        }
    }

    /**
        Pivots found below zero and made zero, as 2.4 makes them, since the model was made: 2.4's order's, the tree's
        (and the reference's). */
    pub fn negative_pivots(&self) -> (u64, u64) {
        (self.cholesky.negative_pivots, self.tree.negative_pivots)
    }
}

/**
    A section's coefficients from its area, length and volume (prepareTimeStep's, each expression as it writes it): its
    inertance, its loss (the larger of its DC and AC losses times half its length, before the pressure recovered past a
    widening is added), its walls' alpha and the factors beta multiplies their current, its rate and its second rate by
    (the last the walls' mass, multiplied in its turn), and its `e` (dt theta over its compliance plus alpha). The
    sinuses' by Poiseuille's raised fifteenfold; the glottis's two without walls. */
#[derive(Clone, Copy, Debug, Default)]
pub struct SectionCoefficients {
    pub l: f64,
    pub r: f64,
    pub alpha: f64,
    pub e: f64,
    pub wall: [f64; 3],
}

// (2.4's AC exponent is 1: its power the number itself, as pow gives it.)
fn section_coefficients(i: usize, area: f64, length: f64, volume: f64, dt: f64, soft_walls: bool) -> SectionCoefficients {
    let circ = 2.0 * (area * PI).sqrt();
    let sinus = (tube::FIRST_SINUS_SECTION..=tube::LAST_SINUS_SECTION).contains(&i);
    let (l, c, r);
    if sinus {
        l = AMBIENT_DENSITY_CGS * (length / area);
        c = volume / (AMBIENT_DENSITY_CGS * SOUND_VELOCITY_CGS * SOUND_VELOCITY_CGS);
        const EMPIRICAL_FACTOR: f64 = 15.0;
        r = EMPIRICAL_FACTOR * (8.0 * AIR_VISCOSITY_CGS * PI * length) / (area * area);
    } else {
        l = (AMBIENT_DENSITY_CGS * 0.5 * length) / area;
        c = volume / (AMBIENT_DENSITY_CGS * SOUND_VELOCITY_CGS * SOUND_VELOCITY_CGS);
        let dc = DC_R0 * (REF_AREA_CM2 / area).powf(DC_EXPONENT);
        let ac = AC_R0 * if AC_EXPONENT == 1.0 { REF_AREA_CM2 / area } else { (REF_AREA_CM2 / area).powf(AC_EXPONENT) } * AC_FREQUENCY_HZ.sqrt();
        r = if dc > ac { 0.5 * length * dc } else { 0.5 * length * ac };
    }
    let (mut alpha, mut wall) = (0.0, [0.0; 3]);
    if soft_walls && i != tube::LOWER_GLOTTIS_SECTION && i != tube::UPPER_GLOTTIS_SECTION {
        let mut surface = if sinus { 4.0 * PI * ((3.0 * volume) / (4.0 * PI)).powf(2.0 / 3.0) } else { circ * length };
        if surface < MIN_AREA_CM2 {
            surface = MIN_AREA_CM2;
        }
        let rw = WALL_DAMPING_PER_UNIT_AREA_CGS / surface;
        let lw = WALL_MASS_PER_UNIT_AREA_CGS / surface;
        let cw = surface / WALL_STIFFNESS_PER_UNIT_AREA_CGS;
        let current = lw / (dt * dt * THETA * THETA) + rw / (dt * THETA);
        alpha = 1.0 / (current + 1.0 / cw);
        wall = [current, lw * (THETA1 / THETA + 1.0) / (dt * THETA) + rw * (THETA1 / THETA), lw];
    }
    SectionCoefficients { l, r, alpha, e: dt * THETA / (c + alpha), wall }
}

/**
    The radiation's resistance and inductance at an opening of `area` (cm^2): a piston's (for its tests and the passive
    core's radiation laws: acoustics/radiation.json's `piston`). */
pub fn radiation_at(area: f64) -> (f64, f64) {
    radiation(area)
}

/// The radiation's resistance and inductance at an opening of `area` (cm^2): a piston's.
fn radiation(area: f64) -> (f64, f64) {
    ((128.0 * AMBIENT_DENSITY_CGS * SOUND_VELOCITY_CGS) / (9.0 * PI * PI * area), (8.0 * AMBIENT_DENSITY_CGS) / (3.0 * PI * (area * PI).sqrt()))
}


/// Sondhi's (1983) junction inductance between two sections, an inner length correction.
fn junction_inductance(a1: f64, a2: f64) -> f64 {
    let a1 = a1.max(MIN_AREA_CM2);
    let a2 = a2.max(MIN_AREA_CM2);
    let (a, b) = if a1 > a2 { ((a1 / PI).sqrt(), (a2 / PI).sqrt()) } else { ((a2 / PI).sqrt(), (a1 / PI).sqrt()) };
    let h = 1.0 - b / a;
    8.0 * AMBIENT_DENSITY_CGS * h / (3.0 * PI * PI * b)
}

#[cfg(test)]
mod tests {
    use super::*;
    use musebots_registry::units::DB_AMPLITUDE;

    /** A duct from the pharynx to the lips of the radii given (cm) by the way from its beginning (cm), its teeth where they stand: how much a jet out of the section at `from` has room to give back. */
    fn room_for(art: Articulator, radius: impl Fn(f64) -> f64, teeth_cm: f64, from: usize) -> f64 {
        const LONG_CM: f64 = 0.4;
        let mut tds = TdsModel::new();
        for (k, s) in tds.ts[tube::FIRST_PHARYNX_SECTION..=tube::LAST_MOUTH_SECTION].iter_mut().enumerate() {
            (s.pos, s.length) = (LONG_CM * k as f64, LONG_CM);
            s.area = PI * radius(s.pos).powi(2);
        }
        tds.ts[tube::FIRST_PHARYNX_SECTION + from].articulator = art;
        tds.teeth_position = teeth_cm;
        tds.room(tube::FIRST_PHARYNX_SECTION + from)
    }

    #[test]
    fn a_lip_passage_keeps_its_outlet_as_its_section_crosses_the_teeth() {
        let radius = |x: f64| if x < 4.1 { 0.17 } else { 0.56 };
        let lips = |teeth| room_for(Articulator::LowerLip, radius, teeth, 10);
        assert_eq!(lips(4.39999), lips(4.40001));
        assert!(lips(4.40001) > room_for(Articulator::Tongue, radius, 4.40001, 10));
    }

    /** A hiss's jet half a centimetre from the teeth has next to no room; a duct widening within seven degrees gives most of it; one that narrows, or that comes back to the jet's own width, all of it. */
    #[test]
    fn a_jet_gives_back_what_it_has_room_for() {
        fn room(radius: impl Fn(f64) -> f64, teeth_cm: f64, from: usize) -> f64 {
            room_for(Articulator::Tongue, radius, teeth_cm, from)
        }
        let hiss = |x: f64| if x < 4.1 { 0.17 } else { 0.56 };
        let at_teeth = room(hiss, 4.9, 10);
        assert!(at_teeth > 0.05 && at_teeth < 0.2, "{at_teeth}");
        assert!(room(hiss, 9.0, 10) > 2.0 * at_teeth);
        let slow = room(|x| 0.3 + 7f64.to_radians().tan() * x, 12.0, 0);
        assert!(slow > 0.9 && slow < 1.0, "{slow}");
        assert_eq!(room(|x| 1.0 - 0.05 * x, 12.0, 3), 1.0);
        assert_eq!(room(|x| if (4.1..6.0).contains(&x) { 0.5 } else { 0.17 }, 12.0, 10), 1.0);
    }

    /** What is drawn in is a jet of its own, one for each of the mouth's three and for no other. */
    #[test]
    fn each_passage_of_the_mouth_draws_in_a_jet_of_its_own() {
        let within: Vec<usize> = (0..JET_KINDS).filter_map(drawn_in).collect();
        assert_eq!(within, (0..JET_KINDS).filter(|kind| draws_in(*kind)).collect::<Vec<_>>());
        assert_eq!(within.len(), [TONGUE_JET, SECOND_TONGUE_JET, LIPS_JET].len());
        assert!(![GLOTTIS_JET, VELIC_JET, GLOTTIS_WALL_JET].iter().any(|kind| within.contains(kind)));
    }

    /** A jet of the tongue's goes on to the teeth where nothing stands before them; as a second passage shuts before them, or on them,
    it is stopped behind that, over the mouth's width there and not that passage's, and never goes on through it. */
    #[test]
    fn a_jet_is_stopped_by_the_next_passage_before_the_teeth() {
        const LONG_CM: f64 = 0.4;
        const WIDE_CM2: f64 = 3.0;
        const BACK: usize = tube::FIRST_MOUTH_SECTION + 6;
        const TEETH: usize = tube::FIRST_MOUTH_SECTION + 20;
        let thrown = |front: usize, by: Articulator, front_cm2: f64| {
            let mut tds = TdsModel::new();
            (tds.options.jet_sources, tds.options.hisses) = (true, Some(HissLaw::default()));
            for (k, s) in tds.ts[tube::FIRST_PHARYNX_SECTION..=tube::LAST_MOUTH_SECTION].iter_mut().enumerate() {
                (s.pos, s.length, s.area, s.shape, s.articulator) = (LONG_CM * k as f64, LONG_CM, WIDE_CM2, 1.0, Articulator::Tongue);
            }
            tds.ts[BACK].area = 0.2;
            (tds.ts[front].area, tds.ts[front].articulator) = (front_cm2, by);
            tds.teeth_position = tds.ts[TEETH].pos + HALF * LONG_CM;
            let mut k = TubeCoefficients::default();
            tds.constrictions(&mut k);
            let jet = k.constriction[..k.num_constrictions].iter().find(|jet| jet.narrowest == BACK).copied().unwrap();
            (jet.strikes[..jet.strike_count].iter().map(|&(at, share)| at as f64 * share).sum::<f64>(), jet.struck, jet.on_teeth)
        };
        let middle = |section: usize| section as f64 + HALF;
        for (front, by) in [(TEETH - 5, Articulator::Tongue), (TEETH, Articulator::LowerLip)] {
            let (open, half, shut) = (thrown(front, by, WIDE_CM2), thrown(front, by, 0.3), thrown(front, by, 0.02));
            assert!((open.0 - middle(TEETH)).abs() < 1e-6, "{open:?}: not at the teeth, {}", middle(TEETH));
            assert!(shut.0 - middle(front) <= 0.05 * (middle(TEETH) - middle(front)) && shut.1 > 0.8 * WIDE_CM2 && shut.2 > 0.0, "{shut:?}: not at the passage at {front}");
            assert!(shut.0 < half.0 && half.0 < open.0, "{half:?} is not between {shut:?} and {open:?}");
        }
    }

    /** What a lip on the teeth leaves open hisses alike, to 2 dB, however open the lips are before it, and whether it is one of the tube's sections long or two: its force is within it, and pushes over it alone. */
    #[test]
    fn a_slot_on_the_teeth_pushes_over_itself_alone() {
        const LONG_CM: f64 = 0.25;
        const SLOT_CM2: f64 = 0.1;
        const TEETH: usize = tube::LAST_MOUTH_SECTION - 2;
        let struck = |long: usize, before_cm2: f64| {
            let mut tds = TdsModel::new();
            (tds.options.jet_sources, tds.options.hisses) = (true, Some(HissLaw::default()));
            for (k, s) in tds.ts[tube::FIRST_PHARYNX_SECTION..=tube::LAST_MOUTH_SECTION].iter_mut().enumerate() {
                (s.pos, s.length, s.area, s.shape, s.articulator) = (LONG_CM * k as f64, LONG_CM, 3.0, 1.0, Articulator::Tongue);
            }
            tds.ts[TEETH + 1..=tube::LAST_MOUTH_SECTION].iter_mut().for_each(|s| (s.area, s.articulator) = (before_cm2, Articulator::LowerLip));
            tds.ts[TEETH + 1 - long..=TEETH].iter_mut().for_each(|s| (s.area, s.articulator) = (SLOT_CM2, Articulator::LowerLip));
            tds.teeth_position = tds.ts[TEETH].pos + HALF * LONG_CM;
            let mut k = TubeCoefficients::default();
            tds.constrictions(&mut k);
            k.constriction[..k.num_constrictions].iter().find(|jet| jet.kind == LIPS_JET).unwrap().struck
        };
        for (long, before_cm2) in [(1, 0.4), (1, 1.5), (1, 3.0), (2, 0.4), (2, 1.5), (2, 3.0)] {
            let pushed = struck(long, before_cm2);
            let softer_db = DB_AMPLITUDE * (pushed / SLOT_CM2).log10();
            assert!((0.0..2.0).contains(&softer_db), "{long} long, {before_cm2} cm2 before it: pushes over {pushed}, {softer_db} dB softer");
        }
    }

    /** What is drawn in is stopped by a tongue whose back is shut, the less the farther behind; and hardly where the way behind is open. It is laid just behind the passage. */
    #[test]
    fn what_is_drawn_in_is_stopped_by_what_stands_behind() {
        const LONG_CM: f64 = 0.4;
        const WIDE_CM2: f64 = 0.6;
        const PASSAGE: usize = tube::FIRST_PHARYNX_SECTION + 20;
        let stopped = |back: usize, back_cm2: f64| {
            let mut tds = TdsModel::new();
            for (k, s) in tds.ts[tube::FIRST_PHARYNX_SECTION..=tube::LAST_MOUTH_SECTION].iter_mut().enumerate() {
                (s.pos, s.length, s.area) = (LONG_CM * k as f64, LONG_CM, WIDE_CM2);
            }
            tds.ts[PASSAGE].area = 0.05;
            tds.ts[back].area = back_cm2;
            let at = PASSAGE as i32;
            let begins = tds.ts[PASSAGE].pos;
            let c = Constriction { first_section: at, last_section: at, narrowest_section: at, begins: Some((begins, LONG_CM)), ..Constriction::default() };
            let behind = tds.behind(&c, (begins, LONG_CM), |x| Some((tube::FIRST_PHARYNX_SECTION + (x / LONG_CM) as usize, 1.0)));
            assert_eq!(behind.strikes[0], (PASSAGE - 1, 1.0));
            behind.stopped
        };
        let [near, far, open] = [stopped(PASSAGE - 4, MIN_AREA_CM2), stopped(PASSAGE - 12, MIN_AREA_CM2), stopped(PASSAGE - 4, 0.95 * WIDE_CM2)];
        assert!(near > far && far > 0.0 && near <= 1.0 && open < 0.1 * near, "{near} near, {far} far, {open} where it is open");
    }
}
