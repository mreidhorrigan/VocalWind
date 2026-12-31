/*
    VocalTractLab 2.4's "Triangular glottis" (TriangularGlottis.cpp; P. Birkholz, B. J. Kröger & C. Neuschaefer-Rube
    2011, "Synthesis of breathy, normal, and pressed phonation using a two-mass model with a triangular glottis",
    Interspeech 2011, 2681-2684, doi:10.21437/interspeech.2011-685): folds that the air moves, where the Geometric
    glottis lays each edge down as a cosine. Each fold is two masses on springs -- its lower edge and its upper -- joined
    by a spring; the pressures in the glottis push them, a contact spring and more damping meet them where the folds
    touch, and their tension follows the pitch asked (Q, on their masses, springs, length and thickness). The glottis is
    a triangle: the folds meet at the front and stand `rest` apart at the vocal processes, so that as a mass swings in
    they close from the front backward and open from the back forward, gradually, the more so the further apart they
    rest -- pressed (rest under nothing, the folds parallel), normal, breathy -- with the chink between the arytenoids
    beside them. Each expression in the C++'s order.

    Why it is here (19 November 2026; aim for physical accuracy first and use noise as an approximation only
    where computational limits require it): a glottis laid down by a formula repeats itself
    exactly, and where its folds part and meet along their whole length at once its flow's pulse begins and ends with
    corners of like strength, which cancel at regular places up its spectrum -- the tenor's [a] at C4 without its fourth
    harmonic, 28 dB under its third (research/VOCALWIND_BREATH.md). Folds moved by the air close as their own physics
    has it, are pushed about by whatever the flow and the tract do to the pressures on them, and stand open or closed
    by how far apart they rest: `Glottis2025::masses`, asked of the engine by `masses=1` (vtl-stream), and stepped
    centred, as the singer's tools ask them, by `masses=centred` (`step_centred`). */
use super::constants::{AMBIENT_DENSITY_CGS, PI};
use super::pace::Pace;
use super::passive::{viscous_per_length, GlottisAir, GlottisStep};
use super::plate::{Plate, PlateAir, Stored};
use super::section::{Basis, Layer, Lumped, Modal, Own, Section, SECTION_DAMPING_RATIOS, SECTION_LEAST_THINNED, SECTION_STRAIN_STEP, SECTION_THINNED_STEP, SECTION_THINNING_ROUNDS};
use super::tds::MIN_AREA_CM2;
use super::wedge::WEDGE_SLANT;
use crate::xml::Node;
use std::sync::OnceLock;
use musebots_registry::arithmetic::{PAIR, QUADRUPLE, TRIPLE, TWO};

pub mod bilateral;
pub mod exposure;
pub mod longitudinal;
mod folds;
mod wedged;
pub use folds::Folds;

pub const REST_LENGTH: usize = 0;
pub const REST_THICKNESS_1: usize = 1;
pub const REST_THICKNESS_2: usize = 2;
pub const MASS_1: usize = 3;
pub const MASS_2: usize = 4;
pub const DAMPING_RATIO_1: usize = 5;
pub const DAMPING_RATIO_2: usize = 6;
pub const SPRING_K_1: usize = 7;
pub const SPRING_K_2: usize = 8;
pub const CONTACT_SPRING_K_1: usize = 9;
pub const CONTACT_SPRING_K_2: usize = 10;
pub const COUPLING_SPRING_K: usize = 11;
pub const INLET_LENGTH: usize = 12;
pub const OUTLET_LENGTH: usize = 13;
pub const NATURAL_F0: usize = 14;
pub const F0_DIV_Q: usize = 15;
pub const NUM_STATIC_PARAMS: usize = 16;

/*
    (The model's numbers, each with what it is and where it comes from, in acoustics/tract.json's `folds`: its sixteen
    static parameters TRIANGULAR_CORD_LENGTH_CM to TRIANGULAR_F0_DIV_Q_HZ; TRIANGULAR_CLOSED_DAMPING; the C++'s guards
    TRIANGULAR_LEAST_Q, TRIANGULAR_LEAST_F0_DIV_Q_HZ, TRIANGULAR_EPSILON; its own flutter TRIANGULAR_OWN_FLUTTER_PERCENT
    and Klatt's three sinusoids KLATT_FLUTTER_1_HZ to KLATT_FLUTTER_3_HZ; its controls' ranges TRIANGULAR_MOST_PRESSURE_DPA,
    TRIANGULAR_LEAST_CHINK_CM2, TRIANGULAR_MOST_CHINK_CM2; and where they rest, TRIANGULAR_NEUTRAL_F0_HZ to
    TRIANGULAR_NEUTRAL_CHINK_CM2. VocalWind's own, in its `foldsPitch`: how their cycles are read, CYCLE_MEAN_CYCLES to
    CYCLE_MOST_OCTAVES, and how the hold moves the pitch told, PITCH_HOLD_GAIN to PITCH_HOLD_MOST_CENTS.) */
include!(concat!(env!("OUT_DIR"), "/tract-v24-masses.rs"));

/**
    The geometric glottis's measure of flutter: its control's percent p puts p/FLUTTER_MEASURE of a percent of F0 on
    each of the three sinusoids (Glottis2025's incTime); and a percent's hundred. */
pub const FLUTTER_MEASURE: f64 = 50.0;
pub const PERCENT: f64 = 100.0;
/// An octave's cents; and the share of a swing, peak to trough about its mean, that lies under it.
pub const OCTAVE_CENTS: f64 = 1200.0;
const UNDER_ITS_MEAN: f64 = 0.5;

/**
    The model's own static parameters, as TriangularGlottis.cpp gives them (cm, g, dyn/cm, Hz): the cords' length, the
    lower and upper masses' thickness, mass, damping ratio, spring, contact spring, the spring between them, the inlet's
    and the outlet's lengths, and the pitch at a tension of one with the pitch a unit of tension adds. */
pub const OWN_STATICS: [f64; NUM_STATIC_PARAMS] = [
    TRIANGULAR_CORD_LENGTH_CM,
    TRIANGULAR_LOWER_THICKNESS_CM,
    TRIANGULAR_UPPER_THICKNESS_CM,
    TRIANGULAR_LOWER_MASS_G,
    TRIANGULAR_UPPER_MASS_G,
    TRIANGULAR_LOWER_DAMPING_RATIO,
    TRIANGULAR_UPPER_DAMPING_RATIO,
    TRIANGULAR_LOWER_SPRING_K,
    TRIANGULAR_UPPER_SPRING_K,
    TRIANGULAR_LOWER_CONTACT_SPRING_K,
    TRIANGULAR_UPPER_CONTACT_SPRING_K,
    TRIANGULAR_COUPLING_SPRING_K,
    TRIANGULAR_INLET_LENGTH_CM,
    TRIANGULAR_OUTLET_LENGTH_CM,
    TRIANGULAR_NATURAL_F0_HZ,
    TRIANGULAR_F0_DIV_Q_HZ,
];
/// Their names in a speaker file, by index.
pub const NAMES: [&str; NUM_STATIC_PARAMS] = [
    "Cord length",
    "L. rest thickness",
    "U. rest thickness",
    "L. rest mass",
    "U. rest mass",
    "L. damping ratio",
    "U. damping ratio",
    "L. spring k",
    "U. spring k",
    "L. contact spring k",
    "U. contact spring k",
    "Coupling spring k",
    "Inlet length",
    "Outlet length",
    "Natural F0",
    "dF0/dQ",
];
/// Klatt's flutter, its three sinusoids (Hz), as both glottises have them.
pub const FLUTTER_HZ: [f64; 3] = [KLATT_FLUTTER_1_HZ, KLATT_FLUTTER_2_HZ, KLATT_FLUTTER_3_HZ];
/// The pressures traced beside the folds (`traced_dpa`): below them and above.
pub const TRACED_SIDES: usize = 2;
/**
    What the folds' control gives a trace (`traced`): the pitch told, the map's and the hold's cents, the strain asked,
    stood at and its speed, and the pressures below the folds and above. */
pub const TRACED_VALUES: usize = 8;

/// The folds' open and closed parts, each for the lower and the upper mass (getOpenCloseDimensions).
#[derive(Clone, Copy, Debug, Default)]
pub struct Parts {
    pub open_length: [f64; 2],
    pub contact_length: [f64; 2],
    pub mean_open_width: [f64; 2],
    pub mean_contact_z: [f64; 2],
}

/**
    The glottis's two tube sections as the masses stand (calcGeometry, getTubeData): their lengths (each mass's
    thickness, cm), their areas with the chink's (cm2), the cords' length (cm) and the parts they are in; the openings
    the air enters and leaves the glottis by, at its lower margin and its upper, and its least opening anywhere (cm2,
    the chink's with them): the sections' areas and the lesser of them where each section is even; on the plate
    (`Laid::plate`), where a section's area is its region's harmonic mean -- what the core's inertance takes, and its
    trace -- its margins' openings and its narrowest height's, which may lie within it. The jets' noise reads the
    least and the upper margin, their turbulence's exits the margins. */
#[derive(Clone, Copy, Debug, Default)]
pub struct Geometry {
    pub lengths: [f64; 2],
    pub areas: [f64; 2],
    pub cord_length: f64,
    pub parts: Parts,
    pub openings: [f64; 2],
    pub least: f64,
    pub rear_at_least: f64,
}

impl Geometry {
    /** Express the hydraulic diameter as twice area over an
    equivalent slit length. In a rear triangle of altitude L and
    area A the half perimeter is A/L + hypot(L,A/L). For simultaneous
    openings assume equal speeds and use the flow-weighted diameter.
    The moving part retains the long-slit approximation. */
    pub(super) fn jet_span(&self, rear_cm: Option<f64>) -> f64 {
        let Some(length) = rear_cm else { return self.cord_length };
        let area = self.least;
        let rear = self.rear_at_least.min(area);
        if area <= MIN_AREA_CM2 || rear <= 0. { return self.cord_length }
        let half = rear / length;
        let perimeter_half = half + length.hypot(half);
        let front = area - rear;
        area * area / (front * front / self.cord_length + rear * rear / perimeter_half)
    }

    /// Whether the folds stand apart on both edges, the flow through more than the chink.
    pub fn apart(&self) -> bool {
        self.parts.open_length[0] > 0.0 && self.parts.open_length[1] > 0.0
    }

    /**
        The folds' contact area (cm^2): each mass's length in contact times its thickness, summed (Derived::contact_cm2):
        what an electroglottograph reads, whatever gap stands behind (`apart` counts a gap behind folds met in front as
        open, as the flow does). */
    pub fn contact_area(&self) -> f64 {
        self.parts.contact_length[0] * self.lengths[0] + self.parts.contact_length[1] * self.lengths[1]
    }
}

/**
    `flutter_fixed`: The flutter fixed, as 2.4's own is (TRIANGULAR_OWN_FLUTTER_PERCENT, its parity's), in place of the glottis's control:
    between two frames a constant control is interpolated, which is not always that constant to the last bit.
    None: the control, as a phrase asks it.

    `centred`: Stepped centred (`step_centred`), where set: the acoustics take the glottis as it stands at the middle of
    their step, and the masses the pressures at the instant their step is taken about, so that each is a step's
    half behind the other no more -- in place of 2.4's own stepping (`step`), whose lags and one-sided springs and
    damping put an error in the sound the size of the step itself (research/VOCALWIND_DEEPER_MODELS.md, 1.5).

    `pressures_before`: The pressures about the folds at the middle of the last step (dPa), where stepped centred: their mean with the
    next step's middle's is the pressure at the instant between.

    `before`: Each mass's displacement from its rest (cm; lower, upper): the last step's, and this one's.

    `steps`: The steps taken: its time is their count times the step, as the C++ has it (`pos`).

    `reader`: Their own cycles, read as they go.

    `hold`: The pitch held, where set (vtl-stream pitchhold=1): the pitch their tension law is told moved from the pitch
    asked by what their own cycles call for. None: told the pitch asked, as VocalTractLab tells it.

    `map`: The pitch their tension law is told, measured for their body, where set (vtl-stream pitchmap=): the cents over
    the pitch asked at which they sounded it, at the lung pressure (`lung_dpa`). None: no cents but the hold's.

    `lung_dpa`: The lung pressure the glottis is given now (dPa), at which the map is read.

    `traced_dpa`: The pressures under and over the folds as the glottis gave them last (dPa): what a trace reads (`traced`).

    `register`: The register the glottis is given now (Glottis2025's REGISTER: 0 chest, 1 falsetto and head voice), by which
    the law from measured larynges lays the thyroarytenoid's activity (MeasuredLaw::at_register); 2.4's law reads
    none of it.

    `following` marks an explicit moving reference for the pitch hold. A held or approached target uses
    the entire correction implied by the strain reached.

    `vowel`: The vowel being sung now, as the map reads it (`VowelSung`, the live voice's from its score: none given, its
    vowels' mean).

    `asked_hz`: The pitch the glottis is asked now (Hz, its control before the flutter, the map and the hold), at which the
    law from measured larynges reads each note's muscles where they are laid (MeasuredLaw::at_note); 2.4's law
    reads none of it.

    `modal_rest`: The rest displacements of the speaker's modal shape (cm; the lower mass's, the upper's): with each note's
    muscles laid the folds rest where the law's posture has them, and what the controls ask beyond the modal
    shape -- a breathy line's gap, a consonant's opening -- is added to it (`rested`).

    `measured`: The tension law from measured larynges in 2.4's place (vtl-stream tension=measured). None: 2.4's, to the bit.

    `body_before`: With that law's body laid: the body's displacement from its rest (cm), the last step's and this one's.

    `paper_contact`: With that law's body laid: the folds' contact as the paper's own model has it, where set (vtl-stream
    closure=paper; B. H. Story's LeTalker 1.22, calc_pressures.m and eom_3m.m) -- no contact spring and no damping
    added where they meet, each mass's closed part pressed by the mean of the pressures below and above the glottis
    (I. R. Titze 2002, doi:10.1121/1.1417526), the masses free to pass the midline. Else 2.4's contact.

    `met`: With that law's body laid: the most each mass's closed part has been pressed with since last taken (dPa; the
    lower's, the upper's) -- its contact's force over the closed part's area, or the paper's pressure there -- to be
    held to what folds are measured to meet at, 0.5 to 1 of the pressure below them (research/
    VOCALWIND_DEEPER_MODELS.md 1.10, *What folds are measured to meet at*). Read and cleared by `take_met`.

    `exact`: Stepped as one body with the air (`step_exchange`; vtl-stream masses=exact), where set: what the folds gain the
    air loses, to rounding, in place of `step_centred`'s pressures taken from the edge's own terms.

    `wave`: With `exact`: the last film between the folds laid by the wave law, where set (by default: the better law),
    else by the film's designed area (vtl-stream film=area) -- each section's displaced air a plug only as far as
    it leaves the folds' own opening no faster than their contact is measured to travel (`Laid::glottal`;
    research/VOCALWIND_DEEPER_MODELS.md, 1.10, *The wave law*).

    `escape`: With `wave`: the squeezed air's own inertia laid too, by the wave law's share (vtl-stream inertia=escape), and
    laid again each step passively -- the air that leaves the plug as its share falls takes its momentum and its
    energy out by the opening's flank, the air that joins it as its share rises joins it from rest (`step_exchange`;
    research/VOCALWIND_DEEPER_MODELS.md, 1.10, *The wave law*). Off by default, the inferior today: M01's 120 Hz
    unsteady with it. The joining is booked across the step's forces, so a step may give a little energy (`escaped`
    under nothing: at most 4e-4 of the energy's peak, measured); joined before them it would be passive.

    `plate`: With `wave` and without `escape`: the glottis's air on the paper's plate (by default; src/v24/plate.rs), one
    straight medial surface through the two masses, each at the middle of its region, where the two steps lay each
    mass's section even (vtl-stream medial=steps; `Laid::glottal`; research/VOCALWIND_DEEPER_MODELS.md 1.6, *Its
    design*).

    `moved`: With `exact`: each mass's last move (cm, this step's place less the last's, kept as solved), the place its
    glottis was last laid at (the middle of that move), and what the last step kept for the next (`Kept`).

    `modes`: The folds' own modes as the last step of the exchange left them, where the law lumps the folds from their
    section (`Moded`).

    `unsettled`: With `exact`: the steps whose move was not found within its rounds (EXCHANGE_MOST_ROUNDS), since at rest. A
    step's books are of the move it took; one not found leaves its equation unmet, and is counted.

    `pressed`: With `exact`: the most the air has pushed each mass's walls with since at rest, its push over their area (dPa;
    the lower's, the upper's) -- the pressure below or above, the moving air's and the losses', the squeezed air's
    among them -- to be held to what folds are measured to meet at (research/VOCALWIND_DEEPER_MODELS.md, 1.10).

    `cushioned`: With `exact`: of that, the most beyond the pressure each mass's walls face (dPa; the lower's, the upper's): the
    moving and the squeezed air's push and the losses', a cushion where it is over nothing.

    `paced`: With the law from measured larynges, where set (vtl-stream posture=paced, the default with a law): the folds'
    posture a state of their own (`stood`), moved each step toward the law's at the note's pitch told, its strain
    no faster than their muscles move it -- shortened at most at the thyroarytenoid's greatest speed, lengthened at
    the cricothyroid's (LAW_SHORTENING_PER_S, LAW_LENGTHENING_PER_S, with why) -- and every number of theirs read
    at it: one posture of one body. The flutter is laid on their own frequency (`flutter`), their masses and
    stiffnesses scaled together as 2.4's tension scales them, not read backwards through the law. Unset
    (posture=instant), the law's at once, its flutter through it, as built before. The law is read backwards, from
    a pitch to the strain that sounds it, and no muscle is in that reading: where the measured cover hangs slack its
    lowest own frequency hardly moves with its length, and the law laid 15 % of the folds' length in under a
    millisecond for 1.4 cents of the pitch told, a click, and swung it so with every flutter across that band
    (research/VOCALWIND_SPEAKING.md 17, *The model's clicks*). And no muscle stops what it moves at once: the
    speed their strain moves at is made and unmade at the muscles' own rates (`pace`, src/v24/pace.rs).

    `stood`: With `paced`: the posture the folds stand at -- their strain and the thyroarytenoid's and the lateral
    cricoarytenoid's activities -- None before their first step.

    `pace`: With `paced`: their strain as their muscles move it -- where it stands, as `stood` has it, and at what speed --
    None before their first step.

    `flutter`: With `paced`: the step's flutter, the pitch told with it over the note's: their masses over it and their
    stiffnesses times it.

    `standing`: With the law's section as measured (MeasuredLaw::with_its_section_as_measured): every motion of theirs as
    the last step left it (wedged::Standing); `now`, `before`, `moved` and `middle` are then their face's at the
    two margins of their thickness. */
#[derive(Clone, Debug)]
pub struct Masses {
    pub statics: [f64; NUM_STATIC_PARAMS],
    pub flutter_fixed: Option<f64>,
    pub centred: bool,
    pub pressures_before: Option<[f64; 4]>,
    before: [f64; 2],
    now: [f64; 2],
    steps: u64,
    pub reader: CycleReader,
    pub hold: Option<PitchHold>,
    pub map: Option<PitchMap>,
    pub lung_dpa: f64,
    pub traced_dpa: [f64; TRACED_SIDES],
    pub register: f64,
    pub vowel: VowelSung,
    pub(crate) following: bool,
    pub asked_hz: f64,
    pub modal_rest: [f64; 2],
    pub measured: Option<MeasuredLaw>,
    pub exposure: Option<Box<exposure::Exposure>>,
    pub cover_memory: Option<Box<longitudinal::CoverMemory>>,
    pub(super) bilateral: Option<Box<bilateral::Bilateral>>,
    pub posterior_taper: f64,
    pub(super) posterior_jet_cm: Option<f64>,
    body_before: f64,
    body_now: f64,
    pub paper_contact: bool,
    pub met: [f64; 2],
    pub exact: bool,
    pub wave: bool,
    pub escape: bool,
    pub plate: bool,
    moved: [f64; 2],
    middle: [f64; 2],
    kept: Option<Kept>,
    modes: Option<Moded>,
    pub unsettled: u64,
    pub newton_steps: u64,
    pub pressed: [f64; 2],
    pub cushioned: [f64; 2],
    pub paced: bool,
    pub(super) activation: Option<[[f64; PAIR]; QUADRUPLE]>,
    pub(super) edge: [f64; PAIR],
    stood: Option<(f64, f64, f64)>,
    pace: Option<Pace>,
    flutter: f64,
    standing: Option<Box<wedged::Standing>>,
}

/**
    The folds' numbers for one step of the exchange: the cords' length and each mass's thickness (cm), each mass (g),
    its spring and its contact's (dyn/cm), the spring between them, each mass's rest at the vocal processes (cm), the
    chink's area (cm2), and the inlet's and the outlet's lengths (cm); and with the wave law, the speed their contact
    travels at (`wave`, cm/s: EXCHANGE_CONTACT_WAVELENGTH_CM times the pitch told; nothing where the film's designed
    area is laid) and each mass's speed over the last step, by which each section's share of a plug is laid (`swing`,
    cm/s); and whether the squeezed air's own inertia is laid by that share (`escape`), and whether the glottis's air
    is laid on the paper's plate (`plate`: `rest` then the law's at the lower margin and at the upper).

    `stiffening`: How each mass's spring to the wall stiffens as it is deflected (1/cm2): its force k x (1 + this x^2), as
    measured on excised folds (LAW_SPRING_STIFFENING_PER_CM2), where the law lumps the folds from their section's
    modes; nothing else.

    `stiffens`: The springs that stiffening scales with (dyn/cm, one fold's): each mass's spring to the wall -- `spring`
    itself, but where the folds are stepped on their modes (`Masses::modal_by_tension`), whose springs are the
    modes' and not the two points', the two points' as the law lumps them.

    `body`: The law's body under the cover, where it lays one (`LaidBody`): `spring` is then each cover mass's spring
    to the body, not to the wall. */
#[derive(Clone, Copy, Debug)]
struct Laid {
    cord: f64,
    thickness: [f64; 2],
    mass: [f64; 2],
    spring: [f64; 2],
    contact: [f64; 2],
    coupling: f64,
    stiffening: f64,
    stiffens: [f64; 2],
    rest: [f64; 2],
    chink: f64,
    inlet: f64,
    outlet: f64,
    wave: f64,
    swing: [f64; 2],
    escape: bool,
    plate: bool,
    body: Option<LaidBody>,
}

/**
    The body under the cover as a step of the exchange lays it (the paper's third mass, `MeasuredLaw::body`): one
    fold's body's mass (g) and its spring to the wall (dyn/cm), and each cover mass's fibres' own spring to the wall
    where they are strung between the cartilages (none else). */
#[derive(Clone, Copy, Debug)]
struct LaidBody {
    mass: f64,
    spring: f64,
    strung: [f64; 2],
}

/**
    What a step of the exchange keeps for the next: its numbers; the glottis's air as it laid it, at the middle of its
    move; the volumes the folds' walls bound at its end and at the end of the step before it (cm3; from the node below,
    from the node above); and the folds' energy at its end (erg), their masses' with the squeezed air's and their
    springs' and contact's. */
#[derive(Clone, Copy, Debug)]
struct Kept {
    laid: Laid,
    air: Glottal,
    ends: [[f64; 2]; 2],
    energy: f64,
}

/**
    The folds' own modes where a step of the exchange left them (the law's, lumped from its section:
    `MeasuredLaw::modal_at`): each family's modes' numbers as that step laid them, the flutter on them, and each
    mode's part of its family's coordinate of the face (cm, one fold's) at the step's end and a step before -- the
    family moving alike first, then the rocking one. */
#[derive(Clone, Debug)]
struct Moded {
    laid: Modal,
    now: [Vec<f64>; 2],
    before: [Vec<f64>; 2],
}

impl Moded {
    /**
        The modes at rest as `laid` lays them, where the face's two coordinates stand (`coordinates`, cm: its mean
        and its slope): each mode's part what a standing push would give it, its share over its square frequency of
        its family's. */
    fn still(laid: &Modal, coordinates: [f64; 2]) -> Moded {
        let places = |family: &[Own], coordinate: f64| -> Vec<f64> {
            let yields = |m: &Own| if m.square > 0.0 { m.share / m.square } else { 0.0 };
            let whole: f64 = family.iter().map(yields).sum();
            family.iter().map(|m| if whole > 0.0 { coordinate * yields(m) / whole } else { 0.0 }).collect()
        };
        let now = [places(&laid.together, coordinates[0]), places(&laid.rocking, coordinates[1])];
        Moded { laid: laid.clone(), before: now.clone(), now }
    }
}

/**
    What a step of the folds' modes books, both folds' (erg): what their damping took on their whole moves
    (`lost`); their energy at their speeds and the middles of their moves (`swung`); and the muscles' work on them --
    their stiffnesses laid again where they stood (`relaid`), their masses at the momentum held (`reweighed`: what
    the folds gave up by it, as the masses' own is booked). */
#[derive(Clone, Copy, Debug, Default)]
struct Booked {
    lost: f64,
    swung: f64,
    relaid: f64,
    reweighed: f64,
}

/**
    One family's modes condensed onto its coordinate of the face over a step `dt` of the exchange. Each mode is a
    linear oscillator on the coordinate, stepped as the masses are: both folds' momentum's change over the step is
    its spring's push on the mean of its two middles, its damping's on its whole move, and the force on the
    coordinate by its share --
      (2 / dt + dt lambda / 2 + 2 zeta omega) moved = 2 (c / c_was) last / dt - 2 dt lambda a + dt lambda last / 2
                                                      - 2 zeta omega last + c dt F
    for a mode of share c (its mass inverted; c_was as the last step laid it, its momentum kept), square frequency
    lambda and damping ratio zeta, a its part of the coordinate and `last` its last move. The coordinate's move is
    its modes' moves' sum, so the family answers it by one stiffness over the step -- 1 over the sum of c over each
    mode's left side (`stiffness`) -- less what its modes move unforced (`unforced`: the sum of each mode's right
    side without F over its left). Each mode's two sides are kept (`sides`) for its own move once the coordinate's
    stands. */
struct Condensed {
    stiffness: f64,
    unforced: f64,
    sides: Vec<[f64; 2]>,
}

impl Condensed {
    fn of(own: &[Own], was: &[Own], now: &[f64], before: &[f64], dt: f64) -> Condensed {
        let (mut yields, mut unforced) = (0.0, 0.0);
        let sides: Vec<[f64; 2]> = own
            .iter()
            .enumerate()
            .map(|(j, mode)| {
                let (omega, last) = (mode.square.max(0.0).sqrt(), now[j] - before[j]);
                let resisted = 2.0 * mode.damping * omega;
                let carried = if was[j].share > 0.0 { mode.share / was[j].share } else { 1.0 };
                let left = BOTH_FOLDS / dt + HALF * dt * mode.square + resisted;
                let right = BOTH_FOLDS * carried * last / dt - BOTH_FOLDS * dt * mode.square * now[j] + HALF * dt * mode.square * last - resisted * last;
                yields += mode.share / left;
                unforced += right / left;
                [right, left]
            })
            .collect();
        Condensed { stiffness: if yields > 0.0 { 1.0 / yields } else { 0.0 }, unforced, sides }
    }

    /**
        Each mode's own move once its coordinate's stands (`coordinate`, cm over the step): the force on the
        coordinate is what the family answers that move by, and each mode moves by its two sides with its share of
        that force. Its place then and a step before are written over `now` and `before`, and its books added to
        `books`: with v its speed over the step and `place` the middle of its move, both folds' energy
        (v2 + lambda place2) / c; lost, 2 zeta omega / c times its whole move's square over 2 dt; and where the muscles
        laid it again (`was`, the last step's numbers), its spring's change at the last middle and its mass's at the
        momentum held. */
    fn moved(&self, own: &[Own], was: &[Own], now: &mut [f64], before: &mut [f64], coordinate: f64, dt: f64, books: &mut Booked) {
        let pushed = self.stiffness * (coordinate - self.unforced);
        for (j, mode) in own.iter().enumerate() {
            let [right, left] = self.sides[j];
            let (stood, last) = (now[j], now[j] - before[j]);
            let moved = (right + mode.share * pushed) / left;
            (before[j], now[j]) = (stood, stood + moved);
            if mode.share <= 0.0 {
                continue;
            }
            let (whole, speed, held, place, middle) = (moved + last, moved / dt, last / dt, stood + MIDDLE_OF_A_STEP * moved, stood - MIDDLE_OF_A_STEP * last);
            books.lost += 2.0 * mode.damping * mode.square.max(0.0).sqrt() / mode.share * whole * whole / (2.0 * dt);
            books.swung += (speed * speed + mode.square * place * place) / mode.share;
            if was[j].share > 0.0 {
                books.relaid += (mode.square / mode.share - was[j].square / was[j].share) * middle * middle;
                books.reweighed += (1.0 / mode.share - 1.0 / was[j].share) * held * speed;
            }
        }
    }
}

/**
    The glottis's air where the masses stand (the middle of a move): one over its edge's inertance, and each
    section's area as the passive core lays it (held to its least); and what the air carried through the sections
    gives the folds' own motion -- the flow each mass's speed sends from the node above to the node below through the
    edge's momentum (`transfer`, cm2: half a section's share of the edge's inertance times its volume's slope by its
    mass's place, the lower's one way and the upper's the other), and the squeezed air's mass on the two masses
    (`added`, g: the lower's, between them, the upper's); with how much of a plug each section's air is there
    (`film`: all of one over EXCHANGE_FILM_AREA_CM2 of the folds' own opening, none where they meet; with the wave
    law, the share of its displaced air that leaves that opening no faster than the contact travels). On the plate
    (`Laid::plate`), its loss pass there too (`plate`), each section's area the harmonic mean of its region's openings,
    so that the passive core's inertance is the plate's, and no transfer and no squeezed air's mass. */
#[derive(Clone, Copy, Debug)]
struct Glottal {
    contact: f64,
    light: f64,
    narrow: [f64; 2],
    film: [f64; 2],
    transfer: [f64; 2],
    added: [f64; 3],
    plate: Option<PlateAir>,
}

/**
    A step of the exchange, for the air and for the account: the glottis as laid at the middle of the folds' move (its
    two sections, the cords' length, the folds' parts there); the air they displaced over the step, from the node
    below and the node above (cm3); the glottis's edge's own step, made with theirs; and the books (erg) -- the folds'
    energy now, what their damping took, what the muscles gave the folds (their tension, rest and chink changed under
    them) and through them the air, what the air gave the folds, their own equation's residual, and what the edge's
    losses took beyond the air's side of them (the folds' walls' part); with the rounds the step took to settle. And with `Masses::escape`, what the squeezed air took as it was laid again (`escaped`: what left
    the plug by the opening's flank, what joining it from rest cost, and its part of the edge's momentum laid again). */
#[derive(Clone, Copy, Debug)]
pub struct Exchanged {
    pub geometry: Geometry,
    pub sunk: [f64; 2],
    pub edge: GlottisStep,
    pub energy: f64,
    pub initial: f64,
    pub lost: f64,
    pub muscles: [f64; 2],
    pub given: f64,
    pub residual: f64,
    pub beyond: f64,
    pub rounds: u32,
    pub escaped: f64,
}

/**
    One mass's open and closed parts at its rest and its swing (getOpenCloseDimensions, a mass at a time): its open
    length, its length in contact, its open part's mean width and where its closed part's middle lies. */
/*
    (Pressed together the folds are taken as parallel, else as a triangle.)

    (a glottis closed along its whole length, until found otherwise)

    (closed whole: as begun)

    (open at the back)

    (open at the front) */
fn part_of(cord_length: f64, rest: f64, rel: f64) -> [f64; 4] {
    let mut rest = rest;
    let back = rest + rel;
    let front = if rest < 0.0 { back } else { rel };
    let mut part = [0.0, cord_length, 0.0, 0.5 * cord_length];
    if back > 0.0 && front > 0.0 {
        part = [cord_length, 0.0, back + front, 0.0];
    } else if back <= 0.0 && front <= 0.0 {
    } else {
        if rest.abs() < TRIANGULAR_EPSILON {
            rest = TRIANGULAR_EPSILON;
        }
        let z_apex = cord_length * (1.0 + rel / rest);
        if (0.0..=cord_length).contains(&z_apex) {
            if back > 0.0 {
                part = [z_apex, cord_length - z_apex, back, 0.5 * (z_apex + cord_length)];
            } else {
                part = [cord_length - z_apex, z_apex, front, 0.5 * z_apex];
            }
        }
    }
    part
}

impl Laid {
    /**
        One mass's open area between the two folds at its swing `x` (cm2, the chink's with it), and its slope: twice
        its open length, the two folds' edges moving apart along it. */
    fn area(&self, i: usize, x: f64) -> (f64, f64) {
        let [open, _, width, _] = part_of(self.cord, self.rest[i], x);
        (open * width + self.chink, BOTH_FOLDS * open)
    }

    /**
        Which of its pieces a mass's open area is on at its swing `x`: shut along its whole length, open along a part
        of it, open along it all. On each the area is the swing's square at the most. */
    fn piece(&self, i: usize, x: f64) -> u8 {
        let open = part_of(self.cord, self.rest[i], x)[0];
        if open <= 0.0 {
            0
        } else if open < self.cord {
            1
        } else {
            2
        }
    }

    /**
        A volume's change over a mass's move from `from` to `to`, over the move (`moved`: the move as the masses'
        equation has it): `volume` gives the volume and its slope at a swing. Where the two swings are on one piece
        of the area the volume is a square at the most between them, and its change over the move is its slope at
        their middle exactly, without the rounding of a difference of volumes over a move of nanometres (a mass at
        its turn); across pieces, the difference over the move (`over_move`). */
    fn volume_between(&self, i: usize, volume: impl Fn(f64) -> (f64, f64), from: f64, to: f64, moved: f64) -> f64 {
        if self.piece(i, from) == self.piece(i, to) {
            volume(HALF * (from + to)).1
        } else {
            over_move(volume(from).0, volume(to).0, moved, || volume(HALF * (from + to)).1)
        }
    }

    /**
        One fold's contact's energy's change over a mass's move from `from` to `to`, over the move: on one piece of
        it exactly -- a cube's between two swings where a triangle's closed part runs to the front (a^2 + ab + b^2
        for a^3 - b^3 over a - b), a square's slope at their middle elsewhere -- and across pieces the difference
        over the move. */
    // (the pieces of `contact`: pressed, in contact or not; a triangle, open, closed to the front, closed whole)
    fn contact_between(&self, i: usize, from: f64, to: f64, moved: f64) -> f64 {
        let (rest, k) = (self.rest[i], self.contact[i]);
        let centre = HALF * (from + to);
        let piece = |x: f64| if rest < 0.0 { (rest + x < 0.0) as u8 } else if x >= 0.0 { 2 } else if x + rest <= 0.0 { 3 } else { 4 };
        match (piece(from), piece(to)) {
            (4, 4) => -HALF * k * A_THIRD * (from * from + from * to + to * to) / rest,
            (a, b) if a == b => self.contact(i, centre).1,
            _ => over_move(self.contact(i, from).0, self.contact(i, to).0, moved, || self.contact(i, centre).1),
        }
    }

    /**
        One fold's spring's stiffening's push on a mass over its move from `from` to `to` (dyn): the change of its
        potential, k eta x^4 / 4 (`stored`), over the move, exactly -- (a^2 + b^2)(a + b) / 4 of k eta for a^4 - b^4
        over 4 (a - b) -- as the contact's is its own potential's (`contact_between`), so that the folds' energy's
        account holds whatever their swing. */
    fn stiffened_between(&self, i: usize, from: f64, to: f64) -> f64 {
        A_QUARTER * self.stiffening * self.stiffens[i] * (from * from + to * to) * (from + to)
    }

    /// One section's volume at its mass's swing `x` (cm3) and its slope: its length times its area.
    fn section(&self, i: usize, x: f64) -> (f64, f64) {
        let (area, slope) = self.area(i, x);
        (self.thickness[i] * area, self.thickness[i] * slope)
    }

    /**
        The air mass `i`'s walls bound (cm3) and its slope, each mass's taken from its own side: the lower mass's
        section and its inlet's wedge from the node below, the upper's and its outlet's wedge from the node above. */
    fn walls(&self, i: usize, x: f64) -> (f64, f64) {
        let (volume, slope) = self.section(i, x);
        let wedge = self.cord * if i == 0 { self.inlet } else { self.outlet };
        (volume + wedge * x, slope + wedge)
    }

    /**
        Both nodes' volumes at the masses' places `x` (cm3; below, above). On the plate, each region's volume between
        the folds, which moves with both masses, and each wedge with its own mass, as the steps lay it. */
    fn volumes(&self, x: [f64; 2]) -> [f64; 2] {
        if self.plate {
            let volume = self.plate().stored(x).volume;
            return [volume[0] + self.cord * self.inlet * x[0], volume[1] + self.cord * self.outlet * x[1]];
        }
        [self.walls(0, x[0]).0, self.walls(1, x[1]).0]
    }

    /**
        The folds as the plate lays them (`plate`): the rest the law's at the lower margin and at the upper, each mass's
        contact spread over its region's depth. */
    fn plate(&self) -> Plate {
        Plate { cord: self.cord, thickness: self.thickness, rest: self.rest, chink: self.chink, contact: self.contact }
    }

    /**
        The glottis's air at the masses' places `y` (`Glottal`), from the air carried through its two sections: each
        a plug whose flow changes along it by what its walls displace, of inertance M_j = rho l_j / a_j. With U the
        flow between the sections and W_j each section's volume's rate, the air's energy is
          1/2 M_1 ((U + W_1/2)^2 + W_1^2/12) + 1/2 M_2 ((U - W_2/2)^2 + W_2^2/12),
        its momentum by U is M U + (M_1 W_1 - M_2 W_2)/2, and written by that momentum p, which the passive core's
        edge holds, p^2 / 2M + 1/2 W.(the squeezed air's mass).W: the flow through the edge p/M less the transfer.
          A plug of air is what a section holds while the folds stand apart. Within the last film between them
        (EXCHANGE_FILM_AREA_CM2: the air's inertia there under its viscosity) it is none, and the terms the plug's
        change along the section gives -- the W's -- are laid with each section's inertance held at the film's, and
        with each volume's slope fading with the folds' own opening under the film's: so that they are nothing where
        the folds meet, as pressed folds, taken parallel, do along their whole length at once. Their energy stays a
        square's: each such inertance is under the section's own.
          With the wave law (`wave`) the plug is what of the displaced air leaves the folds' own opening no faster than
        their contact travels. Real folds meet from the lower margin up, the contact travelling at the mucosal wave's
        speed, and a travelling wave's continuity carries the air ahead of the contact at that speed (Lehoux & Zhang
        2025: no cushion is seen before contact), where a section's flat faces would send all they displace along the
        section through a gap closing to nothing. So each section's share of a plug is laid by its mass's speed over
        the last step: of what its walls displace at that speed (its volume's slope times it), the part that leaves the
        opening no faster than the contact, and none where the folds meet; the rest leaves by the opening's still-open
        flank, outside the tract's one dimension, at some 1/2 rho (the contact's speed)^2 -- tens of dPa -- neglected,
        its volume still the node's. That share is the displaced air's in each loss's flow and in what the losses push
        the walls with. The squeezed air's own inertia -- its mass on the folds and its part of the edge's momentum --
        is left out under this law but with `escape`: within the share its energy is at the most rho (the contact's
        speed)^2 (each section's thickness times its opening, summed) / 6, under an erg at 120 and 196 Hz against the
        folds' own 35 to 45 on average; and laid by a share that moves with the masses' speeds it gives the folds energy
        from nothing each time the share is laid again at a held momentum (measured: research/VOCALWIND_DEEPER_MODELS.md,
        1.10, *The wave law*). With `escape` it is laid by the share, each section's displaced air within it, and laid
        again passively (`Masses::step_exchange`).
          On the plate (`plate`) the air's energy is the whole column's, of inertance rho times the integral of 1/a over
        the depth (`Plate::stored`), and its losses are laid along it (`Plate::air`): the edge's inertance, each
        region's share of a plug, and no transfer or squeezed air's mass, the escape law refused with it. */
    /*
        (none through a section whose folds meet: no plug passes there, whatever its walls displaced over
        the move -- its slope is nothing at its middle when the move takes it past where they meet) */
    fn glottal(&self, y: [f64; 2]) -> Glottal {
        if self.plate {
            let plate = self.plate();
            let stored = plate.stored(y);
            let air = plate.air(y, self.wave, self.swing);
            return Glottal { contact: stored.contact, light: light_of(&stored), narrow: std::array::from_fn(|i| self.thickness[i] / stored.inertance[i]), film: air.share, transfer: [0.0; 2], added: [0.0; 3], plate: Some(air) };
        }
        let part = |i: usize| {
            let (area, slope) = self.area(i, y[i]);
            let narrow = area.max(MIN_AREA_CM2);
            let own = (area - self.chink).max(0.0);
            let whole = AMBIENT_DENSITY_CGS * self.thickness[i] / narrow;
            let (film, plug, inertial) = if self.wave > 0.0 {
                let displaced = self.thickness[i] * slope * self.swing[i].abs();
                let share = if own <= 0.0 {
                    0.0
                } else if displaced > self.wave * own {
                    self.wave * own / displaced
                } else {
                    1.0
                };
                (share, whole, if self.escape { share } else { 0.0 })
            } else {
                let film = (own / EXCHANGE_FILM_AREA_CM2).min(1.0);
                (film, AMBIENT_DENSITY_CGS * self.thickness[i] / area.max(EXCHANGE_FILM_AREA_CM2), film)
            };
            (whole, narrow, plug, self.thickness[i] * slope * inertial, film)
        };
        let ((whole1, n1, m1, s1, film1), (whole2, n2, m2, s2, film2)) = (part(0), part(1));
        let light = 1.0 / (whole1 + whole2);
        let (f1, f2) = (m1 * light, m2 * light);
        Glottal {
            contact: 0.0,
            light,
            narrow: [n1, n2],
            film: [film1, film2],
            transfer: [HALF * f1 * s1, -HALF * f2 * s2],
            added: [m1 * s1 * s1 * (A_THIRD - A_QUARTER * f1), A_QUARTER * f1 * m2 * s1 * s2, m2 * s2 * s2 * (A_THIRD - A_QUARTER * f2)],
            plate: None,
        }
    }

    /**
        One fold's contact's energy at mass `i`'s swing `x` (erg) and its slope: the contact's spring spread along the
        cords, each part of their length pushed back by as far as it has passed the midline -- the potential whose
        slope is 2.4's contact force (its spring times the share of the length in contact times how far the closed
        part's middle has passed). A triangle's closed part runs from where its edge crosses the midline to the front;
        pressed, the whole length alike. */
    fn contact(&self, i: usize, x: f64) -> (f64, f64) {
        let (rest, k) = (self.rest[i], self.contact[i]);
        if rest < 0.0 {
            let past = (rest + x).min(0.0);
            return (HALF * k * past * past, k * past);
        }
        if x >= 0.0 {
            (0.0, 0.0)
        } else if x + rest <= 0.0 {
            let back = x + rest;
            (HALF * k * (back * back + back * x + x * x) * A_THIRD, k * (x + HALF * rest))
        } else {
            (-HALF * k * x * x * x * A_THIRD / rest, -HALF * k * x * x / rest)
        }
    }

    /**
        One fold's springs' and contact's energy at the masses' places `x` (erg), its body at `body` (cm from its
        rest; with the law's body laid: each cover mass's spring to it, its fibres' to the wall, the body's own). Its
        contact each mass's own (`contact`), or on the plate spread along the depth. */
    fn stored(&self, x: [f64; 2], body: f64) -> f64 {
        let springs = match self.body {
            Some(b) => {
                let from = [x[0] - body, x[1] - body];
                HALF * (self.spring[0] * from[0] * from[0] + self.spring[1] * from[1] * from[1] + b.strung[0] * x[0] * x[0] + b.strung[1] * x[1] * x[1] + b.spring * body * body)
            }
            None => (0..2).map(|i| x[i] * x[i] * (HALF * self.spring[i] + A_QUARTER * self.stiffening * self.stiffens[i] * x[i] * x[i])).sum(),
        };
        let sprung = springs + HALF * self.coupling * (x[0] - x[1]) * (x[0] - x[1]);
        if self.plate {
            return sprung + self.plate().stored(x).contact;
        }
        sprung + self.contact(0, x[0]).0 + self.contact(1, x[1]).0
    }

    /**
        The folds' energy (erg): both folds' masses' with the squeezed air's (`air`, as laid at the middle `x` of their
        moves) at the speeds `v`, both folds' bodies' at theirs, and both folds' springs' and contact's at `x` -- the
        body's speed and its place `body` (nothing without one). */
    fn energy(&self, air: &Glottal, v: [f64; 2], x: [f64; 2], body: [f64; 2]) -> f64 {
        HALF * ((BOTH_FOLDS * self.mass[0] + air.added[0]) * v[0] * v[0] + 2.0 * air.added[1] * v[0] * v[1] + (BOTH_FOLDS * self.mass[1] + air.added[2]) * v[1] * v[1])
            + self.body.map_or(0.0, |b| HALF * BOTH_FOLDS * b.mass * body[0] * body[0])
            + BOTH_FOLDS * self.stored(x, body[1])
    }
}

/**
    A loss on one of the glottis's edge's flows: its coefficient (dPa over (cm3/s)^2), what the walls add to the flow
    between the sections to make its flow (cm3/s), and the way that flow runs where the loss is awake -- up, toward the
    pharynx, or down. */
#[derive(Clone, Copy, Debug)]
struct Loss {
    c: f64,
    with: f64,
    up: bool,
}

impl Loss {
    /// Whether the loss is awake where the flow between the sections is `y`.
    #[inline(always)]
    fn awake(&self, y: f64) -> bool {
        if self.up {
            y + self.with > 0.0
        } else {
            y + self.with < 0.0
        }
    }
}

/**
    The glottis's edge's own step with the folds' walls moving (`Masses::step_exchange`): the flow y between the two
    sections at the step's middle, where
      lin y + sum over the losses of c L(y + with) = g,
    L(q) = q|q| where the flow q runs the loss's way and nothing where it runs the other: the edge's inertia over the
    step and its sections' viscous resistance (`lin`), and each join's loss on its own flow. Rising in y and of one
    quadratic between the losses' turns (y = -with): the piece its root lies in found by its values at the turns, and
    that piece's quadratic solved. */
/*
    (the piece: under the first turn at which the function is over nothing; past the last, where at none)

    (a place within it, by which of its losses are awake there)

    (the rising root in the piece. If rounding loses it at a turn, bracket by the turns and bisect. Beyond
    either extreme turn all active losses oppose the outward flow so g / lin bounds the root on that side.) */
fn middle_flow(lin: f64, losses: &[Loss], g: f64) -> f64 {
    let awake = Loss::awake;
    let f = |y: f64| lin * y + losses.iter().filter(|l| awake(l, y)).map(|l| l.c * (y + l.with) * (y + l.with).abs()).sum::<f64>() - g;
    let mut turns: Vec<f64> = losses.iter().map(|l| -l.with).collect();
    turns.sort_by(f64::total_cmp);
    let at = turns.iter().position(|&t| f(t) >= 0.0).unwrap_or(turns.len());
    let (low, high) = (if at == 0 { f64::NEG_INFINITY } else { turns[at - 1] }, if at == turns.len() { f64::INFINITY } else { turns[at] });
    let within = if low.is_finite() && high.is_finite() {
        HALF * (low + high)
    } else if high.is_finite() {
        high - 1.0
    } else if low.is_finite() {
        low + 1.0
    } else {
        0.0
    };
    if let Some(y) = rising_root(lin, losses, g, within).filter(|&y| y >= low && y <= high) {
        return y;
    }
    let mut lo = if low.is_finite() { low } else { g / lin };
    let mut hi = if high.is_finite() { high } else { g / lin };
    loop {
        let y = HALF * lo + HALF * hi;
        if !(lo < y && y < hi) { return y; }
        if f(y) < 0. { lo = y; } else { hi = y; }
    }
}

/** The flow has positive slope on every piece. Only the rising
root can belong to this one. The piece extrapolated from a previous
flow can have no real root at all. */
#[inline(always)]
fn rising_root(lin: f64, losses: &[Loss], g: f64, within: f64) -> Option<f64> {
    let (mut a, mut b, mut c) = (0.0, lin, -g);
    for l in losses.iter().filter(|l| l.awake(within)) {
        let way = if l.up { 1.0 } else { -1.0 };
        (a, b, c) = (a + way * l.c, b + way * 2.0 * l.c * l.with, c + way * l.c * l.with * l.with);
    }
    if a == 0.0 {
        return Some(-c / b);
    }
    let disc = b * b - 4.0 * a * c;
    if disc <= 0. { return None; }
    let q = -HALF * (b + b.signum() * disc.sqrt());
    Some(if b.is_sign_negative() { q / a } else { c / q })
}

/// Try the previous piece first. When the flow changes the active losses, locate the new piece at the turns.
#[inline(always)]
fn middle_flow_from(was: f64, lin: f64, losses: &[Loss], g: f64) -> f64 {
    rising_root(lin, losses, g, was)
        .filter(|&y| losses.iter().all(|l| l.awake(y) == l.awake(was)))
        .unwrap_or_else(|| middle_flow(lin, losses, g))
}

/**
    A function of the two masses' places, its change between two places shared between the masses: each one's part its
    change with the other held at its place before, then after, the two orders' mean, over that mass's move -- which
    together give the function's whole change back exactly; where a mass's move is under EXCHANGE_LEAST_MOVE_CM, the
    function's slope by its place at the move's middle, taken across EXCHANGE_SLOPE_STEP_CM either side. */
fn shared_between(f: impl Fn([f64; 2]) -> f64, from: [f64; 2], to: [f64; 2], moved: [f64; 2]) -> [f64; 2] {
    std::array::from_fn(|i| {
        let at = |own: f64, other: f64| f(if i == 0 { [own, other] } else { [other, own] });
        let (first, second) = (from[1 - i], to[1 - i]);
        if moved[i].abs() > EXCHANGE_LEAST_MOVE_CM {
            HALF * ((at(to[i], first) - at(from[i], first)) + (at(to[i], second) - at(from[i], second))) / moved[i]
        } else {
            let centre = HALF * (to[i] + from[i]);
            let h = EXCHANGE_SLOPE_STEP_CM;
            HALF * ((at(centre + h, first) - at(centre - h, first)) + (at(centre + h, second) - at(centre - h, second))) / (2.0 * h)
        }
    })
}

/**
    A function's change over a move, over the move: its discrete gradient, which gives the function's change back
    exactly when multiplied by the move; where the move is under EXCHANGE_LEAST_MOVE_CM, the slope at its middle. */
fn over_move(from: f64, to: f64, moved: f64, slope: impl Fn() -> f64) -> f64 {
    if moved.abs() > EXCHANGE_LEAST_MOVE_CM {
        (to - from) / moved
    } else {
        slope()
    }
}

/**
    A function of the two masses' places with several values, each one's change between two places shared between
    the masses as `shared_between` shares one's ([value][mass]), the function asked once at each place: the move's four
    corners, or across EXCHANGE_SLOPE_STEP_CM about a mass's middle where its move is under EXCHANGE_LEAST_MOVE_CM. */
/*
    (the corners: both before, the lower moved, the upper moved, both moved)

    (its own move with the other's place held before, then after) */
fn shared_each<const M: usize>(f: impl Fn([f64; 2]) -> [f64; M], from: [f64; 2], to: [f64; 2], moved: [f64; 2], ends: [[f64; M]; 2]) -> [[f64; 2]; M] {
    let far = [moved[0].abs() > EXCHANGE_LEAST_MOVE_CM, moved[1].abs() > EXCHANGE_LEAST_MOVE_CM];
    let corners = (far[0] || far[1]).then(|| [ends[0], f([to[0], from[1]]), f([from[0], to[1]]), ends[1]]);
    let mut out = [[0.0; 2]; M];
    for i in 0..2 {
        let change: [f64; M] = match corners {
            Some(c) if far[i] => {
                let [held_before, moved_before, held_after, moved_after] = if i == 0 { c } else { [c[0], c[2], c[1], c[3]] };
                std::array::from_fn(|j| HALF * ((moved_before[j] - held_before[j]) + (moved_after[j] - held_after[j])) / moved[i])
            }
            _ => {
                let at = |own: f64, other: f64| f(if i == 0 { [own, other] } else { [other, own] });
                let (centre, h) = (HALF * (to[i] + from[i]), EXCHANGE_SLOPE_STEP_CM);
                let (first, second) = (from[1 - i], to[1 - i]);
                let (up_first, down_first, up_second, down_second) = (at(centre + h, first), at(centre - h, first), at(centre + h, second), at(centre - h, second));
                std::array::from_fn(|j| HALF * ((up_first[j] - down_first[j]) + (up_second[j] - down_second[j])) / (2.0 * h))
            }
        };
        for j in 0..M {
            out[j][i] = change[j];
        }
    }
    out
}

/**
    One over the plate's edge's inertance (cm4/g): rho times the integral of 1/a over its depth, as its energy pass has
    it (`Plate::stored`) -- the one function of the masses' places whose change over a move is the moving air's push. */
fn light_of(stored: &Stored) -> f64 {
    1.0 / (AMBIENT_DENSITY_CGS * (stored.inertance[0] + stored.inertance[1]))
}

/**
    One half of a move's losses on the plate (vtl-stream medial=plate), as its loss pass laid them at that half's
    middle (`PlateAir`): each of its four losses on its own flow -- the entrance's and the exit's, 2.4's, and the
    separated jet's up and down -- its coefficient (dPa over (cm3/s)^2), each mass's speed's weight in that flow (cm2)
    and the way the flow runs where the loss is awake; and the viscous law along the depth, its resistance (dPa s/cm3),
    its terms with the masses' speeds (dPa s/cm) and its square's (dPa s cm; [0 0, 0 1, 1 1]). */
#[derive(Clone, Copy, Debug)]
struct PlateHalf {
    losses: [(f64, [f64; 2], bool); 4],
    resist: f64,
    with: [f64; 2],
    squared: [f64; 3],
}

impl PlateHalf {
    /**
        From its loss pass: the entrance's and the exit's coefficients what of the jet's dynamic pressure is not
        recovered past the openings there (`recovered`: into the trachea's last section, into the pharynx's first,
        whose areas are `beside`, cm2), as the steps' are. */
    fn of(air: &PlateAir, recovered: [f64; 2], beside: [f64; 2]) -> PlateHalf {
        let lost = |k: f64, narrow: f64, wide: f64| (1.0 - k) * HALF * AMBIENT_DENSITY_CGS * (1.0 / (narrow * narrow) - 1.0 / (wide * wide)).max(0.0);
        PlateHalf {
            losses: [
                (lost(recovered[0], air.ends[0], beside[0]), air.entrance, false),
                (lost(recovered[1], air.ends[1], beside[1]), air.exit, true),
                (air.forward, air.forward_with, true),
                (air.backward, air.backward_with, false),
            ],
            resist: air.resist,
            with: air.viscous_with,
            squared: air.viscous_squared,
        }
    }
}

/**
    The plate's edge's own step (vtl-stream medial=plate): `y`, the flow between the regions at its middle; the edge's
    whole drop (dPa), what all its losses take and of that its jet's (dPa cm3/s); what the losses push each mass's
    walls with (dyn); and the squeezed air's own damping of the walls (`squeezed`, dyn s/cm: [0 0, 0 1, 1 1]). */
struct PlateEdge {
    y: f64,
    drop: f64,
    lost: f64,
    jet: f64,
    react: [f64; 2],
    squeezed: [f64; 3],
}

/**
    The plate's edge's own step as the steps' is made (`middle_flow`), each half's losses on their own flows -- the
    flow between the regions plus what the walls displace at the masses' mean speeds (`speed`, cm/s), by each loss's
    weights -- the edge's inertia over the step `inertia` and what drives it `drive` given. What each loss takes on its
    flow is the edge's drop times the flow between the regions and the walls' push times their speeds, so that the
    walls' part of every loss is theirs to the last rounding; their push is each loss's drop times its flow's weight
    by their speed. The squeezed air's damping is those pushes' slopes by the walls' speeds, the flow between the
    regions answering them through the edge's own equation: the steps' `squeezed`, never under nothing where each half's
    viscous law and each loss is a square. */
/*
    (the viscous law: its drop resist y + with.speed, and what it takes, resist y^2 + 2 y with.speed + the
    speeds' square by `squared`) */
fn plate_edge(halves: &[PlateHalf; 2], speed: [f64; 2], inertia: f64, drive: f64) -> PlateEdge {
    let dot = |a: [f64; 2]| a[0] * speed[0] + a[1] * speed[1];
    let mut losses = [Loss { c: 0.0, with: 0.0, up: true }; 8];
    let (mut lin, mut drive) = (inertia, drive);
    for (h, p) in halves.iter().enumerate() {
        for (j, &(c, weights, up)) in p.losses.iter().enumerate() {
            losses[4 * h + j] = Loss { c: HALF * c, with: dot(weights), up };
        }
        lin += HALF * p.resist;
        drive -= HALF * dot(p.with);
    }
    let y = middle_flow(lin, &losses, drive);
    let mut out = PlateEdge { y, drop: 0.0, lost: 0.0, jet: 0.0, react: [0.0; 2], squeezed: [0.0; 3] };
    let (mut answering, mut cross, mut steep) = (inertia, [0.0; 2], [0.0; 3]);
    for p in halves {
        let along = dot(p.with);
        let on = [p.squared[0] * speed[0] + p.squared[1] * speed[1], p.squared[1] * speed[0] + p.squared[2] * speed[1]];
        out.drop += HALF * (p.resist * y + along);
        out.lost += HALF * (p.resist * y * y + 2.0 * y * along + dot(on));
        answering += HALF * p.resist;
        for k in 0..2 {
            out.react[k] -= HALF * (p.with[k] * y + on[k]);
            cross[k] += HALF * p.with[k];
        }
        for (s, squared) in steep.iter_mut().zip(p.squared) {
            *s += HALF * squared;
        }
        for &(c, weights, up) in &p.losses {
            let q = y + dot(weights);
            if !(if up { q > 0.0 } else { q < 0.0 }) {
                continue;
            }
            let (taken, slope) = (c * q * q.abs(), 2.0 * c * q.abs());
            out.drop += HALF * taken;
            out.lost += HALF * taken * q;
            out.jet += HALF * taken * q;
            answering += HALF * slope;
            for k in 0..2 {
                out.react[k] -= HALF * taken * weights[k];
                cross[k] += HALF * slope * weights[k];
            }
            steep[0] += HALF * slope * weights[0] * weights[0];
            steep[1] += HALF * slope * weights[0] * weights[1];
            steep[2] += HALF * slope * weights[1] * weights[1];
        }
    }
    out.squeezed = [HALF * (steep[0] - cross[0] * cross[0] / answering), HALF * (steep[1] - cross[0] * cross[1] / answering), HALF * (steep[2] - cross[1] * cross[1] / answering)];
    out
}

/**
    The cycles read since last taken (`Masses::take_cycles`): their count, their mean pitch (Hz) and their mean error
    from the pitch asked over each (cents) -- the error exact where the pitch asked moves, as a mean pitch is not. */
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Cycles {
    pub n: u64,
    pub hz: Option<f64>,
    pub cents: Option<f64>,
}

/**
    The pitch their tension law is told, measured for a body on the engine (research/VOCALWIND_DEEPER_MODELS.md, 1.6
    (a); native/vocaltract/masses-pitch.mjs, voices/masses-pitch.json): in each register measured (Glottis2025's
    REGISTER: 0 chest, 1 falsetto and head voice -- the folds' thyroarytenoid and thickness laid by it, 1.12), at each
    pitch asked of its rows, at each of the row's lung pressures, the cents over that pitch at which the hold had them
    sound it -- the mean of the vowels it was measured on, and each vowel's own where it gives them, read at the vowel
    being sung (`VowelSung`: as a singer knows the vowel it sings, and sets its larynx for it); a vowel it was not
    measured on, or none, read at the mean. Between two rows, two pressures of a row, two vowels and two registers,
    joined straight in octaves of each and in the shares; beyond the first and the last, held at them -- a map measured
    in chest alone read so at every register, as every map was before head voice was measured (7 December 2026), and
    one without its vowels' own lines read at their mean, as every map was before then too.

    `vowels`: The vowels its rows give lines of their own for, by their names as its text gives them (as they were sung:
    phones, masses-pitch.mjs `vowels`).

    `registers`: Each register measured, its share rising, with its rows, their pitches rising. */
#[derive(Clone, Debug, Default, PartialEq)]
pub struct PitchMap {
    vowels: Vec<String>,
    registers: Vec<(f64, Vec<MapRow>)>,
}

/// A pitch asked (Hz), and at each of its lung pressures (dPa, rising) the cents told.
pub type PitchLine = (f64, Vec<(f64, f64)>);

/**
    A pitch map's row: its pitch asked (octaves over a hertz), its line over the lung pressure -- each point a pressure
    (octaves over a dPa, rising) and its cents -- for the mean of its vowels, and each vowel's own line where it has one
    (by its place in the map's `vowels`). */
#[derive(Clone, Debug, Default, PartialEq)]
struct MapRow {
    hz: f64,
    mean: Vec<(f64, f64)>,
    own: Vec<(usize, Vec<(f64, f64)>)>,
}

/**
    The vowel being sung, as a pitch map reads it: from one of its vowels (none: their mean) the share of the way to
    another (none: their mean), as the voice's tract passes from one to the next (the score's vowel tier, its target
    approximation: v24::gestural::GesturalScore::vowels_at). */
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct VowelSung {
    pub from: Option<usize>,
    pub to: Option<usize>,
    pub share: f64,
}

/**
    A map's register where its text gives none: chest's, the first mechanism (masses-pitch.mjs writes chest's rows
    first, as every map was written before head voice was measured). */
const MAP_CHEST: f64 = 0.0;
/**
    Between a register's share and its rows in a map's text (`pitchmap=`), and between its registers; between a row's
    pitch and the vowel whose own line it is. */
const MAP_SHARE_MARK: char = '@';
const MAP_REGISTERS_MARK: char = ';';
const MAP_VOWEL_MARK: char = '/';

// (a line of points, rising, read at x: joined straight between, held beyond)
fn map_along(points: &[(f64, f64)], x: f64) -> f64 {
    match points.partition_point(|p| p.0 < x) {
        k if k == points.len() => points.last().map_or(0.0, |p| p.1),
        0 => points[0].1,
        k => {
            let (a, b) = (points[k - 1], points[k]);
            a.1 + (b.1 - a.1) * (x - a.0) / (b.0 - a.0)
        }
    }
}

// (the two of a list around x by `key`, rising, and the share of the way from the first to the second: held beyond)
fn map_around<T>(list: &[T], x: f64, key: impl Fn(&T) -> f64) -> Option<(&T, &T, f64)> {
    match list.partition_point(|t| key(t) < x) {
        _ if list.is_empty() => None,
        k if k == list.len() => Some((&list[k - 1], &list[k - 1], 0.0)),
        0 => Some((&list[0], &list[0], 0.0)),
        k => {
            let (a, b) = (&list[k - 1], &list[k]);
            Some((a, b, (x - key(a)) / (key(b) - key(a))))
        }
    }
}

/*
    (a register's rows read at the pitch h (octaves over a hertz), the pressure p (octaves over a dPa) and a vowel: its own
    lines straight between the rows beside the pitch -- where one of those has none, between the nearest on either side
    that have one; beyond the rows, the end row's -- and where it has none on one side, or no vowel is asked, the vowels'
    mean straight between the rows beside it. Each of the singers' measured entries left out in turn (7 December 2026,
    the map in chest and head voice, its rows some two semitones apart), its own lines on either side foretold it within
    63 cents on average, the other vowels' mean at its row within 94; from one side alone, its nearest line held within
    104, the mean within 93.) */
fn rows_at(rows: &[MapRow], h: f64, p: f64, vowel: Option<usize>) -> f64 {
    let Some((a, b, w)) = map_around(rows, h, |r| r.hz) else { return 0.0 };
    let mean = || {
        let low = map_along(&a.mean, p);
        if w == 0.0 { low } else { low + w * (map_along(&b.mean, p) - low) }
    };
    let Some(v) = vowel else { return mean() };
    let line = |r: &MapRow| r.own.iter().find(|(i, _)| *i == v).map(|(_, l)| (r.hz, map_along(l, p)));
    let under = rows.iter().rev().filter(|r| r.hz <= a.hz).find_map(line);
    let over = rows.iter().filter(|r| r.hz >= b.hz).find_map(line);
    match (under, over) {
        (Some((hu, yu)), Some((ho, yo))) if ho > hu => yu + (h.clamp(hu, ho) - hu) / (ho - hu) * (yo - yu),
        (Some((_, yu)), Some(_)) => yu,
        _ => mean(),
    }
}

impl PitchMap {
    /**
        From vtl-stream's `pitchmap=`: chest's rows, then each other register measured after a semicolon, its share and
        an at sign before its rows (`ROWS;1@ROWS`; rows with no share given are chest's); its rows joined by commas, each
        `HZ:DPA:CENTS[:DPA:CENTS...]` for its vowels' mean, then each vowel's own after it at the same pitch,
        `HZ/VOWEL:DPA:CENTS[...]`, once a row; the registers' shares rising from 0 to 1, the rows' pitches rising and
        each line's pressures rising. */
    pub fn parse(text: &str) -> Result<PitchMap, String> {
        let mut map = PitchMap::default();
        for block in text.split(MAP_REGISTERS_MARK) {
            let (share, rows_text) = match block.split_once(MAP_SHARE_MARK) {
                Some((share, rows)) => (share.trim().parse::<f64>().map_err(|_| format!("{share}: a register's share is a number"))?, rows),
                None => (MAP_CHEST, block),
            };
            if !(0.0..=1.0).contains(&share) || map.registers.last().is_some_and(|(before, _)| share <= *before) {
                return Err(format!("{share}: the registers' shares from 0 to 1, rising"));
            }
            let mut rows: Vec<MapRow> = Vec::new();
            for row in rows_text.split(',') {
                let (head, rest) = row.split_once(':').ok_or_else(|| format!("{row}: a pitch and one or more pressures, each with its cents"))?;
                let (hz_text, vowel) = match head.split_once(MAP_VOWEL_MARK) {
                    Some((hz, vowel)) if !vowel.trim().is_empty() => (hz, Some(vowel.trim())),
                    Some(_) => return Err(format!("{row}: a vowel's name after its pitch")),
                    None => (head, None),
                };
                let v: Vec<f64> = std::iter::once(hz_text).chain(rest.split(':')).map(|x| x.trim().parse::<f64>().map_err(|_| format!("{row}: {x} is not a number"))).collect::<Result<_, _>>()?;
                if v.len() < 3 || v.len() % 2 == 0 || v.iter().any(|x| !x.is_finite()) {
                    return Err(format!("{row}: a pitch and one or more pressures, each with its cents"));
                }
                if v[0] <= 0.0 || v[1..].chunks(2).any(|p| p[0] <= 0.0) {
                    return Err(format!("{row}: its pitch and pressures above nothing"));
                }
                let points: Vec<(f64, f64)> = v[1..].chunks(2).map(|p| (p[0].log2(), p[1])).collect();
                if points.windows(2).any(|w| w[1].0 <= w[0].0) {
                    return Err(format!("{row}: its pressures rising"));
                }
                match vowel {
                    None => {
                        if rows.last().is_some_and(|r| v[0].log2() <= r.hz) {
                            return Err(format!("{row}: the rows' pitches rising"));
                        }
                        rows.push(MapRow { hz: v[0].log2(), mean: points, own: Vec::new() });
                    }
                    Some(name) => {
                        let Some(last) = rows.last_mut().filter(|r| r.hz == v[0].log2()) else {
                            return Err(format!("{row}: a vowel's own line after its row's, at its pitch"));
                        };
                        let k = map.vowels.iter().position(|n| n == name).unwrap_or_else(|| {
                            map.vowels.push(name.to_string());
                            map.vowels.len() - 1
                        });
                        if last.own.iter().any(|(i, _)| *i == k) {
                            return Err(format!("{row}: a vowel's own line once a row"));
                        }
                        last.own.push((k, points));
                    }
                }
            }
            map.registers.push((share, rows));
        }
        Ok(map)
    }

    /// Chest's rows alone, of no vowel's own: each pitch asked (Hz, rising), and at each of its lung pressures (dPa, rising) the cents told.
    pub fn of(rows: Vec<PitchLine>) -> PitchMap {
        PitchMap::by_register(vec![(MAP_CHEST, rows)])
    }

    /// Each register's rows so, the registers rising.
    pub fn by_register(registers: Vec<(f64, Vec<PitchLine>)>) -> PitchMap {
        let row = |(hz, line): PitchLine| MapRow { hz: hz.log2(), mean: line.into_iter().map(|(dpa, cents)| (dpa.log2(), cents)).collect(), own: Vec::new() };
        PitchMap { vowels: Vec::new(), registers: registers.into_iter().map(|(share, rows)| (share, rows.into_iter().map(row).collect())).collect() }
    }

    /// How many pitches asked it has rows for, in all its registers.
    pub fn rows(&self) -> usize {
        self.registers.iter().map(|(_, rows)| rows.len()).sum()
    }

    /// The vowels it has lines of their own for, by name, each at its place (`VowelSung`'s).
    pub fn vowels(&self) -> &[String] {
        &self.vowels
    }

    /**
        The cents told at the pitch asked `hz`, the lung pressure `dpa`, the register `register` (0 chest, 1 falsetto
        and head voice) and the vowel being sung. */
    // (each of the two vowels read over a register's rows, blended straight in the share)
    pub fn cents(&self, hz: f64, dpa: f64, register: f64, vowel: VowelSung) -> f64 {
        let (p, h) = (if dpa > 0.0 { dpa.log2() } else { f64::NEG_INFINITY }, if hz > 0.0 { hz.log2() } else { f64::NEG_INFINITY });
        let at = |rows: &[MapRow]| -> f64 {
            let from = rows_at(rows, h, p, vowel.from);
            if vowel.share == 0.0 || vowel.to == vowel.from { from } else { from + vowel.share * (rows_at(rows, h, p, vowel.to) - from) }
        };
        map_around(&self.registers, register, |r| r.0).map_or(0.0, |(a, b, w)| {
            let low = at(&a.1);
            if w == 0.0 { low } else { low + w * (at(&b.1) - low) }
        })
    }
}

/**
    The masses' own cycles, read as they go (research/VOCALWIND_DEEPER_MODELS.md, 1.6): the lower mass's upward
    crossings of its running mean (CYCLE_MEAN_CYCLES of the pitch asked), each placed between its two steps where the
    line through them meets the mean's, and counted once the mass has been half CYCLE_LEAST_SWING_CM under its mean since
    the last -- a swing peak to trough of at least that, about it -- its cycle read where its pitch lies within
    CYCLE_MOST_OCTAVES of the pitch asked over it. Reading changes nothing.

    `mean`: The lower mass's running mean (cm), and whether it stood at or over it at the last step.

    `armed`: Whether it has been half the least swing under its mean since the last crossing counted, and when that was (s).

    `asked`: The pitch asked summed over the steps since (Hz), and their count.

    `since_start`: The cycles read since the voice began, until it stops (PITCH_HOLD_LOST_CYCLES without one).

    `read`: The cycles read since last taken (`Masses::take_cycles`), their periods summed (s) and their errors summed
    (octaves over the pitch asked). */
#[derive(Clone, Debug, Default)]
pub struct CycleReader {
    mean: Option<f64>,
    over: bool,
    armed: bool,
    crossed: Option<f64>,
    asked: f64,
    asked_steps: u64,
    since_start: u64,
    read: (u64, f64, f64),
}

/**
    What a step's reading found (CycleReader::step): the error from the pitch asked of a cycle that ended there and
    was read (octaves over it), the cycles read since the voice began, that one among them, and whether the voice has
    stopped (no cycle for PITCH_HOLD_LOST_CYCLES of the pitch asked). */
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Read {
    pub octaves: Option<f64>,
    pub since_start: u64,
    pub stopped: bool,
}

impl CycleReader {
    /**
        A step read: a lower mass's displacement after it `x` and before it `x_before` (cm), the time after it `t` (s),
        the step `dt` and the pitch asked at it (Hz). The folds of any model moved by the air are read so (masses.rs's
        triangular glottis, two_mass.rs's classical one). */
    /*
        (where the line through the two steps meets the mean's line through them)

        (no cycle for PITCH_HOLD_LOST_CYCLES of the pitch asked: the voice has stopped) */
    pub fn step(&mut self, x: f64, x_before: f64, t: f64, dt: f64, asked_hz: f64) -> Read {
        let r = self;
        let mean_before = r.mean.unwrap_or(x);
        let mean = mean_before + (x - mean_before) * (asked_hz.max(0.0) * dt / CYCLE_MEAN_CYCLES).min(1.0);
        r.mean = Some(mean);
        r.armed |= x - mean < -UNDER_ITS_MEAN * CYCLE_LEAST_SWING_CM;
        r.asked += asked_hz;
        r.asked_steps += 1;
        let over = x >= mean;
        let up = over && !r.over;
        r.over = over;
        let mut read = None;
        if up && r.armed {
            let (under, above) = (x_before - mean_before, x - mean);
            let at = t - dt + dt * if above > under { -under / (above - under) } else { 1.0 };
            if let Some(last) = r.crossed {
                let (period, asked) = (at - last, r.asked / r.asked_steps as f64);
                let octaves = (1.0 / (period * asked)).log2();
                if period > 0.0 && octaves.abs() <= CYCLE_MOST_OCTAVES {
                    r.read.0 += 1;
                    r.read.1 += period;
                    r.read.2 += octaves;
                    r.since_start += 1;
                    read = Some(octaves);
                }
            }
            (r.crossed, r.armed, r.asked, r.asked_steps) = (Some(at), false, 0.0, 0);
        }
        let since_start = r.since_start;
        let stopped = r.crossed.is_some_and(|last| (t - last) * asked_hz > PITCH_HOLD_LOST_CYCLES);
        if stopped {
            (r.crossed, r.since_start) = (None, 0);
        }
        Read { octaves: read, since_start, stopped }
    }

    /// The cycles read since last taken, cleared.
    pub fn take(&mut self) -> Cycles {
        let (n, seconds, octaves) = std::mem::take(&mut self.read);
        let read = n > 0 && seconds > 0.0;
        Cycles { n, hz: read.then(|| n as f64 / seconds), cents: read.then(|| OCTAVE_CENTS * octaves / n as f64) }
    }
}

/**
    The pitch held (research/VOCALWIND_DEEPER_MODELS.md, 1.6). At each cycle's end take a share of its error in cents
    (PITCH_HOLD_GAIN in the original control, bounded in real time on a calibrated muscle law)
    is taken off the pitch the tension law is told -- from where the folds stand, where their muscles have not yet
    brought them to the strain told (Masses::read_cycle) -- within PITCH_HOLD_MOST_CENTS of the pitch asked, once the
    voice has sung PITCH_HOLD_SETTLE_CYCLES; let go where it stops.

    `cents`: The pitch told over the pitch asked now (cents). */
#[derive(Clone, Debug, Default)]
pub struct PitchHold {
    pub cents: f64,
}

impl PitchHold {
    /** The pitch map moves even with no integral correction. Keep
    only the realized part of the previous correction. A lagging
    fold can cancel that correction but cannot supply a new one
    without a measured cycle error. */
    fn realized(&self, standing: Option<f64>) -> f64 {
        standing.map_or(self.cents, |s| s.clamp(self.cents.min(0.), self.cents.max(0.)))
    }

    /** With the calibrated muscles the cycle is an observation interval. Limit
    the correction to a first-order response with the fastest antagonist's
    measured half-force time. The strain's speed and acceleration still have
    their own directional bounds. This motor controller omits
    auditory delay. */
    fn response(period_s: f64) -> f64 {
        (1.0 - (-period_s / LAW_HALF_FORCE_S[0]).exp2()).min(PITCH_HOLD_GAIN)
    }
}

/**
    The folds' tension law from measured larynges, in 2.4's law's place where asked (vtl-stream tension=measured;
    research/VOCALWIND_DEEPER_MODELS.md, 1.6, "The tension law"): I. R. Titze & B. H. Story 2002, "Rules for controlling
    low-dimensional vocal fold models with muscle activation", JASA 112(3), 1064-1076, doi:10.1121/1.1496080. The pitch
    told gives a strain -- the one at which the cover's two masses' lowest own frequency is that pitch, read from a
    table made once for the folds -- and the strain gives everything else: the cords' length, the masses' thickness
    and the nodal point between them, the cover's depth and so its two masses, each mass's spring from the cover's
    shear and from its fibres' stress at that strain, and the spring between them from its shear alone. A fold's strain
    is bounded by what its muscles can do (the cricothyroid from nothing to its whole, the others as laid), so its
    length is; its mass hardly changes with its pitch, and its springs rise as its pitch's square, so that the folds'
    mechanical impedance rises with the pitch, where 2.4's law keeps it the same and lengthens the cords without
    bound. The paper's cover stands on a body that moves, its third mass: laid here too (`body`, `body_at`; the owner,
    21 November 2026), on its own spring to the wall, the cover's two springs standing on it, and the pitch told read
    against the three masses' lowest own frequency. With `body` unset the cover stands on a body held still, as 2.4's
    masses stand on a wall and as this law was first built (vtl-stream tension=cover). Its numbers: acoustics/tract.json
    `foldsLaw`.

    `rest_length`: The folds at rest: their length, their thickness, and their mucosa's and ligament's depths (cm).

    `ta`: The thyroarytenoid's and the lateral cricoarytenoid's activities it is laid at (of full activity).

    `damping`: Each mass's damping ratio with the folds apart (LAW_BODY_DAMPING_RATIOS on the body, LAW_DAMPING_RATIOS on a
    body held still, each with why).

    `muscle_depth`: The thyroarytenoid's depth at rest (cm): the body's, by its activity's share of it (eq. 60).

    `body`: The body under the cover laid, the paper's third mass; unset, the cover's two stand on a body held still.

    `body_damping`: The body's damping ratio, between it and the wall (with `body`).

    `mucosa`: The mucosa's passive stress's constants (LAW_MUCOSA, the paper's Table I's row; an experiment may lay another
    reading of its second strain: vtl-stream tension=...:MUCOSA).

    `cover_measured`: The cover's tissue as measured on human covers, where set (vtl-stream covertissue=measured), in the place of
    the paper's Table I's row for its mucosa and of its 500 Pa of shear: its fibres' stress by `measured_cover_stress`
    on the section it was measured on (`cover_section`), and across its fibres -- the plane the paper's shear
    modulus is of (its eqs. 20 to 29) -- its block's two layers each by its own measured modulus, the mucosa's
    LAW_COVER_TRANSVERSE_MODULUS_PA and the ligament's half's LAW_LIGAMENT_TRANSVERSE_MODULUS_PA: one after the
    other where it is pressed against its body, and side by side, by each modulus's shear, where its two masses rock
    (research/VOCALWIND_DEEPER_MODELS.md 1.6, *The cover as measured*, *The cover's moduli across its fibres*). The
    two readings of that row's second strain stand a hundred times under and some five times over what six human
    covers measured at rest.

    `cover_section`: The section a measured cover's stress is of (cm2): the strands those covers were pulled as, each one's stress
    reckoned on its own section (LAW_COVER_SECTION_CM2, by the folds' size). The cover's fibres' tension is that
    stress times this section, a force, whatever depth the paper's mucosa is given (`cover_with`).

    `stiffness`, `force`: The folds' own tissue over the measured one (`Folds`; vocal-folds=): the cover's moduli and its
    fibres' stress, and the thyroarytenoid's active stress; on the section as measured (`wedged`).

    `strung_to_wall`: The cover's fibres strung between the cartilages, where set (vtl-stream fibres=cartilages): each of its masses'
    string term (the paper's eq. 39) a spring of its own to the wall, where the paper's lumping lays it in the
    mass's spring to the body. A layer's fibres end at the thyroid and the arytenoid cartilages, not in the layer
    beside it: strung so, the cover's tension and the body's carry the pitch side by side (I. R. Titze, E. S. Luschei
    & M. Hirano 1989, doi:10.1016/S0892-1997(89)80003-7: one string of both, each by its section), and the cover's
    two modes -- its masses together, and rocking -- keep near each other at every tension, as a fold's margins keep
    their lag. With the paper's soft mucosa the two lumpings hardly differ; with the cover as measured, stiffer along
    its length than the ligament, the paper's leaves it hanging on the body and its masses rigidly together (1.6,
    *The cover's fibres strung between the cartilages*).

    `register_thinning`: The register's own thinning: the share of their thickness the folds keep at a register of 1 beyond what their
    strain there takes of it (1: none, as built before the register reached the masses; `lay_register_thinning`,
    from a measured fold's thickness in chest and in head voice).

    `muscles`: Each note's muscles, where laid (vtl-stream muscles=; `lay_muscles`): the thyroarytenoid's and the lateral
    cricoarytenoid's activities by the pitch asked and the register, in the place of the two the law is laid at
    (`ta`, `lc`) and of the register's share of the first (`ta_at_register`). With them the folds' rest is the
    law's own too (`posture`: the paper's adduction and convergence rules, its eqs. 62 and 63), in the place of the
    speaker's modal shape's (research/VOCALWIND_DEEPER_MODELS.md 1.6, *Each note's muscles*; 24 November 2026,
    adopt the proposed design).

    `margin_radiates`: The upper margin's wave carried off, where set (vtl-stream margin=radiating; `with_the_margin_radiating`): a
    fold's mucosal wave runs up its medial surface and on over its upper surface, where it dies away -- it does
    not come back down. A plate that ends at the upper margin sends it back whole; with this the margin is held by
    the resistance a shear wave meets in the tissue it runs on into (`Cover::radiated`), from the wall: the lumped
    models' way to that lag has been a damping ratio of 0.6 for the upper mass alone (Ishizaka & Flanagan 1972,
    the paper's p. 1069), which this resistance is at a speaking pitch and is not at a high one (1.6, *The upper
    margin's wave carried off*).

    `tables`: Each strain tabled with the folds' lowest own frequency there (Hz), both rising: at the thyroarytenoid's
    activity as laid (the first), and at each share of it down to none, LAW_REGISTER_STEPS even steps -- the
    register's (`at_register`).

    `feet`: The feet of the folds' reach as the thyroarytenoid alone is let go (Hz): their lowest own frequency with the
    cricothyroid at rest at each of the register's steps of the muscle's activity, from as laid to none, the
    folds keeping one share of their thickness throughout -- at each step of that share down to the register's
    own (`thin_place`; one on the rules' lumping, whose frequency keeps as they thin). `at_register` reaches
    down by them: a muscle let go for a low pitch does not thin the folds as a register does, and the tables'
    own first points, each thinned as its register, are not the feet of folds that keep their thickness.

    `by_activity`: With `muscles`: each strain tabled with the folds' own frequency there likewise, at each of LAW_MUSCLE_STEPS
    even steps of the thyroarytenoid's activity from none to its whole, over every strain the muscles reach at
    any activity of the lateral cricoarytenoid (`at_note`) -- and, lumped from the section's modes, whose
    frequency moves as the folds thin, at each step of the share of their thickness they keep down to the
    register's own (`thin_place`); one such table on the rules' lumping, whose frequency keeps.

    `sectioned`: The folds lumped from their section's own modes, where set (`lumped_from_its_section`: the law stepped as
    one body with the air): the section's basis and the lumping tabled over the folds' posture (`Sectioned`),
    in the place of the rules' three masses -- the body is then within the two modes, and `body` unset.

    `own_modes`: The folds carrying their section's own modes, every one of each family (`with_its_section_s_own_modes`,
    `modal_at`), where set; else the two lumped ones, one a family.

    `wedged`: The folds on their section as MRI measures it, where set (`with_its_section_as_measured`). */
#[derive(Clone, Debug, PartialEq)]
pub struct MeasuredLaw {
    pub rest_length: f64,
    pub rest_thickness: f64,
    pub mucosa_depth: f64,
    pub ligament_depth: f64,
    pub ta: f64,
    pub lc: f64,
    pub damping: [f64; 2],
    pub muscle_depth: f64,
    pub body: bool,
    pub body_damping: f64,
    pub mucosa: [f64; 5],
    pub cover_measured: bool,
    pub cover_section: f64,
    pub stiffness: f64,
    pub force: f64,
    pub strung_to_wall: bool,
    pub register_thinning: f64,
    pub muscles: Option<Muscles>,
    pub margin_radiates: bool,
    tables: Vec<Vec<(f64, f64)>>,
    feet: Vec<Vec<f64>>,
    by_activity: Vec<Vec<Vec<(f64, f64)>>>,
    sectioned: Option<Sectioned>,
    own_modes: bool,
    wedged: Option<wedged::Measured>,
}

/**
    The lumping from the section's own modes, tabled (src/v24/section.rs; research/VOCALWIND_DEEPER_MODELS.md 1.6,
    *The lumping from the section's own modes*): the folds' numbers it was made for (`key`: made again where they
    change), the section's basis for their layers, and at each step of the share of their thickness the folds keep --
    from all of it down, SECTION_THINNED_STEP apart, each made when first read -- the two lumped modes at every strain
    of the grid (SECTION_STRAIN_STEP apart over all the muscles reach) and every step of the thyroarytenoid's
    activity (LAW_MUSCLE_STEPS, from none to its whole). Read straight between its points (`MeasuredLaw::lumped_at`):
    each mass and stiffness is positive at every point, so between them too.

    `owned`: The same grid's own modes (`MeasuredLaw::modal_at`), each slice made when first read. */
#[derive(Clone, Debug, PartialEq)]
struct Sectioned {
    key: [f64; 8],
    basis: Basis,
    slices: Vec<OnceLock<Vec<Lumped>>>,
    owned: Vec<OnceLock<Vec<Modal>>>,
}

/**
    Each note's muscles, found for a body on the engine (native/vocaltract/fold-muscles.mjs, voices/fold-muscles.json):
    at each pitch asked of its rows, at each of the row's registers (0 chest, 1 falsetto and head voice), the
    thyroarytenoid's and the lateral cricoarytenoid's activities. Between two rows joined straight in octaves, and
    between two registers of a row straight in the share; beyond the first and the last, held at them. The
    cricothyroid's is not tabled: it is what brings the strain to the pitch told (the paper's eq. 55).

    `rows`: Each row's pitch asked (octaves over a hertz), and its registers with their two activities, rising. */
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Muscles {
    rows: Vec<(f64, Vec<(f64, [f64; 2])>)>,
}

impl Muscles {
    /**
        From vtl-stream's `muscles=`: rows joined by commas, each `HZ:REGISTER:TA:LC[:REGISTER:TA:LC...]`, the rows'
        pitches rising and each row's registers rising; an activity of the thyroarytenoid from none to its whole, of
        the lateral cricoarytenoid from the posterior cricoarytenoid's whole (-1, the paper's abduction) to its own. */
    pub fn parse(text: &str) -> Result<Muscles, String> {
        const POINT: usize = 3;
        let mut rows: Vec<(f64, Vec<(f64, [f64; 2])>)> = Vec::new();
        for row in text.split(',') {
            let v: Vec<f64> = row.split(':').map(|x| x.trim().parse::<f64>().map_err(|_| format!("{row}: {x} is not a number"))).collect::<Result<_, _>>()?;
            if v.len() < 1 + POINT || (v.len() - 1) % POINT != 0 || v.iter().any(|x| !x.is_finite()) {
                return Err(format!("{row}: a pitch and one or more registers, each with the thyroarytenoid's and the lateral cricoarytenoid's activities"));
            }
            let points: Vec<(f64, [f64; 2])> = v[1..].chunks(POINT).map(|p| (p[0], [p[1], p[2]])).collect();
            if v[0] <= 0.0 || points.iter().any(|(register, [ta, lc])| !(0.0..=1.0).contains(register) || !(0.0..=1.0).contains(ta) || !(-1.0..=1.0).contains(lc)) {
                return Err(format!("{row}: its pitch above nothing, each register and thyroarytenoid activity from 0 to 1, each lateral cricoarytenoid activity from -1 to 1"));
            }
            if points.windows(2).any(|w| w[1].0 <= w[0].0) || rows.last().is_some_and(|(hz, _)| v[0].log2() <= *hz) {
                return Err(format!("{row}: its registers, and the rows' pitches, rising"));
            }
            rows.push((v[0].log2(), points));
        }
        Ok(Muscles { rows })
    }

    /// From each pitch asked (Hz, rising), its registers' two activities, the registers rising.
    pub fn of(rows: Vec<(f64, Vec<(f64, [f64; PAIR])>)>) -> Muscles {
        Muscles { rows: rows.into_iter().map(|(hz, points)| (hz.log2(), points)).collect() }
    }

    /// How many pitches asked it has rows for.
    pub fn rows(&self) -> usize {
        self.rows.len()
    }

    /// The thyroarytenoid's and the lateral cricoarytenoid's activities at the pitch asked `hz` and the register.
    // (a line of points, rising, read at x: joined straight between, held beyond)
    pub fn at(&self, hz: f64, register: f64) -> [f64; 2] {
        fn along(points: &[(f64, [f64; 2])], x: f64) -> [f64; 2] {
            match points.iter().position(|p| p.0 >= x) {
                None => points.last().map_or([0.0; 2], |p| p.1),
                Some(0) => points[0].1,
                Some(k) => {
                    let (a, b) = (points[k - 1], points[k]);
                    let w = (x - a.0) / (b.0 - a.0);
                    [a.1[0] + (b.1[0] - a.1[0]) * w, a.1[1] + (b.1[1] - a.1[1]) * w]
                }
            }
        }
        let by_row: Vec<(f64, [f64; 2])> = self.rows.iter().map(|(hz, points)| (*hz, along(points, register))).collect();
        along(&by_row, if hz > 0.0 { hz.log2() } else { f64::NEG_INFINITY })
    }
}

/**
    The body under the cover as the law lays it at a strain (the paper's eqs. 49 to 51, 53, 60): its mass (g) and its
    spring to the wall (dyn/cm). */
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Body {
    pub mass: f64,
    pub spring: f64,
}

/**
    The cover as the law lays it at a strain: the cords' length and the lower and upper masses' thickness (cm), the two
    masses (g), each one's spring to the body, its fibres' own to the wall where they are strung there
    (`MeasuredLaw::strung_to_wall`; none else, the spring to the body carrying them), the cover's tissue compressed
    over its depth on each mass's share of the medial face -- the stiffness the folds' contact meets where they press
    each other -- and the spring between the two masses (dyn/cm); and the resistance its upper margin's wave is
    carried off by where the law has it so (g/s; `MeasuredLaw::margin_radiates`; none else): what a shear wave in the
    plane across the fibres meets in the tissue it runs on into, its density times its speed on the cover's section --
    the root of the density times that plane's shear modulus, times the folds' length and the cover's depth.

    `between`: Lumped from the section's modes (`MeasuredLaw::lumped_from_its_section`): the mass the two share between
    them (g) -- the two modes' masses written in the plate's two points, `mass` each point's own. Nothing on the
    rules' lumping. (The folds are stepped on the modes themselves: `Masses::modal_by_tension`.) */
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Cover {
    pub length: f64,
    pub thickness: [f64; 2],
    pub mass: [f64; 2],
    pub spring: [f64; 2],
    pub strung: [f64; 2],
    pub compressed: [f64; 2],
    pub coupling: f64,
    pub radiated: f64,
    pub between: f64,
}

/**
    A kilopascal's and a pascal's dyn/cm2; a third, of the cover's moment about its nodal point (the paper's eq. 34);
    the shear's two faces (eq. 25) and half its torque's arm (eq. 29). */
const DYN_CM2_PER_KPA: f64 = 1.0e4;
const DYN_CM2_PER_PA: f64 = 10.0;
const A_THIRD: f64 = 1.0 / 3.0;
const A_QUARTER: f64 = 0.25;
const BOTH_FACES: f64 = 2.0;
const HALF: f64 = 0.5;
/// The two folds: one coordinate moves both, and their energy counts twice.
const BOTH_FOLDS: f64 = 2.0;
/// An incompressible tissue's modulus along a pull over its shear modulus.
pub(super) const MODULUS_OVER_SHEAR: f64 = 3.0;
/// An elastic tissue's modulus over its shear modulus, for each unit of one and its Poisson's ratio: E = 2 G (1 + nu).
const MODULUS_PER_SHEAR: f64 = 2.0;

/**
    A layer's passive stress at a strain (the paper's eq. 54; dyn/cm2): `layer` its Table I row -- the strain at which
    its linear part is nothing, the strain from which its exponential part begins, its stress at no strain and its
    exponential part's scale (kPa), and that part's rate.
    A symmetric three-by-three matrix's eigenvalues, least first, by Jacobi's rotations: each sweep turns each of its
    three pairs to nothing, until what is left off its diagonal is LAW_MODES_SETTLED of what is on it. */
fn symmetric_eigenvalues(a: [[f64; 3]; 3]) -> [f64; 3] {
    let (mut found, _) = symmetric_eigenvectors(a);
    found.sort_by(f64::total_cmp);
    found
}

/// The same eigenvalues as they come, each with its vector: the k-th value's is the k-th column of the second.
fn symmetric_eigenvectors(mut a: [[f64; 3]; 3]) -> ([f64; 3], [[f64; 3]; 3]) {
    let mut v = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    for _ in 0..LAW_MODES_SWEEPS {
        let (off, on) = (a[0][1].abs() + a[0][2].abs() + a[1][2].abs(), a[0][0].abs() + a[1][1].abs() + a[2][2].abs());
        if off <= LAW_MODES_SETTLED * on {
            break;
        }
        for (p, q) in [(0, 1), (0, 2), (1, 2)] {
            if a[p][q] == 0.0 {
                continue;
            }
            let theta = HALF * (a[q][q] - a[p][p]) / a[p][q];
            let t = theta.signum() / (theta.abs() + (theta * theta + 1.0).sqrt());
            let c = 1.0 / (t * t + 1.0).sqrt();
            let s = t * c;
            for row in a.iter_mut().chain(v.iter_mut()) {
                (row[p], row[q]) = (c * row[p] - s * row[q], s * row[p] + c * row[q]);
            }
            for k in 0..3 {
                (a[p][k], a[q][k]) = (c * a[p][k] - s * a[q][k], s * a[p][k] + c * a[q][k]);
            }
        }
    }
    ([a[0][0], a[1][1], a[2][2]], v)
}

/** Small linear system, solved by elimination. Keep the given
order on the positive three-mass step. Pivot when solving a
possibly nonsymmetric Jacobian. */
pub(super) fn solve_small<const N: usize>(mut a: [[f64; N]; N], mut b: [f64; N], pivot: bool) -> [f64; N] {
    for i in 0..N {
        if pivot {
            let p = (i..N).max_by(|&j, &k| a[j][i].abs().total_cmp(&a[k][i].abs())).unwrap();
            if a[p][i] == 0. || !a[p][i].is_finite() { return [f64::NAN; N] }
            a.swap(i, p);
            b.swap(i, p);
        }
        for k in i + 1..N {
            let share = a[k][i] / a[i][i];
            for j in i..N {
                a[k][j] -= share * a[i][j];
            }
            b[k] -= share * b[i];
        }
    }
    let mut x = [0.0; N];
    for i in (0..N).rev() {
        x[i] = (b[i] - (i + 1..N).map(|j| a[i][j] * x[j]).sum::<f64>()) / a[i][i];
    }
    x
}

/**
    The three masses' own frequencies, least first (Hz): the cover's two on their springs to the body and the spring
    between them, the body on its spring to the wall -- the paper's modes 1, 2 and 3, its lower compressional mode, its
    shear mode and its higher compressional one, as its rules lay them (their order by frequency, which is theirs
    wherever the cover is softer than the body). */
pub fn modes(cover: &Cover, body: &Body) -> [f64; 3] {
    symmetric_eigenvalues(own_matrix(cover, body).0).map(|square| square.max(0.0).sqrt() / (2.0 * PI))
}

/**
    The three masses' stiffnesses over their masses, each coordinate a displacement times its mass's root, with the
    three masses (g): each of the cover's on its spring to the body, its fibres' to the wall where strung there and
    the spring between the two, the body on its own to the wall. */
fn own_matrix(cover: &Cover, body: &Body) -> ([[f64; 3]; 3], [f64; 3]) {
    let (k, kc, to_wall) = (cover.spring, cover.coupling, cover.strung);
    let m = [cover.mass[0], cover.mass[1], body.mass];
    let stiff = [[k[0] + to_wall[0] + kc, -kc, -k[0]], [-kc, k[1] + to_wall[1] + kc, -k[1]], [-k[0], -k[1], body.spring + k[0] + k[1]]];
    (std::array::from_fn(|i| std::array::from_fn(|j| stiff[i][j] / (m[i] * m[j]).sqrt())), m)
}

/**
    The frequency of the mode the cover's two masses move most together in (Hz): of the three, the one nearest the
    cover's two masses moving alike with its body still. With the cover's fibres strung between the cartilages the
    folds' pitch follows it -- the air moves the cover -- where on the paper's lumping the lowest mode is that one:
    below the tension at which the cover's own string passes its body's, the cover and the body together (the lowest);
    above it, the cover over a body that hardly follows. */
pub fn cover_mode(cover: &Cover, body: &Body) -> f64 {
    let (a, m) = own_matrix(cover, body);
    let (squares, vectors) = symmetric_eigenvectors(a);
    let alike = [m[0].sqrt(), m[1].sqrt(), 0.0];
    let share = |k: usize| (0..3).map(|i| alike[i] * vectors[i][k]).sum::<f64>().abs();
    let most = (0..3).max_by(|&a, &b| share(a).total_cmp(&share(b))).unwrap_or(0);
    squares[most].max(0.0).sqrt() / (2.0 * PI)
}

fn passive_stress(layer: &[f64; 5], strain: f64) -> f64 {
    let [slack, stiffening, at_rest, scale, rate] = *layer;
    if strain < slack {
        return 0.0;
    }
    let linear = -(at_rest / slack) * (strain - slack);
    let past = rate * (strain - stiffening);
    DYN_CM2_PER_KPA * if strain <= stiffening { linear } else { linear + scale * (past.exp() - past - 1.0) }
}

/**
    The mucosa's own damping ratio in shear at a pitch (Hz): half its loss modulus over its storage modulus, as a
    rheometer measures the two sliding human covers between two plates (LAW_MUCOSA_LOSS_SHEAR over
    LAW_MUCOSA_STORAGE_SHEAR, each a power of the pitch). Beyond the pitches measured (LAW_MUCOSA_SHEAR_MEASURED_HZ)
    by the same two laws, which is then no measurement. */
fn mucosa_damping(hz: f64) -> f64 {
    let ([stored, rise], [lost, slope]) = (LAW_MUCOSA_STORAGE_SHEAR, LAW_MUCOSA_LOSS_SHEAR);
    HALF * lost * hz.powf(slope) / (stored * hz.powf(rise))
}

/**
    The cover's fibres' stress at a strain as measured on human covers (dyn/cm2), on the section it was measured on:
    the strand's own at rest, the pull over that section -- so that this stress times that section
    (`MeasuredLaw::cover_section`) is the cover's tension, the force a string's law takes. None at or under its rest
    length -- a cover shortened is slack -- and stretched, a hyperelastic tissue's of one term (R. W. Ogden's form,
    incompressible, pulled along its fibres), 2 mu / alpha (lambda^(alpha - 1) - lambda^(-alpha / 2 - 1)): its modulus
    at rest 3 mu = LAW_COVER_MODULUS_KPA, six human covers' measured along their length (J. E. Kelleher, T. Siegmund,
    M. Du, E. Naseri & R. W. Chan 2013, doi:10.1007/s10237-012-0425-4, Table 2), its power alpha
    LAW_COVER_OGDEN_POWER, one human cover's (R. W. Chan, T. Siegmund & K. Zhang 2009,
    doi:10.3109/14015430902913501): acoustics/tract.json `foldsLaw`, with each one's span. */
fn measured_cover_stress(strain: f64) -> f64 {
    if strain <= 0.0 {
        return 0.0;
    }
    let (stretch, power) = (1.0 + strain, LAW_COVER_OGDEN_POWER);
    let shear = LAW_COVER_MODULUS_KPA / MODULUS_OVER_SHEAR;
    DYN_CM2_PER_KPA * BOTH_FACES * shear / power * (stretch.powf(power - 1.0) - stretch.powf(-HALF * power - 1.0))
}

impl Cover {
    /**
        The two masses' lowest own frequency, each on its spring and the two joined (Hz): the lesser root of their
        two-by-two system. */
    pub fn lowest_hz(&self) -> f64 {
        self.own_hz()[0]
    }

    /**
        The two masses' two own frequencies, the lower first (Hz): the roots of their two-by-two system, with the
        mass the two share between them where the folds are lumped from their section's modes (`between`). */
    pub fn own_hz(&self) -> [f64; 2] {
        let (k, m, kc, shared) = ([self.spring[0] + self.strung[0], self.spring[1] + self.strung[1]], self.mass, self.coupling, self.between);
        let (a, b, c) = (m[0] * m[1] - shared * shared, (k[0] + kc) * m[1] + (k[1] + kc) * m[0] + 2.0 * kc * shared, (k[0] + kc) * (k[1] + kc) - kc * kc);
        let apart = (b * b - 4.0 * a * c).max(0.0).sqrt();
        [b - apart, b + apart].map(|twice| (twice / (2.0 * a)).max(0.0).sqrt() / (2.0 * PI))
    }
}

impl MeasuredLaw {
    /// The law for folds `size` times the rules' man's in length, their other measures as the rules have them at it (`Folds::of_size`).
    pub fn for_size(size: f64) -> MeasuredLaw {
        MeasuredLaw::of(Folds::of_size(size))
    }

    /**
        The law for a person's `folds`, laid at the activities in configuration.

        The paper's three masses: the cover on its body (`body`). */
    pub fn of(folds: Folds) -> MeasuredLaw {
        let [lower, upper, body] = LAW_BODY_DAMPING_RATIOS;
        let mut law = MeasuredLaw {
            rest_length: folds.length,
            rest_thickness: folds.thickness,
            mucosa_depth: folds.mucosa,
            ligament_depth: folds.ligament,
            ta: LAW_TA_ACTIVITY,
            lc: Self::neutral_lc(),
            damping: [lower, upper],
            muscle_depth: folds.muscle,
            body: true,
            body_damping: body,
            mucosa: LAW_MUCOSA,
            cover_measured: false,
            cover_section: folds.cover_section,
            stiffness: folds.stiffness,
            force: folds.force,
            strung_to_wall: false,
            register_thinning: 1.0,
            muscles: None,
            margin_radiates: false,
            tables: Vec::new(),
            feet: Vec::new(),
            by_activity: Vec::new(),
            sectioned: None,
            own_modes: false,
            wedged: None,
        };
        law.tabulate();
        law
    }

    /**
        The same law with its cover as measured on human covers (`cover_measured`; vtl-stream tension=measured, unless
        covertissue=table): the paper's model whole, its masses' damping ratios the paper's own
        (LAW_COVER_MEASURED_DAMPING_RATIOS, with why), its tables made again. */
    pub fn with_the_cover_as_measured(mut self) -> MeasuredLaw {
        self.cover_measured = true;
        self.with_damping(LAW_COVER_MEASURED_DAMPING_RATIOS)
    }

    fn with_damping(mut self, [lower, upper, body]: [f64; TRIPLE]) -> MeasuredLaw {
        self.damping = [lower, upper];
        self.body_damping = body;
        self.tabulate();
        self
    }

    /**
        The same law with its cover's fibres strung between the cartilages (`strung_to_wall`; vtl-stream
        fibres=cartilages, an experiment's): each mass's damping ratio then the tissue's measured one
        (LAW_BODY_DAMPING_RATIOS) -- a mass's ratio is of its own swing against the wall there, and the paper's 0.6
        for its upper mass, chosen for a cover that hangs on its body, would stop the pitch's own mode -- its tables
        made again. */
    pub fn strung_between_the_cartilages(mut self) -> MeasuredLaw {
        self.strung_to_wall = true;
        self.with_damping(LAW_BODY_DAMPING_RATIOS)
    }

    /// How many times as long as the rules' man's folds are, that are `length_cm` long at rest.
    pub fn size_of(length_cm: f64) -> f64 {
        length_cm / LAW_REST_LENGTH_CM
    }

    /// How long at rest (cm) folds are that are `size` times as long as the rules' man's.
    pub fn rest_length_of(size: f64) -> f64 {
        LAW_REST_LENGTH_CM * size
    }

    /**
        The same folds' cover on a body held still (vtl-stream tension=cover): the law as it was first built, its two
        masses' damping ratios that case's own (LAW_DAMPING_RATIOS). */
    pub fn on_a_still_body(folds: Folds) -> MeasuredLaw {
        let mut law = MeasuredLaw { body: false, damping: LAW_DAMPING_RATIOS, ..MeasuredLaw::of(folds) };
        law.tabulate();
        law
    }

    /// The strains the muscles reach as laid (the paper's eq. 55): the cricothyroid at rest, and at its whole.
    pub fn strains(&self) -> (f64, f64) {
        self.strains_with(self.ta)
    }

    /// The same with the thyroarytenoid at the activity `ta`.
    fn strains_with(&self, ta: f64) -> (f64, f64) {
        let at = |ct: f64| LAW_ELONGATION_GAIN * (LAW_TORQUE_RATIO * ct - ta) - LAW_ADDUCTORY_STRAIN * self.lc;
        (at(0.0), at(1.0))
    }

    /**
        The thyroarytenoid's activity at a register's share (0, chest: as laid; 1, falsetto and head voice: none): the
        register is the muscle's (research/VOCALWIND_DEEPER_MODELS.md 1.12, *The masses' register*; Z. Zhang 2016,
        doi:10.1121/1.4964509: falsetto the cricothyroid's stretch with the thyroarytenoid slack), every share between. */
    pub fn ta_at_register(&self, register: f64) -> f64 {
        self.ta * (1.0 - register.clamp(0.0, 1.0))
    }

    /**
        The share of their thickness the folds keep at a register's share, beyond their strain's own thinning: 1 in
        chest, `register_thinning` in falsetto, straight between. */
    pub fn thinned_at_register(&self, register: f64) -> f64 {
        1.0 - register.clamp(0.0, 1.0) * (1.0 - self.register_thinning)
    }

    /**
        The register's own thinning laid from a measured fold's medial thickness in chest (`chest`: Hz, mm) and in
        head voice (`head`): the measured ratio over what these folds' own rule gives between the two -- their
        thickness at the strain of the chest's pitch at a register of 0 and of the head's at a register of 1 (eq. 59)
        -- so that between those two notes they thin as the measured ones did; never thicker than the rule. As
        SecondMechanism::measured lays it on the laid folds (voices/measured-singing.json `register.thickness`: one
        soprano's, Z. Zhang et al. 2026, doi:10.1121/10.0044145).

        Lumped from the section's modes the folds' frequency moves as they thin, so the head's strain is read on
        tables made with the thinning itself: laid SECTION_THINNING_ROUNDS times, the tables made again after each. */
    pub fn lay_register_thinning(&mut self, chest: (f64, f64), head: (f64, f64)) {
        let rest = self.rest_thickness;
        let by_rule = |strain: f64| rest / (1.0 + LAW_THICKNESS_STRAIN * strain);
        let moves = self.sectioned.is_some() || self.is_wedged();
        for _ in 0..if moves { SECTION_THINNING_ROUNDS } else { 1 } {
            let own = by_rule(self.at_register(head.0, 1.0).0) / by_rule(self.at_register(chest.0, 0.0).0);
            self.register_thinning = (head.1 / chest.1 / own).min(1.0);
            if moves {
                self.tabulate();
            }
        }
    }

    /**
        The tables made again: at the thyroarytenoid's activity as laid and at each of LAW_REGISTER_STEPS even shares of
        it down to none, each strain from the least to the most the muscles reach there, LAW_TABLE_STEP apart, with the
        folds' lowest own frequency, kept where it rises. */
    /*
        (lumped from the section's modes: its grid made again where the folds' numbers have changed)

        (the feet the folds reach down by, the muscle let go at each share of the thickness they keep)

        (and each note's muscles' own tables, where they are laid) */
    pub fn tabulate(&mut self) {
        if let Some(key) = self.sectioned.as_ref().map(|_| self.section_key()) {
            if self.sectioned.as_ref().is_some_and(|s| s.key != key) {
                self.sectioned = Some(self.section_grid());
            }
        }
        self.lay_measured_section();
        self.tables.clear();
        for k in 0..=LAW_REGISTER_STEPS {
            let register = k as f64 / LAW_REGISTER_STEPS as f64;
            let (ta, thinned) = (self.ta_at_register(register), self.thinned_at_register(register));
            let table = self.pitch_table(self.strains_with(ta), ta, thinned, false);
            self.tables.push(table);
        }
        let (deepest, toward) = self.thin_place(self.register_thinning);
        self.feet = (0..=deepest + (toward > 0.0) as usize)
            .map(|thin| {
                let thinned = 1.0 - thin as f64 * SECTION_THINNED_STEP;
                (0..=LAW_REGISTER_STEPS)
                    .map(|k| {
                        let ta = self.ta_at_register(k as f64 / LAW_REGISTER_STEPS as f64);
                        self.lowest_hz_with(self.strains_with(ta).0, ta, thinned)
                    })
                    .collect()
            })
            .collect();
        if let Some(muscles) = self.muscles.take() {
            self.lay_muscles(muscles);
        }
    }

    /// The pitches the law reaches as laid: its table's first and last (Hz).
    pub fn reach(&self) -> (f64, f64) {
        self.reach_at_register(0.0)
    }

    /// The pitches it reaches at a register's share: its nearest table's first and last (Hz).
    pub fn reach_at_register(&self, register: f64) -> (f64, f64) {
        let k = (register.clamp(0.0, 1.0) * LAW_REGISTER_STEPS as f64).round() as usize;
        let table = &self.tables[k.min(self.tables.len() - 1)];
        (table.first().map_or(0.0, |p| p.1), table.last().map_or(0.0, |p| p.1))
    }

    /**
        The folds' lowest own frequency at a strain (Hz): the three masses' where the body is laid (the paper's mode
        1, which its results' pitch follows), else the cover's two masses'. */
    pub fn lowest_hz_at(&self, strain: f64) -> f64 {
        self.lowest_hz_with(strain, self.ta, 1.0)
    }

    /**
        The same with the thyroarytenoid at the activity `ta` and the folds keeping `thinned` of their thickness:
        lumped from the section's modes, the frequency its two sound at together (`Lumped::sounding_hz`), which
        moves as the folds thin; on the rules' lumping, which keeps its frequency as they thin, at their whole
        thickness. */
    // (the cover's fibres strung between the cartilages: the mode the cover moves in, `cover_mode`)
    fn lowest_hz_with(&self, strain: f64, ta: f64, thinned: f64) -> f64 {
        if self.is_wedged() {
            return self.sounding_hz_with(strain, ta, thinned);
        }
        if self.sectioned.is_some() {
            return self.lumped_at(strain, ta, thinned).sounding_hz();
        }
        let cover = self.cover_with(strain, ta, 1.0);
        if self.body && self.strung_to_wall {
            cover_mode(&cover, &self.body_with(strain, ta, 1.0))
        } else if self.body {
            modes(&cover, &self.body_with(strain, ta, 1.0))[0]
        } else {
            cover.lowest_hz()
        }
    }

    /**
        The body at a strain (the paper's eqs. 60, 53, 51, 49, 50): its depth the thyroarytenoid's activity's share of
        the muscle's with the ligament's lateral half; its fibres' stress the ligament's and the muscle's, passive and
        active, each by its depth at rest; its spring its shear's over its depth and its fibres' as a string's; its mass. */
    pub fn body_at(&self, strain: f64) -> Body {
        self.body_with(strain, self.ta, 1.0)
    }

    /**
        The same with the thyroarytenoid at the activity `ta` and the folds keeping `thinned` of their thickness
        (`thinned_at_register`). */
    /*
        (with the cover as measured, each layer's shear along its fibres with its stress, as the cover's: the
        ligament's lateral half's as measured, the muscle's the paper's one modulus, on the depth that vibrates) */
    pub fn body_with(&self, strain: f64, ta: f64, thinned: f64) -> Body {
        let length = self.rest_length * (1.0 + strain);
        let thickness = thinned * self.rest_thickness / (1.0 + LAW_THICKNESS_STRAIN * strain);
        let lateral = 1.0 - LAW_LIGAMENT_SHARE;
        let depth = (ta * self.muscle_depth + lateral * self.ligament_depth) / (1.0 + LAW_DEPTH_STRAIN * strain);
        let [greatest, best, falls] = LAW_MUSCLE_ACTIVE;
        let active = ta * DYN_CM2_PER_KPA * greatest * (1.0 - falls * (strain - best) * (strain - best)).max(0.0);
        let muscle = active + passive_stress(&LAW_MUSCLE, strain);
        let stress = (lateral * passive_stress(&LAW_LIGAMENT, strain) * self.ligament_depth + muscle * self.muscle_depth) / depth;
        let shear = DYN_CM2_PER_PA * LAW_BODY_SHEAR_PA;
        let along = if self.cover_measured { (lateral * DYN_CM2_PER_PA * LAW_LIGAMENT_SHEAR_ALONG_PA * self.ligament_depth + shear * ta * self.muscle_depth) / depth } else { 0.0 };
        Body { mass: LAW_TISSUE_DENSITY * length * thickness * depth, spring: BOTH_FACES * shear * (length * thickness / depth) + PI * PI * (stress + along) * (depth / length) * thickness }
    }

    /**
        The strain at which the folds' lowest own frequency is `hz`: read between the table's points, held at its
        ends -- the strain is bounded, and a pitch past its reach is the hold's and the singer's to answer. */
    pub fn strain_for(&self, hz: f64) -> f64 {
        Self::strain_in(&self.tables[0], hz)
    }

    fn strain_in(table: &[(f64, f64)], hz: f64) -> f64 {
        match table.iter().position(|p| p.1 >= hz) {
            None => table.last().map_or(0.0, |p| p.0),
            Some(0) => table[0].0,
            Some(k) => {
                let (a, b) = (table[k - 1], table[k]);
                a.0 + (b.0 - a.0) * (hz - a.1) / (b.1 - a.1)
            }
        }
    }

    /**
        The strain at which the folds' lowest own frequency is `hz` at a register's share, with the thyroarytenoid's
        activity there: the strain read in the two tables about the share and taken between them (at a share of 0,
        `strain_for`'s, to the bit).

        A pitch under the folds' reach there -- under their lowest own frequency with the cricothyroid at rest -- is
        reached as a larynx reaches down: by the thyroarytenoid let go further, the folds keeping the thickness the
        register keeps, to the activity at which their lowest own frequency at rest is that pitch (read between
        their feet there, `feet`, while they fall with the activity), and held at the lowest they so reach below
        that: at no activity, or where their feet turn and rise again -- a foot that rises is no way down. With
        the table's cover, whose lowest frequency the muscle hardly moves, nothing changes: the strain held at its
        least. The reading moves with the pitch, never at once (`under_its_reach_the_law_is_read_without_a_jump`):
        between two tables each is read as far over its own foot as the pitch is over the register's, so that at
        the register's foot both stand at theirs, the least strain, which is where the reach down begins. */
    /*
        (the feet at the thickness the register keeps, between the steps of the share kept about it)

        (down the steps toward no activity while their feet fall: to the first whose foot is under the
        pitch, read between it and the step before; else to the last, or to where the feet turn, and held) */
    pub fn at_register(&self, hz: f64, register: f64) -> (f64, f64) {
        let x = register.clamp(0.0, 1.0) * LAW_REGISTER_STEPS as f64;
        let k = (x as usize).min(LAW_REGISTER_STEPS - 1);
        let w = x - k as f64;
        let first = |j: usize| self.tables[j].first().map_or(0.0, |p| p.1);
        let foot = if w == 0.0 { first(k) } else { (1.0 - w) * first(k) + w * first(k + 1) };
        if self.cover_measured && hz < foot {
            let (thin, toward) = self.thin_place(self.thinned_at_register(register));
            let thin = thin.min(self.feet.len() - 1);
            let at = |j: usize| if toward == 0.0 || thin + 1 >= self.feet.len() { self.feet[thin][j] } else { (1.0 - toward) * self.feet[thin][j] + toward * self.feet[thin + 1][j] };
            let (mut share, mut above) = (x, foot);
            for j in k + 1..=LAW_REGISTER_STEPS {
                let below = at(j);
                if below >= above {
                    break;
                }
                if below <= hz {
                    share += (j as f64 - share) * (above - hz) / (above - below);
                    break;
                }
                (share, above) = (j as f64, below);
            }
            let ta = self.ta * (1.0 - share / LAW_REGISTER_STEPS as f64);
            return (self.strains_with(ta).0, ta);
        }
        let strain = if w == 0.0 { Self::strain_in(&self.tables[k], hz) } else { (1.0 - w) * Self::strain_in(&self.tables[k], hz + first(k) - foot) + w * Self::strain_in(&self.tables[k + 1], hz + first(k + 1) - foot) };
        (strain, self.ta_at_register(register))
    }

    /// The cover at a strain (the paper's eqs. 56, 58, 59, 61, 52, 44 to 48).
    pub fn cover(&self, strain: f64) -> Cover {
        self.cover_with(strain, self.ta, 1.0)
    }

    /**
        The same with the thyroarytenoid at the activity `ta`, which lays the nodal point between its two masses, and
        the folds keeping `thinned` of their thickness (`thinned_at_register`): each mass and its spring go with the
        thickness, so that the folds' lowest own frequency stays, and the spring between the two masses stiffens as
        they thin -- their edges nearer in phase, as a thin fold's are.

        Lumped from the section's modes (`lumped_from_its_section`), the two masses are the plate's two points --
        each at the middle of its region, the lower region the nodal point's share of the thickness, which is then
        the air's two sections' and no property of the tissue's -- carrying the section's two modes: with a the upper
        region's share, the face's mean is (1 - a) x1 + a x2 and its slope over half its height x2 - x1, and the
        modes' masses m, m' and stiffnesses k, k' are, in the two points,
          masses (1 - a)^2 m + m' and a^2 m + m', and a (1 - a) m - m' between them;
          springs (1 - a) k and a k to the wall, and k' - a (1 - a) k between them (it may be negative: the two
          together are a stiffness no less);
        and the tissue's resistance likewise from each mode's own, 2 zeta sqrt(k m). The contact's tissue is the
        cover's pressed over its depth, as on the rules' lumping. */
    /*
        (the nodal point's share of the thickness: the lower mass's, under it)

        (the cover's tissue across its fibres, the plane the paper's one shear modulus is of: where the cover is
        pressed against its body, eq. 25's twice that modulus -- a modulus with nothing bulging beside it -- and
        where its masses rock, eq. 29's modulus itself. The paper's 500 Pa in both; or the cover as measured, its
        modulus across its fibres where pressed and that modulus's shear where rocked -- by its two layers, the
        mucosa and the ligament's medial half, each its own tissue as measured: pressed against the body they give
        one after the other, their depths over their moduli adding; rocked they shear side by side, each
        modulus's shear by its depth.)

        (Its fibres' tension over the folds' thickness as it stands, dyn/cm, and the depth its shear along its
        fibres stands on. The paper's Table I's row: the mucosa's stress on the mucosa's depth. The cover as
        measured: a strand's force -- its stress on its own section at rest times that section, whatever depth
        the paper gives its mucosa -- spread over the thickness, and the strand's section over the thickness at
        rest for its shear. A tension is a force: on the mucosa's depth that stress gave the cover 5.4 times the
        pull of the covers it was measured on, a man's, and 7 times a woman's.)

        (and, as measured, each layer's shear along its fibres with its stress: what a fold bowed along its
        length shears on)

        (each spring: the cover pressed over its depth, and its fibres' tension as a string's, eq. 39 -- to the
        body with the first as the paper lumps it, or to the wall, where the fibres end)

        (the upper margin's wave carried off, where the law has it so: a shear wave's resistance in that plane, on
        the cover's section) */
    pub fn cover_with(&self, strain: f64, ta: f64, thinned: f64) -> Cover {
        let length = self.rest_length * (1.0 + strain);
        let thickness = thinned * self.rest_thickness / (1.0 + LAW_THICKNESS_STRAIN * strain);
        let depth = (self.mucosa_depth + LAW_LIGAMENT_SHARE * self.ligament_depth) / (1.0 + LAW_DEPTH_STRAIN * strain);
        let lower = (1.0 + ta) / LAW_NODAL_SHARE;
        if self.sectioned.is_some() {
            let Lumped { together, rocking } = self.lumped_at(strain, ta, thinned);
            let (below, above) = (lower, 1.0 - lower);
            let split = below * above;
            let pressed = self.across().0 * (length * thickness / depth);
            return Cover {
                length,
                thickness: [below * thickness, above * thickness],
                mass: [below * below * together.mass + rocking.mass, above * above * together.mass + rocking.mass],
                spring: [below * together.stiffness, above * together.stiffness],
                strung: [0.0; 2],
                compressed: [pressed * below, pressed * above],
                coupling: rocking.stiffness - split * together.stiffness,
                radiated: 0.0,
                between: split * together.mass - rocking.mass,
            };
        }
        let (pressed, rocked) = self.across();
        let (fibres, strand) = if self.cover_measured {
            let strand = self.cover_section / self.rest_thickness;
            (strand * (1.0 + LAW_THICKNESS_STRAIN * strain) * measured_cover_stress(strain), strand)
        } else {
            (passive_stress(&self.mucosa, strain) * self.mucosa_depth, 0.0)
        };
        let stress = (fibres + LAW_LIGAMENT_SHARE * passive_stress(&LAW_LIGAMENT, strain) * self.ligament_depth) / depth;
        let along = if self.cover_measured { DYN_CM2_PER_PA * (LAW_COVER_SHEAR_ALONG_PA * strand + LAW_LIGAMENT_SHARE * LAW_LIGAMENT_SHEAR_ALONG_PA * self.ligament_depth) / depth } else { 0.0 };
        let (sheared, strung) = (pressed * (length * thickness / depth), PI * PI * (stress + along) * (depth / length) * thickness);
        let (to_body, to_wall) = if self.strung_to_wall { (sheared, strung) } else { (sheared + strung, 0.0) };
        let split = lower * (1.0 - lower);
        let mass = LAW_TISSUE_DENSITY * length * thickness * depth;
        let radiated = if self.margin_radiates { (LAW_TISSUE_DENSITY * rocked).sqrt() * length * depth } else { 0.0 };
        Cover {
            length,
            thickness: [lower * thickness, (1.0 - lower) * thickness],
            mass: [mass * lower, mass * (1.0 - lower)],
            spring: [to_body * lower, to_body * (1.0 - lower)],
            strung: [to_wall * lower, to_wall * (1.0 - lower)],
            compressed: [sheared * lower, sheared * (1.0 - lower)],
            coupling: (HALF * rocked * (length * depth / thickness) / (A_THIRD - split) - sheared) * split,
            radiated,
            between: 0.0,
        }
    }

    /**
        The cover's tissue across its fibres (dyn/cm2): the modulus it is pressed against its body on, and the one its
        two masses rock on (`cover_with`, with why). */
    fn across(&self) -> (f64, f64) {
        if self.cover_measured {
            let (cover, ligament) = (DYN_CM2_PER_PA * LAW_COVER_TRANSVERSE_MODULUS_PA, DYN_CM2_PER_PA * LAW_LIGAMENT_TRANSVERSE_MODULUS_PA);
            let (deep, half) = (self.mucosa_depth, LAW_LIGAMENT_SHARE * self.ligament_depth);
            let (cover, ligament) = (self.stiffness * cover, self.stiffness * ligament);
            ((deep + half) / (deep / cover + half / ligament), (cover * deep + ligament * half) / ((deep + half) * MODULUS_PER_SHEAR * (1.0 + LAW_COVER_TRANSVERSE_POISSON)))
        } else {
            let shear = DYN_CM2_PER_PA * LAW_COVER_SHEAR_PA;
            (BOTH_FACES * shear, shear)
        }
    }

    /**
        The same law with the folds lumped from their section's own modes (`sectioned`; as every program lays the
        law where it is stepped as one body with the air): the cover as measured, the whole thyroarytenoid to the
        cartilage under it, each mode damped at the tissue's own ratio (SECTION_DAMPING_RATIOS), and no third mass --
        the body is within the two modes. Its tables made again. */
    pub fn lumped_from_its_section(mut self) -> MeasuredLaw {
        (self.cover_measured, self.body, self.strung_to_wall, self.margin_radiates, self.damping) = (true, false, false, false, SECTION_DAMPING_RATIOS);
        self.sectioned = Some(self.section_grid());
        self.tabulate();
        self
    }

    /// Whether the folds are lumped from their section's own modes.
    pub fn is_sectioned(&self) -> bool {
        self.sectioned.is_some()
    }

    /// The folds' numbers the section's grid is made for.
    fn section_key(&self) -> [f64; 8] {
        [self.rest_length, self.rest_thickness, self.mucosa_depth, self.ligament_depth, self.muscle_depth, self.cover_section, self.damping[0], self.damping[1]]
    }

    /**
        The section's grid, empty: its basis for the folds' layers from the wall -- the thyroarytenoid, the ligament
        and the mucosa, by their depths at rest, which shrink alike as the folds lengthen -- and a place for each
        step of the share of their thickness they keep. */
    fn section_grid(&self) -> Sectioned {
        let slices = ((1.0 - SECTION_LEAST_THINNED) / SECTION_THINNED_STEP).round() as usize + 1;
        Sectioned { key: self.section_key(), basis: Basis::of(&[self.muscle_depth, self.ligament_depth, self.mucosa_depth]), slices: (0..slices).map(|_| OnceLock::new()).collect(), owned: (0..slices).map(|_| OnceLock::new()).collect() }
    }

    /**
        The grid's strains: the least and the most the muscles reach at any activities (eq. 55), and how many,
        SECTION_STRAIN_STEP apart at the most. */
    fn section_strains(&self) -> (f64, f64, usize) {
        let (least, most) = (self.strain_of(0.0, 1.0, 1.0), self.strain_of(1.0, 0.0, -1.0));
        (least, most, ((most - least) / SECTION_STRAIN_STEP).ceil() as usize + 1)
    }

    /**
        The folds' section at a strain, the thyroarytenoid at the activity `ta`, keeping `thinned` of their thickness
        (src/v24/section.rs): its layers from the wall, each with its shear modulus across its fibres and what holds
        it along them -- the force its fibres carry over the thickness, their stress on their depth at rest with the
        shear along them, over its depth as it stands. The thyroarytenoid whole, to the cartilage: what of it swings
        is the mechanics', where the rules lay a depth "in vibration" by its activity (their eq. 60). Its stress
        passive and active (eqs. 51, 53), its shear the rules' one modulus both ways; the ligament's stress the rules'
        (their Table I) and its shears as measured; the mucosa's a measured cover's strand's force
        (`measured_cover_stress`) and its shears as measured, its loss in them a rheometer's at the pitch `hz`
        (`mucosa_damping`; acoustics/tract.json `foldsLaw`). Of what holds a layer along its fibres, the shear
        along them is the part its tissue is strained in (`Layer::slid`): the fibres' stress loses nothing. */
    fn section_at(&self, strain: f64, ta: f64, thinned: f64, hz: f64) -> Section {
        let shrunk = 1.0 + LAW_DEPTH_STRAIN * strain;
        let [greatest, best, falls] = LAW_MUSCLE_ACTIVE;
        let active = ta * DYN_CM2_PER_KPA * greatest * (1.0 - falls * (strain - best) * (strain - best)).max(0.0);
        let body = DYN_CM2_PER_PA * LAW_BODY_SHEAR_PA;
        let shear = |modulus: f64| DYN_CM2_PER_PA * modulus / (MODULUS_PER_SHEAR * (1.0 + LAW_COVER_TRANSVERSE_POISSON));
        let strand = self.cover_section / self.rest_thickness;
        let slid_along = strand * DYN_CM2_PER_PA * LAW_COVER_SHEAR_ALONG_PA;
        let pulled = strand * (1.0 + LAW_THICKNESS_STRAIN * strain) * measured_cover_stress(strain) + slid_along;
        Section {
            depth: (self.muscle_depth + self.ligament_depth + self.mucosa_depth) / shrunk,
            thickness: thinned * self.rest_thickness / (1.0 + LAW_THICKNESS_STRAIN * strain),
            length: self.rest_length * (1.0 + strain),
            density: LAW_TISSUE_DENSITY,
            layers: vec![
                Layer { shear: body, along: (active + passive_stress(&LAW_MUSCLE, strain) + body) * shrunk, slid: body * shrunk, damping: None },
                Layer { shear: shear(LAW_LIGAMENT_TRANSVERSE_MODULUS_PA), along: (passive_stress(&LAW_LIGAMENT, strain) + DYN_CM2_PER_PA * LAW_LIGAMENT_SHEAR_ALONG_PA) * shrunk, slid: DYN_CM2_PER_PA * LAW_LIGAMENT_SHEAR_ALONG_PA * shrunk, damping: None },
                Layer { shear: shear(LAW_COVER_TRANSVERSE_MODULUS_PA), along: pulled * shrunk / self.mucosa_depth, slid: slid_along * shrunk / self.mucosa_depth, damping: Some(mucosa_damping(hz)) },
            ],
        }
    }

    /**
        The folds' two lumped modes at a posture, from their section itself (`section_at`, on the grid's `basis`). The
        mucosa's loss is a rheometer's at the pitch the folds swing at, the pitch the two modes sound at together,
        which no tissue's loss moves: so the section is lumped at the highest pitch the rheometer measured, for that
        pitch, and then at it. */
    fn lumped_of(&self, basis: &Basis, strain: f64, ta: f64, thinned: f64) -> Lumped {
        let sounding = basis.lumped(&self.section_at(strain, ta, thinned, LAW_MUCOSA_SHEAR_MEASURED_HZ[1]), self.damping).sounding_hz();
        basis.lumped(&self.section_at(strain, ta, thinned, sounding), self.damping)
    }

    /**
        The same law with the folds carrying their section's own modes (`own_modes`; research/VOCALWIND_DEEPER_MODELS.md
        1.6, *The folds as their section's own modes*): every mode of each family, each with its own share of the
        face's motion and its own damping, where the lumping keeps one a family read through a bandwidth. The law's
        tables from a strain to a pitch stay the lumping's. */
    pub fn with_its_section_s_own_modes(mut self) -> MeasuredLaw {
        self.own_modes = true;
        self
    }

    /// Whether the folds carry their section's own modes.
    pub fn carries_own_modes(&self) -> bool {
        self.own_modes
    }

    /**
        The folds' own modes at a posture, from their section itself (`section_at`, on the grid's `basis`), the
        mucosa's loss at the pitch the two lumped modes sound at (`lumped_of`). */
    fn modal_of(&self, basis: &Basis, strain: f64, ta: f64, thinned: f64) -> Modal {
        let sounding = self.lumped_of(basis, strain, ta, thinned).sounding_hz();
        basis.modal(&self.section_at(strain, ta, thinned, sounding), self.damping)
    }

    /**
        The folds' own modes at a posture (`sectioned`): the section's, every one, read in the grid as the lumping is
        (`lumped_at`: straight between its points, each mode by its place in its family, held at the grid's ends)
        where the folds carry them (`own_modes`); else the two lumped modes, one a family. */
    pub fn modal_at(&self, strain: f64, ta: f64, thinned: f64) -> Modal {
        if !self.own_modes {
            return Modal::of(&self.lumped_at(strain, ta, thinned));
        }
        let Some(grid) = &self.sectioned else { panic!("the law is not lumped from its section") };
        let (least, most, count) = self.section_strains();
        let activities = LAW_MUSCLE_STEPS + 1;
        let slice = |k: usize| {
            grid.owned[k].get_or_init(|| {
                let kept = 1.0 - k as f64 * SECTION_THINNED_STEP;
                (0..count * activities).map(|at| self.modal_of(&grid.basis, least + (most - least) * (at / activities) as f64 / (count - 1) as f64, (at % activities) as f64 / LAW_MUSCLE_STEPS as f64, kept)).collect()
            })
        };
        let x = ((strain - least) / (most - least) * (count - 1) as f64).clamp(0.0, (count - 1) as f64);
        let i = (x as usize).min(count - 2);
        let y = ta.clamp(0.0, 1.0) * LAW_MUSCLE_STEPS as f64;
        let a = (y as usize).min(LAW_MUSCLE_STEPS - 1);
        let within = |nodes: &Vec<Modal>| {
            let along = |a: usize| nodes[i * activities + a].toward(&nodes[(i + 1) * activities + a], x - i as f64);
            along(a).toward(&along(a + 1), y - a as f64)
        };
        let (k, w) = self.thin_place(thinned);
        if w == 0.0 {
            within(slice(k))
        } else {
            within(slice(k)).toward(&within(slice(k + 1)), w)
        }
    }

    /**
        Where a share of the thickness kept lies among the grid's steps: the step at or over it, and how far toward
        the next (nothing at a step itself, so that folds keeping all their thickness read one table). */
    fn thin_place(&self, thinned: f64) -> (usize, f64) {
        let last = self.wedge_slices().or(self.sectioned.as_ref().map(|s| s.slices.len())).map_or(0, |slices| slices - 1);
        let x = ((1.0 - thinned) / SECTION_THINNED_STEP).clamp(0.0, last as f64);
        let k = (x as usize).min(last.saturating_sub(1));
        if x >= last as f64 {
            (last, 0.0)
        } else {
            (k, x - k as f64)
        }
    }

    /**
        The folds' two lumped modes at a posture (`sectioned`): read in the grid, straight between its points along
        the strain, the thyroarytenoid's activity and the share of the thickness kept, held at its ends. */
    pub fn lumped_at(&self, strain: f64, ta: f64, thinned: f64) -> Lumped {
        let Some(grid) = &self.sectioned else { panic!("the law is not lumped from its section") };
        let (least, most, count) = self.section_strains();
        let activities = LAW_MUSCLE_STEPS + 1;
        let slice = |k: usize| {
            grid.slices[k].get_or_init(|| {
                let kept = 1.0 - k as f64 * SECTION_THINNED_STEP;
                (0..count * activities).map(|at| self.lumped_of(&grid.basis, least + (most - least) * (at / activities) as f64 / (count - 1) as f64, (at % activities) as f64 / LAW_MUSCLE_STEPS as f64, kept)).collect()
            })
        };
        let x = ((strain - least) / (most - least) * (count - 1) as f64).clamp(0.0, (count - 1) as f64);
        let i = (x as usize).min(count - 2);
        let y = ta.clamp(0.0, 1.0) * LAW_MUSCLE_STEPS as f64;
        let a = (y as usize).min(LAW_MUSCLE_STEPS - 1);
        let within = |nodes: &Vec<Lumped>| {
            let along = |a: usize| nodes[i * activities + a].toward(&nodes[(i + 1) * activities + a], x - i as f64);
            along(a).toward(&along(a + 1), y - a as f64)
        };
        let (k, w) = self.thin_place(thinned);
        if w == 0.0 {
            within(slice(k))
        } else {
            within(slice(k)).toward(&within(slice(k + 1)), w)
        }
    }

    /** Natural frequencies can fall as an initially compressed
    fold lengthens. For calibrated sections use the continuous
    rising branch that reaches full extension. Retaining each
    successive record high from the compressed end would bridge
    the whole valley with one interval of the inverse. Direct
    muscle commands can still take the shorter lengths. */
    fn pitch_table(&self, (least, most): (f64, f64), ta: f64, thinned: f64, rising: bool) -> Vec<(f64, f64)> {
        let steps = ((most - least) / LAW_TABLE_STEP).round().max(1.0) as usize;
        let mut table: Vec<(f64, f64)> = Vec::new();
        for i in 0..=steps {
            let strain = least + (most - least) * i as f64 / steps as f64;
            let hz = self.lowest_hz_with(strain, ta, thinned);
            if table.last().is_some_and(|last| hz <= last.1) {
                if !rising { continue }
                table.clear();
            }
            table.push((strain, hz));
        }
        table
    }

    /**
        Each note's muscles laid (`muscles`): its table kept, and the tables it reads the strain in made -- at each of
        LAW_MUSCLE_STEPS even steps of the thyroarytenoid's activity from none to its whole, each strain from the
        least to the most the muscles reach at any activity of the lateral cricoarytenoid from none to its whole,
        LAW_TABLE_STEP apart, with the folds' own frequency there. The
        measured and lumped sections keep a connected rising branch. */
    // (lumped from the section's modes: at each step of the thickness kept from all of it to the register's own)
    pub fn lay_muscles(&mut self, muscles: Muscles) {
        self.by_activity.clear();
        let (deepest, toward) = self.thin_place(self.register_thinning);
        for thin in 0..=deepest + (toward > 0.0) as usize {
            let thinned = 1.0 - thin as f64 * SECTION_THINNED_STEP;
            let mut tables = Vec::new();
            for k in 0..=LAW_MUSCLE_STEPS {
                let ta = k as f64 / LAW_MUSCLE_STEPS as f64;
                let (least, most) = (self.strain_of(0.0, ta, 1.0), self.strain_of(1.0, ta, 0.0));
                tables.push(self.pitch_table((least, most), ta, thinned, self.is_wedged() || self.is_sectioned()));
            }
            self.by_activity.push(tables);
        }
        self.muscles = Some(muscles);
    }

    /**
        The strain three activities give (the paper's eq. 55): the cricothyroid's, the thyroarytenoid's and the lateral
        cricoarytenoid's. */
    fn strain_of(&self, ct: f64, ta: f64, lc: f64) -> f64 {
        LAW_ELONGATION_GAIN * (LAW_TORQUE_RATIO * ct - ta) - LAW_ADDUCTORY_STRAIN * lc
    }

    /**
        A note's strain and its thyroarytenoid's and lateral cricoarytenoid's activities: the pitch asked `asked_hz`
        and the register read in the note's muscles where they are laid, and the strain at which the folds' own
        frequency at that thyroarytenoid activity is the pitch told `told_hz` -- read in the two tables about the
        activity and taken between them, held within what the cricothyroid reaches from rest to its whole at those two
        activities. Without them, `at_register`'s at the pitch told and the activity the law is laid at. */
    // (lumped from the section's modes: between the tables about the thickness the register keeps)
    pub fn at_note(&self, asked_hz: f64, told_hz: f64, register: f64) -> (f64, f64, f64) {
        let Some(muscles) = &self.muscles else {
            let (strain, ta) = self.at_register(told_hz, register);
            return (strain, ta, self.lc);
        };
        let [ta, lc] = muscles.at(asked_hz, register);
        let x = ta.clamp(0.0, 1.0) * LAW_MUSCLE_STEPS as f64;
        let k = (x as usize).min(LAW_MUSCLE_STEPS - 1);
        let w = x - k as f64;
        let read_in = |tables: &Vec<Vec<(f64, f64)>>| if w == 0.0 { Self::strain_in(&tables[k], told_hz) } else { (1.0 - w) * Self::strain_in(&tables[k], told_hz) + w * Self::strain_in(&tables[k + 1], told_hz) };
        let (thin, toward) = self.thin_place(self.thinned_at_register(register));
        let thin = thin.min(self.by_activity.len() - 1);
        let read = if toward == 0.0 || thin + 1 >= self.by_activity.len() { read_in(&self.by_activity[thin]) } else { (1.0 - toward) * read_in(&self.by_activity[thin]) + toward * read_in(&self.by_activity[thin + 1]) };
        (read.clamp(self.strain_of(0.0, ta, lc), self.strain_of(1.0, ta, lc)), ta, lc)
    }

    /**
        The lateral cricoarytenoid's activity the law is laid at where no note's muscles are laid: the one at which
        the adduction rule (eq. 62) lays a man's upper margin the authors' own program's distance from the midline
        (LAW_REST_DISTANCE_CM), the same for every body. */
    pub fn neutral_lc() -> f64 {
        Self::adducted_to(LAW_REST_DISTANCE_CM)
    }

    /// The lateral cricoarytenoid's activity at which that rule lays a man's upper margin `distance` from the midline.
    fn adducted_to(distance: f64) -> f64 {
        (1.0 - distance / (LAW_ADDUCTION_GAP * LAW_REST_LENGTH_CM)) / LAW_ADDUCTION_GAIN
    }

    /**
        The folds' rest by two activities (the paper's adduction and convergence rules, its eqs. 62 and 63): the
        glottis's half-width at the vocal processes at the lower margin and at the upper (cm) -- the upper a quarter
        of the folds' rest length with the lateral cricoarytenoid at rest, nothing at half its activity and pressed
        beyond; the lower wider than it by 0.05 of the folds' thickness `thickness` (cm) with the thyroarytenoid
        slack, alike at a third of its activity and narrower by 0.1 of the thickness at its whole; on the section as
        measured, narrower by the bulge measured in living larynges (WEDGE_SLANT). */
    pub fn posture(&self, ta: f64, lc: f64, thickness: f64) -> [f64; 2] {
        let upper = LAW_ADDUCTION_GAP * self.rest_length * (1.0 - LAW_ADDUCTION_GAIN * lc);
        let slant = if self.is_wedged() { WEDGE_SLANT } else { LAW_CONVERGENCE - LAW_CONVERGENCE_BY_TA * ta };
        [upper + thickness * slant, upper]
    }

    /**
        The same law with its upper margin's wave carried off (`margin_radiates`; vtl-stream margin=radiating, an
        experiment's). */
    pub fn with_the_margin_radiating(mut self) -> MeasuredLaw {
        self.margin_radiates = true;
        self
    }
}

impl Default for Masses {
    fn default() -> Self {
        Masses::new(OWN_STATICS)
    }
}

impl Masses {
    pub fn new(statics: [f64; NUM_STATIC_PARAMS]) -> Masses {
        Masses {
            statics,
            flutter_fixed: None,
            centred: false,
            pressures_before: None,
            before: [0.0; 2],
            now: [0.0; 2],
            steps: 0,
            reader: CycleReader::default(),
            hold: None,
            map: None,
            lung_dpa: 0.0,
            traced_dpa: [0.0; TRACED_SIDES],
            register: 0.0,
            vowel: VowelSung::default(),
            following: false,
            asked_hz: 0.0,
            modal_rest: [0.0; 2],
            measured: None,
            exposure: None,
            cover_memory: None,
            bilateral: None,
            posterior_taper: 0.,
            posterior_jet_cm: None,
            body_before: 0.0,
            body_now: 0.0,
            paper_contact: false,
            met: [0.0; 2],
            exact: false,
            wave: true,
            escape: false,
            plate: false,
            moved: [0.0; 2],
            middle: [0.0; 2],
            kept: None,
            modes: None,
            unsettled: 0,
            newton_steps: 0,
            pressed: [f64::NEG_INFINITY; 2],
            cushioned: [f64::NEG_INFINITY; 2],
            paced: false,
            stood: None,
            activation: None,
            edge: [0.; PAIR],
            pace: None,
            flutter: 1.0,
            standing: None,
        }
    }

    /**
        Each mass, each mass's spring and contact spring, and the spring between them at the tension `q` (g, dyn/cm):
        2.4's, each mass over Q and each spring times it, the spring between them the same at every tension, which lets
        them oscillate to 600 Hz and over; or the law from measured larynges' (`measured`). */
    /*
        (the law from measured larynges: the cover at the strain of the pitch told; each contact spring its tissue's,
        the cover compressed over its depth where the folds press each other -- the same tissue as its spring
        pressed against its body, on the closed part's share of its face (research/VOCALWIND_DEEPER_MODELS.md 1.6,
        *The contact as its tissue*) -- where 2.4's statics lay it three times the mass's spring, Ishizaka and
        Flanagan's stiffening by design)

        (each mass's whole stiffness, its fibres' own to the wall with it: the mass's one spring where its body
        is held still, the wall; and where the folds' posture stands, the flutter on their own frequency) */
    fn by_tension(&self, q: f64) -> ([f64; 2], [f64; 2], [f64; 2], f64) {
        let s = &self.statics;
        if let Some(law) = &self.measured {
            let cover = self.cover_at(law, q);
            let whole = [cover.spring[0] + cover.strung[0], cover.spring[1] + cover.strung[1]];
            let r = self.fluttered();
            let spring = if law.body { cover.spring } else { whole };
            return (cover.mass.map(|m| m / r), spring.map(|k| k * r), cover.compressed.map(|k| k * r), cover.coupling * r);
        }
        ([s[MASS_1] / q, s[MASS_2] / q], [s[SPRING_K_1] * q, s[SPRING_K_2] * q], [s[CONTACT_SPRING_K_1] * q, s[CONTACT_SPRING_K_2] * q], s[COUPLING_SPRING_K])
    }

    /**
        Where the law lumps the folds from their section, at the tension `q`: the modes they are stepped on -- the
        two lumped ones, one a family, or their section's own, every one of each (`MeasuredLaw::modal_at`) -- with
        the flutter on them, a mode's share going as its mass inverted and its square frequency as its stiffness
        over its mass; the lower region's share of the folds' thickness, by which the face's two coordinates are
        the two points' (`MeasuredLaw::cover_with`); and the mode they move alike in as the lumping reads it, its
        mass and its stiffness (g and dyn/cm, one fold's), whose time constant the contact's resistance is laid by. */
    fn modal_by_tension(&self, q: f64) -> Option<(Modal, f64, [f64; 2])> {
        let law = self.measured.as_ref().filter(|law| law.is_sectioned())?;
        let (strain, ta) = self.note_at(law, q);
        let thinned = law.thinned_at_register(self.register);
        let lumped = law.lumped_at(strain, ta, thinned);
        let mut modal = if law.carries_own_modes() { law.modal_at(strain, ta, thinned) } else { Modal::of(&lumped) };
        let r = self.fluttered();
        for mode in modal.together.iter_mut().chain(modal.rocking.iter_mut()) {
            (mode.share, mode.square) = (mode.share * r, mode.square * r * r);
        }
        Some((modal, (1.0 + ta) / LAW_NODAL_SHARE, [lumped.together.mass / r, lumped.together.stiffness * r]))
    }

    /** Titze and Story 2002, equations 55 and 62. Infer CT at the
    calibrated target, then let individual commands displace that
    target. The model keeps the net pull of LCA and opposing PCA.
    It has no separate stiffness law for antagonist co-contraction. */
    fn ct(strain: f64, ta: f64, lc: f64) -> f64 {
        (strain + LAW_ELONGATION_GAIN * ta + LAW_ADDUCTORY_STRAIN * lc)
            / (LAW_ELONGATION_GAIN * LAW_TORQUE_RATIO)
    }

    fn activities(&self, (strain, ta, lc): (f64, f64, f64)) -> [f64; QUADRUPLE] {
        let ct = Self::ct(strain, ta, lc);
        let base = [ct, ta, lc.max(0.), (-lc).max(0.)];
        let active = self.activation.map_or(base, |command| std::array::from_fn(|k| {
            let [w, y] = command[k];
            ((1. - w.clamp(0., 1.)) * base[k] + y).clamp(0., 1.)
        }));
        self.bilateral.as_deref().map_or(active, |b| b.mean(active))
    }

    fn driven(&self, law: &MeasuredLaw, told: f64) -> (f64, f64, f64) {
        let natural = law.at_note(self.asked_hz, told, self.register);
        if self.activation.is_none() && !self.bilateral.as_ref().is_some_and(|b| b.commands()) { return natural; }
        let [ct, ta, lca, pca] = self.activities(natural);
        let lc = lca - pca;
        (law.strain_of(ct, ta, lc), ta, lc)
    }

    /** Fraction of full medial height retained after stretching.
    Vary the section without changing the note, register or their
    calibration. The measured grid bounds an explicit request. */
    fn edge_fraction(&self, law: &MeasuredLaw) -> f64 {
        let base = law.thinned_at_register(self.register);
        let [w, y] = self.edge;
        if w == 0. && y == 0. { return base }
        ((1. - w.clamp(0., 1.)) * base + y).clamp(SECTION_LEAST_THINNED, 1.)
    }

    pub(super) fn posture(&self) -> Option<super::passive::LaryngealPosture> {
        let (law, pace) = (self.measured.as_ref()?, self.pace.as_ref()?);
        let (_, ta, lc) = self.stood?;
        let base = law.muscles.as_ref().map_or(law.lc, |map| map.at(self.asked_hz, self.register)[1]);
        let [_, _, lca, pca] = self.activities((0., 0., base));
        let activity = [Self::ct(pace.asked(), ta, lc), ta, lca, pca];
        let edge_fraction = self.edge_fraction(law);
        let [told_hz, map_cents, hold_cents, ..] = self.traced();
        Some(super::passive::LaryngealPosture {
            told_hz, map_cents, hold_cents, lung_dpa: self.lung_dpa,
            edge_fraction,
            thickness_cm: edge_fraction * law.rest_thickness / (1. + LAW_THICKNESS_STRAIN * pace.strain),
            note_hz: self.asked_hz, register: self.register, activity, target: pace.asked(), strain: pace.strain,
        })
    }

    /**
        The law's note at the tension `q`: its strain and its thyroarytenoid's activity (MeasuredLaw::at_note, at the
        pitch asked, the pitch that tension stands for and the register) -- the posture the folds stand at, where it
        is paced (`paced`). */
    fn note_at(&self, law: &MeasuredLaw, q: f64) -> (f64, f64) {
        if let Some((strain, ta, _)) = self.stood {
            return (strain, ta);
        }
        let (strain, ta, _) = self.driven(law, self.pitch_at(q));
        (strain, ta)
    }

    /**
        The folds' posture stood for the step `dt` (`paced`): the law's at the note's tension `note` at their first
        step, else its strain moved toward the law's as their muscles move it (`Pace::step`: no faster than they
        shorten, that speed made and unmade no faster than their force), its activities the law's; and the step's
        flutter, the pitch the tension `fluttered` stands for over the note's. */
    fn stand(&mut self, dt: f64, note: f64, fluttered: f64) {
        let (strain, ta, lc) = match self.measured.as_ref() {
            Some(law) if self.paced => self.driven(law, self.pitch_at(note)),
            _ => return,
        };
        let strain = match self.pace.as_mut() {
            None => self.pace.insert(Pace::at(strain)).strain,
            Some(pace) => pace.step(dt, strain),
        };
        self.stood = Some((strain, ta, lc));
        let pitch = self.pitch_at(note);
        self.flutter = if pitch > 0.0 { self.pitch_at(fluttered) / pitch } else { 1.0 };
    }


    /**
        The flutter the folds' masses and stiffnesses are scaled by: the step's where their posture stands (`paced`),
        else none -- the law reads it in the pitch told. */
    fn fluttered(&self) -> f64 {
        if self.stood.is_some() {
            self.flutter
        } else {
            1.0
        }
    }

    /// The law's cover at the tension `q`, as the register thins it.
    fn cover_at(&self, law: &MeasuredLaw, q: f64) -> Cover {
        let (strain, ta) = self.note_at(law, q);
        law.cover_with(strain, ta, law.thinned_at_register(self.register))
    }

    /**
        Each of the cover's masses' fibres' spring to the wall at the tension `q` (dyn/cm), the law's where its cover's
        fibres are strung between the cartilages over a body that moves (`MeasuredLaw::strung_to_wall`; none else),
        and the resistance its upper margin's wave is carried off by (g/s; `Cover::radiated`). */
    // (the flutter on the springs; a resistance, as the square root of a mass times a stiffness, keeps)
    fn strung_by_tension(&self, q: f64) -> ([f64; 2], f64) {
        let Some(law) = self.measured.as_ref().filter(|law| law.body && (law.strung_to_wall || law.margin_radiates)) else { return ([0.0; 2], 0.0) };
        let cover = self.cover_at(law, q);
        let r = self.fluttered();
        (if law.strung_to_wall { cover.strung.map(|k| k * r) } else { [0.0; 2] }, cover.radiated)
    }

    /**
        The body under the cover at the tension `q`, with its damping ratio, where the law from measured larynges lays
        one; and its displacement from its rest now (cm). */
    fn body_by_tension(&self, q: f64) -> Option<(Body, f64)> {
        let law = self.measured.as_ref().filter(|law| law.body)?;
        let (strain, ta) = self.note_at(law, q);
        let (body, r) = (law.body_with(strain, ta, law.thinned_at_register(self.register)), self.fluttered());
        Some((Body { mass: body.mass / r, spring: body.spring * r }, law.body_damping))
    }

    /**
        The rest the folds are laid at (cm; the lower mass's, the upper's): where the law from measured larynges lays
        them, its own posture at the note (MeasuredLaw::posture, at the note's two activities -- each note's muscles'
        where they are laid, else the law's own -- and the folds' thickness there) with what the glottis's two
        controls `rest` ask beyond the speaker's modal shape (`modal_rest`) added to it: the muscles that set the
        folds' stiffness set their posture too, where the modal shape's two rest displacements were designed for 2.4's
        law (research/VOCALWIND_DEEPER_MODELS.md 1.6, *The law's own posture*). Else `rest` itself, 2.4's. */
    pub fn rested(&self, rest: [f64; 2]) -> [f64; 2] {
        let Some(law) = self.measured.as_ref() else { return rest };
        let q = self.tension(self.told(self.asked_hz));
        let (strain, ta, lc) = self.stood.unwrap_or_else(|| self.driven(law, self.pitch_at(q)));
        let thickness = self.edge_fraction(law) * law.rest_thickness / (1.0 + LAW_THICKNESS_STRAIN * strain);
        let laid = law.posture(ta, lc, thickness);
        [laid[0] + rest[0] - self.modal_rest[0], laid[1] + rest[1] - self.modal_rest[1]]
    }

    pub fn body_displacement(&self) -> f64 {
        self.body_now
    }

    /**
        Their control as it stands, for a trace (vtl-stream's VOCALWIND_TRACE; research's, never a setting): the pitch
        their tension law is told (Hz), the map's cents and the hold's in it, the strain asked of them, the strain they
        stand at and its speed (strain a second; none where they are not paced), and the pressures under and over them
        (dPa). */
    pub fn traced(&self) -> [f64; TRACED_VALUES] {
        let map = self.map.as_ref().map_or(0.0, |m| m.cents(self.asked_hz, self.lung_dpa.abs(), self.register, self.vowel));
        let (asked, stood, speed) = self.pace.as_ref().map_or((f64::NAN, f64::NAN, f64::NAN), |p| (p.asked(), p.strain, p.speed));
        let held = self.hold.as_ref().map_or(0.0, |h| h.cents);
        [self.told(self.asked_hz), map, held, asked, stood, speed, self.traced_dpa[0], self.traced_dpa[1]]
    }

    /**
        The pitch their tension law is told for the pitch asked `f0` (Hz): moved by the map's cents at the lung pressure
        and the hold's, where they are set; else `f0` itself. */
    pub fn told(&self, f0: f64) -> f64 {
        self.told_at(f0, self.hold.as_ref().map_or(0.0, |h| h.cents))
    }

    /**
        The pitch told for the pitch asked `f0` (Hz) with the hold at `held` cents: moved by the map's cents at the lung
        pressure, where it is set, and by `held`; else `f0` itself. */
    fn told_at(&self, f0: f64, held: f64) -> f64 {
        let cents = self.map.as_ref().map_or(0.0, |m| m.cents(f0, self.lung_dpa.abs(), self.register, self.vowel)) + held;
        if cents != 0.0 {
            f0 * (cents / OCTAVE_CENTS).exp2()
        } else {
            f0
        }
    }

    /// The cycles read since last taken, cleared.
    pub fn take_cycles(&mut self) -> Cycles {
        self.reader.take()
    }

    /// The most each closed part has been pressed with since last taken (`met`), cleared.
    pub fn take_met(&mut self) -> [f64; 2] {
        std::mem::take(&mut self.met)
    }

    /** Where the folds stand, as a pitch correction in cents.
    A compressed or fully extended fold may lie on a flat part of
    the pitch-to-strain curve. When the previous posture is outside
    today's reachable interval, find the closest reachable length.
    Among equivalent commands use the one nearest zero correction.
    A change of register need not send the hold to its octave limit. */
    fn standing_hold(&self, f0: f64) -> Option<f64> {
        let (law, (stood, _, _), held) = (self.measured.as_ref()?, self.stood?, self.hold.as_ref()?.cents);
        let strain = |held: f64| self.driven(law, self.pitch_at(self.tension(self.told_at(f0, held)))).0;
        Self::correction_at(stood, held, strain)
    }

    fn correction_at(stood: f64, held: f64, strain: impl Fn(f64) -> f64) -> Option<f64> {
        let now = strain(held);
        if now == stood && (held == 0. || strain(held.signum() * PITCH_HOLD_MOST_CENTS) != stood) {
            return None;
        }
        let at_rest = strain(0.);
        let up = stood > at_rest;
        let mut end = if up { PITCH_HOLD_MOST_CENTS } else { -PITCH_HOLD_MOST_CENTS };
        let reach = strain(end);
        let target = if up { reach.min(stood) } else { reach.max(stood) };
        if target == at_rest { return (held != 0.).then_some(0.) }
        let mut begin = 0.;
        loop {
            let middle = begin + HALF * (end - begin);
            if middle == begin || middle == end { return (end != held).then_some(end) }
            let at = strain(middle);
            if (up && at >= target) || (!up && at <= target) {
                end = middle;
            } else {
                begin = middle;
            }
        }
    }

    /**
        The step just taken read for a cycle's end (CycleReader::step), `asked_hz` the pitch asked at it (with its
        flutter), and the hold moved by the error of a cycle that ended there -- from where the folds stand, told as the
        hold, at the pitch asked `f0` (`standing_hold`). A hold moved from the one it told before took, cycle after
        cycle, the error of a posture the folds' muscles had not yet brought them to, and told ever further ahead of
        them: the integrator's windup, and its remedy, the integrator kept where its actuator stands (K. J. Åström &
        L. Rundqwist 1989, "Integrator windup and how to avoid it", 1989 American Control Conference, 1693-1698,
        doi:10.23919/ACC.1989.4790464). Where the folds stand at the strain told, as before, to the bit. */
    // (no cycle for PITCH_HOLD_LOST_CYCLES of the pitch asked: the voice has stopped)
    fn read_cycle(&mut self, dt: f64, asked_hz: f64, f0: f64) {
        let start = self.reader.crossed;
        let read = self.reader.step(self.now[0], self.before[0], self.steps as f64 * dt, dt, asked_hz);
        let taken = read.octaves.filter(|_| read.since_start as f64 > PITCH_HOLD_SETTLE_CYCLES);
        let standing = taken.and_then(|_| self.standing_hold(f0));
        if let Some(h) = self.hold.as_mut() {
            if let Some(octaves) = taken {
                let (base, gain) = match (start, self.reader.crossed) {
                    (Some(a), Some(b)) if self.paced && self.measured.as_ref().is_some_and(|m| m.muscles.is_some()) => {
                        let realized = if self.following { h.realized(standing) } else { standing.unwrap_or(h.cents) };
                        (realized, PitchHold::response(b - a))
                    }
                    _ => (standing.unwrap_or(h.cents), PITCH_HOLD_GAIN),
                };
                h.cents = (base - gain * OCTAVE_CENTS * octaves).clamp(-PITCH_HOLD_MOST_CENTS, PITCH_HOLD_MOST_CENTS);
            }
            if read.stopped {
                h.cents = 0.0;
            }
        }
    }

    /// Each mass's displacement from its rest now (cm; lower, upper).
    pub fn displacement(&self) -> [f64; 2] {
        self.now
    }

    /**
        Each mass's displacement at the middle of the step to come (cm): its last step carried on by half of itself,
        as the centred stepping lays the glottis for the acoustics. */
    pub fn middle(&self) -> [f64; 2] {
        std::array::from_fn(|i| self.now[i] + MIDDLE_OF_A_STEP * (self.now[i] - self.before[i]))
    }

    /**
        The displacement the glottis is laid at: the middle of the step to come where stepped centred (carried on from
        the last; as one body with the air, the middle of the move its step found), else now. */
    pub fn laid(&self) -> [f64; 2] {
        if self.exact {
            self.middle
        } else if self.centred {
            self.middle()
        } else {
            self.now
        }
    }

    /// A speaker file's "Triangular glottis" (its static parameters' values, each by its index and its name).
    pub fn from_xml(node: &Node) -> Result<Masses, String> {
        let mut statics = OWN_STATICS;
        if let Some(list) = node.child("static_params") {
            for p in &list.children {
                let index = p.num("index")? as usize;
                let name = p.attr("name").unwrap_or("");
                let own = NAMES.get(index).ok_or_else(|| format!("the triangular glottis's static parameter {index} out of range"))?;
                if *own != name {
                    return Err(format!("the triangular glottis's static parameter {index} is '{name}', not '{own}'"));
                }
                statics[index] = p.num("value")?;
            }
        }
        Ok(Masses::new(statics))
    }

    pub fn reset_motion(&mut self) {
        self.before = [0.0; 2];
        self.now = [0.0; 2];
        (self.body_before, self.body_now) = (0.0, 0.0);
        self.steps = 0;
        self.pressures_before = None;
        self.moved = [0.0; 2];
        self.middle = [0.0; 2];
        self.kept = None;
        self.modes = None;
        self.unsettled = 0;
        self.newton_steps = 0;
        self.pressed = [f64::NEG_INFINITY; 2];
        self.cushioned = [f64::NEG_INFINITY; 2];
        self.met = [0.0; 2];
        self.activation = None;
        self.edge = [0.; PAIR];
        (self.stood, self.pace, self.flutter) = (None, None, 1.0);
        self.standing = None;
        self.reader = CycleReader::default();
        if let Some(h) = self.hold.as_mut() {
            h.cents = 0.0;
        }
    }

    /// The tension Q at a pitch (getTensionParameter).
    pub fn tension(&self, f0: f64) -> f64 {
        super::tension(f0, self.statics[NATURAL_F0], self.statics[F0_DIV_Q], TRIANGULAR_LEAST_F0_DIV_Q_HZ, TRIANGULAR_LEAST_Q)
    }

    /**
        Each mass's damping ratio with the folds apart: the statics', or the law from measured larynges' own
        (LAW_DAMPING_RATIOS, with why). */
    fn damping_ratios(&self) -> [f64; 2] {
        match &self.measured {
            Some(law) => law.damping,
            None => [self.statics[DAMPING_RATIO_1], self.statics[DAMPING_RATIO_2]],
        }
    }

    /**
        The resistance (g/s) the folds' contact adds to a mass where the share `closed` of its length is closed, at its
        mass, whole stiffness and contact's spring (g, dyn/cm) as laid. Under the law from measured larynges its tissue's:
        a Kelvin-Voigt tissue's, the contact's spring on the closed share damped with the time constant the tissue has
        at its measured damping ratio on the mass's whole stiffness (LAW_CONTACT_DAMPING_RATIO, with why). Under 2.4's
        law the C++'s critical damping added on the closed share (TRIANGULAR_CLOSED_DAMPING). */
    fn contact_resistance(&self, mass: f64, whole: f64, contact: f64, closed: f64) -> f64 {
        let critical = 2.0 * (mass * whole).sqrt();
        match self.measured {
            Some(_) => critical * LAW_CONTACT_DAMPING_RATIO * contact * closed / whole,
            None => critical * closed * TRIANGULAR_CLOSED_DAMPING,
        }
    }

    /**
        A mass's whole resistance (g/s) on a wall, its tissue's damping ratio `apart` on its stiffness `spring` and its
        contact's (`contact_resistance`); under 2.4's law summed as the C++ sums them, to the bit. */
    fn resistance(&self, apart: f64, mass: f64, spring: f64, contact: f64, closed: f64) -> f64 {
        match self.measured {
            Some(_) => 2.0 * apart * (mass * spring).sqrt() + self.contact_resistance(mass, spring, contact, closed),
            None => 2.0 * (apart + closed * TRIANGULAR_CLOSED_DAMPING) * (mass * spring).sqrt(),
        }
    }

    /**
        The pitch a tension stands for (Hz): `tension` read back. 2.4's tension is a straight line in the pitch told;
        the law from measured larynges takes the pitch itself, carried to it as that line's tension. */
    fn pitch_at(&self, q: f64) -> f64 {
        self.statics[NATURAL_F0] + (q - 1.0) * self.statics[F0_DIV_Q].max(TRIANGULAR_LEAST_F0_DIV_Q_HZ)
    }

    /// The cords' length and the two masses' thickness at a tension (getLengthAndThickness).
    pub fn length_and_thickness(&self, q: f64) -> (f64, [f64; 2]) {
        if let Some(law) = &self.measured {
            if law.is_wedged() {
                return law.glottis_at(self.note_at(law, q).0, self.edge_fraction(law));
            }
            let cover = self.cover_at(law, q);
            return (cover.length, cover.thickness);
        }
        let factor = q.sqrt();
        (self.statics[REST_LENGTH] * factor, [self.statics[REST_THICKNESS_1] / factor, self.statics[REST_THICKNESS_2] / factor])
    }

    /// Each mass's displacement at the vocal processes (cm from the midline): its rest and its swing, as laid.
    pub fn back(&self, rest: [f64; 2]) -> [f64; 2] {
        let laid = self.laid();
        [rest[0] + laid[0], rest[1] + laid[1]]
    }

    /**
        How much of each mass's length is open and how much in contact, the open part's mean width and where the
        closed part's middle lies, at the pitch `f0` asked and the rest displacements `rest` (getOpenCloseDimensions). */
    pub fn parts(&self, f0: f64, rest: [f64; 2]) -> Parts {
        self.parts_at(f0, rest, self.now)
    }

    /// The same at the masses' displacements `rel` (cm).
    pub fn parts_at(&self, f0: f64, rest: [f64; 2], rel: [f64; 2]) -> Parts {
        let q = self.tension(f0);
        let (cord_length, _) = self.length_and_thickness(q);
        let mut parts = Parts::default();
        for i in 0..2 {
            [parts.open_length[i], parts.contact_length[i], parts.mean_open_width[i], parts.mean_contact_z[i]] = part_of(cord_length, rest[i], rel[i]);
        }
        parts
    }

    /**
        The glottis's two sections as laid (`laid`: now, or the middle of the step to come where stepped centred), at the
        pitch `f0` asked, the rest displacements `rest` and the chink's area (calcGeometry, getTubeData). */
    pub fn geometry(&self, f0: f64, rest: [f64; 2], chink_cm2: f64) -> Geometry {
        let f0 = self.told(f0);
        let chink = if chink_cm2 < 0.0 { 0.0 } else { chink_cm2 };
        let (cord_length, lengths) = self.length_and_thickness(self.tension(f0));
        let parts = self.parts_at(f0, rest, self.laid());
        let areas = [parts.open_length[0] * parts.mean_open_width[0] + chink, parts.open_length[1] * parts.mean_open_width[1] + chink];
        Geometry { rear_at_least: 0., lengths, areas, cord_length, parts, openings: areas, least: areas[0].min(areas[1]) }
    }

    /**
        One step (incTime): `f0` the pitch asked (Hz), `flutter_percent` the geometric glottis's measure of Klatt's
        three sinusoids on it (each p/FLUTTER_MEASURE of a percent of it; `flutter_fixed` in its place where set),
        `rest` the masses' rest displacements at the vocal processes (cm), `pressure_dpa` under the glottis, at its
        lower edge, at its upper edge and above it. */
    /*
        (the pitch told: the pitch asked, or where the hold holds, moved by it; the folds' posture stood at the
        note's, its flutter beside it)

        (the section's two modes share a mass between the two points, which only the exchange steps: setup lays them
        where the folds and the air are one body)

        (alpha: the share of the glottis in contact)

        (The pressures on the masses' open faces, and on the inlet and the outlet: one half for the torque's balance,
        one for the mean.)

        (Where the closed part's middle rests: a triangle's where the folds stand apart, the folds' own where pressed.)

        (The C++'s products as it writes them, left to right: kc*T*T is (kc T) T, T*T*(...) is (T T)(...).) */
    pub fn step(&mut self, dt: f64, f0: f64, flutter_percent: f64, rest: [f64; 2], pressure_dpa: &[f64; 4]) {
        let t = self.steps as f64 * dt;
        let flutter_percent = self.flutter_fixed.unwrap_or(flutter_percent);
        let fluttered = f0 + (flutter_percent / FLUTTER_MEASURE) * (f0 / PERCENT) * FLUTTER_HZ.iter().map(|hz| (2.0 * PI * hz * t).sin()).sum::<f64>();
        let q = self.tension(self.told(fluttered));
        self.stand(dt, self.tension(self.told(f0)), q);
        let [subglottal, lower_edge, upper_edge, supraglottal] = *pressure_dpa;
        let rel = self.now;
        let prev = self.before;
        let (cord_length, thickness) = self.length_and_thickness(q);
        let parts = self.parts(self.told(f0), rest);
        let s = &self.statics;
        debug_assert!(self.measured.as_ref().is_none_or(|law| !law.is_sectioned()), "the folds lumped from their section are stepped as one body with the air");
        let (mass, spring, contact_spring, kc) = self.by_tension(q);
        let alpha = [parts.contact_length[0] / cord_length, parts.contact_length[1] / cord_length];
        let apart = self.damping_ratios();
        let r: [f64; 2] = std::array::from_fn(|i| self.resistance(apart[i], mass[i], spring[i], contact_spring[i], alpha[i]));
        let mut force = [lower_edge * parts.open_length[0] * thickness[0], upper_edge * parts.open_length[1] * thickness[1]];
        force[0] += 0.5 * 0.5 * (subglottal + lower_edge) * s[INLET_LENGTH] * cord_length;
        force[1] += 0.5 * 0.5 * (supraglottal + upper_edge) * s[OUTLET_LENGTH] * cord_length;
        let rest_star: [f64; 2] = std::array::from_fn(|i| if rest[i] >= 0.0 { rest[i] * (1.0 - parts.mean_contact_z[i] / cord_length) } else { rest[i] });
        let a = mass[0] + r[0] * dt + dt * dt * (spring[0] + contact_spring[0] * alpha[0]) + kc * dt * dt;
        let b = -kc * dt * dt;
        let c = -kc * dt * dt;
        let d = mass[1] + r[1] * dt + dt * dt * (spring[1] + contact_spring[1] * alpha[1]) + kc * dt * dt;
        let e = force[0] * dt * dt + 2.0 * mass[0] * rel[0] - mass[0] * prev[0] + r[0] * dt * rel[0] - dt * dt * contact_spring[0] * alpha[0] * rest_star[0];
        let f = force[1] * dt * dt + 2.0 * mass[1] * rel[1] - mass[1] * prev[1] + r[1] * dt * rel[1] - dt * dt * contact_spring[1] * alpha[1] * rest_star[1];
        let mut det = a * d - b * c;
        if det.abs() < TRIANGULAR_EPSILON {
            det = TRIANGULAR_EPSILON;
        }
        self.before = rel;
        self.now = [(e * d - b * f) / det, (a * f - e * c) / det];
        self.steps += 1;
        self.read_cycle(dt, fluttered, f0);
    }

    /**
        One step centred, from the pressures at the instant it is taken about (`pressure_dpa`, the mean of the two
        steps' middles either side: the synthesizer's glottis_after): the masses' inertia as `step` has it, their
        springs -- each mass's own, its contact's and the one between them -- on the mean of the step's three
        displacements, NEWMARK_BETA of the next and of the last, and their damping on the two steps either side,
        N. M. Newmark's average acceleration (1959, "A method of computation for structural dynamics", Journal of the
        Engineering Mechanics Division 85(3), 67-94, doi:10.1061/JMCEA3.0000098), its three-step form. Second order in the step where 2.4's is first:
        its springs on the step's end and its damping on the step behind, each half a step off the instant its
        inertia is taken at, lag the masses' swing and drain it as a damping of the step's own. The forces otherwise
        the C++'s, on the masses as they stand now. */
    /*
        (the pitch told: the pitch asked, or where the hold holds, moved by it; the folds' posture stood at the
        note's, its flutter beside it)

        (the section's two modes share a mass between the two points, which only the exchange steps: setup lays them
        where the folds and the air are one body)

        The paper's three masses, where the law lays its body (Titze & Story 2002, III.A; B. H. Story & I. R. Titze
        1995, doi:10.1121/1.412234): each of the cover's masses on its spring and its tissue's damping to the body,
        the body on its own to the wall; the contact's spring and its damping to the midline still, as the two
        folds meet there. Newmark's average acceleration on the three, as on the two below.

        (the paper's own contact, where asked: no spring nor damping of its own, the closed part pressed by the
        mean of the pressures below and above)

        (each mass's fibres' own spring to the wall, where strung there: its damping ratio is of its whole
        stiffness, each spring damped by its share of it -- the one to the body between the two, the fibres'
        to the wall; and what carries the upper margin's wave off, where the law has it so)

        (the upper margin's wave carried off: the upper mass, the last of the two the wave runs through, held by
        that resistance from the wall -- the tissue beyond it at rest. Held at the plate's upper edge instead,
        the upper mass's place carried on past it as a rigid plate lies, the plate turns about that edge and
        its two masses swing together: tried, 24 November 2026, the upper mass 16 degrees behind the lower
        where it is 31 without, driven from below at 150 Hz.)

        (what the contact pressed each closed part with: its spring's force on the overlap at the part's middle
        over the part's area, or the paper's pressure there)

        (Each mass's stiffness -- its own spring, its contact's and the one between -- and what pushes it at rest: the
        pressures, less its contact's spring held to the closed part's middle.)

        (the springs' part of each displacement already known: 1 - 2 beta of this step's, beta of the last's) */
    pub fn step_centred(&mut self, dt: f64, f0: f64, flutter_percent: f64, rest: [f64; 2], pressure_dpa: &[f64; 4]) {
        let t = self.steps as f64 * dt;
        let flutter_percent = self.flutter_fixed.unwrap_or(flutter_percent);
        let fluttered = f0 + (flutter_percent / FLUTTER_MEASURE) * (f0 / PERCENT) * FLUTTER_HZ.iter().map(|hz| (2.0 * PI * hz * t).sin()).sum::<f64>();
        let q = self.tension(self.told(fluttered));
        self.stand(dt, self.tension(self.told(f0)), q);
        let [subglottal, lower_edge, upper_edge, supraglottal] = *pressure_dpa;
        let (rel, prev) = (self.now, self.before);
        let (cord_length, thickness) = self.length_and_thickness(q);
        let parts = self.parts(self.told(f0), rest);
        let s = &self.statics;
        debug_assert!(self.measured.as_ref().is_none_or(|law| !law.is_sectioned()), "the folds lumped from their section are stepped as one body with the air");
        let (mass, spring, contact_spring, kc) = self.by_tension(q);
        let alpha = [parts.contact_length[0] / cord_length, parts.contact_length[1] / cord_length];
        let apart = self.damping_ratios();
        let r: [f64; 2] = std::array::from_fn(|i| self.resistance(apart[i], mass[i], spring[i], contact_spring[i], alpha[i]));
        let mut force = [lower_edge * parts.open_length[0] * thickness[0], upper_edge * parts.open_length[1] * thickness[1]];
        force[0] += 0.5 * 0.5 * (subglottal + lower_edge) * s[INLET_LENGTH] * cord_length;
        force[1] += 0.5 * 0.5 * (supraglottal + upper_edge) * s[OUTLET_LENGTH] * cord_length;
        let rest_star: [f64; 2] = std::array::from_fn(|i| if rest[i] >= 0.0 { rest[i] * (1.0 - parts.mean_contact_z[i] / cord_length) } else { rest[i] });
        if let Some((body, body_ratio)) = self.body_by_tension(q) {
            let contact_spring = if self.paper_contact { [0.0; 2] } else { contact_spring };
            if self.paper_contact {
                let between = 0.5 * (subglottal + supraglottal);
                for i in 0..2 {
                    force[i] += between * parts.contact_length[i] * thickness[i];
                }
            }
            let (strung, radiated) = self.strung_by_tension(q);
            let whole: [f64; 2] = std::array::from_fn(|i| spring[i] + strung[i]);
            let ratio_on = |i: usize, ratio: f64| 2.0 * ratio * (mass[i] * whole[i]).sqrt();
            let tissue: [f64; 2] = std::array::from_fn(|i| if strung[i] == 0.0 { ratio_on(i, apart[i]) } else { ratio_on(i, apart[i]) * spring[i] / whole[i] });
            let to_wall: [f64; 2] = std::array::from_fn(|i| if strung[i] == 0.0 { 0.0 } else { ratio_on(i, apart[i]) * strung[i] / whole[i] });
            let met: [f64; 2] = std::array::from_fn(|i| self.contact_resistance(mass[i], whole[i], contact_spring[i], alpha[i]));
            let wall = 2.0 * body_ratio * (body.mass * body.spring).sqrt();
            let (at, at_prev) = (self.body_now, self.body_before);
            let mean_known = |now: f64, last: f64| (1.0 - 2.0 * NEWMARK_BETA) * now + NEWMARK_BETA * last;
            let known = [mean_known(rel[0], prev[0]), mean_known(rel[1], prev[1]), mean_known(at, at_prev)];
            let (dt2, damped, sprung) = (dt * dt, dt * MIDDLE_OF_A_STEP, NEWMARK_BETA * dt * dt);
            let own: [f64; 2] = std::array::from_fn(|i| whole[i] + kc + contact_spring[i] * alpha[i]);
            let (mut a, mut b) = ([[0.0; 3]; 3], [0.0; 3]);
            for i in 0..2 {
                let j = 1 - i;
                let rubbed = tissue[i] + met[i] + to_wall[i];
                a[i][i] = mass[i] + damped * rubbed + sprung * own[i];
                a[i][j] = -sprung * kc;
                a[i][2] = -damped * tissue[i] - sprung * spring[i];
                a[2][i] = a[i][2];
                let push = force[i] - contact_spring[i] * alpha[i] * rest_star[i];
                b[i] = dt2 * push + mass[i] * (2.0 * rel[i] - prev[i]) + damped * (rubbed * prev[i] - tissue[i] * at_prev) - dt2 * (own[i] * known[i] - kc * known[j] - spring[i] * known[2]);
            }
            if radiated > 0.0 {
                a[1][1] += damped * radiated;
                b[1] += damped * radiated * prev[1];
            }
            let (rubbed, held) = (wall + tissue[0] + tissue[1], body.spring + spring[0] + spring[1]);
            a[2][2] = body.mass + damped * rubbed + sprung * held;
            b[2] = body.mass * (2.0 * at - at_prev) + damped * (rubbed * at_prev - tissue[0] * prev[0] - tissue[1] * prev[1]) - dt2 * (held * known[2] - spring[0] * known[0] - spring[1] * known[1]);
            let next = solve_small(a, b, false);
            for i in 0..2 {
                let area = parts.contact_length[i] * thickness[i];
                if area > 0.0 {
                    let pressed = if self.paper_contact { 0.5 * (subglottal + supraglottal) } else { -contact_spring[i] * alpha[i] * (next[i] + rest_star[i]) / area };
                    self.met[i] = self.met[i].max(pressed);
                }
            }
            self.before = rel;
            self.now = [next[0], next[1]];
            (self.body_before, self.body_now) = (at, next[2]);
            self.steps += 1;
            self.read_cycle(dt, fluttered, f0);
            return;
        }
        let k = [spring[0] + contact_spring[0] * alpha[0] + kc, spring[1] + contact_spring[1] * alpha[1] + kc];
        let push = [force[0] - contact_spring[0] * alpha[0] * rest_star[0], force[1] - contact_spring[1] * alpha[1] * rest_star[1]];
        let known: [f64; 2] = std::array::from_fn(|i| (1.0 - 2.0 * NEWMARK_BETA) * rel[i] + NEWMARK_BETA * prev[i]);
        let (dt2, damped) = (dt * dt, dt * MIDDLE_OF_A_STEP);
        let a = mass[0] + r[0] * damped + NEWMARK_BETA * dt2 * k[0];
        let b = -NEWMARK_BETA * dt2 * kc;
        let c = b;
        let d = mass[1] + r[1] * damped + NEWMARK_BETA * dt2 * k[1];
        let e = push[0] * dt2 + mass[0] * (2.0 * rel[0] - prev[0]) + r[0] * damped * prev[0] - dt2 * (k[0] * known[0] - kc * known[1]);
        let f = push[1] * dt2 + mass[1] * (2.0 * rel[1] - prev[1]) + r[1] * damped * prev[1] - dt2 * (k[1] * known[1] - kc * known[0]);
        let mut det = a * d - b * c;
        if det.abs() < TRIANGULAR_EPSILON {
            det = TRIANGULAR_EPSILON;
        }
        self.before = rel;
        self.now = [(e * d - b * f) / det, (a * f - e * c) / det];
        self.steps += 1;
        self.read_cycle(dt, fluttered, f0);
    }

    /**
        A step begun as one body with the air: the pitch asked with the glottis's flutter on it (`flutter_percent`, or the
        fixed one), and the tension it is told as; the folds' posture stood for the step (`stand`). */
    fn fluttering(&mut self, dt: f64, f0: f64, flutter_percent: f64) -> [f64; PAIR] {
        let t = self.steps as f64 * dt;
        let flutter_percent = self.flutter_fixed.unwrap_or(flutter_percent);
        let fluttered = f0 + (flutter_percent / FLUTTER_MEASURE) * (f0 / PERCENT) * FLUTTER_HZ.iter().map(|hz| (2.0 * PI * hz * t).sin()).sum::<f64>();
        let told = self.tension(self.told(fluttered));
        self.stand(dt, self.tension(self.told(f0)), told);
        [fluttered, told]
    }

    /**
        One step as one body with the air (research/VOCALWIND_DEEPER_MODELS.md, 1.10, *The exchange made exact*; 20
        November 2026, adopt the proposed exchange): taken before the air's, from the air as it
        stands at the step's start (`air`: PassiveModel::begin_exchange), so that what the folds gain over it the air
        loses, to rounding. The glottis's air is carried through its two sections (`Laid::glottal`): the flow in below
        is the flow between them and what the lower section's walls displace, the flow out above that flow less what
        the upper's do, so that the lower mass's walls take their air from the node below and the upper's from the node
        above, and each wall's pressure comes out as 2.4 lays it -- its node's, less the moving air's dynamic pressure
        there, the flow's inertia and viscosity as far as the section's middle, and the losses of the joins between.
        The folds' momentum, with the squeezed air's mass on them and their part of the edge's momentum (`transfer`),
        changes over the step by the forces at its middle:
          the air's pressure: each node's corrected pressure times the change, over the mass's whole move, of the
          volume its walls bound;
          the moving air: what laying the edge again gives the air (GlottisAir::relaid), with the squeezed air's mass
          and the transfer as they change with the masses' places -- one function of the places, its change between
          the middle of the last move and of this one shared between the masses (`shared_between`);
          the joins' losses and the sections' viscous drops, each on its own flow: what the flow into the lower section
          loses out into the trachea pushes the lower mass's walls in, what the flow out of the upper loses into the
          pharynx pushes the upper's out, and half each section's viscous drop pushes its walls, by its flow's way;
          the contact, from its potential (Laid::contact), its change between those two middles over the move; the
          springs on the mean of the two middles (Newmark's average acceleration); the damping on the whole move.
        The edge's own step is made here with theirs (`middle_flow`), each loss on the flow it is of, and given to
        the air's step as made. The places after are found together, each force above a function of them: by plain
        rounds from the move carried on, then Newton's, a mass let meet the other fold only where the squeezed air
        cannot stop it short, and a last resort along each mass's own move (below, where each is; a step whose move is
        still not found is counted, `unsettled`). What is left is booked, the muscles' work: the folds' numbers
        changing under them (their tension with the pitch told, their rest, the chink), on the folds and through them
        the air. */
    /*
        (the masses and springs by the pitch told with its flutter, the cords' length and the masses' thickness by
        the pitch told, as the laid glottis's sections are: `step`'s two pitches of the same note -- where the
        folds' posture stands, at the note's, its flutter on their own frequency)

        (where the law lumps the folds from their section, they are stepped on their modes -- the two lumped ones
        or their section's own -- in the place of the two points' masses, springs and resistances: the points
        keep the contact, the springs' stiffening by the points' own springs, and the air)

        (the law's body under the cover, where it lays one: its own numbers by the same pitch told, its place and
        its last move as the masses' are kept -- where it stands, what it moved over the last step and the middle
        of that move)

        (with the wave law, the speed the folds' contact travels at, by the pitch told, and each section's share of a
        plug laid by its mass's speed over the last step)

        (each spring's stiffening as it is deflected, where the folds are lumped from their section's modes: the
        rules' three masses keep their authors' straight springs)

        (the glottis's air where it was last laid, by this step's numbers)

        (each mass's damping, one fold's, with the share of its length in contact at its place now, as 2.4 lays it,
        its contact's as the law lays the folds (contact_resistance):
        on the whole move of two steps, both folds' is its resistance times the move over one step; on the plate,
        the share of its region in contact)

        (with the law's body, as its centred step damps them: each cover mass's damping ratio is of its whole
        stiffness, shared between its spring to the body -- `tissue`, on the two's move against each other -- and
        its fibres' to the wall; its contact's and what carries the upper margin's wave off to the wall with them
        (`r`); and the body's own to the wall)
        Lumped from the section: the tissue's resistance is its modes' own (`Condensed`), and the points keep the
        contact's, by the time constant of the mode the two move alike in as the lumping reads it.

        The folds' modes, condensed (`Condensed`): each family answers its coordinate's move by one stiffness
        over the step, less what its modes move unforced; the two families', written in the two points -- the
        face's mean their two moves by the lower region's share and the upper's, its slope their difference --
        join the masses' system (`round`), and each mode's own move is found from the masses' once they stand.

        (what the folds' momentum was, as the last step laid it: their masses' with the squeezed air's, and their
        part of the edge's)

        (with the escape law the squeezed air laid again passively, from as the last step laid it to as this one
        does at the same places: what of its mass falls is shed at the speeds held -- that air takes its momentum
        out by the opening's flank -- and what rises is taken up at the momentum held, joining from rest; its part
        of the edge's momentum laid again at that momentum and the speeds held. Without it, all of it laid again at
        the momentum held, as the folds' own masses are, and booked as the muscles' work)

        (both folds' springs on the mean of the two middles: the part of it already known)

        (the body's place on the mean of its two middles, the part of it already known)

        The body's own equation, where the law lays one: both folds' bodies' momentum changes over the step by
        their springs -- to the wall and to the cover's two masses, on the mean of the two middles as the masses'
        are -- and their damping on the whole move, to the wall and against each cover mass. No air touches it, so
        it is linear in the three moves: A y = B + c_0 m_0 + c_1 m_1 for the body's move y, which the cover's
        system takes in closed form (below, `round`) and which is found from the masses' moves once they stand.

        (Nothing is put across the edge from outside it: a node's pressure is its flow's total pressure, the
        edge's drops its jet's losses alone, and its noise its jet's turbulence, fed what those losses take
        (`GlottisStep::jet`) -- research/VOCAL_TRACT_PASSIVE_CORE.md, "One mechanism".)
        Each half of the whole move has its own squeezed air: the sections' areas as its glottis was laid at its
        middle, and its sections' volumes' slopes over its own move. The air squeezed out as the folds closed
        over the last move left through the glottis of that move, not through the one this move lays (where they
        have met, that is the least area the engine holds, and the air they displaced while still apart, sent
        through it, would push them with a hundred million dPa: found 21 November 2026). So each join's loss and
        each section's viscous drop is the mean of two, one for each half, each on its own flow. And the air a
        half's walls displace is in those flows as far as it is a plug there (`Glottal::film`): within the last
        film between the folds it is squeezed out against its viscosity and the tissue's own yielding, of which the
        engine has the contact's spring, and a plug's jet from a gap of microns would cushion folds that close
        along their whole length -- M01's and W02's upper edges rest 4 micrometres apart -- a hundred times harder
        than folds are measured to meet (their impact stress, kilopascals as recalled of Jiang & Titze 1994,
        doi:10.1016/S0892-1997(05)80305-4: to be read, research/SOURCES_TO_FETCH.md). The film's law is designed:
        research/VOCALWIND_DEEPER_MODELS.md, 1.10, "the last film".

        (the sections' viscous resistance; and the losses out into the trachea, between the sections up and
        down, and out into the pharynx)

        One round: the forces at a move, and the move the two masses' system then gives -- with what that move
        leaves the system unmet by, which is nothing where the move is the step's.

        the edge's own step: the flow between the sections at its middle, each half's losses on its own flows

        (the edge's step and the air's forces on the walls, both folds' together: the edge's centred flow and its
        momentum after; its drop, what all its losses take and of that its jet's; the air's push on each mass's
        walls, the contact's slope, the squeezed air's damping, each mass's walls' area and of the push what is
        over the pressure they face)

        On the plate: each half's losses as its loss pass laid them, at the masses' mean speeds; each
        region's volume moving with both masses (the walls' rates, a 2 by 2 slope over the whole move, each
        node's pressure on it); the moving air's push and the contact's, the changes of the column's energy
        and of the contact along the depth between the last move's middle and this one's -- each a function
        of both places, shared between the masses

        (each mass's walls' area its own region's, with its wedge: never nothing)

        (each half's: its sections' slopes, their resistance and the joins' losses, and the rates its walls
        displace at, at the masses' mean speeds)

        (each half's flows -- into the lower section, along it, between the two, along the upper, out of it
        -- its drops on them and each drop's slope by its flow; then the edge's whole drop, what is lost, and
        what pushes each mass's walls)

        (of that, the jet's: out into the trachea, between the sections, out into the pharynx)

        the forces on the two coordinates, both folds' together

        (and the squeezed air's own damping of the walls, in the system and not in the push alone: each
        drop's slope by its flow -- the sections' viscous resistance, twice a join's loss over its flow --
        as the walls' speeds move the flows, the flow between the sections answering them through the edge's
        equation. Where the folds are nearly shut it outweighs their inertia over a step tenfold, and a
        push taken at the last round's speeds then never settles)

        (each spring's stiffening as it is deflected, from its potential as the contact's is: between the two
        middles)

        the two masses' system: their momentum with the squeezed air's mass, their springs' part of this move
        and their damping on it, and the squeezed air's

        (the folds' modes' two families, condensed)

        (the body's move taken out of the two masses' equations by its own: each mass's spring and tissue to it
        answer -c_i y, and y = (B + c.m) / A)

        (the size of each mass's equation's own terms, against which what a move leaves unmet is held)

        (the air's push on each mass's walls over their area: the walls' slope holds the wedge's, never nothing)

        The step's move, found: from the last move carried on, plain rounds while each brings it nearer by half at
        the least (the masses' inertia over a step is some ten thousand times most forces' slope, and a round then
        brings it that many times nearer); where they slow or their count is spent -- pressed folds parting by
        under a micron, the air squeezed from between them resisting by a law steep in the gap -- Newton's on what
        the system is left unmet by, its slopes taken across EXCHANGE_NEWTON_STEP of the move, the whole of its
        step taken or the half, the quarter ... that leaves less unmet.

        (the move stands: two rounds agree; or they have come to rounding's floor, a round bringing it no nearer
        and what the two differ by worth, at the masses' mean speeds, under EXCHANGE_FLOOR_ERG and
        EXCHANGE_FLOOR of the forces' own work over the move -- the moving air's push is the change of its
        energy over the move, and that energy is held to its own last places)

        (a move meets the masses' system where what it leaves each mass's equation unmet by is under EXCHANGE_FLOOR
        of that equation's own terms)

        The resort, where rounds do not find the move: each mass's own equation along its own move, the other's
        held. Where a mass's middle crosses the place the folds meet, the squeezed air's resistance climbs by
        hundreds of times across a tenth of a micron: Newton's, which takes the half and the quarter of its step by
        what is left unmet, stands beside that cliff at the least it finds, and a plain round begun on the cliff
        walks off it. So its two sides are looked for from the move as it stands, by steps doubled from
        EXCHANGE_SCAN_CM, and the move found between them by halving; each mass in turn, EXCHANGE_TURNS times or
        until the move meets the system, and the move is taken as the halving left it.

        (the equation rises with the move where the masses' inertia rules it: the other side is looked
        for that way first)

        (of the two sides, the one that leaves the less unmet)

        A mass meets the other fold only where the air squeezed out from between them cannot stop it short. Where
        this move would bring one to meet -- its swing at or past where the folds touch, from short of it -- the
        forces are asked at a move that leaves them EXCHANGE_GRAZE_CM apart, where the squeezed air resists as much
        as it can: if the mass's own equation would there have it move less far, the air stops it, and its move is
        found between that one and none at all (halving, the other mass's held), then the other's by the resort.
        Parallel faces closing at speed squeeze their air out through a gap closing to nothing, and the move that
        takes them through is one the air's own drops, taken at the least area, leave no answer to at the next.

        (on the plate, where the folds meet at the mass's own height)

        (the body's move, from the masses' as found, its speed and the middle of its move)

        the books. What their damping took; the muscles' work on the folds (their masses, the squeezed air's and
        the transfer changed where the folds stood, their springs and contact too) and through them on the air
        (the volumes the walls bound and the edge's inertance, changed where the folds stood); their energy now;
        what the air gave them, all told

        (with the escape law, the folds' own masses laid again are the muscles'; what the squeezed air shed at the
        speeds held, what it cost to take up at the momentum held, and its part of the edge's momentum laid again --
        the product of that change and the edge's over the step -- are what escaped)

        (the body's mass laid again under it, as the masses' own are: the muscles')

        (the folds' modes: each one's move from its family's coordinate's, and their books -- `Condensed::moved`)

        (the edge's losses, the air's side of them -- on its centred flow -- and all of them, each on its own flow)

        (on the plate, each region as a section: its area the harmonic mean of its openings, so that the passive
        core's inertance is the plate's; open where it is open at every height, its least open length; its
        contact its closed part over its depth; its mean width its mean opening's less the chink's along the
        cords. Where along them its closed part's middle lies is not laid: no step of the exchange reads it. And
        the openings at its margins, where the air enters the glottis and leaves it, and its narrowest anywhere:
        its opening is convex along a triangle closing from the front, so that a twisted plate can be narrowest
        within, under both margins) */
    pub fn step_exchange(&mut self, dt: f64, f0: f64, flutter_percent: f64, rest: [f64; 2], chink_cm2: f64, air: &GlottisAir) -> Exchanged {
        if self.measured.as_ref().is_some_and(MeasuredLaw::is_wedged) {
            return self.step_measured(dt, f0, flutter_percent, rest, chink_cm2, air);
        }
        let [fluttered, told] = self.fluttering(dt, f0, flutter_percent);
        let (mass, spring, contact, coupling) = self.by_tension(told);
        let modal = self.modal_by_tension(told);
        let stiffens = spring;
        let (mass, spring, coupling) = if modal.is_some() { ([0.0; 2], [0.0; 2], 0.0) } else { (mass, spring, coupling) };
        let (cord, thickness) = self.length_and_thickness(self.tension(self.told(f0)));
        let bodied = self.body_by_tension(told).map(|(body, ratio)| (body, ratio, self.strung_by_tension(told)));
        let (body_at, body_last) = (self.body_now, self.body_now - self.body_before);
        let (body_was, body_middle) = (body_last / dt, body_at - HALF * body_last);
        let (x, before, last, middle) = (self.now, self.before, self.moved, self.middle);
        let was = [last[0] / dt, last[1] / dt];
        let wave = if self.wave { EXCHANGE_CONTACT_WAVELENGTH_CM * self.told(f0) } else { 0.0 };
        let stiffening = if modal.is_some() { LAW_SPRING_STIFFENING_PER_CM2 } else { 0.0 };
        let laid = Laid { cord, thickness, mass, spring, contact, coupling, stiffening, stiffens, rest, chink: chink_cm2.max(0.0), inlet: self.statics[INLET_LENGTH], outlet: self.statics[OUTLET_LENGTH], wave, swing: was, escape: self.wave && self.escape, plate: self.plate, body: bodied.map(|(body, _, (strung, _))| LaidBody { mass: body.mass, spring: body.spring, strung }) };
        let plate = laid.plate();
        let stood = laid.glottal(middle);
        let first = self.kept.is_none();
        let stood_at = laid.volumes(before);
        let kept = self.kept.unwrap_or_else(|| Kept { laid, air: stood, ends: [laid.volumes(x), stood_at], energy: laid.energy(&stood, was, middle, [body_was, body_middle]) });
        let (rho, momentum) = (AMBIENT_DENSITY_CGS, air.momentum);
        let apart = self.damping_ratios();
        let closed: [f64; 2] = if laid.plate {
            let shut = plate.stored(x).closed;
            std::array::from_fn(|i| shut[i] / (cord * thickness[i]))
        } else {
            std::array::from_fn(|i| part_of(cord, rest[i], x[i])[1] / cord)
        };
        let (r, tissue, walled): ([f64; 2], [f64; 2], f64) = match (bodied, &modal) {
            (_, Some((_, _, [alike, held]))) => (std::array::from_fn(|i| self.contact_resistance(*alike, *held, contact[i], closed[i])), [0.0; 2], 0.0),
            (Some((body, ratio, (strung, radiated))), None) => {
                let whole: [f64; 2] = std::array::from_fn(|i| spring[i] + strung[i]);
                let on = |i: usize, share: f64| 2.0 * share * (mass[i] * whole[i]).sqrt();
                (
                    std::array::from_fn(|i| on(i, apart[i]) * strung[i] / whole[i] + self.contact_resistance(mass[i], whole[i], contact[i], closed[i]) + if i == 1 { radiated } else { 0.0 }),
                    std::array::from_fn(|i| on(i, apart[i]) * spring[i] / whole[i]),
                    2.0 * ratio * (body.mass * body.spring).sqrt(),
                )
            }
            (None, None) => (std::array::from_fn(|i| self.resistance(apart[i], mass[i], spring[i], contact[i], closed[i])), [0.0; 2], 0.0),
        };
        if self.kept.is_none() {
            self.modes = None;
        }
        let moded = modal.as_ref().map(|(numbers, below, _)| {
            let fits = |m: &Moded| m.now[0].len() == numbers.together.len() && m.now[1].len() == numbers.rocking.len();
            let state = self.modes.take().filter(fits).unwrap_or_else(|| Moded::still(numbers, [below * x[0] + (1.0 - below) * x[1], x[1] - x[0]]));
            let families = [Condensed::of(&numbers.together, &state.laid.together, &state.now[0], &state.before[0], dt), Condensed::of(&numbers.rocking, &state.laid.rocking, &state.now[1], &state.before[1], dt)];
            let (below, above) = (*below, 1.0 - *below);
            let (alike, rocked) = (families[0].stiffness, families[1].stiffness);
            let system = [below * below * alike + rocked, below * above * alike - rocked, above * above * alike + rocked, below * alike * families[0].unforced - rocked * families[1].unforced, above * alike * families[0].unforced + rocked * families[1].unforced];
            (state, families, [below, above], system)
        });
        let joined_modes = moded.as_ref().map_or([0.0; 5], |(_, _, _, system)| *system);
        let heavy = |g: &Glottal, m: &[f64; 2]| [BOTH_FOLDS * m[0] + g.added[0], g.added[1], BOTH_FOLDS * m[1] + g.added[2]];
        let weighed = heavy(&kept.air, &kept.laid.mass);
        let (grown, shed, transfer_on) = if laid.escape {
            let (grown, shed) = split([stood.added[0] - kept.air.added[0], stood.added[1] - kept.air.added[1], stood.added[2] - kept.air.added[2]]);
            (grown, shed, stood.transfer)
        } else {
            ([0.0; 3], [0.0; 3], kept.air.transfer)
        };
        let carried_on = [(weighed[0] - shed[0]) * was[0] + (weighed[1] - shed[1]) * was[1] + transfer_on[0] * momentum, (weighed[1] - shed[1]) * was[0] + (weighed[2] - shed[2]) * was[1] + transfer_on[1] * momentum];
        let transfer_was = kept.air.transfer[0] * was[0] + kept.air.transfer[1] * was[1];
        let strung = bodied.map_or([0.0; 2], |(_, _, (strung, _))| strung);
        let k = [BOTH_FOLDS * (spring[0] + strung[0] + coupling), BOTH_FOLDS * (spring[1] + strung[1] + coupling), BOTH_FOLDS * coupling];
        let held = [x[0] + middle[0], x[1] + middle[1]];
        let body_held = body_at - HALF * HALF * body_last;
        let to_body = if bodied.is_some() { [BOTH_FOLDS * spring[0], BOTH_FOLDS * spring[1]] } else { [0.0; 2] };
        let sprung = [HALF * (k[0] * held[0] - k[2] * held[1]) - to_body[0] * body_held, HALF * (k[1] * held[1] - k[2] * held[0]) - to_body[1] * body_held];
        let body_step = bodied.map(|(body, _, _)| {
            let own = BOTH_FOLDS * (body.spring + spring[0] + spring[1]);
            let a = BOTH_FOLDS * body.mass / dt + HALF * HALF * dt * own + walled + tissue[0] + tissue[1];
            let c = [HALF * HALF * dt * to_body[0] + tissue[0], HALF * HALF * dt * to_body[1] + tissue[1]];
            let carried = BOTH_FOLDS * kept.laid.body.map_or(body.mass, |was| was.mass) * body_was;
            let b = carried - dt * (own * body_held - HALF * to_body[0] * held[0] - HALF * to_body[1] * held[1]) - (walled + tissue[0] + tissue[1]) * body_last + tissue[0] * last[0] + tissue[1] * last[1];
            (a, b, c)
        });
        let lossy = |narrow: [f64; 2], long: [f64; 2]| {
            let lost = |k: f64, narrow: f64, wide: f64| (1.0 - k) * HALF * rho * (1.0 / (narrow * narrow) - 1.0 / (wide * wide)).max(0.0);
            ([long[0] * viscous_per_length(narrow[0]), long[1] * viscous_per_length(narrow[1])], [lost(air.recovered[0], narrow[0], air.beside[0]), lost(air.recovered[1], narrow[0], narrow[1]), lost(air.recovered[1], narrow[1], narrow[0]), lost(air.recovered[1], narrow[1], air.beside[1])])
        };
        let lossy_was = lossy(kept.air.narrow, kept.laid.thickness);
        let sections_was: [f64; 2] = std::array::from_fn(|i| kept.air.film[i] * laid.volume_between(i, |at| laid.section(i, at), before[i], x[i], last[i]));
        struct Found {
            next: [f64; 2],
            place: [f64; 2],
            laid: Glottal,
            pressures: [f64; 2],
            edge: [f64; 2],
            drop: f64,
            lost: f64,
            jet: f64,
            transfer: f64,
            leftover: [f64; 2],
            half: [f64; 2],
            weight: [f64; 2],
            work: f64,
            scale: [f64; 2],
            pressed: [f64; 2],
            cushioned: [f64; 2],
        }
        let round = |moved: [f64; 2]| -> ([f64; 2], Found) {
            let next = [x[0] + moved[0], x[1] + moved[1]];
            let place = [x[0] + MIDDLE_OF_A_STEP * moved[0], x[1] + MIDDLE_OF_A_STEP * moved[1]];
            let whole = [moved[0] + last[0], moved[1] + last[1]];
            let half = [MIDDLE_OF_A_STEP * whole[0], MIDDLE_OF_A_STEP * whole[1]];
            let v = [moved[0] / dt, moved[1] / dt];
            let g = laid.glottal(place);
            let transfer = g.transfer[0] * v[0] + g.transfer[1] * v[1];
            let mean_transfer = HALF * (transfer + transfer_was);
            let (held, flow_was) = (air.corrected(g.light), g.light * momentum);
            let ends = if laid.plate || air.nodes.is_some() { laid.volumes(next) } else { [0.0; 2] };
            let met = air.nodes.map(|nodes| {
                nodes.meet(g.light, 0.0, momentum, [ends[0] - kept.ends[0][0] - transfer * dt, ends[1] - kept.ends[0][1] + transfer * dt], [0.0; TRIPLE])
            });
            let inertia = met.map_or(TWO / (g.light * dt), |met| met.inertia);
            let driven = met.map_or(-(held[1] - held[0]) - inertia * (mean_transfer - flow_was), |met| met.drive - inertia * mean_transfer);
            let [resists, pushes] = air.struck;
            let (inertia, driven) = (inertia + resists, driven - pushes - resists * mean_transfer);
            let left = |centred: f64| met.map_or((held, (TWO * centred - flow_was) / g.light), |met| (met.pressures(centred), momentum + met.gained(centred) / g.light));
            let (drop, lost_all, jet_all, (pressures, [centred, after]), aired, touch, squeezed, area, cushion) = if let (Some(now), Some(was)) = (g.plate, kept.air.plate) {
                let halves = [PlateHalf::of(&was, air.recovered, air.beside), PlateHalf::of(&now, air.recovered, air.beside)];
                let edge = plate_edge(&halves, [half[0] / dt, half[1] / dt], inertia, driven);
                let centred = edge.y + mean_transfer;
                let ([below, above], after) = left(centred);
                let walls = shared_each(|at| laid.volumes(at), before, next, whole, [stood_at, ends]);
                let [moving, touch] = shared_each(
                    |at| {
                        let stored = plate.stored(at);
                        [-air.relaid(light_of(&stored)), stored.contact]
                    },
                    middle,
                    place,
                    half,
                    [[-air.relaid(stood.light), stood.contact], [-air.relaid(g.light), g.contact]],
                );
                let cushion = [moving[0] + edge.react[0], moving[1] + edge.react[1]];
                let aired = [below * walls[0][0] + above * walls[1][0] + cushion[0], below * walls[0][1] + above * walls[1][1] + cushion[1]];
                (edge.drop, edge.lost, edge.jet, ([below, above], [centred, after]), aired, touch, edge.squeezed, [walls[0][0], walls[1][1]], cushion)
            } else {
                let sections: [f64; 2] = std::array::from_fn(|i| g.film[i] * laid.volume_between(i, |at| laid.section(i, at), x[i], next[i], moved[i]));
                let halves = [(sections_was, lossy_was), (sections, lossy(g.narrow, thickness))].map(|(slope, (resist, c))| (slope, resist, c, [slope[0] * half[0] / dt, slope[1] * half[1] / dt]));
                let mut losses = [Loss { c: 0.0, with: 0.0, up: true }; 8];
                let (mut lin, mut drive) = (inertia, driven);
                for (h, (_, resist, c, rate)) in halves.iter().enumerate() {
                    losses[4 * h] = Loss { c: HALF * c[0], with: rate[0], up: false };
                    losses[4 * h + 1] = Loss { c: HALF * c[1], with: 0.0, up: true };
                    losses[4 * h + 2] = Loss { c: HALF * c[2], with: 0.0, up: false };
                    losses[4 * h + 3] = Loss { c: HALF * c[3], with: -rate[1], up: true };
                    lin += HALF * (resist[0] + resist[1]);
                    drive += A_QUARTER * (resist[1] * rate[1] - resist[0] * rate[0]);
                }
                let y = middle_flow(lin, &losses, drive);
                let square = |q: f64| q * q.abs();
                let (mut drop, mut lost_all, mut jet_all, mut react) = (0.0, 0.0, 0.0, [0.0; 2]);
                let (mut answering, mut lower, mut upper, mut steep) = (inertia, 0.0, 0.0, [0.0; 2]);
                for (slope, resist, c, rate) in &halves {
                    let flows = [y + rate[0], y + HALF * rate[0], y, y - HALF * rate[1], y - rate[1]];
                    let drops = [if flows[0] < 0.0 { c[0] * square(flows[0]) } else { 0.0 }, resist[0] * flows[1], if y > 0.0 { c[1] * square(y) } else { c[2] * square(y) }, resist[1] * flows[3], if flows[4] > 0.0 { c[3] * square(flows[4]) } else { 0.0 }];
                    let slopes = [if flows[0] < 0.0 { 2.0 * c[0] * flows[0].abs() } else { 0.0 }, resist[0], 2.0 * if y > 0.0 { c[1] } else { c[2] } * y.abs(), resist[1], if flows[4] > 0.0 { 2.0 * c[3] * flows[4].abs() } else { 0.0 }];
                    drop += HALF * drops.iter().sum::<f64>();
                    lost_all += HALF * (0..5).map(|j| drops[j] * flows[j]).sum::<f64>();
                    jet_all += HALF * (drops[0] * flows[0] + drops[2] * flows[2] + drops[4] * flows[4]);
                    react = [react[0] - HALF * (drops[0] + HALF * drops[1]) * slope[0], react[1] + HALF * (drops[4] + HALF * drops[3]) * slope[1]];
                    answering += HALF * slopes.iter().sum::<f64>();
                    lower += HALF * (slopes[0] + HALF * slopes[1]) * slope[0];
                    upper += HALF * (HALF * slopes[3] + slopes[4]) * slope[1];
                    steep = [steep[0] + HALF * slope[0] * slope[0] * (slopes[0] + A_QUARTER * slopes[1]), steep[1] + HALF * slope[1] * slope[1] * (slopes[4] + A_QUARTER * slopes[3])];
                }
                let centred = y + mean_transfer;
                let ([below, above], after) = left(centred);
                let walls: [f64; 2] = std::array::from_fn(|i| laid.volume_between(i, |at| laid.walls(i, at), before[i], next[i], whole[i]));
                let carried = |at: [f64; 2]| {
                    let g = laid.glottal(at);
                    -air.relaid(g.light) + HALF * (g.added[0] * was[0] * v[0] + g.added[1] * (was[0] * v[1] + was[1] * v[0]) + g.added[2] * was[1] * v[1]) + HALF * (g.transfer[0] * (after * was[0] + momentum * v[0]) + g.transfer[1] * (after * was[1] + momentum * v[1]))
                };
                let moving = shared_between(carried, middle, place, half);
                let touch: [f64; 2] = std::array::from_fn(|i| laid.contact_between(i, middle[i], place[i], half[i]));
                let aired = [below * walls[0] + moving[0] + react[0], above * walls[1] + moving[1] + react[1]];
                let squeezed = [HALF * (steep[0] - lower * lower / answering), HALF * lower * upper / answering, HALF * (steep[1] - upper * upper / answering)];
                (drop, lost_all, jet_all, ([below, above], [centred, after]), aired, touch, squeezed, walls, [moving[0] + react[0], moving[1] + react[1]])
            };
            let stiffened: [f64; 2] = std::array::from_fn(|i| laid.stiffened_between(i, middle[i], place[i]));
            let push = [aired[0] - BOTH_FOLDS * (touch[0] + stiffened[0]), aired[1] - BOTH_FOLDS * (touch[1] + stiffened[1])];
            let m = heavy(&g, &mass);
            let (mut a, mut b, mut d) = (m[0] / dt + HALF * HALF * dt * k[0] + r[0] + tissue[0] + squeezed[0], m[1] / dt - HALF * HALF * dt * k[2] + squeezed[1], m[2] / dt + HALF * HALF * dt * k[1] + r[1] + tissue[1] + squeezed[2]);
            let mut e = carried_on[0] - g.transfer[0] * after - dt * sprung[0] - (r[0] + tissue[0]) * last[0] + tissue[0] * body_last + dt * push[0] + squeezed[0] * moved[0] + squeezed[1] * moved[1];
            let mut f = carried_on[1] - g.transfer[1] * after - dt * sprung[1] - (r[1] + tissue[1]) * last[1] + tissue[1] * body_last + dt * push[1] + squeezed[1] * moved[0] + squeezed[2] * moved[1];
            (a, b, d, e, f) = (a + joined_modes[0], b + joined_modes[1], d + joined_modes[2], e + joined_modes[3], f + joined_modes[4]);
            if let Some((own, known, c)) = body_step {
                a -= c[0] * c[0] / own;
                b -= c[0] * c[1] / own;
                d -= c[1] * c[1] / own;
                e += c[0] * known / own;
                f += c[1] * known / own;
            }
            let mut det = a * d - b * b;
            if det.abs() < TRIANGULAR_EPSILON {
                det = TRIANGULAR_EPSILON;
            }
            let solved = [(e * d - b * f) / det, (a * f - e * b) / det];
            let leftover = [a * moved[0] + b * moved[1] - e, b * moved[0] + d * moved[1] - f];
            let work = push[0].abs() * half[0].abs() + push[1].abs() * half[1].abs();
            let scale = [a.abs() * moved[0].abs() + b.abs() * moved[1].abs() + e.abs(), b.abs() * moved[0].abs() + d.abs() * moved[1].abs() + f.abs()];
            let pressed = [aired[0] / area[0], aired[1] / area[1]];
            let cushioned = [cushion[0] / area[0], cushion[1] / area[1]];
            (solved, Found { next, place, laid: g, pressures, edge: [centred, after], drop, lost: lost_all, jet: jet_all, transfer, leftover, half, weight: [m[0] + dt * joined_modes[0], m[2] + dt * joined_modes[2]], work, scale, pressed, cushioned })
        };
        let settle = |from: [f64; 2], spent: u32| -> ([f64; 2], Found, u32) {
            let (mut moved, mut rounds, mut reach) = (from, spent + 1, f64::INFINITY);
            let (mut solved, mut found) = round(moved);
            loop {
                let within = |share: f64| (0..2).all(|i| (solved[i] - moved[i]).abs() <= share * (solved[i].abs() + moved[i].abs()) + EXCHANGE_SETTLED_CM);
                let step = (solved[0] - moved[0]).abs().max((solved[1] - moved[1]).abs());
                let worth = (0..2).map(|i| found.weight[i] / dt * (solved[i] - moved[i]).abs() * found.half[i].abs() / dt).sum::<f64>();
                let stands = within(EXCHANGE_SETTLED) || (step >= HALF * reach && worth <= EXCHANGE_FLOOR_ERG + EXCHANGE_FLOOR * found.work);
                if stands || rounds >= EXCHANGE_MOST_ROUNDS as u32 {
                    break;
                }
                if rounds < EXCHANGE_PLAIN_ROUNDS as u32 && step < HALF * reach {
                    (moved, reach) = (solved, step);
                    (solved, found) = round(moved);
                    rounds += 1;
                    continue;
                }
                let unmet = |f: &Found| f.leftover[0].abs().max(f.leftover[1].abs());
                let slopes: [[f64; 2]; 2] = std::array::from_fn(|j| {
                    let across = EXCHANGE_NEWTON_STEP * (moved[j].abs() + last[j].abs()) + EXCHANGE_LEAST_MOVE_CM;
                    let mut at = moved;
                    at[j] += across;
                    let beside = round(at).1.leftover;
                    [(beside[0] - found.leftover[0]) / across, (beside[1] - found.leftover[1]) / across]
                });
                rounds += 2;
                let det = slopes[0][0] * slopes[1][1] - slopes[1][0] * slopes[0][1];
                if det == 0.0 || !det.is_finite() {
                    break;
                }
                let newton = [-(found.leftover[0] * slopes[1][1] - slopes[1][0] * found.leftover[1]) / det, -(slopes[0][0] * found.leftover[1] - found.leftover[0] * slopes[0][1]) / det];
                let mut share = 1.0;
                loop {
                    let at = [moved[0] + share * newton[0], moved[1] + share * newton[1]];
                    let (given, tried) = round(at);
                    rounds += 1;
                    if unmet(&tried) < unmet(&found) || share <= EXCHANGE_LEAST_SHARE {
                        (moved, solved, found) = (at, given, tried);
                        break;
                    }
                    share *= HALF;
                }
                reach = share * newton[0].abs().max(newton[1].abs());
            }
            (moved, found, rounds)
        };
        let (mut moved, mut found, rounds) = settle(last, 0);
        let mut settled = rounds < EXCHANGE_MOST_ROUNDS as u32;
        let met = |f: &Found| (0..2).all(|i| f.leftover[i].abs() <= EXCHANGE_FLOOR * f.scale[i]);
        let resort = |from: [f64; 2]| -> ([f64; 2], Found) {
            let (mut moved, mut found) = (from, round(from).1);
            for _ in 0..EXCHANGE_TURNS as u32 {
                if met(&found) {
                    break;
                }
                for i in 0..2 {
                    let unmet = |own: f64, moved: [f64; 2]| {
                        let mut at = moved;
                        at[i] = own;
                        round(at).1
                    };
                    let stands = unmet(moved[i], moved);
                    let here = stands.leftover[i];
                    if here.abs() <= EXCHANGE_FLOOR * stands.scale[i] {
                        continue;
                    }
                    let mut sides = None;
                    'ways: for way in [-here.signum(), here.signum()] {
                        let mut reach = EXCHANGE_SCAN_CM;
                        while reach <= EXCHANGE_SCAN_MOST_CM {
                            let there = moved[i] + way * reach;
                            if unmet(there, moved).leftover[i] * here < 0.0 {
                                sides = Some((moved[i] + way * HALF * reach * (reach > EXCHANGE_SCAN_CM) as u8 as f64, there));
                                break 'ways;
                            }
                            reach *= 2.0;
                        }
                    }
                    let Some((mut same, mut other)) = sides else {
                        continue;
                    };
                    for _ in 0..EXCHANGE_HALVINGS as u32 {
                        let between = HALF * (same + other);
                        if unmet(between, moved).leftover[i] * here > 0.0 {
                            same = between;
                        } else {
                            other = between;
                        }
                    }
                    moved[i] = if unmet(same, moved).leftover[i].abs() < unmet(other, moved).leftover[i].abs() { same } else { other };
                }
                found = round(moved).1;
            }
            (moved, found)
        };
        let mut grazed = false;
        for i in 0..2 {
            let meets = if laid.plate { plate.meets(i) } else { -rest[i] };
            if !(x[i] > meets && x[i] + moved[i] <= meets) {
                continue;
            }
            let unmet = |own: f64, moved: [f64; 2]| {
                let mut at = moved;
                at[i] = own;
                round(at).1.leftover[i]
            };
            let (mut near, mut far) = (meets + EXCHANGE_GRAZE_CM - x[i], 0.0);
            if near >= far || unmet(near, moved) >= 0.0 || unmet(far, moved) <= 0.0 {
                continue;
            }
            for _ in 0..EXCHANGE_HALVINGS as u32 {
                let middle_move = HALF * (near + far);
                if unmet(middle_move, moved) < 0.0 {
                    near = middle_move;
                } else {
                    far = middle_move;
                }
            }
            moved[i] = far;
            grazed = true;
        }
        if grazed || !settled {
            (moved, found) = resort(moved);
            settled = met(&found);
        }
        if !settled {
            self.unsettled += 1;
        }
        let Found { next, place, laid: g, pressures: [below, above], edge: [centred, after], drop, lost: lost_all, jet: jet_all, transfer, leftover, pressed, cushioned, .. } = found;
        self.pressed = [self.pressed[0].max(pressed[0]), self.pressed[1].max(pressed[1])];
        self.cushioned = [self.cushioned[0].max(cushioned[0]), self.cushioned[1].max(cushioned[1])];
        let whole = [moved[0] + last[0], moved[1] + last[1]];
        let v = [moved[0] / dt, moved[1] / dt];
        let body_moved = body_step.map_or(0.0, |(own, known, c)| (known + c[0] * moved[0] + c[1] * moved[1]) / own);
        let (body_whole, body_v, body_place) = (body_moved + body_last, body_moved / dt, body_at + HALF * body_moved);
        let against = [whole[0] - body_whole, whole[1] - body_whole];
        let lost = (r[0] * whole[0] * whole[0] + r[1] * whole[1] * whole[1] + tissue[0] * against[0] * against[0] + tissue[1] * against[1] * against[1] + walled * body_whole * body_whole) / (2.0 * dt);
        let (now, then) = (heavy(&stood, &mass), weighed);
        let mixed = |m: [f64; 3], a: [f64; 2], b: [f64; 2]| m[0] * a[0] * b[0] + m[1] * (a[0] * b[1] + a[1] * b[0]) + m[2] * a[1] * b[1];
        let relaid = [stood.transfer[0] - kept.air.transfer[0], stood.transfer[1] - kept.air.transfer[1]];
        let (reweighed, escaped) = if laid.escape {
            let folds = [BOTH_FOLDS * (mass[0] - kept.laid.mass[0]), 0.0, BOTH_FOLDS * (mass[1] - kept.laid.mass[1])];
            (HALF * mixed(folds, was, v), HALF * (mixed(shed, was, was) + mixed(grown, was, v) + (relaid[0] * was[0] + relaid[1] * was[1]) * (after - momentum)))
        } else {
            (HALF * mixed([now[0] - then[0], now[1] - then[1], now[2] - then[2]], was, v) + HALF * (relaid[0] * (after * was[0] + momentum * v[0]) + relaid[1] * (after * was[1] + momentum * v[1])), 0.0)
        };
        let reweighed = reweighed + HALF * BOTH_FOLDS * (laid.body.map_or(0.0, |b| b.mass) - kept.laid.body.map_or(laid.body.map_or(0.0, |b| b.mass), |b| b.mass)) * body_was * body_v;
        let mut booked = Booked::default();
        if let (Some((mut state, families, [below, above], _)), Some((numbers, _, _))) = (moded, modal) {
            let moves = [below * moved[0] + above * moved[1], moved[1] - moved[0]];
            let Moded { laid: was, now, before } = &mut state;
            families[0].moved(&numbers.together, &was.together, &mut now[0], &mut before[0], moves[0], dt, &mut booked);
            families[1].moved(&numbers.rocking, &was.rocking, &mut now[1], &mut before[1], moves[1], dt, &mut booked);
            state.laid = numbers;
            self.modes = Some(state);
        }
        let (lost, reweighed) = (lost + booked.lost, reweighed + booked.reweighed);
        let onto_folds = -reweighed + booked.relaid + BOTH_FOLDS * (laid.stored(middle, body_middle) - kept.laid.stored(middle, body_middle));
        let onto_air = -HALF * (below * (stood_at[0] - kept.ends[1][0]) + above * (stood_at[1] - kept.ends[1][1])) + air.relaid(stood.light);
        let energy = laid.energy(&g, v, place, [body_v, body_place]) + booked.swung;
        let given = energy - kept.energy + lost + escaped - onto_folds;
        let residual = HALF * (leftover[0] * whole[0] + leftover[1] * whole[1]) / dt;
        let edge = GlottisStep { centred, momentum: after, lost: dt * centred * drop, jet: dt * jet_all };
        let beyond = dt * lost_all - edge.lost;
        let ends = laid.volumes(next);
        let sunk = [ends[0] - kept.ends[0][0] - transfer * dt, ends[1] - kept.ends[0][1] + transfer * dt];
        self.kept = Some(Kept { laid, air: g, ends: [ends, kept.ends[0]], energy });
        (self.before, self.now, self.moved, self.middle) = (x, next, moved, place);
        if bodied.is_some() {
            (self.body_before, self.body_now) = (body_at, body_at + body_moved);
        }
        self.steps += 1;
        self.read_cycle(dt, fluttered, f0);
        let geometry = if laid.plate {
            let stored = plate.stored(place);
            let parts = Parts {
                open_length: stored.least_open,
                contact_length: std::array::from_fn(|i| stored.closed[i] / thickness[i]),
                mean_open_width: std::array::from_fn(|i| (stored.volume[i] / thickness[i] - laid.chink) / cord),
                mean_contact_z: [0.0; 2],
            };
            let (openings, least) = g.plate.map_or((g.narrow, g.narrow[0].min(g.narrow[1])), |air| (air.ends, air.least));
            Geometry { rear_at_least: 0., lengths: thickness, areas: g.narrow, cord_length: cord, parts, openings, least }
        } else {
            let mut parts = Parts::default();
            for i in 0..2 {
                [parts.open_length[i], parts.contact_length[i], parts.mean_open_width[i], parts.mean_contact_z[i]] = part_of(cord, rest[i], place[i]);
            }
            let areas = [laid.area(0, place[0]).0, laid.area(1, place[1]).0];
            Geometry { rear_at_least: 0., lengths: thickness, areas, cord_length: cord, parts, openings: areas, least: areas[0].min(areas[1]) }
        };
        Exchanged { geometry, sunk, edge, energy, initial: if first { kept.energy } else { 0.0 }, lost, muscles: [onto_folds, onto_air], given, residual, beyond, rounds, escaped }
    }
}

/**
    A symmetric two-by-two matrix (its first diagonal, its off-diagonal, its second diagonal) split into what of it
    grows and what shrinks: two matrices with no negative eigenvalue, the first less the second the whole -- by its
    eigenvalues, the larger's direction in the first where they differ in sign. */
fn split(d: [f64; 3]) -> ([f64; 3], [f64; 3]) {
    let (mean, reach) = (HALF * (d[0] + d[2]), (HALF * (d[0] - d[2])).hypot(d[1]));
    let (high, low) = (mean + reach, mean - reach);
    if low >= 0.0 {
        (d, [0.0; 3])
    } else if high <= 0.0 {
        ([0.0; 3], [-d[0], -d[1], -d[2]])
    } else {
        let share = high / (high - low);
        let grown = [share * (d[0] - low), share * d[1], share * (d[2] - low)];
        (grown, [grown[0] - d[0], grown[1] - d[1], grown[2] - d[2]])
    }
}

/**
    Where in its step a centred stepping takes what it takes between two instants (its middle), and Newmark's beta for
    his average acceleration, the share of each of the next and the last displacement in the springs' mean (Newmark
    1959; the rule that adds no damping of its own at any step). */
pub const MIDDLE_OF_A_STEP: f64 = 0.5;
const NEWMARK_BETA: f64 = 0.25;

#[cfg(test)]
mod tests {
    use super::*;

    /**
        The law from measured larynges, for the rules' man: his folds rest the authors' own program's distance apart
        (0.01 cm from the midline at the upper margin, the lateral cricoarytenoid at 0.4875; the lower margin wider by
        the rules' convergence), a woman's nearer as her folds are shorter; his folds' length is bounded by his strain
        (the paper's 0.85 to 1.45 of rest with the thyroarytenoid at a quarter and the lateral cricoarytenoid at a
        half, a quarter of a hundredth longer at that activity); his cover's mass hardly changes over it where its
        springs rise many times; its lowest own frequency rises with the strain and is read back from the pitch; and a
        woman's folds, 1.0 cm to his 1.6, have her thickness and depths. */
    /*
        (the spring between them is the shear's alone: it moves with the cover's shape, some three times over the
        range, where the masses' own springs move with the fibres' stress, hundreds of times)

        (With the mucosa's exponential part begun at a strain of 0.35, as the paper's Table I prints it and the
        owner reads it, 21 November 2026: 54 to 691 Hz. Taken as -0.35 until then it reached from 110 Hz.) */
    #[test]
    fn the_law_from_measured_larynges_bounds_the_folds() {
        let law = MeasuredLaw::on_a_still_body(Folds::of_size(1.0));
        assert!((MeasuredLaw::neutral_lc() - 0.4875).abs() < 1e-12 && law.lc == MeasuredLaw::neutral_lc(), "laid at {}", law.lc);
        let rest = law.posture(law.ta, law.lc, law.rest_thickness);
        assert!((rest[1] - LAW_REST_DISTANCE_CM).abs() < 1e-12 && (rest[0] - 0.01375).abs() < 1e-12, "his folds rest {rest:?} cm from the midline");
        let (least, most) = law.strains();
        assert!((least + 0.1475).abs() < 1e-12 && (most - 0.4525).abs() < 1e-12, "the strains {least} to {most}");
        let (slack, taut) = (law.cover(least), law.cover(most));
        assert!((slack.length - 1.6 * 0.8525).abs() < 1e-12 && (taut.length - 1.6 * 1.4525).abs() < 1e-12);
        let whole = |c: &Cover| c.mass[0] + c.mass[1];
        assert!((whole(&taut) / whole(&slack) - 1.0).abs() < 0.2, "its mass {} to {} g", whole(&slack), whole(&taut));
        assert!(taut.spring[0] > 20.0 * slack.spring[0], "its lower spring {} to {} dyn/cm", slack.spring[0], taut.spring[0]);
        assert!(slack.coupling > 0.0 && taut.coupling / slack.coupling < 5.0 && taut.spring[0] / slack.spring[0] > 10.0 * taut.coupling / slack.coupling, "the spring between them: {} to {}", slack.coupling, taut.coupling);
        let (low, high) = law.reach();
        assert!(low > 50.0 && low < 60.0 && high > 650.0 && high < 720.0, "it reaches {low} to {high} Hz");
        for hz in [150.0, 220.0, 440.0] {
            let back = law.cover(law.strain_for(hz)).lowest_hz();
            assert!((back / hz - 1.0).abs() < 1e-3, "{hz} Hz read back as {back}");
        }
        assert_eq!(law.strain_for(10.0), least, "held at its least strain under its reach");
        let woman = MeasuredLaw::on_a_still_body(Folds::of_size(1.0 / 1.6));
        assert!((woman.rest_length - 1.0).abs() < 1e-12 && (woman.rest_thickness - 0.20).abs() < 1e-12 && (woman.mucosa_depth - 0.15).abs() < 1e-12 && (woman.ligament_depth - 0.15).abs() < 1e-12);
        assert!(woman.reach().0 > low, "her folds begin higher: {} Hz", woman.reach().0);
        let hers = woman.posture(woman.ta, woman.lc, woman.rest_thickness)[1];
        assert!((hers - LAW_REST_DISTANCE_CM / 1.6).abs() < 1e-12, "her upper margin rests {hers} cm from the midline");
    }

    /**
        The body under the cover, for the rules' man at the paper's speaking setting (the cricothyroid 0.2, the
        thyroarytenoid 0.25, the lateral cricoarytenoid 0.5: a strain of -0.03): its depth the paper's eq. 60, its mass
        its eq. 50, its spring its eq. 49 with the muscle's stress, active and passive, and the ligament's lateral
        half's (53, 51) -- each worked here by hand from the paper's constants; the three masses' own frequencies in
        their order, the lowest under the cover's own on a body held still; and a woman's muscle 0.3 cm deep. */
    /*
        (the muscle's stress, kPa: a quarter of 105 by 1 - 1.07 (strain - 0.4)^2, and its passive stress, which
        past -0.05 has its exponential part; the ligament's, linear under no strain)

        (the three's lowest read back from the pitch, as the cover's is) */
    #[test]
    fn the_body_under_the_cover_is_the_papers() {
        let law = MeasuredLaw::for_size(1.0);
        assert!(law.body && (law.muscle_depth - 0.4).abs() < 1e-12);
        let strain: f64 = 0.2 * (3.0 * 0.2 - 0.25) - 0.2 * 0.5;
        assert!((strain + 0.03).abs() < 1e-12);
        let body = law.body_at(strain);
        let (length, thickness, depth) = (1.6 * 0.97, 0.3 / (1.0 - 0.8 * 0.03), (0.25 * 0.4 + 0.5 * 0.2) / (1.0 - 0.2 * 0.03));
        assert!((body.mass - 1.04 * length * thickness * depth).abs() < 1e-12, "its mass {} g", body.mass);
        let past = 6.5 * (strain + 0.05);
        let muscle = 0.25 * 105.0 * (1.0 - 1.07 * (strain - 0.4) * (strain - 0.4)) + 2.0 * (strain + 0.5) + 1.5 * (past.exp() - past - 1.0);
        let ligament = 0.8 * (strain + 0.5);
        let stress = 1.0e4 * (0.5 * ligament * 0.2 + muscle * 0.4) / depth;
        let spring = 2.0 * 1.0e4 * length * thickness / depth + PI * PI * stress * (depth / length) * thickness;
        assert!((body.spring / spring - 1.0).abs() < 1e-12, "its spring {} dyn/cm, by hand {spring}", body.spring);
        let [first, second, third] = modes(&law.cover(strain), &body);
        assert!(first < second && second < third && first < law.cover(strain).lowest_hz(), "its modes {first}, {second} and {third} Hz");
        assert!((law.lowest_hz_at(strain) - first).abs() < 1e-12);
        let hz = 0.5 * (law.reach().0 + law.reach().1);
        assert!((law.lowest_hz_at(law.strain_for(hz)) / hz - 1.0).abs() < 1e-3);
        assert!((MeasuredLaw::for_size(1.0 / 1.6).muscle_depth - 0.3).abs() < 1e-12);
    }

    /**
        The cover as measured on human covers (covertissue=measured): slack at or under its rest length and stiffening
        steeply stretched, its modulus at rest the six covers' mean; with it the rules' man's lowest own frequency at
        rest is a man's speaking pitch, his body moving with his cover (the paper's own account of its model: its first
        mode from some 100 Hz, its second about twice it), where the table's row read with a second strain of 0.35
        leaves the cover on a body all but still at half that pitch; and a woman's begins higher. */
    /*
        (its stress on its strand's section at rest, by hand at a strain of 0.1: 2 mu / alpha (lambda^14 - lambda^-8.5))

        (its modulus at rest: the stress over a small strain)

        (the paper's speaking setting: the cricothyroid 0.2, a strain of -0.03)

        (how far the body moves with the cover in the lowest mode: the body's own swing over the cover's, from
        the three masses' equations at that mode's frequency, the cover's two taken together)

        (its second mode its two masses rocking, the body still: across its fibres the cover is soft, and at rest
        that mode stands within a fifth or so of its first)

        (the cover's moduli across its fibres, by its two layers, the mucosa and the ligament's half: pressed, one
        after the other, their depths over their measured moduli adding; rocked, side by side, each modulus's
        shear by its depth -- the block softer than its mucosa alone both ways)

        (its fibres' term: the ligament's half's stress -- the cover's own none, slack -- and each one's shear along its fibres)
        (the cover's own on the strand its stress was measured on, spread over the thickness at rest)

        (stretched, its fibres' tension is a force: the strand's stress times the strand's own section, as a
        string's term takes it, pi^2 times the tension over the length -- whatever depth the mucosa is given. A
        man's cover pulls 0.335 N for each unit of stretch at rest, within what his sex's covers measured.)

        (its reach a man's, chest to the top of his falsetto; a woman's folds begin higher) */
    #[test]
    fn the_cover_as_measured_sings_a_speaking_pitch_on_its_body() {
        let by_hand = 1.0e4 * (2.0 * 100.0 / 15.0) * (1.1f64.powi(14) - 1.1f64.powf(-8.5));
        assert!((measured_cover_stress(0.1) / by_hand - 1.0).abs() < 1e-12 && measured_cover_stress(0.0) == 0.0 && measured_cover_stress(-0.1) == 0.0);
        let small = 1e-6;
        assert!((measured_cover_stress(small) / small / (1.0e4 * LAW_COVER_MODULUS_KPA) - 1.0).abs() < 1e-4);
        let mut table = MeasuredLaw::for_size(1.0);
        let mut measured = MeasuredLaw { cover_measured: true, ..table.clone() };
        measured.tabulate();
        table.tabulate();
        let strain = -0.03;
        let shape = |law: &MeasuredLaw| {
            let (cover, body) = (law.cover(strain), law.body_at(strain));
            let w2 = (2.0 * PI * modes(&cover, &body)[0]).powi(2);
            let (k, m) = (cover.spring[0] + cover.spring[1], cover.mass[0] + cover.mass[1]);
            (k - m * w2) / k
        };
        let (own, rocking) = (modes(&measured.cover(strain), &measured.body_at(strain))[0], modes(&measured.cover(strain), &measured.body_at(strain))[1]);
        assert!(own > 85.0 && own < 120.0, "its lowest own frequency at rest, {own} Hz");
        assert!(rocking / own > 1.3 && rocking / own < 1.8, "its masses rock at {rocking} Hz, its first mode {own}");
        let c = measured.cover(strain);
        let (thick, deep) = (c.thickness[0] + c.thickness[1], (measured.mucosa_depth + LAW_LIGAMENT_SHARE * measured.ligament_depth) / (1.0 + LAW_DEPTH_STRAIN * strain));
        let (ec, el) = (DYN_CM2_PER_PA * LAW_COVER_TRANSVERSE_MODULUS_PA, DYN_CM2_PER_PA * LAW_LIGAMENT_TRANSVERSE_MODULUS_PA);
        let (dm, dl) = (measured.mucosa_depth, LAW_LIGAMENT_SHARE * measured.ligament_depth);
        let across = |dm: f64| (dm + dl) / (dm / ec + dl / el);
        assert!(across(dm) < ec && across(dm) > el && (across(dm) / 4.71e4 - 1.0).abs() < 0.01);
        let pressed = across(dm) * c.length * thick / deep;
        let strand = measured.cover_section / measured.rest_thickness;
        assert!((measured.cover_section - LAW_COVER_SECTION_CM2[0]).abs() < 1e-15 && strand < 0.2 * measured.mucosa_depth);
        let along = DYN_CM2_PER_PA * (LAW_COVER_SHEAR_ALONG_PA * strand + LAW_LIGAMENT_SHARE * LAW_LIGAMENT_SHEAR_ALONG_PA * measured.ligament_depth);
        let strung = PI * PI * (LAW_LIGAMENT_SHARE * passive_stress(&LAW_LIGAMENT, strain) * measured.ligament_depth + along) / c.length * thick;
        assert!(((c.spring[0] + c.spring[1]) / (pressed + strung) - 1.0).abs() < 1e-9 && c.strung == [0.0; 2], "its springs to the body {} dyn/cm, by hand {}", c.spring[0] + c.spring[1], pressed + strung);
        let taut = 0.2;
        let (t, deep_taut) = (measured.cover(taut), (measured.mucosa_depth + LAW_LIGAMENT_SHARE * measured.ligament_depth) / (1.0 + LAW_DEPTH_STRAIN * taut));
        let thick_taut = t.thickness[0] + t.thickness[1];
        let others = across(dm) * t.length * thick_taut / deep_taut + PI * PI * (LAW_LIGAMENT_SHARE * passive_stress(&LAW_LIGAMENT, taut) * measured.ligament_depth + along) / t.length * thick_taut;
        let pull = measured.cover_section * measured_cover_stress(taut);
        assert!(((t.spring[0] + t.spring[1] - others) / (PI * PI * pull / t.length) - 1.0).abs() < 1e-9, "its fibres' pull {pull} dyn");
        let newtons_a_stretch = 1.0e-5 * measured.cover_section * measured_cover_stress(small) / small;
        assert!(newtons_a_stretch > 0.171 && newtons_a_stretch < 0.550, "a man's cover pulls {newtons_a_stretch} N for each unit of stretch");
        let deeper = MeasuredLaw { mucosa_depth: 2.0 * measured.mucosa_depth, ..measured.clone() };
        let d = deeper.cover(taut);
        let deep_deeper = (deeper.mucosa_depth + LAW_LIGAMENT_SHARE * deeper.ligament_depth) / (1.0 + LAW_DEPTH_STRAIN * taut);
        let pressed_deeper = across(deeper.mucosa_depth) * d.length * thick_taut / deep_deeper;
        let pressed_taut = across(dm) * t.length * thick_taut / deep_taut;
        assert!(((d.spring[0] + d.spring[1] - pressed_deeper) / (t.spring[0] + t.spring[1] - pressed_taut) - 1.0).abs() < 1e-9, "its fibres' springs with the mucosa's depth");
        let rocked = (ec * dm + el * dl) / ((dm + dl) * MODULUS_PER_SHEAR * (1.0 + LAW_COVER_TRANSVERSE_POISSON));
        assert!((rocked / 1.684e4 - 1.0).abs() < 0.01);
        let (share, split) = (c.thickness[0] / thick, c.thickness[0] * c.thickness[1] / (thick * thick));
        assert!((share - (1.0 + measured.ta) / LAW_NODAL_SHARE).abs() < 1e-12);
        let between = (HALF * rocked * (c.length * deep / thick) / (A_THIRD - split) - pressed) * split;
        assert!((c.coupling / between - 1.0).abs() < 1e-9 && c.coupling > 0.0 && c.coupling < 0.25 * (c.spring[0] + c.spring[1]), "the spring between its masses {} dyn/cm, by hand {between}", c.coupling);
        assert!(shape(&measured) > 0.25, "its body moves with its cover: {} of its swing", shape(&measured));
        let read = modes(&table.cover(strain), &table.body_at(strain))[0];
        assert!(read < 0.6 * own && shape(&table) < 0.15, "the table's row: {read} Hz, its body {} of its cover's swing", shape(&table));
        let (low, high) = measured.reach();
        assert!(low > 85.0 && low < 120.0 && high > 400.0, "it reaches {low} to {high} Hz");
        let mut woman = MeasuredLaw { cover_measured: true, ..MeasuredLaw::for_size(1.0 / 1.6) };
        woman.tabulate();
        assert!(woman.reach().0 > 1.3 * low && woman.reach().1 > 1.3 * high, "a woman's {:?}", woman.reach());
    }

    /**
        The cover's fibres strung between the cartilages (MeasuredLaw::strung_to_wall): each mass's whole stiffness as
        it was, its fibres' part to the wall; slack, the folds near what the paper's lumping has them; stretched, its
        three modes within a third of each other where the paper's lumping leaves the rocking one at nearly twice
        the pitch's, and the pitch read off the mode the cover moves in -- the lowest at the law's own activities,
        the cover's pull as measured leaving its own string under its body's. */
    /*
        (slack: the cover's fibres bear nothing but their shear along them, and the two lumpings' modes stand near
        one another's)

        (stretched: hung on its body the cover's masses rock at nearly twice the pitch's mode; strung to the
        wall, the three modes stand within a third of each other, the cover's the lowest)

        (its tables rise, and reach a man's chest and over)

        (the masses take it: the fibres' springs to the wall, none where they hang on the body) */
    #[test]
    fn the_cover_s_fibres_are_strung_between_the_cartilages() {
        let hung = MeasuredLaw::for_size(1.0).with_the_cover_as_measured();
        let strung = hung.clone().strung_between_the_cartilages();
        assert!(strung.strung_to_wall && strung.damping == [LAW_BODY_DAMPING_RATIOS[0], LAW_BODY_DAMPING_RATIOS[1]] && hung.damping == [LAW_COVER_MEASURED_DAMPING_RATIOS[0], LAW_COVER_MEASURED_DAMPING_RATIOS[1]]);
        for strain in [-0.1, 0.05, 0.3] {
            let (a, b) = (hung.cover(strain), strung.cover(strain));
            for i in 0..2 {
                assert!(((b.spring[i] + b.strung[i]) / a.spring[i] - 1.0).abs() < 1e-12 && a.strung[i] == 0.0);
            }
            assert_eq!((a.mass, a.coupling, a.length), (b.mass, b.coupling, b.length));
        }
        let slack = -0.1;
        let (a, b) = (modes(&hung.cover(slack), &hung.body_at(slack)), modes(&strung.cover(slack), &strung.body_at(slack)));
        assert!((0..3).all(|k| (b[k] / a[k] - 1.0).abs() < 0.2), "slack: {a:?} hung, {b:?} strung");
        assert!((cover_mode(&strung.cover(slack), &strung.body_at(slack)) - b[0]).abs() < 1e-9, "slack, the cover's mode is the lowest");
        let taut = 0.3;
        let a = modes(&hung.cover(taut), &hung.body_at(taut));
        assert!(a[1] / a[0] > 1.7, "hung, stretched: its modes {a:?}");
        let (cover, body) = (strung.cover(taut), strung.body_at(taut));
        let (b, together) = (modes(&cover, &body), cover_mode(&cover, &body));
        assert!((together - b[0]).abs() < 1e-9 && b[2] / b[0] < 1.35, "strung, stretched: the cover's mode {together} Hz of {b:?}");
        assert!(b[1] / b[0] < a[1] / a[0] / 1.4, "its masses rock nearer its pitch's mode than hung: {b:?} to {a:?}");
        let (low, high) = strung.reach();
        assert!(low > 85.0 && low < 120.0 && high > 700.0, "strung, it reaches {low} to {high} Hz");
        for hz in [120.0, 200.0, 500.0, 800.0] {
            let strain = strung.strain_for(hz);
            assert!(strain > strung.strains().0 - 1e-12 && strain < strung.strains().1 + 1e-12);
        }
        let m = Masses { centred: true, measured: Some(strung.clone()), ..Masses::default() };
        let q = m.tension(300.0);
        assert!(m.strung_by_tension(q).0.iter().all(|k| *k > 0.0));
        let m = Masses { centred: true, measured: Some(hung.clone()), ..Masses::default() };
        assert_eq!(m.strung_by_tension(m.tension(300.0)), ([0.0; 2], 0.0));
    }

    /** A register supplies a usual thickness. It can also be held
    while the height of the edge moves at fixed elongation. */
    #[test]
    fn edge_height_is_independent_of_the_length_command() {
        for size in [LAW_WOMANS_REST_LENGTH_CM / LAW_REST_LENGTH_CM, 1.] {
            let mut law = MeasuredLaw::for_size(size);
            law.register_thinning = 0.42;
            let mut m = Masses { register: 0.5, asked_hz: 220., measured: Some(law.clone()), ..Masses::default() };
            let base = m.driven(&law, m.asked_hz);
            let initial = m.edge_fraction(&law);
            assert!((initial - 0.71).abs() < 1e-12);
            m.edge = [1., 0.61];
            assert_eq!(m.edge_fraction(&law), 0.61);
            assert_eq!(base, m.driven(&law, m.asked_hz));
            m.stood = Some(base);
            m.pace = Some(Pace::at(base.0));
            let active = m.posture().unwrap();
            let h = law.rest_thickness / (1. + LAW_THICKNESS_STRAIN * base.0);
            assert_eq!(active.register, 0.5);
            assert!((active.thickness_cm - 0.61 * h).abs() < 1e-12);
            m.edge = [0.5, 0.305];
            assert!((m.edge_fraction(&law) - 0.66).abs() < 1e-12);
            m.edge = [0., -1.];
            assert_eq!(m.edge_fraction(&law), SECTION_LEAST_THINNED);
            m.edge = [0., 1.];
            assert_eq!(m.edge_fraction(&law), 1.);
            m.reset_motion();
            assert_eq!(m.edge_fraction(&law), initial);
        }
    }

    /** Separate commands must meet the paper's elongation and
    adduction rules together. Exercise the movement from calibrated
    activation to its override and back on both size scales. */
    #[test]
    fn independent_intrinsic_pull_and_rest() {
        for size in [1., 1. / 1.6] {
            let law = MeasuredLaw::for_size(size).with_the_cover_as_measured().strung_between_the_cartilages();
            let mut m = Masses { paced: true, measured: Some(law.clone()), asked_hz: 180., ..Masses::default() };
            let pitch = m.pitch_at(m.tension(m.asked_hz));
            let original = law.at_note(m.asked_hz, pitch, m.register);
            assert_eq!(original, m.driven(&law, pitch));
            m.activation = Some([[1., 0.4], [1., 0.3], [1., 0.6], [1., 0.1]]);
            let (strain, ta, lc) = m.driven(&law, pitch);
            assert!((strain - 0.08).abs() < 1e-14 && ta == 0.3 && lc == 0.5);
            assert!(m.rested(m.modal_rest)[1].abs() < 1e-14);
            m.activation.as_mut().unwrap()[3][1] += 0.25;
            let (opened, _, _) = m.driven(&law, pitch);
            assert!((opened - strain - 0.05).abs() < 1e-14);
            assert!((m.rested(m.modal_rest)[1] - 0.125 * law.rest_length).abs() < 1e-14);
            m.activation = Some([[0., 0.], [0., 0.], [0., 0.1], [0., 0.1]]);
            assert!((m.driven(&law, pitch).0 - original.0).abs() < 1e-14);
            m.activation = Some([[0.5, 0.2], [0.5, 0.15], [0.5, 0.3], [0.5, 0.05]]);
            let midway = m.driven(&law, pitch);
            assert!((midway.0 - (strain + original.0) * 0.5).abs() < 1e-14);
            m.reset_motion();
            assert_eq!(original, m.driven(&law, pitch));
        }
    }

    #[test]
    fn a_moving_reference_cannot_wind_the_hold_up_or_reverse_it() {
        for sign in [-1., 1.] {
            let held = PitchHold { cents: sign * 40. };
            assert_eq!(held.realized(None), held.cents);
            assert_eq!(held.realized(Some(held.cents)), held.cents);
            assert_eq!(held.realized(Some(sign * 20.)), sign * 20.);
            assert_eq!(held.realized(Some(sign * 100.)), held.cents);
            assert_eq!(held.realized(Some(-sign * 100.)), 0.);
            assert_eq!(PitchHold::default().realized(Some(sign * 100.)), 0.);
        }
    }

    #[test]
    fn a_flat_strain_curve_keeps_the_nearest_effective_command() {
        let limited = |x: f64| x.clamp(-73., 301.);
        for (stood, held, effective) in [(-90., 10., -73.), (350., -50., 301.), (-73., -850., -73.), (301., 500., 301.), (50., 5., 50.)] {
            let result = Masses::correction_at(stood, held, limited).unwrap();
            assert_eq!(result, effective);
            assert_eq!(limited(result), limited(stood));
        }
        assert_eq!(Masses::correction_at(-200., 30., |_| 12.), Some(0.));
        assert_eq!(Masses::correction_at(-73., -73., limited), None);
        assert_eq!(Masses::correction_at(3., 3., limited), None);
    }

    /** Both calibrated geometries can have a compressed branch.
    On the lumped section also check that the previous interpolation
    crossed a wider interval than one grid step. */
    #[test]
    fn lumped_pitch_inverse_keeps_adjacent_strains() {
        for length in [1.1023, 1.4457] {
            let mut law = MeasuredLaw::for_size(length / LAW_REST_LENGTH_CM).lumped_from_its_section();
            law.lay_muscles(Muscles::parse("180:0:0.4:0.5:1:0.2:0.45").unwrap());
            let mut sizes = [0.0_f64; 2];
            for (thin, tables) in law.by_activity.iter().enumerate() {
                for (k, table) in tables.iter().enumerate() {
                    assert!(table.len() >= 2);
                    let ta = k as f64 / LAW_MUSCLE_STEPS as f64;
                    let thinned = 1. - thin as f64 * SECTION_THINNED_STEP;
                    let range = (law.strain_of(0., ta, 1.), law.strain_of(1., ta, 0.));
                    let old = law.pitch_table(range, ta, thinned, false);
                    for (i, t) in [&old, table].into_iter().enumerate() {
                        for span in t.windows(2) {
                            assert!(span[1].1 > span[0].1);
                            sizes[i] = sizes[i].max(span[1].0 - span[0].0);
                        }
                    }
                }
            }
            eprintln!("lumped length {length} cm maximum strain steps {sizes:.6?}");
            assert!(sizes[0] > LAW_TABLE_STEP && sizes[1] <= LAW_TABLE_STEP * (1. + 1e-10));
        }
    }

    /** How far can an arbitrarily small change of requested pitch
    move the inverse through the tissue table? Cover two intermediate
    anatomies and chest and thinned postures, with the measured wedge. */
    #[test]
    fn measured_pitch_inverse_keeps_adjacent_strains() {
        let mut largest: f64 = 0.;
        for length in [1.1023, 1.4457] {
            let mut law = MeasuredLaw::for_size(length / LAW_REST_LENGTH_CM).with_its_section_as_measured();
            law.lay_muscles(Muscles::parse("180:0:0.4:0.5:1:0.2:0.45").unwrap());
            let thinned = [0.375, 0.5].map(|ta| {
                let range = (law.strain_of(0., ta, 1.), law.strain_of(1., ta, 0.));
                law.pitch_table(range, ta, 0.5, true)
            });
            for (thin, tables) in law.by_activity.iter().enumerate() {
                let mut widest = [0.; 5];
                for (k, table) in tables.iter().enumerate() {
                    let ta = k as f64 / LAW_MUSCLE_STEPS as f64;
                    assert!(table.len() >= 2);
                    for span in table.windows(2) {
                        let [(x, a), (y, b)] = [span[0], span[1]];
                        assert!(b > a && y > x);
                        largest = largest.max(y - x);
                        if y - x > widest[2] - widest[1] { widest = [ta, x, y, a, b]; }
                    }
                }
                let (x, y) = (tables[3].first().unwrap(), tables[4].first().unwrap());
                eprintln!("pitch table length {length} slice {thin} TA, strain pair, Hz pair {widest:.5?}, starts {x:.4?} {y:.4?}");
            }
            for table in thinned {
                assert!(table.len() >= 2);
                for span in table.windows(2) {
                    largest = largest.max(span[1].0 - span[0].0);
                    assert!(span[1].1 > span[0].1);
                }
            }
        }
        assert!(largest <= LAW_TABLE_STEP * (1. + 1e-10), "skipped a span of {largest:.5} strain");
    }

    /**
        Each note's muscles (`Muscles`; MeasuredLaw::lay_muscles, at_note, posture; Masses::rested): the table read
        between its rows and its registers; the law's strain for a pitch read at the note's own thyroarytenoid
        activity, within what the cricothyroid reaches; the folds' rest laid by the paper's two rules in the place of
        the speaker's modal shape's, what the controls ask beyond that shape added to it; and with no table the law as
        it was. */
    /*
        (the paper's two rules: touching at half the lateral cricoarytenoid's activity and rectangular at a third
        of the thyroarytenoid's; at rest a quarter of the folds' length apart, narrowing upward by 0.05 of their
        thickness; pressed and widening upward by 0.1 of it with both muscles at work)

        (no table: the law as it was, whatever pitch is asked)

        (no muscles laid: the law's own posture at its own activities, what the controls ask beyond the modal shape
        added; on 2.4's law, the controls' own rest)

        (the table laid: each note's two activities its own, its strain within the cricothyroid's reach there and,
        inside it, the one at which the cover's mode is the pitch told)

        (and the masses rest where the law's posture has them, a breathy line's gap or a consonant's opening added) */
    #[test]
    fn each_note_s_muscles_lay_its_strain_and_its_rest() {
        let muscles = Muscles::parse("110:0:0.5:0.5:1:0:0.45,220:0:0.25:0.52:1:0.1:0.48").unwrap();
        assert_eq!(muscles.rows(), 2);
        assert_eq!(muscles.at(110.0, 0.0), [0.5, 0.5]);
        assert_eq!(muscles.at(80.0, 1.0), [0.0, 0.45]);
        assert_eq!(muscles.at(440.0, 0.0), [0.25, 0.52]);
        let between = muscles.at(110.0 * 2f64.sqrt(), 0.5);
        assert!((between[0] - 0.2125).abs() < 1e-12 && (between[1] - 0.4875).abs() < 1e-12, "between its rows and its registers {between:?}");
        for (bad, why) in [("110:0:0.5", "a pitch and one or more registers"), ("110:0:1.5:0.5", "from 0 to 1"), ("220:0:0.2:0.5,110:0:0.2:0.5", "rising"), ("110:0.5:0.2:0.5:0.2:0.2:0.5", "rising"), ("x:0:0.2:0.5", "not a number")] {
            let said = Muscles::parse(bad).unwrap_err();
            assert!(said.contains(why), "{bad}: {said}");
        }
        let mut law = MeasuredLaw::for_size(1.0).with_the_cover_as_measured().strung_between_the_cartilages();
        let thickness = 0.3;
        let rectangular = law.posture(1.0 / 3.0, 0.5, thickness);
        assert!(rectangular[1] == 0.0 && rectangular[0].abs() < 1e-15, "touching and rectangular: {rectangular:?}");
        let slack = law.posture(0.0, 0.0, thickness);
        assert!((slack[1] - 0.25 * law.rest_length).abs() < 1e-15 && (slack[0] - slack[1] - 0.05 * thickness).abs() < 1e-15, "at rest {slack:?}");
        let bulged = law.posture(1.0, 0.6, thickness);
        assert!(bulged[1] < 0.0 && (bulged[0] - bulged[1] + 0.1 * thickness).abs() < 1e-15, "pressed {bulged:?}");
        for register in [0.0, 0.4, 1.0] {
            let (strain, ta) = law.at_register(300.0, register);
            assert_eq!(law.at_note(123.0, 300.0, register), (strain, ta, law.lc));
        }
        let m = Masses { centred: true, measured: Some(law.clone()), modal_rest: [0.0074, 0.0067], asked_hz: 220.0, ..Masses::default() };
        let (strain, ta, lc) = law.at_note(220.0, m.pitch_at(m.tension(220.0)), 0.0);
        let own = law.posture(ta, lc, law.rest_thickness / (1.0 + LAW_THICKNESS_STRAIN * strain));
        let rested = m.rested([0.0124, 0.0167]);
        assert!((0..2).all(|i| (rested[i] - own[i] - [0.005, 0.01][i]).abs() < 1e-15), "no muscles laid: {rested:?}, the law's own posture {own:?}");
        assert_eq!(Masses::default().rested([0.01, 0.02]), [0.01, 0.02], "2.4's law: the controls' own rest");
        law.lay_muscles(muscles.clone());
        for (asked, register) in [(160.0, 0.0), (220.0, 1.0), (200.0, 0.5)] {
            let [ta, lc] = muscles.at(asked, register);
            let (strain, got_ta, got_lc) = law.at_note(asked, asked, register);
            assert_eq!((got_ta, got_lc), (ta, lc));
            let (least, most) = (law.strain_of(0.0, ta, lc), law.strain_of(1.0, ta, lc));
            assert!(strain >= least && strain <= most, "{asked} Hz: a strain of {strain} within {least} to {most}");
            if strain > least && strain < most {
                let back = law.lowest_hz_with(strain, ta, law.thinned_at_register(register));
                assert!((back / asked - 1.0).abs() < 0.03, "{asked} Hz at a register of {register} read back as {back}");
            }
        }
        let m = Masses { centred: true, measured: Some(law.clone()), modal_rest: [0.0074, 0.0067], asked_hz: 220.0, ..Masses::default() };
        let [ta, lc] = muscles.at(220.0, 0.0);
        let strain = law.at_note(220.0, m.pitch_at(m.tension(220.0)), 0.0).0;
        let laid = law.posture(ta, lc, law.rest_thickness / (1.0 + LAW_THICKNESS_STRAIN * strain));
        let (modal, opened) = (m.rested([0.0074, 0.0067]), m.rested([0.0574, 0.0567]));
        assert!((0..2).all(|i| (modal[i] - laid[i]).abs() < 1e-15 && (opened[i] - laid[i] - 0.05).abs() < 1e-15), "in the modal shape {modal:?}, opened {opened:?}; the law's posture {laid:?}");
    }

    /**
        Lumped from their section's own modes (`lumped_from_its_section`; src/v24/section.rs), the plate's two points
        have the section's two modes as their own: moving alike, both by one, and rocking about their mean by the
        lower's and the upper's shares, each with its mode's mass and stiffness, and neither mixed with the other in
        the masses or the springs -- at slack and stretched folds, a slack and a
        tensed thyroarytenoid, folds whole and thinned. Where people speak the two stand within a fifth of each other,
        where the rules' three masses' two lowest stand 1.6 to 1.7 times apart (VFM-001); what they sound at together
        rises with the strain and is read back from the pitch; and read between the grid's points a mode is the
        section's own there within a part in fifty. */
    /*
        (the masses and the springs each positive as a pair, though the mass between and the spring between may not be)

        (where people speak: the thyroarytenoid at a quarter, strains about rest)

        (the pitch they sound at rises with the strain past rest, and a pitch is read back at its strain -- within
        half a part in a hundred, the table's straight lines between its strains against the grid's)

        (between the grid's points: the section's own modes there) */
    #[test]
    fn lumped_from_their_section_the_two_points_have_its_two_modes() {
        let law = MeasuredLaw::for_size(1.0).lumped_from_its_section();
        assert!(law.is_sectioned() && !law.body && law.cover_measured && law.damping == SECTION_DAMPING_RATIOS);
        let form = |a: &[[f64; 2]; 2], x: [f64; 2], y: [f64; 2]| (0..2).map(|i| (0..2).map(|j| x[i] * a[i][j] * y[j]).sum::<f64>()).sum::<f64>();
        for (strain, ta, thinned) in [(0.0, 0.25, 1.0), (0.1, 0.25, 1.0), (0.22, 0.6, 1.0), (0.35, 0.05, 0.6), (-0.1, 1.0, 0.8)] {
            let (lumped, cover) = (law.lumped_at(strain, ta, thinned), law.cover_with(strain, ta, thinned));
            let m = [[cover.mass[0], cover.between], [cover.between, cover.mass[1]]];
            let k = [[cover.spring[0] + cover.coupling, -cover.coupling], [-cover.coupling, cover.spring[1] + cover.coupling]];
            let lower = (1.0 + ta) / LAW_NODAL_SHARE;
            let (alike, rocked) = ([1.0, 1.0], [lower - 1.0, lower]);
            for (shape, mode) in [(alike, &lumped.together), (rocked, &lumped.rocking)] {
                let (mass, stiff) = (form(&m, shape, shape), form(&k, shape, shape));
                assert!((mass / mode.mass - 1.0).abs() < 1e-12 && (stiff / mode.stiffness - 1.0).abs() < 1e-12, "at {strain}, {ta}, {thinned}: {mass} g and {stiff} dyn/cm for {mode:?}");
            }
            for (of, whole) in [(&m, lumped.together.mass), (&k, lumped.together.stiffness)] {
                assert!(form(of, alike, rocked).abs() < 1e-12 * whole, "the two modes mixed at {strain}, {ta}, {thinned}");
            }
            assert!(m[0][0] > 0.0 && m[0][0] * m[1][1] > m[0][1] * m[0][1] && k[0][0] > 0.0 && k[0][0] * k[1][1] > k[0][1] * k[0][1]);
            let (own, modes) = (cover.own_hz(), [lumped.together.hz().min(lumped.rocking.hz()), lumped.together.hz().max(lumped.rocking.hz())]);
            assert!((0..2).all(|i| (own[i] / modes[i] - 1.0).abs() < 1e-9), "the two points' own {own:?} Hz for the section's {modes:?}");
            assert!((law.lowest_hz_with(strain, ta, thinned) / lumped.sounding_hz() - 1.0).abs() < 1e-15);
        }
        for strain in [-0.05, 0.0, 0.05, 0.1] {
            let lumped = law.lumped_at(strain, law.ta, 1.0);
            let apart = lumped.rocking.hz() / lumped.together.hz();
            assert!(apart > 1.0 && apart < 1.2, "at a strain of {strain} the two modes {:.1} and {:.1} Hz", lumped.together.hz(), lumped.rocking.hz());
        }
        let (least, most) = law.strains();
        let rising: Vec<f64> = (0..=20).map(|i| law.lowest_hz_at(0.05 + (most - 0.05) * i as f64 / 20.0)).collect();
        assert!(rising.windows(2).all(|w| w[1] > w[0]), "the pitch against the strain: {rising:?}");
        for hz in [130.0, 220.0, 440.0] {
            let strain = law.at_register(hz, 0.0).0;
            assert!(strain > least && strain < most && (law.lowest_hz_at(strain) / hz - 1.0).abs() < 5e-3, "{hz} Hz read at a strain of {strain}: {} Hz there", law.lowest_hz_at(strain));
        }
        let grid = law.sectioned.as_ref().unwrap();
        for (strain, ta, thinned) in [(0.11, 0.3125, 1.0), (0.29, 0.0625, 1.0), (0.01, 0.6875, 0.9375)] {
            let (read, own) = (law.lumped_at(strain, ta, thinned), law.lumped_of(&grid.basis, strain, ta, thinned));
            for (a, b) in [(&read.together, &own.together), (&read.rocking, &own.rocking)] {
                assert!((a.hz() / b.hz() - 1.0).abs() < 0.02 && (a.mass / b.mass - 1.0).abs() < 0.1, "at {strain}, {ta}, {thinned}: read {a:?}, the section's {b:?}");
            }
        }
    }

    /**
        Each lumped mode is damped where its tissue is strained (src/v24/section.rs `Family::damping`): the mucosa at
        a rheometer's ratio, the paper's own at 112 and 250 Hz; a man's folds at rest within what whole folds are
        measured at, 0.1 to 0.2 of critical; and stretched, by less -- their fibres' stress stores more of each mode
        and loses none of it. */
    #[test]
    fn the_folds_are_damped_where_their_tissue_is_strained() {
        assert!((2.0 * mucosa_damping(112.0) - 0.79).abs() < 0.005 && (2.0 * mucosa_damping(250.0) - 0.62).abs() < 0.005, "the mucosa's loss over its storage: {} and {}", 2.0 * mucosa_damping(112.0), 2.0 * mucosa_damping(250.0));
        let law = MeasuredLaw::for_size(1.0).lumped_from_its_section();
        let (rest, taut) = (law.lumped_at(0.0, law.ta, 1.0), law.lumped_at(0.3, law.ta, 1.0));
        for mode in [&rest.together, &rest.rocking] {
            assert!(mode.damping > 0.1 && mode.damping < 0.2, "at rest {mode:?}");
        }
        assert!(taut.together.damping < 0.5 * rest.together.damping && taut.rocking.damping < rest.rocking.damping, "stretched {taut:?}, at rest {rest:?}");
    }

    /**
        Lumped from their section the folds' frequency moves as they thin, so the register's own thinning is laid in
        rounds, the tables made again after each (`lay_register_thinning`): after its rounds one more moves it by
        under a part in a thousand, and the head's pitch is read at a strain the muscles reach. */
    // (one soprano's medial thickness, chest and head: voices/measured-singing.json register.thickness)
    #[test]
    fn lumped_from_their_section_the_register_s_thinning_settles() {
        let mut law = MeasuredLaw::for_size(0.625).lumped_from_its_section();
        let (chest, head) = ((218.0, 2.05), (697.0, 0.87));
        law.lay_register_thinning(chest, head);
        let settled = law.register_thinning;
        assert!(settled > 0.3 && settled < 0.7, "the register's own thinning {settled}");
        let rest = law.rest_thickness;
        let by_rule = |strain: f64| rest / (1.0 + LAW_THICKNESS_STRAIN * strain);
        let again = (head.1 / chest.1 / (by_rule(law.at_register(head.0, 1.0).0) / by_rule(law.at_register(chest.0, 0.0).0))).min(1.0);
        assert!((again / settled - 1.0).abs() < 1e-3, "one more round: {again} for {settled}");
        let (strain, ta) = law.at_register(head.0, 1.0);
        let (least, most) = (law.strain_of(0.0, ta, law.lc), law.strain_of(1.0, ta, law.lc));
        assert!(ta == 0.0 && strain >= least && strain <= most, "the head's pitch at a strain of {strain}, within {least} to {most}");
    }

    /**
        The upper margin's wave carried off (`margin_radiates`): the cover's plate held at its upper edge, from the
        wall, by the resistance a shear wave meets on the cover's section. Driven from below at a speaking pitch, the
        folds apart, its upper mass then swings later behind its lower than on a plate that ends at its margin;
        unforced it dies away and gains nothing; and the law's masses and springs are as they were. */
    /*
        (a pressure swinging at 150 Hz on the lower mass's face alone; each mass's phase over the last tenth of a
        second, fifteen cycles, by its sums against the pressure's sine and cosine)

        (31 and 63 degrees as laid)

        (set swinging together and left alone, the folds apart: the mode that outlasts the others dies away at a
        damping ratio within what folds are measured at, 0.1 to 0.2 -- its lower mass's peaks from the third to the
        sixth; 0.12 on the plate and 0.15 with its wave carried off, as laid) */
    #[test]
    fn the_upper_margin_s_wave_is_carried_off() {
        let free = MeasuredLaw::for_size(1.0).with_the_cover_as_measured().strung_between_the_cartilages();
        let radiating = free.clone().with_the_margin_radiating();
        let (strain, ta) = (0.05, free.ta);
        let (a, b) = (free.cover_with(strain, ta, 1.0), radiating.cover_with(strain, ta, 1.0));
        let depth = (free.mucosa_depth + LAW_LIGAMENT_SHARE * free.ligament_depth) / (1.0 + LAW_DEPTH_STRAIN * strain);
        let (dm, dl) = (free.mucosa_depth, LAW_LIGAMENT_SHARE * free.ligament_depth);
        let shear = DYN_CM2_PER_PA * (LAW_COVER_TRANSVERSE_MODULUS_PA * dm + LAW_LIGAMENT_TRANSVERSE_MODULUS_PA * dl) / ((dm + dl) * MODULUS_PER_SHEAR * (1.0 + LAW_COVER_TRANSVERSE_POISSON));
        assert_eq!(a.radiated, 0.0);
        assert!((b.radiated - (LAW_TISSUE_DENSITY * shear).sqrt() * b.length * depth).abs() < 1e-9 && b.radiated > 50.0 && b.radiated < 100.0, "its resistance {} g/s", b.radiated);
        assert_eq!((a.mass, a.spring, a.strung, a.coupling), (b.mass, b.spring, b.strung, b.coupling));
        let lag = |law: &MeasuredLaw| {
            let mut m = Masses { centred: true, measured: Some(law.clone()), asked_hz: 150.0, ..Masses::default() };
            let (dt, hz, steps, read) = (1.0 / 96_000.0, 150.0, 96_000, 9_600);
            let mut sums = [[0.0f64; 2]; 2];
            for step in 0..steps {
                let phase = 2.0 * PI * hz * step as f64 * dt;
                m.step_centred(dt, hz, 0.0, [0.1, 0.1], &[0.0, 2000.0 * phase.sin(), 0.0, 0.0]);
                if step >= steps - read {
                    for i in 0..2 {
                        sums[i][0] += m.displacement()[i] * phase.sin();
                        sums[i][1] += m.displacement()[i] * phase.cos();
                    }
                }
            }
            let behind = |s: [f64; 2]| -s[1].atan2(s[0]);
            (behind(sums[1]) - behind(sums[0])).to_degrees()
        };
        let (plate, carried) = (lag(&free), lag(&radiating));
        assert!(carried > plate + 20.0 && carried < 90.0, "the upper mass behind the lower: {plate} degrees on the plate, {carried} with its wave carried off");
        let ratio = |law: &MeasuredLaw| {
            let mut m = Masses { centred: true, measured: Some(law.clone()), asked_hz: 150.0, ..Masses::default() };
            (m.now, m.before, m.body_now, m.body_before) = ([0.02, 0.02], [0.02, 0.02], 0.02, 0.02);
            let (dt, mut peaks, mut last) = (1.0 / 96_000.0, Vec::new(), (0.0f64, 0.0f64));
            for _ in 0..9_600 {
                m.step_centred(dt, 150.0, 0.0, [0.1, 0.1], &[0.0; 4]);
                let x = m.displacement()[0];
                if last.0 > last.1 && last.0 > x && last.0 > 0.0 {
                    peaks.push(last.0);
                }
                last = (x, last.0);
            }
            let (from, to) = (2, 5);
            -(peaks[to] / peaks[from]).ln() / (2.0 * PI * (to - from) as f64)
        };
        let (plate, carried) = (ratio(&free), ratio(&radiating));
        assert!(plate > 0.09 && plate < 0.14 && carried > plate + 0.02 && carried < 0.2, "the lasting mode's damping ratio: {plate} on the plate, {carried} with its wave carried off");
        let mut m = Masses { centred: true, measured: Some(radiating), ..Masses::default() };
        (m.now, m.before) = ([0.02, 0.01], [0.02, 0.01]);
        let (dt, mut most) = (1.0 / 48_000.0, [0.0f64; 4]);
        for step in 0..9_600 {
            m.step_centred(dt, 120.0, 0.0, [0.05, 0.05], &[0.0; 4]);
            assert!(m.displacement().iter().all(|x| x.is_finite() && x.abs() <= 0.021), "step {step}: {:?}", m.displacement());
            most[step / 2_400] = most[step / 2_400].max(m.displacement()[0].abs());
        }
        assert!(most[1] < most[0] && most[2] < most[1] && most[3] < most[2], "its swing by quarters {most:?}");
    }

    /**
        A pitch falling through the foot of the folds' reach, and on under the lowest they reach by letting the
        thyroarytenoid go, moves the activity and the strain read for it with it, never at once: read on the cover's
        table and on the folds lumped from their section, whose feet fall with the activity and then rise again (the
        muscle let go lengthens the folds as it softens them), at chest and at a register between. Where the feet
        turn the folds are held at the lowest they reach; a jump there moved their rest 0.006 cm in a step, the
        model's click (research/VOCALWIND_SPEAKING.md 17). */
    /*
        (every hundredth of a hertz from over the foot to well under the lowest foot: where two readings
        next to each other differ, the pitch between them halved until they are a rounding apart)

        (under the lowest the folds reach: held there, the strain the least that activity gives) */
    #[test]
    fn under_its_reach_the_law_is_read_without_a_jump() {
        let (chest, head) = crate::fold_law::measured_thickness().unwrap();
        let mut turned = false;
        for mut law in [MeasuredLaw { cover_measured: true, ..MeasuredLaw::for_size(1.0) }, MeasuredLaw::for_size(1.0).with_the_cover_as_measured().lumped_from_its_section()] {
            law.tabulate();
            law.lay_register_thinning(chest, head);
            let feet: Vec<f64> = law.tables.iter().map(|table| table[0].1).collect();
            let lowest = feet.iter().copied().fold(f64::INFINITY, f64::min);
            turned |= feet.windows(2).any(|pair| pair[1] > pair[0]);
            for register in [0.0, 0.3] {
                let read = |hz: f64| law.at_register(hz, register);
                let apart = |a: (f64, f64), b: (f64, f64)| (a.0 - b.0).abs().max((a.1 - b.1).abs());
                let (from, to, step) = (feet[0] + 5.0, 0.5 * lowest, 0.01);
                let mut hz = from;
                while hz > to {
                    let (mut high, mut low) = (hz, hz - step);
                    if apart(read(high), read(low)) > 1e-4 {
                        for _ in 0..40 {
                            let middle = 0.5 * (high + low);
                            if apart(read(high), read(middle)) >= apart(read(middle), read(low)) { low = middle } else { high = middle }
                        }
                        assert!(apart(read(high), read(low)) < 1e-6, "at {high} Hz and a register of {register} the law's reading jumps from {:?} to {:?}; its feet {feet:?}", read(high), read(low));
                    }
                    hz -= step;
                }
                let (strain, ta) = read(to);
                assert!((strain - law.strains_with(ta).0).abs() < 1e-15 && read(0.5 * to) == (strain, ta), "under its reach the law reads {strain}, {ta}");
            }
        }
        assert!(turned, "the feet of the folds lumped from their section turn: the case this test is for");
    }

    /**
        The register is the thyroarytenoid's (MeasuredLaw::at_register): at a share of 0 the law as laid, to the bit;
        at 1 the muscle slack -- the body its ligament's half alone, half as deep, the nodal point at a third of the
        thickness -- and every share between its own activity, the strain for a pitch read between the tables about
        it; a pitch low in a man's overlap, which his muscle carries in chest, falsetto reaches at a greater strain,
        the folds longer; and thinner by the register's own thinning besides, laid from a measured fold's thickness
        in chest and in head voice. */
    /*
        (one soprano's medial thickness, chest and head: voices/measured-singing.json register.thickness)

        (each read back: the three masses' lowest own frequency at its strain and activity is the pitch)

        (a pitch under chest's reach: the muscle let go to where the folds' lowest own frequency at rest is that
        pitch, the cricothyroid at rest; under the law's foot, none of it)

        (the masses take it: their body lighter at a register of 1) */
    #[test]
    fn the_register_slackens_the_thyroarytenoid() {
        let mut law = MeasuredLaw { cover_measured: true, ..MeasuredLaw::for_size(1.0) };
        law.tabulate();
        assert_eq!(law.thinned_at_register(1.0), 1.0, "none until laid");
        law.lay_register_thinning((218.0, 2.05), (697.0, 0.87));
        assert!(law.register_thinning > 0.3 && law.register_thinning < 0.7, "the register's own thinning {}", law.register_thinning);
        assert!(law.thinned_at_register(0.0) == 1.0 && (law.thinned_at_register(0.5) - 0.5 * (1.0 + law.register_thinning)).abs() < 1e-15);
        let hz = 140.0;
        assert_eq!(law.at_register(hz, 0.0), (law.strain_for(hz), law.ta));
        let (chest, falsetto) = (law.at_register(hz, 0.0), law.at_register(hz, 1.0));
        assert_eq!(falsetto.1, 0.0);
        assert!(falsetto.0 > chest.0, "falsetto's strain {} over chest's {}", falsetto.0, chest.0);
        let (thick, thin) = (law.cover_with(chest.0, chest.1, 1.0), law.cover_with(falsetto.0, falsetto.1, law.thinned_at_register(1.0)));
        assert!(thin.length > thick.length && thin.thickness[0] + thin.thickness[1] < thick.thickness[0] + thick.thickness[1]);
        assert!((thin.thickness[0] / (thin.thickness[0] + thin.thickness[1]) - 1.0 / 3.0).abs() < 1e-12);
        let (heavy, light) = (law.body_with(chest.0, chest.1, 1.0), law.body_with(falsetto.0, falsetto.1, law.thinned_at_register(1.0)));
        assert!(light.mass < 0.6 * heavy.mass, "its body {} g in falsetto, {} in chest", light.mass, heavy.mass);
        for register in [0.0, 0.3, 0.5, 1.0] {
            let (strain, ta) = law.at_register(hz, register);
            assert!((ta - law.ta * (1.0 - register)).abs() < 1e-15);
            let back = modes(&law.cover_with(strain, ta, law.thinned_at_register(register)), &law.body_with(strain, ta, law.thinned_at_register(register)))[0];
            assert!((back / hz - 1.0).abs() < 0.02, "{hz} Hz at a register of {register} read back as {back}");
        }
        let (foot, least) = (law.reach().0, law.reach_at_register(1.0).0);
        let low = 0.5 * (foot + least);
        let (strain, ta) = law.at_register(low, 0.0);
        assert!(ta > 0.0 && ta < law.ta && (strain - law.strains_with(ta).0).abs() < 1e-15, "{low} Hz: the thyroarytenoid at {ta}");
        let back = modes(&law.cover_with(strain, ta, 1.0), &law.body_with(strain, ta, 1.0))[0];
        assert!((back / low - 1.0).abs() < 0.02, "{low} Hz under chest's reach read back as {back}");
        assert_eq!(law.at_register(0.5 * least, 0.0).1, 0.0);
        let mut m = Masses { centred: true, measured: Some(law.clone()), ..Masses::default() };
        let q = m.tension(hz);
        let chest_body = m.body_by_tension(q).unwrap().0;
        m.register = 1.0;
        assert!(m.body_by_tension(q).unwrap().0.mass < 0.6 * chest_body.mass);
    }

    /**
        The folds' strain paced (`paced`, vtl-stream posture=paced): where the measured cover hangs slack, its lowest
        own frequency hardly moving with the folds' length, the law lays for a pitch told falling through it a strain
        no muscle reaches so fast; the folds stand where their muscles carry them (src/v24/pace.rs) -- shortened at
        most at LAW_SHORTENING_PER_S and lengthened at most at LAW_LENGTHENING_PER_S, either speed made and unmade no
        faster than the muscle's rate, so that they meet the law's strain at rest -- reach it once it holds, and where
        they are taut stand at it: to the bit, but for the steps after each turn of the law's own tables. */
    /*
        (the band: from the cricothyroid at rest, the law's foot, to the folds' rest length, a few cents apart)

        (the pitch told gliding 100 Hz a second from `from` to `to`, then held 0.2 s: the fastest the folds shortened
        and lengthened, the fastest their speed changed while they shortened and while they lengthened, the fastest
        the law's own strain moved, the furthest they stood from it and the share of the steps they stood at it to
        the bit once `settled` s had passed, and whether they stood at it at the end)

        (at rest again they stand nowhere, and their first step lays the law's strain at once; where they are taut
        the law moves slower than the muscles: its glide begun at once is caught up with within 50 ms, and they
        stand at its strain from then on but where its own speed turns faster than a muscle's -- at its tables'
        knots, and where the glide stops: there it is passed by no more than their speed carries them, that speed
        squared over twice their rate)

        (the flutter on their own frequency: the posture the note's, the masses over it and the stiffnesses times it) */
    #[test]
    fn the_folds_strain_moves_no_faster_than_their_muscles() {
        use crate::v24::pace::{PACE_LENGTHENING_PER_S2, PACE_SHORTENING_PER_S2};
        let mut law = MeasuredLaw::for_size(1.0).with_the_cover_as_measured();
        law.tabulate();
        let (foot, top, least) = (law.reach().0, law.lowest_hz_at(0.0), law.strains_with(law.ta).0);
        assert!(least < -0.1 && top > foot && OCTAVE_CENTS * (top / foot).log2() < 20.0, "the slack band {foot} to {top} Hz, from a strain of {least}");
        let dt = 1.0 / 240_000.0;
        let mut m = Masses { centred: true, measured: Some(law.clone()), paced: true, ..Masses::default() };
        struct Glide {
            fastest: [f64; 2],
            sharpest: [f64; 2],
            law_fastest: f64,
            furthest: f64,
            at_law: f64,
            reached: bool,
        }
        let glide = |m: &mut Masses, from: f64, to: f64, settled: f64| {
            let steps = ((from - to).abs() / (100.0 * dt)) as usize;
            let held = (0.2 / dt) as usize;
            let mut g = Glide { fastest: [0.0; 2], sharpest: [0.0; 2], law_fastest: 0.0, furthest: 0.0, at_law: 0.0, reached: false };
            let (mut last, mut speed, mut counted) = (None::<(f64, f64)>, 0.0f64, 0usize);
            for k in 0..=steps + held {
                let q = m.tension(from + (to - from) * (k.min(steps) as f64 / steps as f64));
                m.stand(dt, q, q);
                let (stood, laid) = (m.stood.unwrap().0, law.at_register(m.pitch_at(q), 0.0).0);
                if let Some((was, law_was)) = last {
                    let now = (stood - was) / dt;
                    g.fastest = [g.fastest[0].max(-now), g.fastest[1].max(now)];
                    let muscle = if now < 0.0 || speed < 0.0 { 0 } else { 1 };
                    g.sharpest[muscle] = g.sharpest[muscle].max((now - speed).abs() / dt);
                    g.law_fastest = g.law_fastest.max((laid - law_was).abs() / dt);
                    speed = now;
                }
                if k as f64 * dt >= settled {
                    g.furthest = g.furthest.max((stood - laid).abs());
                    g.at_law += if stood == laid { 1.0 } else { 0.0 };
                    counted += 1;
                }
                g.reached = stood == laid;
                last = Some((stood, laid));
            }
            g.at_law /= counted as f64;
            g
        };
        let fall = glide(&mut m, top + 0.5, foot - 0.5, 0.0);
        let rates = [PACE_SHORTENING_PER_S2, PACE_LENGTHENING_PER_S2];
        let paced = |g: &Glide| (0..2).all(|muscle| g.sharpest[muscle] <= rates[muscle] * (1.0 + 1e-6));
        println!("falling: the law's strain {} a second at the most, the folds' {}, their speed changed {:?} a second squared at the most", fall.law_fastest, fall.fastest[0], fall.sharpest);
        assert!(fall.law_fastest > 10.0 * LAW_SHORTENING_PER_S, "the law's own strain moved {} a second at the most", fall.law_fastest);
        assert!(fall.fastest[0] <= LAW_SHORTENING_PER_S * (1.0 + 1e-9) && fall.fastest[0] > 0.9 * LAW_SHORTENING_PER_S && fall.reached, "falling: shortened {} a second at the most", fall.fastest[0]);
        assert!(paced(&fall) && fall.sharpest[0] > 0.99 * rates[0], "falling: their speed changed {:?} a second squared at the most", fall.sharpest);
        let rise = glide(&mut m, foot - 0.5, top + 0.5, 0.0);
        println!("rising: the folds' strain {} a second at the most, their speed changed {:?} a second squared at the most", rise.fastest[1], rise.sharpest);
        assert!(rise.fastest[1] <= LAW_LENGTHENING_PER_S * (1.0 + 1e-9) && rise.fastest[1] > 0.9 * LAW_LENGTHENING_PER_S && rise.reached, "rising: lengthened {} a second at the most", rise.fastest[1]);
        assert!(paced(&rise) && rise.sharpest[1] > 0.99 * rates[1], "rising: their speed changed {:?} a second squared at the most", rise.sharpest);
        m.reset_motion();
        assert_eq!((m.stood, m.pace), (None, None));
        let taut = glide(&mut m, 120.0, 140.0, 0.05);
        println!("taut: the law's strain {} a second at the most; the folds {} from it at the most and at it in {} of their steps", taut.law_fastest, taut.furthest, taut.at_law);
        assert!(taut.law_fastest < LAW_LENGTHENING_PER_S && taut.reached, "taut: the law's strain {} a second at the most", taut.law_fastest);
        assert!(paced(&taut) && taut.furthest <= taut.law_fastest.powi(2) / (2.0 * PACE_LENGTHENING_PER_S2) && taut.at_law > 0.9, "taut: {} from the law's strain at the most, at it in {} of their steps", taut.furthest, taut.at_law);
        let (note, r) = (m.tension(140.0), 1.01);
        let (mass, spring, contact, coupling) = m.by_tension(note);
        let body = m.body_by_tension(note).unwrap().0;
        let stood = m.stood;
        m.stand(dt, note, m.tension(140.0 * r));
        let (fluttered, fluttered_body) = (m.by_tension(note), m.body_by_tension(note).unwrap().0);
        assert_eq!(m.stood, stood);
        assert!((m.flutter / r - 1.0).abs() < 1e-12);
        let near = |a: f64, b: f64| (a / b - 1.0).abs() < 1e-12;
        assert!((0..2).all(|i| near(fluttered.0[i] * r, mass[i]) && near(fluttered.1[i], spring[i] * r) && near(fluttered.2[i], contact[i] * r)) && near(fluttered.3, coupling * r));
        assert!(near(fluttered_body.mass * r, body.mass) && near(fluttered_body.spring, body.spring * r));
    }

    /**
        The three masses stepped centred ring and die away unforced: the cover's two and the body set swinging, no
        pressure on them, lose their swing at their damping's rate and gain none (Newmark's rule adds no energy). */
    #[test]
    fn the_three_masses_ring_and_die_away_unforced() {
        let mut m = Masses { centred: true, measured: Some(MeasuredLaw::for_size(1.0)), ..Masses::default() };
        (m.now, m.before) = ([0.02, 0.01], [0.02, 0.01]);
        let (dt, mut most, mut body) = (1.0 / 48_000.0, [0.0f64; 4], 0.0f64);
        for step in 0..9_600 {
            m.step_centred(dt, 120.0, 0.0, [0.05, 0.05], &[0.0; 4]);
            assert!(m.displacement()[0].is_finite() && m.displacement()[0].abs() <= 0.021, "step {step}: {:?}", m.displacement());
            let quarter = step / 2_400;
            most[quarter] = most[quarter].max(m.displacement()[0].abs());
            body = body.max(m.body_displacement().abs());
        }
        assert!(body > 1e-5, "the body moves with its cover: {body} cm");
        assert!(most[1] < most[0] && most[2] < most[1] && most[3] < most[2] && most[3] < 0.5 * most[0], "its swing by quarters {most:?}");
    }

    /**
        A spring to the wall stiffens as it is deflected, as measured on excised folds (LAW_SPRING_STIFFENING_PER_CM2):
        its force k x (1 + eta x^2), from the potential the folds' energy counts, and its push over any move that
        potential's change over the move, to rounding -- the account's own identity, whatever the swing. */
    /*
        (the folds apart, no contact: what the stiffening stores over the straight springs' energy, by hand)

        (its force at a place: k x eta x^2 -- a deflection of a millimetre stiffens a spring by 0.75 of itself)

        (over a move, its push times the move is its potential's change) */
    #[test]
    fn a_spring_stiffens_as_measured_and_its_push_is_its_potential_s() {
        let apart = laid_at([0.05, 0.05], 0.0);
        let stiff = Laid { stiffening: LAW_SPRING_STIFFENING_PER_CM2, ..apart };
        for x in [[0.01, 0.02], [0.1, -0.03], [0.2, 0.15]] {
            let more = stiff.stored(x, 0.0) - apart.stored(x, 0.0);
            let by_hand: f64 = (0..2).map(|i| A_QUARTER * LAW_SPRING_STIFFENING_PER_CM2 * stiff.spring[i] * x[i].powi(4)).sum();
            assert!((more / by_hand - 1.0).abs() < 1e-12, "at {x:?}: {more} erg for {by_hand}");
        }
        let (k, eta) = (stiff.spring[0], LAW_SPRING_STIFFENING_PER_CM2);
        assert!((stiff.stiffened_between(0, 0.1, 0.1) / (k * 0.1 * eta * 0.01) - 1.0).abs() < 1e-12 && (eta * 0.01 - 0.75).abs() < 1e-12);
        for (from, to) in [(0.0, 0.1), (-0.05, 0.12), (0.2, 0.19), (0.03, -0.03)] {
            let (work, change) = (stiff.stiffened_between(1, from, to) * (to - from), A_QUARTER * eta * stiff.spring[1] * (f64::powi(to, 4) - f64::powi(from, 4)));
            assert!((work - change).abs() <= 1e-12 * (work.abs() + change.abs()).max(1e-12), "from {from} to {to}: {work} erg for {change}");
        }
        assert!(apart.stiffened_between(0, 0.0, 0.2) == 0.0);
    }

    /**
        The paper's own contact (`paper_contact`, vtl-stream closure=paper): folds pressed together (their rest under
        nothing) are pressed over their closed part by the mean of the pressures below and above them, and by no spring
        of their contact's, where 2.4's contact presses them by its spring's force over the part's area (`met`); folds
        standing apart are stepped by either to the bit. */
    #[test]
    fn the_paper_s_contact_presses_the_closed_part_by_the_mean_of_the_pressures() {
        let pressures = [8000.0, 7000.0, 6500.0, 400.0];
        let run = |paper: bool, rest: [f64; 2]| {
            let mut m = Masses { centred: true, measured: Some(MeasuredLaw::for_size(1.0)), paper_contact: paper, ..Masses::default() };
            for _ in 0..4 {
                m.step_centred(1.0 / 48_000.0, 120.0, 0.0, rest, &pressures);
            }
            (m.displacement(), m.body_displacement(), m.take_met())
        };
        let (pressed, apart) = ([-0.02, -0.02], [0.05, 0.05]);
        let (_, _, met) = run(true, pressed);
        assert!(met.iter().all(|&p| (p - 0.5 * (pressures[0] + pressures[3])).abs() < 1e-9), "the paper's contact pressed them with {met:?} dPa");
        let (_, _, met) = run(false, pressed);
        assert!(met.iter().all(|&p| p > 0.0), "2.4's contact pressed them with {met:?} dPa");
        let (paper, own) = (run(true, apart), run(false, apart));
        assert_eq!(paper, own, "apart, the two contacts step the folds alike");
        assert_eq!(paper.2, [0.0; 2], "apart, nothing presses a closed part");
    }

    /**
        With the law the masses take the cover's own at the pitch told: lighter and longer they are not, as 2.4's are;
        and their contact is the cover's tissue compressed, no stiffer than the mass's whole spring, where 2.4's is
        three times it. */
    #[test]
    fn the_masses_take_the_law() {
        let mut m = Masses::default();
        let own = m.length_and_thickness(m.tension(400.0)).0;
        m.measured = Some(MeasuredLaw::on_a_still_body(Folds::of_size(1.0)));
        let (length, thickness) = m.length_and_thickness(m.tension(400.0));
        assert!(length < own && length < 1.6 * 1.45, "at 400 Hz the cords {length} cm, 2.4's {own}");
        let q = m.tension(400.0);
        let (mass, spring, contact, _) = m.by_tension(q);
        assert!((mass[0] + mass[1]) > 0.1, "the cover's mass {} g", mass[0] + mass[1]);
        let compressed = m.cover_at(m.measured.as_ref().unwrap(), q).compressed;
        assert!(contact == compressed && (0..2).all(|i| contact[i] > 0.0 && contact[i] <= spring[i]), "the contact {contact:?}, the springs {spring:?}");
        assert!((thickness[0] + thickness[1]) < 0.3);
    }

    /**
        The triangle's parts: folds swung out are open along their whole length, their mean width the back's and the
        front's together; swung in by half their rest they are closed over the front half; swung in past their rest,
        closed whole, the chink alone left; pressed (their rest under nothing) they are parallel.
        The folds' numbers for a step of the exchange, 2.4's own folds at their natural pitch: their rests as given. */
    fn laid_at(rest: [f64; 2], chink: f64) -> Laid {
        let m = Masses::default();
        let q = m.tension(m.statics[NATURAL_F0]);
        let (mass, spring, contact, coupling) = m.by_tension(q);
        let (cord, thickness) = m.length_and_thickness(q);
        Laid { cord, thickness, mass, spring, contact, coupling, stiffening: 0.0, stiffens: spring, rest, chink, inlet: m.statics[INLET_LENGTH], outlet: m.statics[OUTLET_LENGTH], wave: 0.0, swing: [0.0; 2], escape: false, plate: false, body: None }
    }

    /**
        The exchange's pieces, each held to what the step's energy asks of it (`step_exchange`): a volume's and the
        contact's change over a move times the move is the change itself, on one piece of the area and across pieces
        (the folds apart, a triangle closing to the front, pressed folds meeting); the contact's push is its energy's
        slope; a change shared between the two masses is the whole change; and the squeezed air's mass is never under
        nothing, within the film and out of it. */
    /*
        (the contact's slope across a nanometre either side: where two of its pieces join, the slope's
        own change across that, the contact's spring times it, is between the two) */
    #[test]
    fn the_exchange_s_pieces_give_their_energies_back() {
        for rest in [[0.01, 0.012], [0.1074, 0.1067], [-0.02, -0.015], [0.0, 0.0]] {
            let laid = laid_at(rest, 0.02);
            let swings = [-0.2, -0.05, -0.0125, -0.011, -0.004, -1e-5, 0.0, 1e-5, 0.003, 0.0151, 0.021, 0.2];
            for i in 0..2 {
                for &from in &swings {
                    for &to in &swings {
                        let moved: f64 = to - from;
                        if moved == 0.0 {
                            continue;
                        }
                        let walls = laid.volume_between(i, |at| laid.walls(i, at), from, to, moved) * moved;
                        let whole = laid.walls(i, to).0 - laid.walls(i, from).0;
                        assert!((walls - whole).abs() <= 1e-13 * (whole.abs() + 1e-3), "rest {rest:?}, mass {i}, {from} to {to}: the walls' volume's change {walls:e}, not {whole:e}");
                        let touch = laid.contact_between(i, from, to, moved) * moved;
                        let stored = laid.contact(i, to).0 - laid.contact(i, from).0;
                        assert!((touch - stored).abs() <= 1e-12 * (stored.abs() + 1.0), "rest {rest:?}, mass {i}, {from} to {to}: the contact's energy's change {touch:e}, not {stored:e}");
                    }
                    let h = 1e-7;
                    let (slope, across) = (laid.contact(i, from).1, (laid.contact(i, from + h).0 - laid.contact(i, from - h).0) / (2.0 * h));
                    assert!((slope - across).abs() <= 1e-4 * (slope.abs() + 1.0) + laid.contact[i] * h, "rest {rest:?}, mass {i} at {from}: the contact's slope {slope:e}, its energy's {across:e}");
                }
            }
            let carried = |y: [f64; 2]| {
                let g = laid.glottal(y);
                g.light * 3.0 + g.added[0] - 2.0 * g.added[1] + g.transfer[0] * 7.0 - g.transfer[1]
            };
            for &a in &swings {
                for &b in &swings {
                    let (from, to) = ([a, b], [b + 0.001, a - 0.002]);
                    let moved = [to[0] - from[0], to[1] - from[1]];
                    let parts = shared_between(carried, from, to, moved);
                    let whole = carried(to) - carried(from);
                    assert!((parts[0] * moved[0] + parts[1] * moved[1] - whole).abs() <= 1e-11 * (whole.abs() + 1.0), "rest {rest:?}, {from:?} to {to:?}: the two masses' parts {:e}, the whole change {whole:e}", parts[0] * moved[0] + parts[1] * moved[1]);
                    let g = laid.glottal(from);
                    assert!(g.added[0] >= 0.0 && g.added[2] >= 0.0 && g.added[0] * g.added[2] - g.added[1] * g.added[1] >= -1e-18, "rest {rest:?} at {from:?}: the squeezed air's mass {:?} under nothing", g.added);
                }
            }
        }
    }

    /**
        The folds' numbers for a step of the exchange on the plate (`Masses::plate`): `laid_at`'s, with the wave law at
        a man's 120 Hz and the masses' speeds over the last step `swing` (cm/s). */
    fn plate_at(rest: [f64; 2], chink: f64, swing: [f64; 2]) -> Laid {
        Laid { plate: true, wave: EXCHANGE_CONTACT_WAVELENGTH_CM * 120.0, swing, ..laid_at(rest, chink) }
    }

    /**
        The plate's pieces, each held to what the step's energy asks of it (`step_exchange` with `Masses::plate`): each
        node's volume, the column's energy's light and the contact's energy, their changes over a move shared between
        the two masses, give the whole change back; the plate laid even -- its rest and its swing alike at every height
        -- is the two steps', its volumes, its edge's inertance, its springs' and contact's energy and its shares of a
        plug; and its edge's step gives each loss's energy back, what the losses take beyond the edge's drop on its flow
        what the walls' push takes at their speeds, its squeezed air's damping never under nothing. */
    /*
        (laid even, the plate is the two steps)

        (the edge's step on the plate, its halves laid at two places: what its losses take less the edge's drop on
        its flow is what the walls' push takes, the push against their speeds; its damping never under nothing) */
    #[test]
    fn the_plate_s_pieces_give_their_energies_back() {
        let swings = [-0.03, -0.012, -0.004, -1e-5, 0.0, 2e-6, 0.003, 0.0151, 0.04];
        for rest in [[0.01, 0.012], [0.012, 0.004], [-0.002, 0.006], [0.0, 0.0]] {
            for chink in [0.0, 0.02] {
                let laid = plate_at(rest, chink, [30.0, -20.0]);
                let plate = laid.plate();
                let energies = |at: [f64; 2]| {
                    let (stored, volumes) = (plate.stored(at), laid.volumes(at));
                    [volumes[0], volumes[1], light_of(&stored), stored.contact]
                };
                for &a in &swings {
                    for &b in &swings {
                        let (from, to) = ([a, b], [b + 0.001, a - 0.002]);
                        let moved = [to[0] - from[0], to[1] - from[1]];
                        let parts = shared_each(energies, from, to, moved, [energies(from), energies(to)]);
                        let (before, after) = (energies(from), energies(to));
                        for j in 0..4 {
                            let (whole, shared) = (after[j] - before[j], parts[j][0] * moved[0] + parts[j][1] * moved[1]);
                            assert!((shared - whole).abs() <= 1e-12 * (before[j].abs() + after[j].abs()) + 1e-24, "rest {rest:?}, chink {chink}, {from:?} to {to:?}: value {j}'s parts {shared:e}, its whole change {whole:e}");
                        }
                    }
                }
            }
        }
        let near = |a: f64, b: f64| (a - b).abs() <= 1e-12 * (a.abs() + b.abs()) + 1e-24;
        for rest in [0.01, 0.0, -0.004] {
            for x in [-0.02, -0.006, -1e-4, 0.0, 0.003, 0.02] {
                for swing in [[25.0, 25.0], [80.0, -3.0]] {
                    let steps = Laid { wave: EXCHANGE_CONTACT_WAVELENGTH_CM * 120.0, swing, ..laid_at([rest; 2], 0.02) };
                    let even = Laid { plate: true, ..steps };
                    let (s, p) = (steps.glottal([x; 2]), even.glottal([x; 2]));
                    let (vs, vp) = (steps.volumes([x; 2]), even.volumes([x; 2]));
                    assert!(near(s.light, p.light) && near(vs[0], vp[0]) && near(vs[1], vp[1]), "rest {rest}, swing {x}: the light {} and {}, the volumes {vs:?} and {vp:?}", s.light, p.light);
                    assert!(near(steps.stored([x; 2], 0.0), even.stored([x; 2], 0.0)), "rest {rest}, swing {x}: the springs' and contact's energy {} and {}", steps.stored([x; 2], 0.0), even.stored([x; 2], 0.0));
                    assert!((0..2).all(|i| (s.film[i] - p.film[i]).abs() <= 1e-12), "rest {rest}, swing {x}: the shares of a plug {:?} and {:?}", s.film, p.film);
                }
            }
        }
        let laid = plate_at([0.012, 0.004], 0.0, [40.0, -25.0]);
        for (was, now) in [([0.004, 0.006], [0.005, 0.004]), ([0.02, 0.003], [0.018, 0.0]), ([-0.003, 0.01], [-0.002, 0.012]), ([0.03, 0.03], [0.03, 0.03])] {
            let (laid_was, laid_now) = (laid.glottal(was), laid.glottal(now));
            let halves = [laid_was, laid_now].map(|g| PlateHalf::of(&g.plate.expect("laid on the plate"), [0.5, 0.2], [2.0, 3.0]));
            let inertia = 2.0 / (laid_now.light * 1e-5);
            for speed in [[40.0, -25.0], [-60.0, 10.0], [0.0, 0.0], [5.0, 5.0]] {
                for drive in [-8000.0, -50.0, 0.0, 300.0, 8000.0] {
                    let e = plate_edge(&halves, speed, inertia, drive);
                    let walls = e.react[0] * speed[0] + e.react[1] * speed[1];
                    let scale = e.lost.abs() + (e.y * e.drop).abs() + walls.abs();
                    assert!((e.lost - e.y * e.drop + walls).abs() <= 1e-12 * scale + 1e-30, "{was:?} then {now:?}, speeds {speed:?}, drive {drive}: lost {:e}, the edge's {:e}, the walls' {walls:e}", e.lost, e.y * e.drop);
                    let [a, b, d] = e.squeezed;
                    assert!(a >= 0.0 && d >= 0.0 && a * d - b * b >= -1e-12 * (a * d).abs(), "{was:?} then {now:?}, speeds {speed:?}, drive {drive}: the squeezed air's damping {:?}", e.squeezed);
                }
            }
        }
    }

    /**
        The glottis's edge's own step with the walls moving: the flow between the sections that `middle_flow` gives
        meets its equation, whichever of its pieces it lies on -- each loss awake or asleep, the walls closing or
        opening, the drive either way. */
    // (within the rounding of its own largest term)
    #[test]
    fn the_edge_s_own_step_meets_its_equation() {
        for direction in [-1., 1.] {
            let loss = Loss { c: 1., with: direction, up: direction < 0. };
            let previous = -2. * direction;
            let y = middle_flow_from(previous, 1., &[loss], direction);
            assert_eq!(y, direction, "a reversed jet must leave a piece with no real root");
        }
        let value = |lin: f64, c0: f64, c1: [f64; 2], c2: f64, w: [f64; 2], y: f64| {
            let pos = |q: f64| if q > 0.0 { q * q } else { 0.0 };
            let neg = |q: f64| if q < 0.0 { -q * q } else { 0.0 };
            lin * y + c0 * neg(y + w[0]) + c1[0] * pos(y) + c1[1] * neg(y) + c2 * pos(y - w[1])
        };
        for lin in [1.0, 300.0, 5.0e6] {
            for (c0, c1, c2) in [(0.0, [0.0, 0.0], 0.0), (2.0, [0.5, 0.0], 3.0), (2.85e4, [0.0, 40.0], 1.0e3), (1.0e7, [1.0e7, 0.0], 1.0e7)] {
                for w in [[0.0, 0.0], [5.0, -3.0], [-25.0, 0.4], [60.0, 60.0], [-0.01, -80.0]] {
                    for g in [-1.0e7, -3.0e3, -1.0, 0.0, 2.0e-3, 4.0e2, 9.0e8] {
                        let losses = [Loss { c: c0, with: w[0], up: false }, Loss { c: c1[0], with: 0.0, up: true }, Loss { c: c1[1], with: 0.0, up: false }, Loss { c: c2, with: -w[1], up: true }];
                        let y = middle_flow(lin, &losses, g);
                        for was in [y, -y, w[1], -w[0]] {
                            let near = middle_flow_from(was, lin, &losses, g);
                            assert!((near - y).abs() <= 1e-9 * y.abs() + 1e-12, "{near} vs {y} from {was}");
                        }
                        let left = value(lin, c0, c1, c2, w, y);
                        let largest = (lin * y).abs().max(c0 * (y + w[0]) * (y + w[0])).max(c1[0].max(c1[1]) * y * y).max(c2 * (y - w[1]) * (y - w[1])).max(g.abs());
                        assert!((left - g).abs() <= 1e-9 * largest + 1e-12, "lin {lin}, losses {c0} {c1:?} {c2}, walls {w:?}, drive {g}: the flow {y:e} leaves {:e}", left - g);
                    }
                }
            }
        }
    }

    // (met in front with a gap behind: apart to the flow, in contact to an electroglottograph)
    #[test]
    fn the_triangle_closes_from_the_front() {
        let mut m = Masses::default();
        let f0 = OWN_STATICS[NATURAL_F0];
        let (length, _) = m.length_and_thickness(m.tension(f0));
        assert!((length - OWN_STATICS[REST_LENGTH]).abs() < 1e-12, "at its natural pitch its tension is one");
        let rest = [0.02, 0.02];
        m.now = [0.01, 0.01];
        let open = m.parts(f0, rest);
        assert_eq!(open.open_length, [length; 2]);
        assert!((open.mean_open_width[0] - 0.04).abs() < 1e-12, "the back's 0.03 and the front's 0.01");
        assert_eq!(m.geometry(f0, rest, 0.0).contact_area(), 0.0, "apart along their whole length");
        m.now = [-0.01, -0.01];
        let half = m.parts(f0, rest);
        assert!((half.open_length[0] - 0.5 * length).abs() < 1e-12 && (half.contact_length[0] - 0.5 * length).abs() < 1e-12);
        assert!((half.mean_open_width[0] - 0.01).abs() < 1e-12 && (half.mean_contact_z[0] - 0.75 * length).abs() < 1e-12);
        let behind = m.geometry(f0, rest, 0.0);
        assert!(behind.apart() && behind.contact_area() > 0.0);
        m.now = [-0.03, -0.03];
        assert_eq!(m.parts(f0, rest).open_length, [0.0; 2]);
        let closed = m.geometry(f0, rest, 0.05);
        assert_eq!(closed.areas, [0.05; 2], "closed, the chink alone");
        assert!(!closed.apart());
        assert!(closed.contact_area() > behind.contact_area(), "in contact along their whole length, not half");
        m.now = [0.02, 0.02];
        let pressed = m.parts(f0, [-0.01, -0.01]);
        assert!((pressed.mean_open_width[0] - 0.02).abs() < 1e-12, "parallel: back and front 0.01 each");
    }

    /**
        Left alone from a displacement, with no pressure on them, the masses swing about their rest and die away, the
        lower near its own spring's pitch. */
    // (0.2 s: the lower mass on its spring alone would swing at sqrt(k/m)/2pi = 130 Hz, 26 times)
    #[test]
    fn the_masses_ring_and_die_away_unforced() {
        let mut m = Masses::default();
        let (dt, f0, rest) = (1.0 / 240_000.0, OWN_STATICS[NATURAL_F0], [0.1, 0.1]);
        m.now = [0.01, 0.01];
        m.before = [0.01, 0.01];
        let (mut crossings, mut last, mut peak_late) = (0, m.now[0], 0f64);
        for k in 0..48_000 {
            m.step(dt, f0, 0.0, rest, &[0.0; 4]);
            if last > 0.0 && m.now[0] <= 0.0 {
                crossings += 1;
            }
            last = m.now[0];
            if k > 36_000 {
                peak_late = peak_late.max(m.now[0].abs());
            }
        }
        assert!((20..=40).contains(&crossings), "{crossings} swings in 0.2 s");
        assert!(peak_late < 0.001, "still {peak_late} cm after 0.15 s");
    }

    #[test]
    fn a_pitch_correction_takes_the_same_time_at_different_pitches() {
        for hz in [100.0, 200.0, 400.0] {
            let cycles = hz * LAW_HALF_FORCE_S[0];
            let remaining = (1.0 - PitchHold::response(1.0 / hz)).powf(cycles);
            assert!((remaining - HALF).abs() < 1e-12, "{hz} Hz leaves {remaining}");
        }
    }

    /**
        The reader reads a lower mass's swing about a drifting mean, stepped at five times 48 kHz, to its pitch within a
        hundredth of a cent; the hold takes PITCH_HOLD_GAIN of each cycle's error (within a tenth of a cent over thirty
        cycles) once the voice has sung
        PITCH_HOLD_SETTLE_CYCLES, and lets go once the swing has stopped for PITCH_HOLD_LOST_CYCLES of the pitch asked.
        A swing under CYCLE_LEAST_SWING_CM is no voice. */
    #[test]
    fn the_reader_reads_a_swing_and_the_hold_takes_its_error() {
        let (dt, hz, asked) = (1.0 / 240_000.0, 217.3, 220.0);
        let swing = |m: &mut Masses, k: u64, amplitude: f64| {
            let t = k as f64 * dt;
            m.before = m.now;
            m.now = [0.02 + 0.01 * t + amplitude * (2.0 * PI * hz * t).sin(), 0.0];
            m.steps = k;
            m.read_cycle(dt, asked, asked);
        };
        let mut m = Masses::default();
        m.hold = Some(PitchHold::default());
        let cycle = (1.0 / hz / dt) as u64;
        for k in 1..=10 * cycle {
            swing(&mut m, k, 0.01);
        }
        m.take_cycles();
        let (settled, from) = (m.hold.as_ref().unwrap().cents, m.reader.since_start);
        assert!(from as f64 > PITCH_HOLD_SETTLE_CYCLES && settled > 0.0, "{from} cycles read, {settled} cents held");
        for k in 10 * cycle + 1..=40 * cycle {
            swing(&mut m, k, 0.01);
        }
        let Cycles { n, hz: read, cents } = m.take_cycles();
        let off = OCTAVE_CENTS * (read.unwrap() / hz).log2();
        assert!((29..=31).contains(&n) && off.abs() < 0.01, "{n} cycles read, {off} cents off");
        let error = OCTAVE_CENTS * (hz / asked).log2();
        assert!((cents.unwrap() - error).abs() < 0.01, "their mean error {cents:?} cents, where the swing's is {error}");
        let taken = (m.reader.since_start - from) as f64;
        let held = m.hold.as_ref().unwrap().cents - settled;
        assert!((held + PITCH_HOLD_GAIN * error * taken).abs() < 0.1, "held {held} cents more after {taken} cycles of {error}");
        assert!(m.told(asked) > asked, "a flat voice told a higher pitch");
        for k in 40 * cycle + 1..=45 * cycle {
            swing(&mut m, k, 0.0);
        }
        assert_eq!(m.hold.as_ref().unwrap().cents, 0.0, "let go where the voice stopped");
        assert_eq!(m.told(asked), asked);
        let mut still = Masses::default();
        for k in 1..=20 * cycle {
            swing(&mut still, k, 0.25 * CYCLE_LEAST_SWING_CM);
        }
        assert_eq!(still.take_cycles(), Cycles::default(), "a swing under the least is no voice");
    }

    /**
        The hold is moved from where the folds stand. A woman's folds paced on the law, told a fifth over the pitch
        asked, stand part way to its strain 2 ms on: where they stand, as the hold, lies between, the least hold at which
        the law lays the strain they stand at; once there, they stand where they are told. And folds that sing the law's
        own pitch for where they stand, a tritone flat of it, at a soprano's 440 Hz on a woman's folds, are brought to
        the pitch asked with the hold moved from where they stand, never passing it by a cent and within a cent of it
        for the last 0.2 s of 0.6 (measured: in 0.125 s, passed by 2e-6 cents); moved from the hold told before, as
        until 6 December 2026, it is passed by more than a semitone and swung about by more (320 and 1,015 cents), as
        the soprano's slurred notes were. */
    /*
        (the folds singing the law's pitch where they stand, a tritone flat of it; each cycle read and the hold moved
        from where they stand, or as until 6 December 2026 from the hold told before) */
    #[test]
    fn the_hold_is_moved_from_where_the_folds_stand() {
        let (dt, f0, fifth, flat) = (1.0 / 240_000.0, 440.0, 700.0, -600.0);
        let law = MeasuredLaw::for_size(LAW_WOMANS_REST_LENGTH_CM / LAW_REST_LENGTH_CM);
        let folds = || Masses { measured: Some(law.clone()), paced: true, hold: Some(PitchHold::default()), asked_hz: f0, ..Masses::default() };
        let stand = |m: &mut Masses| {
            let note = m.tension(m.told(f0));
            m.stand(dt, note, note);
        };
        let strain = |m: &Masses, held: f64| law.at_note(f0, m.pitch_at(m.tension(m.told_at(f0, held))), m.register).0;
        let mut m = folds();
        stand(&mut m);
        m.hold = Some(PitchHold { cents: fifth });
        for _ in 0..(0.002 / dt) as usize {
            stand(&mut m);
        }
        let (stood, standing) = (m.stood.unwrap().0, m.standing_hold(f0).unwrap());
        println!("told a fifth over, after 2 ms: standing at {standing} cents, the strain {stood} between {} and {}", strain(&m, 0.0), strain(&m, fifth));
        assert!(standing > 0.0 && standing < fifth, "{standing} cents");
        assert!((strain(&m, standing) - stood).abs() <= 1e-12 * stood.abs() && strain(&m, standing - 1e-6) < stood, "the least hold that lays it");
        for _ in 0..(0.3 / dt) as usize {
            stand(&mut m);
        }
        assert_eq!(m.standing_hold(f0), None, "standing where they are told");
        let sing = |from_where_they_stand: bool| {
            let mut m = folds();
            let (mut phase, mut sung) = (0.0, Vec::new());
            for k in 1..=(0.6 / dt) as u64 {
                stand(&mut m);
                let held = m.hold.as_ref().unwrap().cents;
                let hz = m.told_at(f0, m.standing_hold(f0).unwrap_or(held)) * (flat / OCTAVE_CENTS).exp2();
                phase += 2.0 * PI * hz * dt;
                m.before = m.now;
                m.now = [0.02 + 0.01 * phase.sin(), 0.0];
                m.steps = k;
                if from_where_they_stand {
                    m.read_cycle(dt, f0, f0);
                } else {
                    let read = m.reader.step(m.now[0], m.before[0], m.steps as f64 * dt, dt, f0);
                    if let (Some(h), Some(octaves)) = (m.hold.as_mut(), read.octaves.filter(|_| read.since_start as f64 > PITCH_HOLD_SETTLE_CYCLES)) {
                        h.cents = (h.cents - PITCH_HOLD_GAIN * OCTAVE_CENTS * octaves).clamp(-PITCH_HOLD_MOST_CENTS, PITCH_HOLD_MOST_CENTS);
                    }
                }
                sung.push(OCTAVE_CENTS * (hz / f0).log2());
            }
            sung
        };
        let measure = |sung: &[f64]| {
            let passed = sung.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
            let within = sung.iter().rposition(|c| c.abs() > 1.0).map_or(0.0, |k| (k + 1) as f64 * dt);
            let last = &sung[sung.len() - (0.2 / dt) as usize..];
            let swing = last.iter().cloned().fold(f64::NEG_INFINITY, f64::max) - last.iter().cloned().fold(f64::INFINITY, f64::min);
            (passed, within, swing)
        };
        let (passed, within, swing) = measure(&sing(true));
        let (passed_before, within_before, swing_before) = measure(&sing(false));
        println!("from where they stand: past the pitch asked by {passed} cents at the most, within a cent of it from {within} s, swung {swing} cents in the last 0.2 s");
        println!("from the hold told before: past it by {passed_before} cents at the most, within a cent from {within_before} s, swung {swing_before} cents in the last 0.2 s");
        assert!(passed < 1.0 && within <= 0.4, "from where they stand: the pitch asked passed by {passed} cents, within a cent of it from {within} s");
        assert!(passed_before > 100.0 && swing_before > 100.0, "from the hold told before: passed by {passed_before} cents, swung {swing_before}");
    }

    /**
        The map read as measured: at a row's pitch and pressure its cents; between, joined straight in octaves of
        each; beyond, held at the last; refused where its rows or pressures do not rise. With it the masses are told
        the pitch asked moved by its cents and the hold's together, and without either, the pitch asked to the bit. */
    #[test]
    fn the_map_is_read_between_its_rows_and_moves_the_pitch_told() {
        let map = PitchMap::parse("200:1000:10:4000:30,400:1000:-20:4000:-40").unwrap();
        let near = |a: f64, b: f64| (a - b).abs() < 1e-9;
        assert!(near(map.cents(200.0, 1000.0, 0.0, VowelSung::default()), 10.0) && near(map.cents(400.0, 4000.0, 0.0, VowelSung::default()), -40.0), "at its points");
        assert!(near(map.cents(200.0, 2000.0, 0.0, VowelSung::default()), 20.0), "a pressure an octave between two, half way: {}", map.cents(200.0, 2000.0, 0.0, VowelSung::default()));
        let between = map.cents(200.0 * 2f64.sqrt(), 2000.0, 0.0, VowelSung::default());
        assert!(near(between, (20.0 - 30.0) / 2.0), "and a pitch half an octave between: {between}");
        assert!(near(map.cents(100.0, 500.0, 0.0, VowelSung::default()), 10.0) && near(map.cents(800.0, 16000.0, 0.0, VowelSung::default()), -40.0) && near(map.cents(300.0, 0.0, 0.0, VowelSung::default()), map.cents(300.0, 1000.0, 0.0, VowelSung::default())), "held beyond");
        assert!(near(map.cents(300.0, 2000.0, 1.0, VowelSung::default()), map.cents(300.0, 2000.0, 0.0, VowelSung::default())), "measured in chest alone: the same at every register");
        for wrong in ["400:1000:0,200:1000:0", "200:4000:0:1000:0", "200:1000", "200:1000:0:4000", "200:-1:0", "x:1:2"] {
            assert!(PitchMap::parse(wrong).is_err(), "{wrong} refused");
        }
        let mut m = Masses::default();
        assert_eq!(m.told(220.0), 220.0);
        m.map = Some(PitchMap::parse("100:1000:120,1000:1000:120;1@100:1000:720,1000:1000:720").unwrap());
        m.register = 1.0;
        m.lung_dpa = 8000.0;
        assert!(near(m.told(220.0), 220.0 * 2f64.powf(0.6)), "in head voice, its own map's cents");
        m.register = 0.0;
        m.lung_dpa = 8000.0;
        assert!(near(m.told(220.0), 220.0 * 2f64.powf(0.1)), "the map's cents");
        m.hold = Some(PitchHold { cents: -120.0 });
        assert_eq!(m.told(220.0), 220.0, "the map's and the hold's together");
    }

    /**
        A map measured in two registers is read in each at its own share, straight in the share between them, and held
        beyond; its registers refused where their shares do not rise from 0 to 1. */
    #[test]
    fn the_map_is_read_at_the_register_sung() {
        let map = PitchMap::parse("200:1000:10,400:1000:-20;1@200:1000:610,400:1000:580").unwrap();
        let near = |a: f64, b: f64| (a - b).abs() < 1e-9;
        assert!(near(map.cents(200.0, 1000.0, 0.0, VowelSung::default()), 10.0) && near(map.cents(200.0, 1000.0, 1.0, VowelSung::default()), 610.0), "at each register's own");
        assert!(near(map.cents(200.0, 1000.0, 0.5, VowelSung::default()), 310.0) && near(map.cents(400.0, 1000.0, 0.25, VowelSung::default()), -20.0 + 0.25 * 600.0), "straight in the share between");
        assert!(near(map.cents(200.0, 1000.0, -1.0, VowelSung::default()), 10.0) && near(map.cents(200.0, 1000.0, 2.0, VowelSung::default()), 610.0), "held beyond");
        assert_eq!(map.rows(), 4);
        for wrong in ["1@200:1000:10;0@200:1000:10", "200:1000:10;0@200:1000:10", "200:1000:10;2@200:1000:10", "200:1000:10;x@200:1000:10"] {
            assert!(PitchMap::parse(wrong).is_err(), "{wrong} refused");
        }
    }

    /**
        A map's vowels' own lines are read at the vowel sung, straight in the share between two as the voice passes
        from one to the next; a vowel with no line at a row, and none given, read at the row's mean; refused where a
        vowel's line is not after its row's, at its pitch, or is given twice there. */
    #[test]
    fn the_map_is_read_at_the_vowel_sung() {
        let map = PitchMap::parse("200:1000:10,200/a:1000:40,200/i:1000:-20,400:1000:100,400/a:1000:160").unwrap();
        let near = |a: f64, b: f64| (a - b).abs() < 1e-9;
        let (a, i) = (map.vowels().iter().position(|v| v == "a"), map.vowels().iter().position(|v| v == "i"));
        let sung = |from: Option<usize>, to: Option<usize>, share: f64| VowelSung { from, to, share };
        assert!(near(map.cents(200.0, 1000.0, 0.0, VowelSung::default()), 10.0) && near(map.cents(200.0, 1000.0, 0.0, sung(a, a, 0.0)), 40.0), "the mean, and a vowel's own");
        assert!(near(map.cents(200.0, 1000.0, 0.0, sung(a, i, 0.25)), 40.0 + 0.25 * (-20.0 - 40.0)), "straight in the share between two");
        assert!(near(map.cents(200.0, 1000.0, 0.0, sung(None, a, 0.5)), 10.0 + 0.5 * (40.0 - 10.0)), "from none, the mean");
        assert!(near(map.cents(400.0, 1000.0, 0.0, sung(i, i, 0.0)), 100.0), "a vowel with no line at a row, its mean");
        assert!(near(map.cents(200.0 * 2f64.sqrt(), 1000.0, 0.0, sung(a, a, 0.0)), 100.0), "and rows between, each read at the vowel");
        assert!(near(map.cents(300.0, 1000.0, 0.0, sung(i, i, 0.0)), 10.0 + (1.5f64).log2() * (100.0 - 10.0)), "a vowel with a line on one side alone, the mean");
        let gapped = PitchMap::parse("200:1000:10,200/a:1000:40,300:1000:70,300/i:1000:50,400:1000:100,400/a:1000:160").unwrap();
        let a = gapped.vowels().iter().position(|v| v == "a");
        for hz in [250.0, 300.0, 350.0] {
            let w = (hz / 200.0f64).log2();
            assert!(near(gapped.cents(hz, 1000.0, 0.0, sung(a, a, 0.0)), 40.0 + w * (160.0 - 40.0)), "a row without the vowel's line passed over: its own lines on either side, at {hz} Hz");
        }
        for wrong in ["200/a:1000:40", "200:1000:10,300/a:1000:40", "200:1000:10,200/a:1000:40,200/a:1000:41", "200:1000:10,200/:1000:4"] {
            assert!(PitchMap::parse(wrong).is_err(), "{wrong} refused");
        }
    }

    /**
        A family's modes condensed onto its coordinate (`Condensed`): moved as the coordinate is, their moves sum to
        its move; and their books close step by step -- their energy's change, what their damping took and the
        muscles' work on them, their numbers laid again under them, are together the work the force on the coordinate
        did, to rounding -- on a man's folds' own modes as they are stretched, the coordinate swung and drifting. At
        rest where the coordinate stands they are a standing push's shape; and one mode alone is a mass on its spring. */
    /*
        (the muscles stretch the folds as they swing: every mode's numbers laid again each step)

        (the force on the coordinate over the step times the coordinate's mean speed over its two moves)

        (one mode alone: the mass on its spring the two points stepped, by the same rule)

        (both folds': 2 m (moved - last) / dt = -dt 2 k (a + (moved - last) / 4) - 2 r (moved + last) / 2 + dt F) */
    #[test]
    fn the_folds_modes_condensed_keep_their_books() {
        let law = MeasuredLaw::for_size(1.0).lumped_from_its_section().with_its_section_s_own_modes();
        let (dt, steps) = (1.0 / 441_000.0, 6_000);
        let at = |strain: f64| law.modal_at(strain, law.ta, 1.0);
        let stands = [0.012, -0.004];
        for k in 0..2 {
            let family = |m: Modal| if k == 0 { m.together } else { m.rocking };
            let mut was = family(at(0.08));
            let mut state = Moded::still(&at(0.08), stands);
            let stood: f64 = state.now[k].iter().sum();
            assert!((stood - stands[k]).abs() < 1e-15 && state.now[k] == state.before[k], "at rest the modes stand {stood} for {}", stands[k]);
            let held = Modal::held(&was);
            assert!(was.iter().zip(&state.now[k]).all(|(m, a)| (a - stands[k] * held * m.share / m.square).abs() < 1e-15), "a standing push's shape");
            let mut energy: f64 = was.iter().zip(&state.now[k]).map(|(m, a)| m.square * a * a / m.share).sum();
            let place = |t: f64| 0.02 * (2.0 * PI * 130.0 * t).sin() + 0.5 * t;
            let (mut worst, mut peak, mut drift) = (0.0f64, energy, 0.0f64);
            for n in 0..steps {
                let t = n as f64 * dt;
                let own = family(at(0.08 + 0.04 * n as f64 / steps as f64));
                let last: f64 = state.now[k].iter().zip(&state.before[k]).map(|(a, b)| a - b).sum();
                let condensed = Condensed::of(&own, &was, &state.now[k], &state.before[k], dt);
                let coordinate = place(t + dt) - place(t);
                let mut books = Booked::default();
                let Moded { now, before, .. } = &mut state;
                condensed.moved(&own, &was, &mut now[k], &mut before[k], coordinate, dt, &mut books);
                let moved: f64 = now[k].iter().zip(before[k].iter()).map(|(a, b)| a - b).sum();
                drift = drift.max((moved - coordinate).abs());
                let work = condensed.stiffness * (coordinate - condensed.unforced) / dt * HALF * (coordinate + last);
                worst = worst.max((books.swung - energy + books.lost + books.reweighed - books.relaid - work).abs());
                assert!(books.lost >= 0.0);
                (energy, peak) = (books.swung, peak.max(books.swung));
                was = own;
            }
            assert!(drift < 1e-15 && worst < 1e-10 * peak, "family {k}: its moves {drift} cm from the coordinate's, its books open by {:.2e} of its energy's peak {peak}", worst / peak);
        }
        let (mass, spring, ratio) = (0.2, 9.0e4f64, 0.1);
        let one = [Own { share: 1.0 / mass, square: spring / mass, damping: ratio }];
        let (a, last, moved) = (0.01, 2.0e-6, 1.5e-6);
        let condensed = Condensed::of(&one, &one, &[a], &[a - last], dt);
        let resistance = 2.0 * ratio * (spring * mass).sqrt();
        let force = (BOTH_FOLDS * mass * (moved - last) / dt + dt * BOTH_FOLDS * spring * (a + A_QUARTER * (moved - last)) + resistance * (moved + last)) / dt;
        assert!((condensed.stiffness * (moved - condensed.unforced) / dt / force - 1.0).abs() < 1e-9, "the force {force} dyn for the move");
    }

    /**
        Where the law lumps the folds from their section they are stepped on their modes (`modal_by_tension`): the
        two lumped ones, one a family, as the two points have them; or, where the law carries them, their section's
        own, every one of each family, read in the grid as the section's there within a part in fifty of what holds
        the face -- with the flutter on each mode's share and square frequency, and the mode they move alike in as
        the lumping reads it kept for the contact. */
    /*
        (the two points' own writing of the two: the same mode moving alike)

        (their section's own modes: more than one a family, the lumping's reading of the mode moving alike kept)

        (the face held more softly by the section whole than by the lumped pair, the slope above all)

        (between the grid's points: the section's own there, by what holds the face)

        (the flutter on their own frequency: each mode's share times it, its square frequency times its square) */
    #[test]
    fn lumped_from_their_section_the_folds_are_stepped_on_their_modes() {
        let law = MeasuredLaw::for_size(1.0).lumped_from_its_section();
        assert!(!law.carries_own_modes());
        let mut m = Masses { measured: Some(law.clone()), paced: true, ..Masses::default() };
        let q = m.tension(140.0);
        let (modal, below, [alike, held]) = m.modal_by_tension(q).unwrap();
        let (strain, ta) = m.note_at(&law, q);
        let thinned = law.thinned_at_register(m.register);
        let lumped = law.lumped_at(strain, ta, thinned);
        assert!(modal == Modal::of(&lumped) && modal == law.modal_at(strain, ta, thinned));
        assert!((below - (1.0 + ta) / LAW_NODAL_SHARE).abs() < 1e-15 && alike == lumped.together.mass && held == lumped.together.stiffness);
        let (mass, spring, _, _) = m.by_tension(q);
        let cover = m.cover_at(&law, q);
        assert!(((mass[0] + mass[1] + 2.0 * cover.between) / alike - 1.0).abs() < 1e-12 && ((spring[0] + spring[1]) / held - 1.0).abs() < 1e-12);
        let whole = law.clone().with_its_section_s_own_modes();
        m.measured = Some(whole.clone());
        let (own, _, kept) = m.modal_by_tension(q).unwrap();
        assert!(own.together.len() > 2 && own.rocking.len() > own.together.len() && kept == [alike, held], "{} and {} modes", own.together.len(), own.rocking.len());
        assert!(Modal::held(&own.together) < held && Modal::held(&own.rocking) < 0.6 * lumped.rocking.stiffness, "held {} and {} dyn/cm for the lumped {held} and {}", Modal::held(&own.together), Modal::held(&own.rocking), lumped.rocking.stiffness);
        let grid = whole.sectioned.as_ref().unwrap();
        for (strain, ta, thinned) in [(0.11, 0.3125, 1.0), (0.01, 0.6875, 0.9375)] {
            let (read, there) = (whole.modal_at(strain, ta, thinned), whole.modal_of(&grid.basis, strain, ta, thinned));
            for (a, b) in [(&read.together, &there.together), (&read.rocking, &there.rocking)] {
                assert!((Modal::held(a) / Modal::held(b) - 1.0).abs() < 0.02 && (a[0].hz() / b[0].hz() - 1.0).abs() < 0.02, "at {strain}, {ta}, {thinned}: held {} for {}", Modal::held(a), Modal::held(b));
            }
        }
        let r = 1.01;
        m.stand(1.0 / 441_000.0, q, m.tension(140.0 * r));
        assert!((m.flutter / r - 1.0).abs() < 1e-12);
        let (fluttered, _, [alike_fluttered, held_fluttered]) = m.modal_by_tension(q).unwrap();
        let near = |a: f64, b: f64| (a / b - 1.0).abs() < 1e-12;
        for (a, b) in fluttered.together.iter().zip(&own.together).chain(fluttered.rocking.iter().zip(&own.rocking)) {
            assert!(near(a.share, b.share * r) && near(a.square, b.square * r * r) && a.damping == b.damping, "{a:?} for {b:?}");
        }
        assert!(near(alike_fluttered * r, alike) && near(held_fluttered, held * r));
    }
}
