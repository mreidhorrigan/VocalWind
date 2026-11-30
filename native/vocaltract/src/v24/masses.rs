// VocalTractLab 2.4's "Triangular glottis" (TriangularGlottis.cpp; P. Birkholz, B. J. Kröger & C. Neuschaefer-Rube
// 2011, "Synthesis of breathy, normal, and pressed phonation using a two-mass model with a triangular glottis",
// Interspeech 2011, 2681-2684, doi:10.21437/interspeech.2011-685): folds that the air moves, where the Geometric
// glottis lays each edge down as a cosine. Each fold is two masses on springs -- its lower edge and its upper -- joined
// by a spring; the pressures in the glottis push them, a contact spring and more damping meet them where the folds
// touch, and their tension follows the pitch asked (Q, on their masses, springs, length and thickness). The glottis is
// a triangle: the folds meet at the front and stand `rest` apart at the vocal processes, so that as a mass swings in
// they close from the front backward and open from the back forward, gradually, the more so the further apart they
// rest -- pressed (rest under nothing, the folds parallel), normal, breathy -- with the chink between the arytenoids
// beside them. Each expression in the C++'s order.
//
// Why it is here (19 November 2026; the owner: "most things that we are forced to model as noise, we model for lack of
// computing power to simulate more deeply. Our model design, however, should assume that our goal is to model with
// extreme accuracy, then make compromises ... where necessary"): a glottis laid down by a formula repeats itself
// exactly, and where its folds part and meet along their whole length at once its flow's pulse begins and ends with
// corners of like strength, which cancel at regular places up its spectrum -- the tenor's [a] at C4 without its fourth
// harmonic, 28 dB under its third (research/VOCALWIND_BREATH.md). Folds moved by the air close as their own physics
// has it, are pushed about by whatever the flow and the tract do to the pressures on them, and stand open or closed
// by how far apart they rest: `Glottis2025::masses`, asked of the engine by `masses=1` (vtl-stream), and stepped
// centred, as the singer's tools ask them, by `masses=centred` (`step_centred`).
use super::constants::{AMBIENT_DENSITY_CGS, PI};
use super::passive::{viscous_per_length, GlottisAir, GlottisStep};
use super::tds::MIN_AREA_CM2;
use crate::xml::Node;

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

// (The model's numbers, each with what it is and where it comes from, in acoustics/tract.json's `folds`: its sixteen
// static parameters TRIANGULAR_CORD_LENGTH_CM to TRIANGULAR_F0_DIV_Q_HZ; TRIANGULAR_CLOSED_DAMPING; the C++'s guards
// TRIANGULAR_LEAST_Q, TRIANGULAR_LEAST_F0_DIV_Q_HZ, TRIANGULAR_EPSILON; its own flutter TRIANGULAR_OWN_FLUTTER_PERCENT
// and Klatt's three sinusoids KLATT_FLUTTER_1_HZ to KLATT_FLUTTER_3_HZ; its controls' ranges TRIANGULAR_MOST_PRESSURE_DPA,
// TRIANGULAR_LEAST_CHINK_CM2, TRIANGULAR_MOST_CHINK_CM2; and where they rest, TRIANGULAR_NEUTRAL_F0_HZ to
// TRIANGULAR_NEUTRAL_CHINK_CM2. VocalWind's own, in its `foldsPitch`: how their cycles are read, CYCLE_MEAN_CYCLES to
// CYCLE_MOST_OCTAVES, and how the hold moves the pitch told, PITCH_HOLD_GAIN to PITCH_HOLD_MOST_CENTS.)
include!(concat!(env!("OUT_DIR"), "/tract-v24-masses.rs"));

/// The geometric glottis's measure of flutter: its control's percent p puts p/FLUTTER_MEASURE of a percent of F0 on
/// each of the three sinusoids (Glottis2025's incTime); and a percent's hundred.
pub const FLUTTER_MEASURE: f64 = 50.0;
pub const PERCENT: f64 = 100.0;
/// An octave's cents; and the share of a swing, peak to trough about its mean, that lies under it.
pub const OCTAVE_CENTS: f64 = 1200.0;
const UNDER_ITS_MEAN: f64 = 0.5;

/// The model's own static parameters, as TriangularGlottis.cpp gives them (cm, g, dyn/cm, Hz): the cords' length, the
/// lower and upper masses' thickness, mass, damping ratio, spring, contact spring, the spring between them, the inlet's
/// and the outlet's lengths, and the pitch at a tension of one with the pitch a unit of tension adds.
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

/// The folds' open and closed parts, each for the lower and the upper mass (getOpenCloseDimensions).
#[derive(Clone, Copy, Debug, Default)]
pub struct Parts {
    pub open_length: [f64; 2],
    pub contact_length: [f64; 2],
    pub mean_open_width: [f64; 2],
    pub mean_contact_z: [f64; 2],
}

/// The glottis's two tube sections as the masses stand (calcGeometry, getTubeData): their lengths (each mass's
/// thickness, cm), their areas with the chink's (cm2), the cords' length (cm) and the parts they are in.
#[derive(Clone, Copy, Debug, Default)]
pub struct Geometry {
    pub lengths: [f64; 2],
    pub areas: [f64; 2],
    pub cord_length: f64,
    pub parts: Parts,
}

impl Geometry {
    /// Whether the folds stand apart on both edges, the flow through more than the chink.
    pub fn apart(&self) -> bool {
        self.parts.open_length[0] > 0.0 && self.parts.open_length[1] > 0.0
    }

    /// The folds' contact area (cm^2): each mass's length in contact times its thickness, summed (Derived::contact_cm2):
    /// what an electroglottograph reads, whatever gap stands behind (`apart` counts a gap behind folds met in front as
    /// open, as the flow does).
    pub fn contact_area(&self) -> f64 {
        self.parts.contact_length[0] * self.lengths[0] + self.parts.contact_length[1] * self.lengths[1]
    }
}

#[derive(Clone, Debug)]
pub struct Masses {
    pub statics: [f64; NUM_STATIC_PARAMS],
    /// The flutter fixed, as 2.4's own is (TRIANGULAR_OWN_FLUTTER_PERCENT, its parity's), in place of the glottis's control:
    /// between two frames a constant control is interpolated, which is not always that constant to the last bit.
    /// None: the control, as a phrase asks it.
    pub flutter_fixed: Option<f64>,
    /// Stepped centred (`step_centred`), where set: the acoustics take the glottis as it stands at the middle of
    /// their step, and the masses the pressures at the instant their step is taken about, so that each is a step's
    /// half behind the other no more -- in place of 2.4's own stepping (`step`), whose lags and one-sided springs and
    /// damping put an error in the sound the size of the step itself (research/VOCALWIND_DEEPER_MODELS.md, 1.5).
    pub centred: bool,
    /// The pressures about the folds at the middle of the last step (dPa), where stepped centred: their mean with the
    /// next step's middle's is the pressure at the instant between.
    pub pressures_before: Option<[f64; 4]>,
    /// Each mass's displacement from its rest (cm; lower, upper): the last step's, and this one's.
    before: [f64; 2],
    now: [f64; 2],
    /// The steps taken: its time is their count times the step, as the C++ has it (`pos`).
    steps: u64,
    /// Their own cycles, read as they go.
    pub reader: CycleReader,
    /// The pitch held, where set (vtl-stream pitchhold=1): the pitch their tension law is told moved from the pitch
    /// asked by what their own cycles call for. None: told the pitch asked, as VocalTractLab tells it.
    pub hold: Option<PitchHold>,
    /// The pitch their tension law is told, measured for their body, where set (vtl-stream pitchmap=): the cents over
    /// the pitch asked at which they sounded it, at the lung pressure (`lung_dpa`). None: no cents but the hold's.
    pub map: Option<PitchMap>,
    /// The lung pressure the glottis is given now (dPa), at which the map is read.
    pub lung_dpa: f64,
    /// The register the glottis is given now (Glottis2025's REGISTER: 0 chest, 1 falsetto and head voice), by which
    /// the law from measured larynges lays the thyroarytenoid's activity (MeasuredLaw::at_register); 2.4's law reads
    /// none of it.
    pub register: f64,
    /// The pitch the glottis is asked now (Hz, its control before the flutter, the map and the hold), at which the
    /// law from measured larynges reads each note's muscles where they are laid (MeasuredLaw::at_note); 2.4's law
    /// reads none of it.
    pub asked_hz: f64,
    /// The rest displacements of the speaker's modal shape (cm; the lower mass's, the upper's): with each note's
    /// muscles laid the folds rest where the law's posture has them, and what the controls ask beyond the modal
    /// shape -- a breathy line's gap, a consonant's opening -- is added to it (`rested`).
    pub modal_rest: [f64; 2],
    /// The tension law from measured larynges in 2.4's place (vtl-stream tension=measured). None: 2.4's, to the bit.
    pub measured: Option<MeasuredLaw>,
    /// With that law's body laid: the body's displacement from its rest (cm), the last step's and this one's.
    body_before: f64,
    body_now: f64,
    /// With that law's body laid: the folds' contact as the paper's own model has it, where set (vtl-stream
    /// closure=paper; B. H. Story's LeTalker 1.22, calc_pressures.m and eom_3m.m) -- no contact spring and no damping
    /// added where they meet, each mass's closed part pressed by the mean of the pressures below and above the glottis
    /// (I. R. Titze 2002, doi:10.1121/1.1417526), the masses free to pass the midline. Else 2.4's contact.
    pub paper_contact: bool,
    /// With that law's body laid: the most each mass's closed part has been pressed with since last taken (dPa; the
    /// lower's, the upper's) -- its contact's force over the closed part's area, or the paper's pressure there -- to be
    /// held to what folds are measured to meet at, 0.5 to 1 of the pressure below them (research/
    /// VOCALWIND_DEEPER_MODELS.md 1.10, *What folds are measured to meet at*). Read and cleared by `take_met`.
    pub met: [f64; 2],
    /// Stepped as one body with the air (`step_exchange`; vtl-stream masses=exact), where set: what the folds gain the
    /// air loses, to rounding, in place of `step_centred`'s pressures taken from the edge's own terms.
    pub exact: bool,
    /// With `exact`: the last film between the folds laid by the wave law, where set (by default: the better law),
    /// else by the film's designed area (vtl-stream film=area) -- each section's displaced air a plug only as far as
    /// it leaves the folds' own opening no faster than their contact is measured to travel (`Laid::glottal`;
    /// research/VOCALWIND_DEEPER_MODELS.md, 1.10, *The wave law*).
    pub wave: bool,
    /// With `wave`: the squeezed air's own inertia laid too, by the wave law's share (vtl-stream inertia=escape), and
    /// laid again each step passively -- the air that leaves the plug as its share falls takes its momentum and its
    /// energy out by the opening's flank, the air that joins it as its share rises joins it from rest (`step_exchange`;
    /// research/VOCALWIND_DEEPER_MODELS.md, 1.10, *The wave law*). Off by default, the inferior today: M01's 120 Hz
    /// unsteady with it. The joining is booked across the step's forces, so a step may give a little energy (`escaped`
    /// under nothing: at most 4e-4 of the energy's peak, measured); joined before them it would be passive.
    pub escape: bool,
    /// With `exact`: each mass's last move (cm, this step's place less the last's, kept as solved), the place its
    /// glottis was last laid at (the middle of that move), and what the last step kept for the next (`Kept`).
    moved: [f64; 2],
    middle: [f64; 2],
    kept: Option<Kept>,
    /// With `exact`: the steps whose move was not found within its rounds (EXCHANGE_MOST_ROUNDS), since at rest. A
    /// step's books are of the move it took; one not found leaves its equation unmet, and is counted.
    pub unsettled: u64,
    /// With `exact`: the most the air has pushed each mass's walls with since at rest, its push over their area (dPa;
    /// the lower's, the upper's) -- the pressure below or above, the moving air's and the losses', the squeezed air's
    /// among them -- to be held to what folds are measured to meet at (research/VOCALWIND_DEEPER_MODELS.md, 1.10).
    pub pressed: [f64; 2],
    /// With `exact`: of that, the most beyond the pressure each mass's walls face (dPa; the lower's, the upper's): the
    /// moving and the squeezed air's push and the losses', a cushion where it is over nothing.
    pub cushioned: [f64; 2],
}

/// The folds' numbers for one step of the exchange: the cords' length and each mass's thickness (cm), each mass (g),
/// its spring and its contact's (dyn/cm), the spring between them, each mass's rest at the vocal processes (cm), the
/// chink's area (cm2), and the inlet's and the outlet's lengths (cm); and with the wave law, the speed their contact
/// travels at (`wave`, cm/s: EXCHANGE_CONTACT_WAVELENGTH_CM times the pitch told; nothing where the film's designed
/// area is laid) and each mass's speed over the last step, by which each section's share of a plug is laid (`swing`,
/// cm/s); and whether the squeezed air's own inertia is laid by that share (`escape`).
#[derive(Clone, Copy, Debug)]
struct Laid {
    cord: f64,
    thickness: [f64; 2],
    mass: [f64; 2],
    spring: [f64; 2],
    contact: [f64; 2],
    coupling: f64,
    rest: [f64; 2],
    chink: f64,
    inlet: f64,
    outlet: f64,
    wave: f64,
    swing: [f64; 2],
    escape: bool,
}

/// What a step of the exchange keeps for the next: its numbers; the glottis's air as it laid it, at the middle of its
/// move; the volumes the folds' walls bound at its end and at the end of the step before it (cm3; from the node below,
/// from the node above); the flows into the lower section and out of the upper at its middle (cm3/s); and the folds'
/// energy at its end (erg), their masses' with the squeezed air's and their springs' and contact's.
#[derive(Clone, Copy, Debug)]
struct Kept {
    laid: Laid,
    air: Glottal,
    ends: [[f64; 2]; 2],
    flows: [f64; 2],
    energy: f64,
}

/// The glottis's air where the masses stand (the middle of a move): one over its edge's inertance, and each
/// section's area as the passive core lays it (held to its least); and what the air carried through the sections
/// gives the folds' own motion -- the flow each mass's speed sends from the node above to the node below through the
/// edge's momentum (`transfer`, cm2: half a section's share of the edge's inertance times its volume's slope by its
/// mass's place, the lower's one way and the upper's the other), and the squeezed air's mass on the two masses
/// (`added`, g: the lower's, between them, the upper's); with how much of a plug each section's air is there
/// (`film`: all of one over EXCHANGE_FILM_AREA_CM2 of the folds' own opening, none where they meet; with the wave
/// law, the share of its displaced air that leaves that opening no faster than the contact travels).
#[derive(Clone, Copy, Debug)]
struct Glottal {
    light: f64,
    narrow: [f64; 2],
    film: [f64; 2],
    transfer: [f64; 2],
    added: [f64; 3],
}

/// A step of the exchange, for the air and for the account: the glottis as laid at the middle of the folds' move (its
/// two sections, the cords' length, the folds' parts there); the air they displaced over the step, from the node
/// below and the node above (cm3); the glottis's edge's own step, made with theirs; and the books (erg) -- the folds'
/// energy now, what their damping took, what the muscles gave the folds (their tension, rest and chink changed under
/// them) and through them the air, what the air gave the folds, their own equation's residual, and what the edge's
/// losses took and its sources gave beyond the air's side of them (the folds' walls' part); with the rounds the step
/// took to settle. And with `Masses::escape`, what the squeezed air took as it was laid again (`escaped`: what left
/// the plug by the opening's flank, what joining it from rest cost, and its part of the edge's momentum laid again).
#[derive(Clone, Copy, Debug)]
pub struct Exchanged {
    pub geometry: Geometry,
    pub sunk: [f64; 2],
    pub edge: GlottisStep,
    pub energy: f64,
    pub lost: f64,
    pub muscles: [f64; 2],
    pub given: f64,
    pub residual: f64,
    pub beyond: [f64; 2],
    pub rounds: u32,
    pub escaped: f64,
}

/// One mass's open and closed parts at its rest and its swing (getOpenCloseDimensions, a mass at a time): its open
/// length, its length in contact, its open part's mean width and where its closed part's middle lies.
fn part_of(cord_length: f64, rest: f64, rel: f64) -> [f64; 4] {
    let mut rest = rest;
    let back = rest + rel;
    // (Pressed together the folds are taken as parallel, else as a triangle.)
    let front = if rest < 0.0 { back } else { rel };
    // (a glottis closed along its whole length, until found otherwise)
    let mut part = [0.0, cord_length, 0.0, 0.5 * cord_length];
    if back > 0.0 && front > 0.0 {
        part = [cord_length, 0.0, back + front, 0.0];
    } else if back <= 0.0 && front <= 0.0 {
        // (closed whole: as begun)
    } else {
        if rest.abs() < TRIANGULAR_EPSILON {
            rest = TRIANGULAR_EPSILON;
        }
        let z_apex = cord_length * (1.0 + rel / rest);
        if (0.0..=cord_length).contains(&z_apex) {
            if back > 0.0 {
                // (open at the back)
                part = [z_apex, cord_length - z_apex, back, 0.5 * (z_apex + cord_length)];
            } else {
                // (open at the front)
                part = [cord_length - z_apex, z_apex, front, 0.5 * z_apex];
            }
        }
    }
    part
}

impl Laid {
    /// One mass's open area between the two folds at its swing `x` (cm2, the chink's with it), and its slope: twice
    /// its open length, the two folds' edges moving apart along it.
    fn area(&self, i: usize, x: f64) -> (f64, f64) {
        let [open, _, width, _] = part_of(self.cord, self.rest[i], x);
        (open * width + self.chink, BOTH_FOLDS * open)
    }

    /// Which of its pieces a mass's open area is on at its swing `x`: shut along its whole length, open along a part
    /// of it, open along it all. On each the area is the swing's square at the most.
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

    /// A volume's change over a mass's move from `from` to `to`, over the move (`moved`: the move as the masses'
    /// equation has it): `volume` gives the volume and its slope at a swing. Where the two swings are on one piece
    /// of the area the volume is a square at the most between them, and its change over the move is its slope at
    /// their middle exactly, without the rounding of a difference of volumes over a move of nanometres (a mass at
    /// its turn); across pieces, the difference over the move (`over_move`).
    fn volume_between(&self, i: usize, volume: impl Fn(f64) -> (f64, f64), from: f64, to: f64, moved: f64) -> f64 {
        if self.piece(i, from) == self.piece(i, to) {
            volume(HALF * (from + to)).1
        } else {
            over_move(volume(from).0, volume(to).0, moved, || volume(HALF * (from + to)).1)
        }
    }

    /// One fold's contact's energy's change over a mass's move from `from` to `to`, over the move: on one piece of
    /// it exactly -- a cube's between two swings where a triangle's closed part runs to the front (a^2 + ab + b^2
    /// for a^3 - b^3 over a - b), a square's slope at their middle elsewhere -- and across pieces the difference
    /// over the move.
    fn contact_between(&self, i: usize, from: f64, to: f64, moved: f64) -> f64 {
        let (rest, k) = (self.rest[i], self.contact[i]);
        let centre = HALF * (from + to);
        // (the pieces of `contact`: pressed, in contact or not; a triangle, open, closed to the front, closed whole)
        let piece = |x: f64| if rest < 0.0 { (rest + x < 0.0) as u8 } else if x >= 0.0 { 2 } else if x + rest <= 0.0 { 3 } else { 4 };
        match (piece(from), piece(to)) {
            (4, 4) => -HALF * k * A_THIRD * (from * from + from * to + to * to) / rest,
            (a, b) if a == b => self.contact(i, centre).1,
            _ => over_move(self.contact(i, from).0, self.contact(i, to).0, moved, || self.contact(i, centre).1),
        }
    }

    /// One section's volume at its mass's swing `x` (cm3) and its slope: its length times its area.
    fn section(&self, i: usize, x: f64) -> (f64, f64) {
        let (area, slope) = self.area(i, x);
        (self.thickness[i] * area, self.thickness[i] * slope)
    }

    /// The air mass `i`'s walls bound (cm3) and its slope, each mass's taken from its own side: the lower mass's
    /// section and its inlet's wedge from the node below, the upper's and its outlet's wedge from the node above.
    fn walls(&self, i: usize, x: f64) -> (f64, f64) {
        let (volume, slope) = self.section(i, x);
        let wedge = self.cord * if i == 0 { self.inlet } else { self.outlet };
        (volume + wedge * x, slope + wedge)
    }

    /// Both nodes' volumes at the masses' places `x` (cm3; below, above).
    fn volumes(&self, x: [f64; 2]) -> [f64; 2] {
        [self.walls(0, x[0]).0, self.walls(1, x[1]).0]
    }

    /// The glottis's air at the masses' places `y` (`Glottal`), from the air carried through its two sections: each
    /// a plug whose flow changes along it by what its walls displace, of inertance M_j = rho l_j / a_j. With U the
    /// flow between the sections and W_j each section's volume's rate, the air's energy is
    ///   1/2 M_1 ((U + W_1/2)^2 + W_1^2/12) + 1/2 M_2 ((U - W_2/2)^2 + W_2^2/12),
    /// its momentum by U is M U + (M_1 W_1 - M_2 W_2)/2, and written by that momentum p, which the passive core's
    /// edge holds, p^2 / 2M + 1/2 W.(the squeezed air's mass).W: the flow through the edge p/M less the transfer.
    ///   A plug of air is what a section holds while the folds stand apart. Within the last film between them
    /// (EXCHANGE_FILM_AREA_CM2: the air's inertia there under its viscosity) it is none, and the terms the plug's
    /// change along the section gives -- the W's -- are laid with each section's inertance held at the film's, and
    /// with each volume's slope fading with the folds' own opening under the film's: so that they are nothing where
    /// the folds meet, as pressed folds, taken parallel, do along their whole length at once. Their energy stays a
    /// square's: each such inertance is under the section's own.
    ///   With the wave law (`wave`) the plug is what of the displaced air leaves the folds' own opening no faster than
    /// their contact travels. Real folds meet from the lower margin up, the contact travelling at the mucosal wave's
    /// speed, and a travelling wave's continuity carries the air ahead of the contact at that speed (Lehoux & Zhang
    /// 2025: no cushion is seen before contact), where a section's flat faces would send all they displace along the
    /// section through a gap closing to nothing. So each section's share of a plug is laid by its mass's speed over
    /// the last step: of what its walls displace at that speed (its volume's slope times it), the part that leaves the
    /// opening no faster than the contact, and none where the folds meet; the rest leaves by the opening's still-open
    /// flank, outside the tract's one dimension, at some 1/2 rho (the contact's speed)^2 -- tens of dPa -- neglected,
    /// its volume still the node's. That share is the displaced air's in each loss's flow and in what the losses push
    /// the walls with. The squeezed air's own inertia -- its mass on the folds and its part of the edge's momentum --
    /// is left out under this law but with `escape`: within the share its energy is at the most rho (the contact's
    /// speed)^2 (each section's thickness times its opening, summed) / 6, under an erg at 120 and 196 Hz against the
    /// folds' own 35 to 45 on average; and laid by a share that moves with the masses' speeds it gives the folds energy
    /// from nothing each time the share is laid again at a held momentum (measured: research/VOCALWIND_DEEPER_MODELS.md,
    /// 1.10, *The wave law*). With `escape` it is laid by the share, each section's displaced air within it, and laid
    /// again passively (`Masses::step_exchange`).
    fn glottal(&self, y: [f64; 2]) -> Glottal {
        let part = |i: usize| {
            let (area, slope) = self.area(i, y[i]);
            let narrow = area.max(MIN_AREA_CM2);
            let own = (area - self.chink).max(0.0);
            let whole = AMBIENT_DENSITY_CGS * self.thickness[i] / narrow;
            let (film, plug, inertial) = if self.wave > 0.0 {
                // (none through a section whose folds meet: no plug passes there, whatever its walls displaced over
                // the move -- its slope is nothing at its middle when the move takes it past where they meet)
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
            light,
            narrow: [n1, n2],
            film: [film1, film2],
            transfer: [HALF * f1 * s1, -HALF * f2 * s2],
            added: [m1 * s1 * s1 * (A_THIRD - A_QUARTER * f1), A_QUARTER * f1 * m2 * s1 * s2, m2 * s2 * s2 * (A_THIRD - A_QUARTER * f2)],
        }
    }

    /// One fold's contact's energy at mass `i`'s swing `x` (erg) and its slope: the contact's spring spread along the
    /// cords, each part of their length pushed back by as far as it has passed the midline -- the potential whose
    /// slope is 2.4's contact force (its spring times the share of the length in contact times how far the closed
    /// part's middle has passed). A triangle's closed part runs from where its edge crosses the midline to the front;
    /// pressed, the whole length alike.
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

    /// One fold's springs' and contact's energy at the masses' places `x` (erg).
    fn stored(&self, x: [f64; 2]) -> f64 {
        HALF * self.spring[0] * x[0] * x[0] + HALF * self.spring[1] * x[1] * x[1] + HALF * self.coupling * (x[0] - x[1]) * (x[0] - x[1]) + self.contact(0, x[0]).0 + self.contact(1, x[1]).0
    }

    /// The folds' energy (erg): both folds' masses' with the squeezed air's (`air`, as laid at the middle `x` of their
    /// moves) at the speeds `v`, and both folds' springs' and contact's at `x`.
    fn energy(&self, air: &Glottal, v: [f64; 2], x: [f64; 2]) -> f64 {
        HALF * ((BOTH_FOLDS * self.mass[0] + air.added[0]) * v[0] * v[0] + 2.0 * air.added[1] * v[0] * v[1] + (BOTH_FOLDS * self.mass[1] + air.added[2]) * v[1] * v[1]) + BOTH_FOLDS * self.stored(x)
    }
}

/// A loss on one of the glottis's edge's flows: its coefficient (dPa over (cm3/s)^2), what the walls add to the flow
/// between the sections to make its flow (cm3/s), and the way that flow runs where the loss is awake -- up, toward the
/// pharynx, or down.
#[derive(Clone, Copy, Debug)]
struct Loss {
    c: f64,
    with: f64,
    up: bool,
}

/// The glottis's edge's own step with the folds' walls moving (`Masses::step_exchange`): the flow y between the two
/// sections at the step's middle, where
///   lin y + sum over the losses of c L(y + with) = g,
/// L(q) = q|q| where the flow q runs the loss's way and nothing where it runs the other: the edge's inertia over the
/// step and its sections' viscous resistance (`lin`), and each join's loss on its own flow. Rising in y and of one
/// quadratic between the losses' turns (y = -with): the piece its root lies in found by its values at the turns, and
/// that piece's quadratic solved.
fn middle_flow(lin: f64, losses: &[Loss], g: f64) -> f64 {
    let awake = |l: &Loss, y: f64| if l.up { y + l.with > 0.0 } else { y + l.with < 0.0 };
    let f = |y: f64| lin * y + losses.iter().filter(|l| awake(l, y)).map(|l| l.c * (y + l.with) * (y + l.with).abs()).sum::<f64>() - g;
    let mut turns: Vec<f64> = losses.iter().map(|l| -l.with).collect();
    turns.sort_by(f64::total_cmp);
    // (the piece: under the first turn at which the function is over nothing; past the last, where at none)
    let at = turns.iter().position(|&t| f(t) >= 0.0).unwrap_or(turns.len());
    let (low, high) = (if at == 0 { f64::NEG_INFINITY } else { turns[at - 1] }, if at == turns.len() { f64::INFINITY } else { turns[at] });
    // (a place within it, by which of its losses are awake there)
    let within = if low.is_finite() && high.is_finite() {
        HALF * (low + high)
    } else if high.is_finite() {
        high - 1.0
    } else if low.is_finite() {
        low + 1.0
    } else {
        0.0
    };
    let (mut a, mut b, mut c) = (0.0, lin, -g);
    for l in losses.iter().filter(|l| awake(l, within)) {
        let way = if l.up { 1.0 } else { -1.0 };
        (a, b, c) = (a + way * l.c, b + way * 2.0 * l.c * l.with, c + way * l.c * l.with * l.with);
    }
    if a == 0.0 {
        return -c / b;
    }
    let disc = (b * b - 4.0 * a * c).max(0.0);
    let q = -HALF * (b + b.signum() * disc.sqrt());
    let roots = [q / a, if q != 0.0 { c / q } else { q / a }];
    // (the root in the piece: the nearer to it of the two)
    let out = |r: f64| (low - r).max(r - high).max(0.0);
    if out(roots[0]) <= out(roots[1]) {
        roots[0]
    } else {
        roots[1]
    }
}

/// A function of the two masses' places, its change between two places shared between the masses: each one's part its
/// change with the other held at its place before, then after, the two orders' mean, over that mass's move -- which
/// together give the function's whole change back exactly; where a mass's move is under EXCHANGE_LEAST_MOVE_CM, the
/// function's slope by its place at the move's middle, taken across EXCHANGE_SLOPE_STEP_CM either side.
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

/// A function's change over a move, over the move: its discrete gradient, which gives the function's change back
/// exactly when multiplied by the move; where the move is under EXCHANGE_LEAST_MOVE_CM, the slope at its middle.
fn over_move(from: f64, to: f64, moved: f64, slope: impl Fn() -> f64) -> f64 {
    if moved.abs() > EXCHANGE_LEAST_MOVE_CM {
        (to - from) / moved
    } else {
        slope()
    }
}

/// The cycles read since last taken (`Masses::take_cycles`): their count, their mean pitch (Hz) and their mean error
/// from the pitch asked over each (cents) -- the error exact where the pitch asked moves, as a mean pitch is not.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Cycles {
    pub n: u64,
    pub hz: Option<f64>,
    pub cents: Option<f64>,
}

/// The pitch their tension law is told, measured for a body on the engine (research/VOCALWIND_DEEPER_MODELS.md, 1.6
/// (a); native/vocaltract/masses-pitch.mjs, voices/masses-pitch.json): at each pitch asked of its rows, at each of the
/// row's lung pressures, the cents over that pitch at which the hold had them sound it. Between two rows, and two
/// pressures of a row, joined straight in octaves of each; beyond the first and the last, held at them.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct PitchMap {
    /// Each row's pitch asked (octaves over a hertz), and its pressures (octaves over a dPa) with their cents, rising.
    rows: Vec<(f64, Vec<(f64, f64)>)>,
}

impl PitchMap {
    /// From vtl-stream's `pitchmap=`: rows joined by commas, each `HZ:DPA:CENTS[:DPA:CENTS...]`, the rows' pitches
    /// rising and each row's pressures rising.
    pub fn parse(text: &str) -> Result<PitchMap, String> {
        let mut rows: Vec<(f64, Vec<(f64, f64)>)> = Vec::new();
        for row in text.split(',') {
            let v: Vec<f64> = row.split(':').map(|x| x.trim().parse::<f64>().map_err(|_| format!("{row}: {x} is not a number"))).collect::<Result<_, _>>()?;
            if v.len() < 3 || v.len() % 2 == 0 || v.iter().any(|x| !x.is_finite()) {
                return Err(format!("{row}: a pitch and one or more pressures, each with its cents"));
            }
            if v[0] <= 0.0 || v[1..].chunks(2).any(|p| p[0] <= 0.0) {
                return Err(format!("{row}: its pitch and pressures above nothing"));
            }
            let points: Vec<(f64, f64)> = v[1..].chunks(2).map(|p| (p[0].log2(), p[1])).collect();
            if points.windows(2).any(|w| w[1].0 <= w[0].0) || rows.last().is_some_and(|(hz, _)| v[0].log2() <= *hz) {
                return Err(format!("{row}: its pressures, and the rows' pitches, rising"));
            }
            rows.push((v[0].log2(), points));
        }
        Ok(PitchMap { rows })
    }

    /// How many pitches asked it has rows for.
    pub fn rows(&self) -> usize {
        self.rows.len()
    }

    /// The cents told at the pitch asked `hz` and the lung pressure `dpa`.
    pub fn cents(&self, hz: f64, dpa: f64) -> f64 {
        // (a line of points, rising, read at x: joined straight between, held beyond)
        fn along(points: &[(f64, f64)], x: f64) -> f64 {
            match points.iter().position(|p| p.0 >= x) {
                None => points.last().map_or(0.0, |p| p.1),
                Some(0) => points[0].1,
                Some(k) => {
                    let (a, b) = (points[k - 1], points[k]);
                    a.1 + (b.1 - a.1) * (x - a.0) / (b.0 - a.0)
                }
            }
        }
        let p = if dpa > 0.0 { dpa.log2() } else { f64::NEG_INFINITY };
        let by_row: Vec<(f64, f64)> = self.rows.iter().map(|(hz, points)| (*hz, along(points, p))).collect();
        along(&by_row, if hz > 0.0 { hz.log2() } else { f64::NEG_INFINITY })
    }
}

/// The masses' own cycles, read as they go (research/VOCALWIND_DEEPER_MODELS.md, 1.6): the lower mass's upward
/// crossings of its running mean (CYCLE_MEAN_CYCLES of the pitch asked), each placed between its two steps where the
/// line through them meets the mean's, and counted once the mass has been half CYCLE_LEAST_SWING_CM under its mean since
/// the last -- a swing peak to trough of at least that, about it -- its cycle read where its pitch lies within
/// CYCLE_MOST_OCTAVES of the pitch asked over it. Reading changes nothing.
#[derive(Clone, Debug, Default)]
pub struct CycleReader {
    /// The lower mass's running mean (cm), and whether it stood at or over it at the last step.
    mean: Option<f64>,
    over: bool,
    /// Whether it has been half the least swing under its mean since the last crossing counted, and when that was (s).
    armed: bool,
    crossed: Option<f64>,
    /// The pitch asked summed over the steps since (Hz), and their count.
    asked: f64,
    asked_steps: u64,
    /// The cycles read since the voice began, until it stops (PITCH_HOLD_LOST_CYCLES without one).
    since_start: u64,
    /// The cycles read since last taken (`Masses::take_cycles`), their periods summed (s) and their errors summed
    /// (octaves over the pitch asked).
    read: (u64, f64, f64),
}

/// What a step's reading found (CycleReader::step): the error from the pitch asked of a cycle that ended there and
/// was read (octaves over it), the cycles read since the voice began, that one among them, and whether the voice has
/// stopped (no cycle for PITCH_HOLD_LOST_CYCLES of the pitch asked).
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Read {
    pub octaves: Option<f64>,
    pub since_start: u64,
    pub stopped: bool,
}

impl CycleReader {
    /// A step read: a lower mass's displacement after it `x` and before it `x_before` (cm), the time after it `t` (s),
    /// the step `dt` and the pitch asked at it (Hz). The folds of any model moved by the air are read so (masses.rs's
    /// triangular glottis, two_mass.rs's classical one).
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
            // (where the line through the two steps meets the mean's line through them)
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
        // (no cycle for PITCH_HOLD_LOST_CYCLES of the pitch asked: the voice has stopped)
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

/// The pitch held (research/VOCALWIND_DEEPER_MODELS.md, 1.6): at each cycle's end PITCH_HOLD_GAIN of its error in cents
/// is taken off the pitch the tension law is told, within PITCH_HOLD_MOST_CENTS of the pitch asked, once the voice has
/// sung PITCH_HOLD_SETTLE_CYCLES; let go where it stops.
#[derive(Clone, Debug, Default)]
pub struct PitchHold {
    /// The pitch told over the pitch asked now (cents).
    pub cents: f64,
}

/// The folds' tension law from measured larynges, in 2.4's law's place where asked (vtl-stream tension=measured;
/// research/VOCALWIND_DEEPER_MODELS.md, 1.6, "The tension law"): I. R. Titze & B. H. Story 2002, "Rules for controlling
/// low-dimensional vocal fold models with muscle activation", JASA 112(3), 1064-1076, doi:10.1121/1.1496080. The pitch
/// told gives a strain -- the one at which the cover's two masses' lowest own frequency is that pitch, read from a
/// table made once for the folds -- and the strain gives everything else: the cords' length, the masses' thickness
/// and the nodal point between them, the cover's depth and so its two masses, each mass's spring from the cover's
/// shear and from its fibres' stress at that strain, and the spring between them from its shear alone. A fold's strain
/// is bounded by what its muscles can do (the cricothyroid from nothing to its whole, the others as laid), so its
/// length is; its mass hardly changes with its pitch, and its springs rise as its pitch's square, so that the folds'
/// mechanical impedance rises with the pitch, where 2.4's law keeps it the same and lengthens the cords without
/// bound. The paper's cover stands on a body that moves, its third mass: laid here too (`body`, `body_at`; the owner,
/// 21 November 2026), on its own spring to the wall, the cover's two springs standing on it, and the pitch told read
/// against the three masses' lowest own frequency. With `body` unset the cover stands on a body held still, as 2.4's
/// masses stand on a wall and as this law was first built (vtl-stream tension=cover). Its numbers: acoustics/tract.json
/// `foldsLaw`.
#[derive(Clone, Debug, PartialEq)]
pub struct MeasuredLaw {
    /// The folds at rest: their length, their thickness, and their mucosa's and ligament's depths (cm).
    pub rest_length: f64,
    pub rest_thickness: f64,
    pub mucosa_depth: f64,
    pub ligament_depth: f64,
    /// The thyroarytenoid's and the lateral cricoarytenoid's activities it is laid at (of full activity).
    pub ta: f64,
    pub lc: f64,
    /// Each mass's damping ratio with the folds apart (LAW_BODY_DAMPING_RATIOS on the body, LAW_DAMPING_RATIOS on a
    /// body held still, each with why).
    pub damping: [f64; 2],
    /// The thyroarytenoid's depth at rest (cm): the body's, by its activity's share of it (eq. 60).
    pub muscle_depth: f64,
    /// The body under the cover laid, the paper's third mass; unset, the cover's two stand on a body held still.
    pub body: bool,
    /// The body's damping ratio, between it and the wall (with `body`).
    pub body_damping: f64,
    /// The mucosa's passive stress's constants (LAW_MUCOSA, the paper's Table I's row; an experiment may lay another
    /// reading of its second strain: vtl-stream tension=...:MUCOSA).
    pub mucosa: [f64; 5],
    /// The cover's tissue as measured on human covers, where set (vtl-stream covertissue=measured), in the place of
    /// the paper's Table I's row for its mucosa and of its 500 Pa of shear: its fibres' stress by `measured_cover_stress`,
    /// and across its fibres -- the plane the paper's shear modulus is of (its eqs. 20 to 29) -- its modulus where it
    /// is pressed against its body, LAW_COVER_TRANSVERSE_MODULUS_PA, and that modulus's shear where its two masses rock
    /// (research/VOCALWIND_DEEPER_MODELS.md 1.6, *The cover as measured*, *The cover's moduli across its fibres*). The
    /// two readings of that row's second strain stand a hundred times under and some five times over what six human
    /// covers measured at rest.
    pub cover_measured: bool,
    /// The cover's fibres strung between the cartilages, where set (vtl-stream fibres=cartilages): each of its masses'
    /// string term (the paper's eq. 39) a spring of its own to the wall, where the paper's lumping lays it in the
    /// mass's spring to the body. A layer's fibres end at the thyroid and the arytenoid cartilages, not in the layer
    /// beside it: strung so, the cover's tension and the body's carry the pitch side by side (I. R. Titze, E. S. Luschei
    /// & M. Hirano 1989, doi:10.1016/S0892-1997(89)80003-7: one string of both, each by its section), and the cover's
    /// two modes -- its masses together, and rocking -- keep near each other at every tension, as a fold's margins keep
    /// their lag. With the paper's soft mucosa the two lumpings hardly differ; with the cover as measured, stiffer along
    /// its length than the ligament, the paper's leaves it hanging on the body and its masses rigidly together (1.6,
    /// *The cover's fibres strung between the cartilages*).
    pub strung_to_wall: bool,
    /// The register's own thinning: the share of their thickness the folds keep at a register of 1 beyond what their
    /// strain there takes of it (1: none, as built before the register reached the masses; `lay_register_thinning`,
    /// from a measured fold's thickness in chest and in head voice).
    pub register_thinning: f64,
    /// Each note's muscles, where laid (vtl-stream muscles=; `lay_muscles`): the thyroarytenoid's and the lateral
    /// cricoarytenoid's activities by the pitch asked and the register, in the place of the two the law is laid at
    /// (`ta`, `lc`) and of the register's share of the first (`ta_at_register`). With them the folds' rest is the
    /// law's own too (`posture`: the paper's adduction and convergence rules, its eqs. 62 and 63), in the place of the
    /// speaker's modal shape's (research/VOCALWIND_DEEPER_MODELS.md 1.6, *Each note's muscles*; the owner's yes to
    /// the design, 24 November 2026: "yes, you are clear to build the design").
    pub muscles: Option<Muscles>,
    /// The upper margin's wave carried off, where set (vtl-stream margin=radiating; `with_the_margin_radiating`): a
    /// fold's mucosal wave runs up its medial surface and on over its upper surface, where it dies away -- it does
    /// not come back down. A plate that ends at the upper margin sends it back whole; with this the margin is held by
    /// the resistance a shear wave meets in the tissue it runs on into (`Cover::radiated`), from the wall: the lumped
    /// models' way to that lag has been a damping ratio of 0.6 for the upper mass alone (Ishizaka & Flanagan 1972,
    /// the paper's p. 1069), which this resistance is at a speaking pitch and is not at a high one (1.6, *The upper
    /// margin's wave carried off*).
    pub margin_radiates: bool,
    /// Each strain tabled with the folds' lowest own frequency there (Hz), both rising: at the thyroarytenoid's
    /// activity as laid (the first), and at each share of it down to none, LAW_REGISTER_STEPS even steps -- the
    /// register's (`at_register`).
    tables: Vec<Vec<(f64, f64)>>,
    /// With `muscles`: each strain tabled with the folds' own frequency there likewise, at each of LAW_MUSCLE_STEPS
    /// even steps of the thyroarytenoid's activity from none to its whole, over every strain the muscles reach at
    /// any activity of the lateral cricoarytenoid (`at_note`).
    by_activity: Vec<Vec<(f64, f64)>>,
}

/// Each note's muscles, found for a body on the engine (native/vocaltract/fold-muscles.mjs, voices/fold-muscles.json):
/// at each pitch asked of its rows, at each of the row's registers (0 chest, 1 falsetto and head voice), the
/// thyroarytenoid's and the lateral cricoarytenoid's activities. Between two rows joined straight in octaves, and
/// between two registers of a row straight in the share; beyond the first and the last, held at them. The
/// cricothyroid's is not tabled: it is what brings the strain to the pitch told (the paper's eq. 55).
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Muscles {
    /// Each row's pitch asked (octaves over a hertz), and its registers with their two activities, rising.
    rows: Vec<(f64, Vec<(f64, [f64; 2])>)>,
}

impl Muscles {
    /// From vtl-stream's `muscles=`: rows joined by commas, each `HZ:REGISTER:TA:LC[:REGISTER:TA:LC...]`, the rows'
    /// pitches rising and each row's registers rising; an activity of the thyroarytenoid from none to its whole, of
    /// the lateral cricoarytenoid from the posterior cricoarytenoid's whole (-1, the paper's abduction) to its own.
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

    /// How many pitches asked it has rows for.
    pub fn rows(&self) -> usize {
        self.rows.len()
    }

    /// The thyroarytenoid's and the lateral cricoarytenoid's activities at the pitch asked `hz` and the register.
    pub fn at(&self, hz: f64, register: f64) -> [f64; 2] {
        // (a line of points, rising, read at x: joined straight between, held beyond)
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

/// The body under the cover as the law lays it at a strain (the paper's eqs. 49 to 51, 53, 60): its mass (g) and its
/// spring to the wall (dyn/cm).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Body {
    pub mass: f64,
    pub spring: f64,
}

/// The cover as the law lays it at a strain: the cords' length and the lower and upper masses' thickness (cm), the two
/// masses (g), each one's spring to the body, its fibres' own to the wall where they are strung there
/// (`MeasuredLaw::strung_to_wall`; none else, the spring to the body carrying them) and the spring between the two
/// masses (dyn/cm); and the resistance its upper margin's wave is carried off by where the law has it so (g/s;
/// `MeasuredLaw::margin_radiates`; none else): what a shear wave in the plane across the fibres meets in the tissue
/// it runs on into, its density times its speed on the cover's section -- the root of the density times that
/// plane's shear modulus, times the folds' length and the cover's depth.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Cover {
    pub length: f64,
    pub thickness: [f64; 2],
    pub mass: [f64; 2],
    pub spring: [f64; 2],
    pub strung: [f64; 2],
    pub coupling: f64,
    pub radiated: f64,
}

/// A kilopascal's and a pascal's dyn/cm2; a third, of the cover's moment about its nodal point (the paper's eq. 34);
/// the shear's two faces (eq. 25) and half its torque's arm (eq. 29).
const DYN_CM2_PER_KPA: f64 = 1.0e4;
const DYN_CM2_PER_PA: f64 = 10.0;
const A_THIRD: f64 = 1.0 / 3.0;
const A_QUARTER: f64 = 0.25;
const BOTH_FACES: f64 = 2.0;
const HALF: f64 = 0.5;
/// The two folds: one coordinate moves both, and their energy counts twice.
const BOTH_FOLDS: f64 = 2.0;
/// An incompressible tissue's modulus along a pull over its shear modulus.
const MODULUS_OVER_SHEAR: f64 = 3.0;
/// An elastic tissue's modulus over its shear modulus, for each unit of one and its Poisson's ratio: E = 2 G (1 + nu).
const MODULUS_PER_SHEAR: f64 = 2.0;

/// A layer's passive stress at a strain (the paper's eq. 54; dyn/cm2): `layer` its Table I row -- the strain at which
/// its linear part is nothing, the strain from which its exponential part begins, its stress at no strain and its
/// exponential part's scale (kPa), and that part's rate.
/// A symmetric three-by-three matrix's eigenvalues, least first, by Jacobi's rotations: each sweep turns each of its
/// three pairs to nothing, until what is left off its diagonal is LAW_MODES_SETTLED of what is on it.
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

/// Three unknowns' linear system solved, its matrix symmetric and positive (the three masses' step): by elimination,
/// in the order given.
fn solve3(mut a: [[f64; 3]; 3], mut b: [f64; 3]) -> [f64; 3] {
    for i in 0..3 {
        for k in i + 1..3 {
            let share = a[k][i] / a[i][i];
            for j in i..3 {
                a[k][j] -= share * a[i][j];
            }
            b[k] -= share * b[i];
        }
    }
    let mut x = [0.0; 3];
    for i in (0..3).rev() {
        x[i] = (b[i] - (i + 1..3).map(|j| a[i][j] * x[j]).sum::<f64>()) / a[i][i];
    }
    x
}

/// The three masses' own frequencies, least first (Hz): the cover's two on their springs to the body and the spring
/// between them, the body on its spring to the wall -- the paper's modes 1, 2 and 3, its lower compressional mode, its
/// shear mode and its higher compressional one, as its rules lay them (their order by frequency, which is theirs
/// wherever the cover is softer than the body).
pub fn modes(cover: &Cover, body: &Body) -> [f64; 3] {
    symmetric_eigenvalues(own_matrix(cover, body).0).map(|square| square.max(0.0).sqrt() / (2.0 * PI))
}

/// The three masses' stiffnesses over their masses, each coordinate a displacement times its mass's root, with the
/// three masses (g): each of the cover's on its spring to the body, its fibres' to the wall where strung there and
/// the spring between the two, the body on its own to the wall.
fn own_matrix(cover: &Cover, body: &Body) -> ([[f64; 3]; 3], [f64; 3]) {
    let (k, kc, to_wall) = (cover.spring, cover.coupling, cover.strung);
    let m = [cover.mass[0], cover.mass[1], body.mass];
    let stiff = [[k[0] + to_wall[0] + kc, -kc, -k[0]], [-kc, k[1] + to_wall[1] + kc, -k[1]], [-k[0], -k[1], body.spring + k[0] + k[1]]];
    (std::array::from_fn(|i| std::array::from_fn(|j| stiff[i][j] / (m[i] * m[j]).sqrt())), m)
}

/// The frequency of the mode the cover's two masses move most together in (Hz): of the three, the one nearest the
/// cover's two masses moving alike with its body still. With the cover's fibres strung between the cartilages the
/// folds' pitch follows it -- the air moves the cover -- where on the paper's lumping the lowest mode is that one:
/// below the tension at which the cover's own string passes its body's, the cover and the body together (the lowest);
/// above it, the cover over a body that hardly follows.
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

/// The cover's fibres' stress at a strain as measured on human covers (dyn/cm2, the stress on the cover's section as
/// it stands, which a string's law takes): none at or under its rest length -- a cover shortened is slack -- and
/// stretched, a hyperelastic tissue's of one term (R. W. Ogden's form, incompressible, pulled along its fibres),
/// 2 mu / alpha (lambda^(alpha - 1) - lambda^(-alpha / 2 - 1)) on the section at rest, times its stretch lambda for
/// the section as it stands: its modulus at rest 3 mu = LAW_COVER_MODULUS_KPA, six human covers' measured along their
/// length (J. E. Kelleher, T. Siegmund, M. Du, E. Naseri & R. W. Chan 2013, doi:10.1007/s10237-012-0425-4, Table 2),
/// its power alpha LAW_COVER_OGDEN_POWER, one human cover's (R. W. Chan, T. Siegmund & K. Zhang 2009,
/// doi:10.3109/14015430902913501): acoustics/tract.json `foldsLaw`, with each one's span.
fn measured_cover_stress(strain: f64) -> f64 {
    if strain <= 0.0 {
        return 0.0;
    }
    let (stretch, power) = (1.0 + strain, LAW_COVER_OGDEN_POWER);
    let shear = LAW_COVER_MODULUS_KPA / MODULUS_OVER_SHEAR;
    let at_rest = BOTH_FACES * shear / power * (stretch.powf(power - 1.0) - stretch.powf(-HALF * power - 1.0));
    DYN_CM2_PER_KPA * at_rest * stretch
}

impl Cover {
    /// The two masses' lowest own frequency, each on its spring and the two joined (Hz): the lesser root of their
    /// two-by-two system.
    pub fn lowest_hz(&self) -> f64 {
        let (k, m, kc) = ([self.spring[0] + self.strung[0], self.spring[1] + self.strung[1]], self.mass, self.coupling);
        let (a, b, c) = (m[0] * m[1], (k[0] + kc) * m[1] + (k[1] + kc) * m[0], (k[0] + kc) * (k[1] + kc) - kc * kc);
        let square = (b - (b * b - 4.0 * a * c).max(0.0).sqrt()) / (2.0 * a);
        square.max(0.0).sqrt() / (2.0 * PI)
    }
}

impl MeasuredLaw {
    /// The law for folds `size` times the rules' man's in length (a chorister's masses' size, src/singers.rs): the
    /// length by the size; the thickness and the two depths by the size to the power that takes the man's to the
    /// woman's at her length over his -- a law in the folds' length read through the paper's two points, and said to
    /// be a reading -- laid at the activities in configuration.
    ///
    /// The paper's three masses: the cover on its body (`body`).
    pub fn for_size(size: f64) -> MeasuredLaw {
        let womans = (LAW_WOMANS_REST_LENGTH_CM / LAW_REST_LENGTH_CM).ln();
        let by_size = |[man, woman]: [f64; 2]| man * size.powf((woman / man).ln() / womans);
        let [lower, upper, body] = LAW_BODY_DAMPING_RATIOS;
        let mut law = MeasuredLaw {
            rest_length: LAW_REST_LENGTH_CM * size,
            rest_thickness: by_size(LAW_REST_THICKNESS_CM),
            mucosa_depth: by_size(LAW_MUCOSA_DEPTH_CM),
            ligament_depth: by_size(LAW_LIGAMENT_DEPTH_CM),
            ta: LAW_TA_ACTIVITY,
            lc: LAW_LC_ACTIVITY,
            damping: [lower, upper],
            muscle_depth: by_size(LAW_MUSCLE_DEPTH_CM),
            body: true,
            body_damping: body,
            mucosa: LAW_MUCOSA,
            cover_measured: false,
            strung_to_wall: false,
            register_thinning: 1.0,
            muscles: None,
            margin_radiates: false,
            tables: Vec::new(),
            by_activity: Vec::new(),
        };
        law.tabulate();
        law
    }

    /// The same law with its cover as measured on human covers (`cover_measured`; vtl-stream tension=measured, unless
    /// covertissue=table): the paper's model whole, its masses' damping ratios the paper's own
    /// (LAW_COVER_MEASURED_DAMPING_RATIOS, with why), its tables made again.
    pub fn with_the_cover_as_measured(mut self) -> MeasuredLaw {
        let [lower, upper, body] = LAW_COVER_MEASURED_DAMPING_RATIOS;
        (self.cover_measured, self.damping, self.body_damping) = (true, [lower, upper], body);
        self.tabulate();
        self
    }

    /// The same law with its cover's fibres strung between the cartilages (`strung_to_wall`; vtl-stream
    /// fibres=cartilages, an experiment's): each mass's damping ratio then the tissue's measured one
    /// (LAW_BODY_DAMPING_RATIOS) -- a mass's ratio is of its own swing against the wall there, and the paper's 0.6
    /// for its upper mass, chosen for a cover that hangs on its body, would stop the pitch's own mode -- its tables
    /// made again.
    pub fn strung_between_the_cartilages(mut self) -> MeasuredLaw {
        let [lower, upper, body] = LAW_BODY_DAMPING_RATIOS;
        (self.strung_to_wall, self.damping, self.body_damping) = (true, [lower, upper], body);
        self.tabulate();
        self
    }

    /// The same folds' cover on a body held still (vtl-stream tension=cover): the law as it was first built, its two
    /// masses' damping ratios that case's own (LAW_DAMPING_RATIOS).
    pub fn on_a_still_body(size: f64) -> MeasuredLaw {
        let mut law = MeasuredLaw { body: false, damping: LAW_DAMPING_RATIOS, ..MeasuredLaw::for_size(size) };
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

    /// The thyroarytenoid's activity at a register's share (0, chest: as laid; 1, falsetto and head voice: none): the
    /// register is the muscle's (research/VOCALWIND_DEEPER_MODELS.md 1.12, *The masses' register*; Z. Zhang 2016,
    /// doi:10.1121/1.4964509: falsetto the cricothyroid's stretch with the thyroarytenoid slack), every share between.
    pub fn ta_at_register(&self, register: f64) -> f64 {
        self.ta * (1.0 - register.clamp(0.0, 1.0))
    }

    /// The share of their thickness the folds keep at a register's share, beyond their strain's own thinning: 1 in
    /// chest, `register_thinning` in falsetto, straight between.
    pub fn thinned_at_register(&self, register: f64) -> f64 {
        1.0 - register.clamp(0.0, 1.0) * (1.0 - self.register_thinning)
    }

    /// The register's own thinning laid from a measured fold's medial thickness in chest (`chest`: Hz, mm) and in
    /// head voice (`head`): the measured ratio over what these folds' own rule gives between the two -- their
    /// thickness at the strain of the chest's pitch at a register of 0 and of the head's at a register of 1 (eq. 59)
    /// -- so that between those two notes they thin as the measured ones did; never thicker than the rule. As
    /// SecondMechanism::measured lays it on the laid folds (voices/measured-singing.json `register.thickness`: one
    /// soprano's, Z. Zhang et al. 2026, doi:10.1121/10.0044145).
    pub fn lay_register_thinning(&mut self, chest: (f64, f64), head: (f64, f64)) {
        let by_rule = |strain: f64| self.rest_thickness / (1.0 + LAW_THICKNESS_STRAIN * strain);
        let own = by_rule(self.at_register(head.0, 1.0).0) / by_rule(self.at_register(chest.0, 0.0).0);
        self.register_thinning = (head.1 / chest.1 / own).min(1.0);
    }

    /// The tables made again: at the thyroarytenoid's activity as laid and at each of LAW_REGISTER_STEPS even shares of
    /// it down to none, each strain from the least to the most the muscles reach there, LAW_TABLE_STEP apart, with the
    /// folds' lowest own frequency, kept where it rises.
    pub fn tabulate(&mut self) {
        self.tables.clear();
        for k in 0..=LAW_REGISTER_STEPS {
            let ta = self.ta_at_register(k as f64 / LAW_REGISTER_STEPS as f64);
            let (least, most) = self.strains_with(ta);
            let steps = ((most - least) / LAW_TABLE_STEP).round().max(1.0) as usize;
            let mut table: Vec<(f64, f64)> = Vec::new();
            for i in 0..=steps {
                let strain = least + (most - least) * i as f64 / steps as f64;
                let hz = self.lowest_hz_with(strain, ta);
                if table.last().is_none_or(|last| hz > last.1) {
                    table.push((strain, hz));
                }
            }
            self.tables.push(table);
        }
        // (and each note's muscles' own tables, where they are laid)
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

    /// The folds' lowest own frequency at a strain (Hz): the three masses' where the body is laid (the paper's mode
    /// 1, which its results' pitch follows), else the cover's two masses'.
    pub fn lowest_hz_at(&self, strain: f64) -> f64 {
        self.lowest_hz_with(strain, self.ta)
    }

    fn lowest_hz_with(&self, strain: f64, ta: f64) -> f64 {
        let cover = self.cover_with(strain, ta, 1.0);
        if self.body && self.strung_to_wall {
            // (the cover's fibres strung between the cartilages: the mode the cover moves in, `cover_mode`)
            cover_mode(&cover, &self.body_with(strain, ta, 1.0))
        } else if self.body {
            modes(&cover, &self.body_with(strain, ta, 1.0))[0]
        } else {
            cover.lowest_hz()
        }
    }

    /// The body at a strain (the paper's eqs. 60, 53, 51, 49, 50): its depth the thyroarytenoid's activity's share of
    /// the muscle's with the ligament's lateral half; its fibres' stress the ligament's and the muscle's, passive and
    /// active, each by its depth at rest; its spring its shear's over its depth and its fibres' as a string's; its mass.
    pub fn body_at(&self, strain: f64) -> Body {
        self.body_with(strain, self.ta, 1.0)
    }

    /// The same with the thyroarytenoid at the activity `ta` and the folds keeping `thinned` of their thickness
    /// (`thinned_at_register`).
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
        // (with the cover as measured, each layer's shear along its fibres with its stress, as the cover's: the
        // ligament's lateral half's as measured, the muscle's the paper's one modulus, on the depth that vibrates)
        let along = if self.cover_measured { (lateral * DYN_CM2_PER_PA * LAW_LIGAMENT_SHEAR_ALONG_PA * self.ligament_depth + shear * ta * self.muscle_depth) / depth } else { 0.0 };
        Body { mass: LAW_TISSUE_DENSITY * length * thickness * depth, spring: BOTH_FACES * shear * (length * thickness / depth) + PI * PI * (stress + along) * (depth / length) * thickness }
    }

    /// The strain at which the folds' lowest own frequency is `hz`: read between the table's points, held at its
    /// ends -- the strain is bounded, and a pitch past its reach is the hold's and the singer's to answer.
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

    /// The strain at which the folds' lowest own frequency is `hz` at a register's share, with the thyroarytenoid's
    /// activity there: the strain read in the two tables about the share and taken between them (at a share of 0,
    /// `strain_for`'s, to the bit).
    ///
    /// A pitch under the folds' reach there -- under their lowest own frequency with the cricothyroid at rest -- is
    /// reached as a larynx reaches down: by the thyroarytenoid let go further, to the activity at which the folds'
    /// lowest own frequency at rest is that pitch (read between the tables' first points, which fall with the
    /// activity), and held at none below that. With the table's cover, whose lowest frequency the muscle hardly
    /// moves, nothing changes: the strain held at its least.
    pub fn at_register(&self, hz: f64, register: f64) -> (f64, f64) {
        let x = register.clamp(0.0, 1.0) * LAW_REGISTER_STEPS as f64;
        let k = (x as usize).min(LAW_REGISTER_STEPS - 1);
        let w = x - k as f64;
        let first = |j: usize| self.tables[j].first().map_or(0.0, |p| p.1);
        let foot = if w == 0.0 { first(k) } else { (1.0 - w) * first(k) + w * first(k + 1) };
        if self.cover_measured && hz < foot {
            // (the first step toward no activity whose foot is under the pitch: between it and the step before)
            let under = (k + 1..=LAW_REGISTER_STEPS).find(|&j| first(j) <= hz);
            let share = match under {
                Some(j) => {
                    let (above, below) = (if j == k + 1 { foot } else { first(j - 1) }, first(j));
                    let from = if j == k + 1 { x } else { (j - 1) as f64 };
                    from + (j as f64 - from) * if above > below { (above - hz) / (above - below) } else { 1.0 }
                }
                None => LAW_REGISTER_STEPS as f64,
            };
            let ta = self.ta * (1.0 - share / LAW_REGISTER_STEPS as f64);
            return (self.strains_with(ta).0, ta);
        }
        let strain = if w == 0.0 { Self::strain_in(&self.tables[k], hz) } else { (1.0 - w) * Self::strain_in(&self.tables[k], hz) + w * Self::strain_in(&self.tables[k + 1], hz) };
        (strain, self.ta_at_register(register))
    }

    /// The cover at a strain (the paper's eqs. 56, 58, 59, 61, 52, 44 to 48).
    pub fn cover(&self, strain: f64) -> Cover {
        self.cover_with(strain, self.ta, 1.0)
    }

    /// The same with the thyroarytenoid at the activity `ta`, which lays the nodal point between its two masses, and
    /// the folds keeping `thinned` of their thickness (`thinned_at_register`): each mass and its spring go with the
    /// thickness, so that the folds' lowest own frequency stays, and the spring between the two masses stiffens as
    /// they thin -- their edges nearer in phase, as a thin fold's are.
    pub fn cover_with(&self, strain: f64, ta: f64, thinned: f64) -> Cover {
        let length = self.rest_length * (1.0 + strain);
        let thickness = thinned * self.rest_thickness / (1.0 + LAW_THICKNESS_STRAIN * strain);
        let depth = (self.mucosa_depth + LAW_LIGAMENT_SHARE * self.ligament_depth) / (1.0 + LAW_DEPTH_STRAIN * strain);
        // (the nodal point's share of the thickness: the lower mass's, under it)
        let lower = (1.0 + ta) / LAW_NODAL_SHARE;
        // (the cover's tissue across its fibres, the plane the paper's one shear modulus is of: where the cover is
        // pressed against its body, eq. 25's twice that modulus -- a modulus with nothing bulging beside it -- and
        // where its masses rock, eq. 29's modulus itself. The paper's 500 Pa in both; or the cover as measured, its
        // modulus across its fibres where pressed and that modulus's shear where rocked. Its fibres' stress: the
        // paper's Table I's row, or the cover as measured.)
        let (mucosa, pressed, rocked) = if self.cover_measured {
            let across = DYN_CM2_PER_PA * LAW_COVER_TRANSVERSE_MODULUS_PA;
            (measured_cover_stress(strain), across, across / (MODULUS_PER_SHEAR * (1.0 + LAW_COVER_TRANSVERSE_POISSON)))
        } else {
            let shear = DYN_CM2_PER_PA * LAW_COVER_SHEAR_PA;
            (passive_stress(&self.mucosa, strain), BOTH_FACES * shear, shear)
        };
        let stress = (mucosa * self.mucosa_depth + LAW_LIGAMENT_SHARE * passive_stress(&LAW_LIGAMENT, strain) * self.ligament_depth) / depth;
        // (and, as measured, each layer's shear along its fibres with its stress: what a fold bowed along its
        // length shears on)
        let along = if self.cover_measured { DYN_CM2_PER_PA * (LAW_COVER_SHEAR_ALONG_PA * self.mucosa_depth + LAW_LIGAMENT_SHARE * LAW_LIGAMENT_SHEAR_ALONG_PA * self.ligament_depth) / depth } else { 0.0 };
        // (each spring: the cover pressed over its depth, and its fibres' tension as a string's, eq. 39 -- to the
        // body with the first as the paper lumps it, or to the wall, where the fibres end)
        let (sheared, strung) = (pressed * (length * thickness / depth), PI * PI * (stress + along) * (depth / length) * thickness);
        let (to_body, to_wall) = if self.strung_to_wall { (sheared, strung) } else { (sheared + strung, 0.0) };
        let split = lower * (1.0 - lower);
        let mass = LAW_TISSUE_DENSITY * length * thickness * depth;
        // (the upper margin's wave carried off, where the law has it so: a shear wave's resistance in that plane, on
        // the cover's section)
        let radiated = if self.margin_radiates { (LAW_TISSUE_DENSITY * rocked).sqrt() * length * depth } else { 0.0 };
        Cover {
            length,
            thickness: [lower * thickness, (1.0 - lower) * thickness],
            mass: [mass * lower, mass * (1.0 - lower)],
            spring: [to_body * lower, to_body * (1.0 - lower)],
            strung: [to_wall * lower, to_wall * (1.0 - lower)],
            coupling: (HALF * rocked * (length * depth / thickness) / (A_THIRD - split) - sheared) * split,
            radiated,
        }
    }

    /// Each note's muscles laid (`muscles`): its table kept, and the tables it reads the strain in made -- at each of
    /// LAW_MUSCLE_STEPS even steps of the thyroarytenoid's activity from none to its whole, each strain from the
    /// least to the most the muscles reach at any activity of the lateral cricoarytenoid from none to its whole,
    /// LAW_TABLE_STEP apart, with the folds' own frequency there, kept where it rises.
    pub fn lay_muscles(&mut self, muscles: Muscles) {
        self.by_activity.clear();
        for k in 0..=LAW_MUSCLE_STEPS {
            let ta = k as f64 / LAW_MUSCLE_STEPS as f64;
            let (least, most) = (self.strain_of(0.0, ta, 1.0), self.strain_of(1.0, ta, 0.0));
            let steps = ((most - least) / LAW_TABLE_STEP).round().max(1.0) as usize;
            let mut table: Vec<(f64, f64)> = Vec::new();
            for i in 0..=steps {
                let strain = least + (most - least) * i as f64 / steps as f64;
                let hz = self.lowest_hz_with(strain, ta);
                if table.last().is_none_or(|last| hz > last.1) {
                    table.push((strain, hz));
                }
            }
            self.by_activity.push(table);
        }
        self.muscles = Some(muscles);
    }

    /// The strain three activities give (the paper's eq. 55): the cricothyroid's, the thyroarytenoid's and the lateral
    /// cricoarytenoid's.
    fn strain_of(&self, ct: f64, ta: f64, lc: f64) -> f64 {
        LAW_ELONGATION_GAIN * (LAW_TORQUE_RATIO * ct - ta) - LAW_ADDUCTORY_STRAIN * lc
    }

    /// A note's strain and its thyroarytenoid's and lateral cricoarytenoid's activities: the pitch asked `asked_hz`
    /// and the register read in the note's muscles where they are laid, and the strain at which the folds' own
    /// frequency at that thyroarytenoid activity is the pitch told `told_hz` -- read in the two tables about the
    /// activity and taken between them, held within what the cricothyroid reaches from rest to its whole at those two
    /// activities. Without them, `at_register`'s at the pitch told and the activity the law is laid at.
    pub fn at_note(&self, asked_hz: f64, told_hz: f64, register: f64) -> (f64, f64, f64) {
        let Some(muscles) = &self.muscles else {
            let (strain, ta) = self.at_register(told_hz, register);
            return (strain, ta, self.lc);
        };
        let [ta, lc] = muscles.at(asked_hz, register);
        let x = ta.clamp(0.0, 1.0) * LAW_MUSCLE_STEPS as f64;
        let k = (x as usize).min(LAW_MUSCLE_STEPS - 1);
        let w = x - k as f64;
        let read = if w == 0.0 { Self::strain_in(&self.by_activity[k], told_hz) } else { (1.0 - w) * Self::strain_in(&self.by_activity[k], told_hz) + w * Self::strain_in(&self.by_activity[k + 1], told_hz) };
        (read.clamp(self.strain_of(0.0, ta, lc), self.strain_of(1.0, ta, lc)), ta, lc)
    }

    /// The folds' rest by two activities (the paper's adduction and convergence rules, its eqs. 62 and 63): the
    /// glottis's half-width at the vocal processes at the lower margin and at the upper (cm) -- the upper a quarter
    /// of the folds' rest length with the lateral cricoarytenoid at rest, nothing at half its activity and pressed
    /// beyond; the lower wider than it by 0.05 of the folds' thickness `thickness` (cm) with the thyroarytenoid
    /// slack, alike at a third of its activity and narrower by 0.1 of the thickness at its whole.
    pub fn posture(&self, ta: f64, lc: f64, thickness: f64) -> [f64; 2] {
        let upper = LAW_ADDUCTION_GAP * self.rest_length * (1.0 - LAW_ADDUCTION_GAIN * lc);
        [upper + thickness * (LAW_CONVERGENCE - LAW_CONVERGENCE_BY_TA * ta), upper]
    }

    /// The same law with its upper margin's wave carried off (`margin_radiates`; vtl-stream margin=radiating, an
    /// experiment's).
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
            register: 0.0,
            asked_hz: 0.0,
            modal_rest: [0.0; 2],
            measured: None,
            body_before: 0.0,
            body_now: 0.0,
            paper_contact: false,
            met: [0.0; 2],
            exact: false,
            wave: true,
            escape: false,
            moved: [0.0; 2],
            middle: [0.0; 2],
            kept: None,
            unsettled: 0,
            pressed: [f64::NEG_INFINITY; 2],
            cushioned: [f64::NEG_INFINITY; 2],
        }
    }

    /// Each mass, each mass's spring and contact spring, and the spring between them at the tension `q` (g, dyn/cm):
    /// 2.4's, each mass over Q and each spring times it, the spring between them the same at every tension, which lets
    /// them oscillate to 600 Hz and over; or the law from measured larynges' (`measured`).
    fn by_tension(&self, q: f64) -> ([f64; 2], [f64; 2], [f64; 2], f64) {
        let s = &self.statics;
        // (the law from measured larynges: the cover at the strain of the pitch told; each contact spring as many
        // times its mass's spring as 2.4's statics have it)
        if let Some(law) = &self.measured {
            let cover = self.cover_at(law, q);
            // (each mass's whole stiffness, its fibres' own to the wall with it: the contact spring's measure, and
            // the mass's one spring where its body is held still, the wall)
            let whole = [cover.spring[0] + cover.strung[0], cover.spring[1] + cover.strung[1]];
            let contact = [whole[0] * s[CONTACT_SPRING_K_1] / s[SPRING_K_1], whole[1] * s[CONTACT_SPRING_K_2] / s[SPRING_K_2]];
            return (cover.mass, if law.body { cover.spring } else { whole }, contact, cover.coupling);
        }
        ([s[MASS_1] / q, s[MASS_2] / q], [s[SPRING_K_1] * q, s[SPRING_K_2] * q], [s[CONTACT_SPRING_K_1] * q, s[CONTACT_SPRING_K_2] * q], s[COUPLING_SPRING_K])
    }

    /// The law's note at the tension `q`: its strain and its thyroarytenoid's activity (MeasuredLaw::at_note, at the
    /// pitch asked, the pitch that tension stands for and the register).
    fn note_at(&self, law: &MeasuredLaw, q: f64) -> (f64, f64) {
        let (strain, ta, _) = law.at_note(self.asked_hz, self.pitch_at(q), self.register);
        (strain, ta)
    }

    /// The law's cover at the tension `q`, as the register thins it.
    fn cover_at(&self, law: &MeasuredLaw, q: f64) -> Cover {
        let (strain, ta) = self.note_at(law, q);
        law.cover_with(strain, ta, law.thinned_at_register(self.register))
    }

    /// Each of the cover's masses' fibres' spring to the wall at the tension `q` (dyn/cm), the law's where its cover's
    /// fibres are strung between the cartilages over a body that moves (`MeasuredLaw::strung_to_wall`; none else),
    /// and the resistance its upper margin's wave is carried off by (g/s; `Cover::radiated`).
    fn strung_by_tension(&self, q: f64) -> ([f64; 2], f64) {
        let Some(law) = self.measured.as_ref().filter(|law| law.body && (law.strung_to_wall || law.margin_radiates)) else { return ([0.0; 2], 0.0) };
        let cover = self.cover_at(law, q);
        (if law.strung_to_wall { cover.strung } else { [0.0; 2] }, cover.radiated)
    }

    /// The body under the cover at the tension `q`, with its damping ratio, where the law from measured larynges lays
    /// one; and its displacement from its rest now (cm).
    fn body_by_tension(&self, q: f64) -> Option<(Body, f64)> {
        let law = self.measured.as_ref().filter(|law| law.body)?;
        let (strain, ta) = self.note_at(law, q);
        Some((law.body_with(strain, ta, law.thinned_at_register(self.register)), law.body_damping))
    }

    /// The rest the folds are laid at (cm; the lower mass's, the upper's): `rest`, the glottis's two controls -- or,
    /// with each note's muscles laid, the law's own posture at the note (MeasuredLaw::posture, at its two
    /// activities and the folds' thickness there) with what those controls ask beyond the speaker's modal shape
    /// (`modal_rest`) added to it.
    pub fn rested(&self, rest: [f64; 2]) -> [f64; 2] {
        let Some(law) = self.measured.as_ref().filter(|law| law.muscles.is_some()) else { return rest };
        let q = self.tension(self.told(self.asked_hz));
        let (strain, ta, lc) = law.at_note(self.asked_hz, self.pitch_at(q), self.register);
        let thickness = law.thinned_at_register(self.register) * law.rest_thickness / (1.0 + LAW_THICKNESS_STRAIN * strain);
        let laid = law.posture(ta, lc, thickness);
        [laid[0] + rest[0] - self.modal_rest[0], laid[1] + rest[1] - self.modal_rest[1]]
    }

    pub fn body_displacement(&self) -> f64 {
        self.body_now
    }

    /// The pitch their tension law is told for the pitch asked `f0` (Hz): moved by the map's cents at the lung pressure
    /// and the hold's, where they are set; else `f0` itself.
    pub fn told(&self, f0: f64) -> f64 {
        let cents = self.map.as_ref().map_or(0.0, |m| m.cents(f0, self.lung_dpa)) + self.hold.as_ref().map_or(0.0, |h| h.cents);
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

    /// The step just taken read for a cycle's end (CycleReader::step), `asked_hz` the pitch asked at it, and the hold
    /// moved by the error of a cycle that ended there.
    fn read_cycle(&mut self, dt: f64, asked_hz: f64) {
        let read = self.reader.step(self.now[0], self.before[0], self.steps as f64 * dt, dt, asked_hz);
        if let Some(h) = self.hold.as_mut() {
            if let Some(octaves) = read.octaves.filter(|_| read.since_start as f64 > PITCH_HOLD_SETTLE_CYCLES) {
                h.cents = (h.cents - PITCH_HOLD_GAIN * OCTAVE_CENTS * octaves).clamp(-PITCH_HOLD_MOST_CENTS, PITCH_HOLD_MOST_CENTS);
            }
            // (no cycle for PITCH_HOLD_LOST_CYCLES of the pitch asked: the voice has stopped)
            if read.stopped {
                h.cents = 0.0;
            }
        }
    }

    /// Each mass's displacement from its rest now (cm; lower, upper).
    pub fn displacement(&self) -> [f64; 2] {
        self.now
    }

    /// Each mass's displacement at the middle of the step to come (cm): its last step carried on by half of itself,
    /// as the centred stepping lays the glottis for the acoustics.
    pub fn middle(&self) -> [f64; 2] {
        std::array::from_fn(|i| self.now[i] + MIDDLE_OF_A_STEP * (self.now[i] - self.before[i]))
    }

    /// The displacement the glottis is laid at: the middle of the step to come where stepped centred (carried on from
    /// the last; as one body with the air, the middle of the move its step found), else now.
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
        self.unsettled = 0;
        self.pressed = [f64::NEG_INFINITY; 2];
        self.cushioned = [f64::NEG_INFINITY; 2];
        self.met = [0.0; 2];
        self.reader = CycleReader::default();
        if let Some(h) = self.hold.as_mut() {
            h.cents = 0.0;
        }
    }

    /// The tension Q at a pitch (getTensionParameter).
    pub fn tension(&self, f0: f64) -> f64 {
        let mut f0_div_q = self.statics[F0_DIV_Q];
        if f0_div_q < TRIANGULAR_LEAST_F0_DIV_Q_HZ {
            f0_div_q = TRIANGULAR_LEAST_F0_DIV_Q_HZ;
        }
        let q = 1.0 + (f0 - self.statics[NATURAL_F0]) / f0_div_q;
        if q < TRIANGULAR_LEAST_Q {
            TRIANGULAR_LEAST_Q
        } else {
            q
        }
    }

    /// Each mass's damping ratio with the folds apart: the statics', or the law from measured larynges' own
    /// (LAW_DAMPING_RATIOS, with why).
    fn damping_ratios(&self) -> [f64; 2] {
        match &self.measured {
            Some(law) => law.damping,
            None => [self.statics[DAMPING_RATIO_1], self.statics[DAMPING_RATIO_2]],
        }
    }

    /// The pitch a tension stands for (Hz): `tension` read back. 2.4's tension is a straight line in the pitch told;
    /// the law from measured larynges takes the pitch itself, carried to it as that line's tension.
    fn pitch_at(&self, q: f64) -> f64 {
        self.statics[NATURAL_F0] + (q - 1.0) * self.statics[F0_DIV_Q].max(TRIANGULAR_LEAST_F0_DIV_Q_HZ)
    }

    /// The cords' length and the two masses' thickness at a tension (getLengthAndThickness).
    pub fn length_and_thickness(&self, q: f64) -> (f64, [f64; 2]) {
        if let Some(law) = &self.measured {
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

    /// How much of each mass's length is open and how much in contact, the open part's mean width and where the
    /// closed part's middle lies, at the pitch `f0` asked and the rest displacements `rest` (getOpenCloseDimensions).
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

    /// The glottis's two sections as laid (`laid`: now, or the middle of the step to come where stepped centred), at the
    /// pitch `f0` asked, the rest displacements `rest` and the chink's area (calcGeometry, getTubeData).
    pub fn geometry(&self, f0: f64, rest: [f64; 2], chink_cm2: f64) -> Geometry {
        let f0 = self.told(f0);
        let chink = if chink_cm2 < 0.0 { 0.0 } else { chink_cm2 };
        let (cord_length, lengths) = self.length_and_thickness(self.tension(f0));
        let parts = self.parts_at(f0, rest, self.laid());
        Geometry { lengths, areas: [parts.open_length[0] * parts.mean_open_width[0] + chink, parts.open_length[1] * parts.mean_open_width[1] + chink], cord_length, parts }
    }

    /// One step (incTime): `f0` the pitch asked (Hz), `flutter_percent` the geometric glottis's measure of Klatt's
    /// three sinusoids on it (each p/FLUTTER_MEASURE of a percent of it; `flutter_fixed` in its place where set),
    /// `rest` the masses' rest displacements at the vocal processes (cm), `pressure_dpa` under the glottis, at its
    /// lower edge, at its upper edge and above it.
    pub fn step(&mut self, dt: f64, f0: f64, flutter_percent: f64, rest: [f64; 2], pressure_dpa: &[f64; 4]) {
        let t = self.steps as f64 * dt;
        let flutter_percent = self.flutter_fixed.unwrap_or(flutter_percent);
        let fluttered = f0 + (flutter_percent / FLUTTER_MEASURE) * (f0 / PERCENT) * FLUTTER_HZ.iter().map(|hz| (2.0 * PI * hz * t).sin()).sum::<f64>();
        // (the pitch told: the pitch asked, or where the hold holds, moved by it)
        let q = self.tension(self.told(fluttered));
        let [subglottal, lower_edge, upper_edge, supraglottal] = *pressure_dpa;
        let rel = self.now;
        let prev = self.before;
        let (cord_length, thickness) = self.length_and_thickness(q);
        let parts = self.parts(self.told(f0), rest);
        let s = &self.statics;
        let (mass, spring, contact_spring, kc) = self.by_tension(q);
        // (alpha: the share of the glottis in contact)
        let alpha = [parts.contact_length[0] / cord_length, parts.contact_length[1] / cord_length];
        let apart = self.damping_ratios();
        let damping_ratio = [apart[0] + alpha[0] * TRIANGULAR_CLOSED_DAMPING, apart[1] + alpha[1] * TRIANGULAR_CLOSED_DAMPING];
        let r = [2.0 * damping_ratio[0] * (mass[0] * spring[0]).sqrt(), 2.0 * damping_ratio[1] * (mass[1] * spring[1]).sqrt()];
        // (The pressures on the masses' open faces, and on the inlet and the outlet: one half for the torque's balance,
        // one for the mean.)
        let mut force = [lower_edge * parts.open_length[0] * thickness[0], upper_edge * parts.open_length[1] * thickness[1]];
        force[0] += 0.5 * 0.5 * (subglottal + lower_edge) * s[INLET_LENGTH] * cord_length;
        force[1] += 0.5 * 0.5 * (supraglottal + upper_edge) * s[OUTLET_LENGTH] * cord_length;
        // (Where the closed part's middle rests: a triangle's where the folds stand apart, the folds' own where pressed.)
        let rest_star: [f64; 2] = std::array::from_fn(|i| if rest[i] >= 0.0 { rest[i] * (1.0 - parts.mean_contact_z[i] / cord_length) } else { rest[i] });
        // (The C++'s products as it writes them, left to right: kc*T*T is (kc T) T, T*T*(...) is (T T)(...).)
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
        self.read_cycle(dt, fluttered);
    }

    /// One step centred, from the pressures at the instant it is taken about (`pressure_dpa`, the mean of the two
    /// steps' middles either side: the synthesizer's glottis_after): the masses' inertia as `step` has it, their
    /// springs -- each mass's own, its contact's and the one between them -- on the mean of the step's three
    /// displacements, NEWMARK_BETA of the next and of the last, and their damping on the two steps either side,
    /// N. M. Newmark's average acceleration (1959, "A method of computation for structural dynamics", Journal of the
    /// Engineering Mechanics Division 85(3), 67-94, doi:10.1061/JMCEA3.0000098), its three-step form. Second order in the step where 2.4's is first:
    /// its springs on the step's end and its damping on the step behind, each half a step off the instant its
    /// inertia is taken at, lag the masses' swing and drain it as a damping of the step's own. The forces otherwise
    /// the C++'s, on the masses as they stand now.
    pub fn step_centred(&mut self, dt: f64, f0: f64, flutter_percent: f64, rest: [f64; 2], pressure_dpa: &[f64; 4]) {
        let t = self.steps as f64 * dt;
        let flutter_percent = self.flutter_fixed.unwrap_or(flutter_percent);
        let fluttered = f0 + (flutter_percent / FLUTTER_MEASURE) * (f0 / PERCENT) * FLUTTER_HZ.iter().map(|hz| (2.0 * PI * hz * t).sin()).sum::<f64>();
        // (the pitch told: the pitch asked, or where the hold holds, moved by it)
        let q = self.tension(self.told(fluttered));
        let [subglottal, lower_edge, upper_edge, supraglottal] = *pressure_dpa;
        let (rel, prev) = (self.now, self.before);
        let (cord_length, thickness) = self.length_and_thickness(q);
        let parts = self.parts(self.told(f0), rest);
        let s = &self.statics;
        let (mass, spring, contact_spring, kc) = self.by_tension(q);
        let alpha = [parts.contact_length[0] / cord_length, parts.contact_length[1] / cord_length];
        let apart = self.damping_ratios();
        let damping_ratio = [apart[0] + alpha[0] * TRIANGULAR_CLOSED_DAMPING, apart[1] + alpha[1] * TRIANGULAR_CLOSED_DAMPING];
        let r = [2.0 * damping_ratio[0] * (mass[0] * spring[0]).sqrt(), 2.0 * damping_ratio[1] * (mass[1] * spring[1]).sqrt()];
        let mut force = [lower_edge * parts.open_length[0] * thickness[0], upper_edge * parts.open_length[1] * thickness[1]];
        force[0] += 0.5 * 0.5 * (subglottal + lower_edge) * s[INLET_LENGTH] * cord_length;
        force[1] += 0.5 * 0.5 * (supraglottal + upper_edge) * s[OUTLET_LENGTH] * cord_length;
        let rest_star: [f64; 2] = std::array::from_fn(|i| if rest[i] >= 0.0 { rest[i] * (1.0 - parts.mean_contact_z[i] / cord_length) } else { rest[i] });
        // The paper's three masses, where the law lays its body (Titze & Story 2002, III.A; B. H. Story & I. R. Titze
        // 1995, doi:10.1121/1.412234): each of the cover's masses on its spring and its tissue's damping to the body,
        // the body on its own to the wall; the contact's spring and its damping to the midline still, as the two
        // folds meet there. Newmark's average acceleration on the three, as on the two below.
        if let Some((body, body_ratio)) = self.body_by_tension(q) {
            // (the paper's own contact, where asked: no spring nor damping of its own, the closed part pressed by the
            // mean of the pressures below and above)
            let (contact_spring, closed_damping) = if self.paper_contact { ([0.0; 2], 0.0) } else { (contact_spring, TRIANGULAR_CLOSED_DAMPING) };
            if self.paper_contact {
                let between = 0.5 * (subglottal + supraglottal);
                for i in 0..2 {
                    force[i] += between * parts.contact_length[i] * thickness[i];
                }
            }
            // (each mass's fibres' own spring to the wall, where strung there: its damping ratio is of its whole
            // stiffness, each spring damped by its share of it -- the one to the body between the two, the fibres'
            // to the wall; and what carries the upper margin's wave off, where the law has it so)
            let (strung, radiated) = self.strung_by_tension(q);
            let whole: [f64; 2] = std::array::from_fn(|i| spring[i] + strung[i]);
            let ratio_on = |i: usize, ratio: f64| 2.0 * ratio * (mass[i] * whole[i]).sqrt();
            let tissue: [f64; 2] = std::array::from_fn(|i| if strung[i] == 0.0 { ratio_on(i, apart[i]) } else { ratio_on(i, apart[i]) * spring[i] / whole[i] });
            let to_wall: [f64; 2] = std::array::from_fn(|i| if strung[i] == 0.0 { 0.0 } else { ratio_on(i, apart[i]) * strung[i] / whole[i] });
            let met: [f64; 2] = std::array::from_fn(|i| ratio_on(i, alpha[i] * closed_damping));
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
            // (the upper margin's wave carried off: the upper mass, the last of the two the wave runs through, held by
            // that resistance from the wall -- the tissue beyond it at rest. Held at the plate's upper edge instead,
            // the upper mass's place carried on past it as a rigid plate lies, the plate turns about that edge and
            // its two masses swing together: tried, 24 November 2026, the upper mass 16 degrees behind the lower
            // where it is 31 without, driven from below at 150 Hz.)
            if radiated > 0.0 {
                a[1][1] += damped * radiated;
                b[1] += damped * radiated * prev[1];
            }
            let (rubbed, held) = (wall + tissue[0] + tissue[1], body.spring + spring[0] + spring[1]);
            a[2][2] = body.mass + damped * rubbed + sprung * held;
            b[2] = body.mass * (2.0 * at - at_prev) + damped * (rubbed * at_prev - tissue[0] * prev[0] - tissue[1] * prev[1]) - dt2 * (held * known[2] - spring[0] * known[0] - spring[1] * known[1]);
            let next = solve3(a, b);
            // (what the contact pressed each closed part with: its spring's force on the overlap at the part's middle
            // over the part's area, or the paper's pressure there)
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
            self.read_cycle(dt, fluttered);
            return;
        }
        // (Each mass's stiffness -- its own spring, its contact's and the one between -- and what pushes it at rest: the
        // pressures, less its contact's spring held to the closed part's middle.)
        let k = [spring[0] + contact_spring[0] * alpha[0] + kc, spring[1] + contact_spring[1] * alpha[1] + kc];
        let push = [force[0] - contact_spring[0] * alpha[0] * rest_star[0], force[1] - contact_spring[1] * alpha[1] * rest_star[1]];
        // (the springs' part of each displacement already known: 1 - 2 beta of this step's, beta of the last's)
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
        self.read_cycle(dt, fluttered);
    }

    /// One step as one body with the air (research/VOCALWIND_DEEPER_MODELS.md, 1.10, *The exchange made exact*; the
    /// owner's yes to its design, 20 November 2026: "Yes, proceed"): taken before the air's, from the air as it
    /// stands at the step's start (`air`: PassiveModel::begin_exchange), so that what the folds gain over it the air
    /// loses, to rounding. The glottis's air is carried through its two sections (`Laid::glottal`): the flow in below
    /// is the flow between them and what the lower section's walls displace, the flow out above that flow less what
    /// the upper's do, so that the lower mass's walls take their air from the node below and the upper's from the node
    /// above, and each wall's pressure comes out as 2.4 lays it -- its node's, less the moving air's dynamic pressure
    /// there, the flow's inertia and viscosity as far as the section's middle, and the losses of the joins between.
    /// The folds' momentum, with the squeezed air's mass on them and their part of the edge's momentum (`transfer`),
    /// changes over the step by the forces at its middle:
    ///   the air's pressure: each node's corrected pressure times the change, over the mass's whole move, of the
    ///   volume its walls bound;
    ///   the moving air: what laying the edge again gives the air (GlottisAir::relaid), with the squeezed air's mass
    ///   and the transfer as they change with the masses' places -- one function of the places, its change between
    ///   the middle of the last move and of this one shared between the masses (`shared_between`);
    ///   the joins' losses and the sections' viscous drops, each on its own flow: what the flow into the lower section
    ///   loses out into the trachea pushes the lower mass's walls in, what the flow out of the upper loses into the
    ///   pharynx pushes the upper's out, and half each section's viscous drop pushes its walls, by its flow's way;
    ///   the contact, from its potential (Laid::contact), its change between those two middles over the move; the
    ///   springs on the mean of the two middles (Newmark's average acceleration); the damping on the whole move.
    /// The edge's own step is made here with theirs (`middle_flow`), each loss on the flow it is of, and given to
    /// the air's step as made. The places after are found together, each force above a function of them: by plain
    /// rounds from the move carried on, then Newton's, a mass let meet the other fold only where the squeezed air
    /// cannot stop it short, and a last resort along each mass's own move (below, where each is; a step whose move is
    /// still not found is counted, `unsettled`). What is left is booked, the muscles' work: the folds' numbers
    /// changing under them (their tension with the pitch told, their rest, the chink), on the folds and through them
    /// the air.
    pub fn step_exchange(&mut self, dt: f64, f0: f64, flutter_percent: f64, rest: [f64; 2], chink_cm2: f64, air: &GlottisAir) -> Exchanged {
        let t = self.steps as f64 * dt;
        let flutter_percent = self.flutter_fixed.unwrap_or(flutter_percent);
        let fluttered = f0 + (flutter_percent / FLUTTER_MEASURE) * (f0 / PERCENT) * FLUTTER_HZ.iter().map(|hz| (2.0 * PI * hz * t).sin()).sum::<f64>();
        // (the masses and springs by the pitch told with its flutter, the cords' length and the masses' thickness by
        // the pitch told, as the laid glottis's sections are: `step`'s two pitches of the same note)
        let (mass, spring, contact, coupling) = self.by_tension(self.tension(self.told(fluttered)));
        let (cord, thickness) = self.length_and_thickness(self.tension(self.told(f0)));
        let (x, before, last, middle) = (self.now, self.before, self.moved, self.middle);
        let was = [last[0] / dt, last[1] / dt];
        // (with the wave law, the speed the folds' contact travels at, by the pitch told, and each section's share of a
        // plug laid by its mass's speed over the last step)
        let wave = if self.wave { EXCHANGE_CONTACT_WAVELENGTH_CM * self.told(f0) } else { 0.0 };
        let laid = Laid { cord, thickness, mass, spring, contact, coupling, rest, chink: chink_cm2.max(0.0), inlet: self.statics[INLET_LENGTH], outlet: self.statics[OUTLET_LENGTH], wave, swing: was, escape: self.wave && self.escape };
        // (the glottis's air where it was last laid, by this step's numbers)
        let stood = laid.glottal(middle);
        let kept = self.kept.unwrap_or_else(|| Kept { laid, air: stood, ends: [laid.volumes(x), laid.volumes(before)], flows: [0.0; 2], energy: laid.energy(&stood, was, middle) });
        let (rho, momentum) = (AMBIENT_DENSITY_CGS, air.momentum);
        // (each mass's damping, one fold's, with the share of its length in contact at its place now, as 2.4 lays it:
        // on the whole move of two steps, both folds' is its resistance times the move over one step)
        let apart = self.damping_ratios();
        let r: [f64; 2] = std::array::from_fn(|i| {
            let alpha = part_of(cord, rest[i], x[i])[1] / cord;
            2.0 * (apart[i] + alpha * TRIANGULAR_CLOSED_DAMPING) * (mass[i] * spring[i]).sqrt()
        });
        // (what the folds' momentum was, as the last step laid it: their masses' with the squeezed air's, and their
        // part of the edge's)
        let heavy = |g: &Glottal, m: &[f64; 2]| [BOTH_FOLDS * m[0] + g.added[0], g.added[1], BOTH_FOLDS * m[1] + g.added[2]];
        let weighed = heavy(&kept.air, &kept.laid.mass);
        // (with the escape law the squeezed air laid again passively, from as the last step laid it to as this one
        // does at the same places: what of its mass falls is shed at the speeds held -- that air takes its momentum
        // out by the opening's flank -- and what rises is taken up at the momentum held, joining from rest; its part
        // of the edge's momentum laid again at that momentum and the speeds held. Without it, all of it laid again at
        // the momentum held, as the folds' own masses are, and booked as the muscles' work)
        let (grown, shed, transfer_on) = if laid.escape {
            let (grown, shed) = split([stood.added[0] - kept.air.added[0], stood.added[1] - kept.air.added[1], stood.added[2] - kept.air.added[2]]);
            (grown, shed, stood.transfer)
        } else {
            ([0.0; 3], [0.0; 3], kept.air.transfer)
        };
        let carried_on = [(weighed[0] - shed[0]) * was[0] + (weighed[1] - shed[1]) * was[1] + transfer_on[0] * momentum, (weighed[1] - shed[1]) * was[0] + (weighed[2] - shed[2]) * was[1] + transfer_on[1] * momentum];
        let transfer_was = kept.air.transfer[0] * was[0] + kept.air.transfer[1] * was[1];
        // (both folds' springs on the mean of the two middles: the part of it already known)
        let k = [BOTH_FOLDS * (spring[0] + coupling), BOTH_FOLDS * (spring[1] + coupling), BOTH_FOLDS * coupling];
        let held = [x[0] + middle[0], x[1] + middle[1]];
        let sprung = [HALF * (k[0] * held[0] - k[2] * held[1]), HALF * (k[1] * held[1] - k[2] * held[0])];
        // (the pressure the nodes' own speeds put across the edge, by the last step's flows: 1/2 rho (v_above^2 - v_below^2))
        let heads = HALF * rho * (kept.flows[1] * kept.flows[1] / (air.beside[1] * air.beside[1]) - kept.flows[0] * kept.flows[0] / (air.beside[0] * air.beside[0]));
        let pushed = air.source + heads;
        // Each half of the whole move has its own squeezed air: the sections' areas as its glottis was laid at its
        // middle, and its sections' volumes' slopes over its own move. The air squeezed out as the folds closed
        // over the last move left through the glottis of that move, not through the one this move lays (where they
        // have met, that is the least area the engine holds, and the air they displaced while still apart, sent
        // through it, would push them with a hundred million dPa: found 21 November 2026). So each join's loss and
        // each section's viscous drop is the mean of two, one for each half, each on its own flow. And the air a
        // half's walls displace is in those flows as far as it is a plug there (`Glottal::film`): within the last
        // film between the folds it is squeezed out against its viscosity and the tissue's own yielding, of which the
        // engine has the contact's spring, and a plug's jet from a gap of microns would cushion folds that close
        // along their whole length -- M01's and W02's upper edges rest 4 micrometres apart -- a hundred times harder
        // than folds are measured to meet (their impact stress, kilopascals as recalled of Jiang & Titze 1994,
        // doi:10.1016/S0892-1997(05)80305-4: to be read, research/SOURCES_TO_FETCH.md). The film's law is designed:
        // research/VOCALWIND_DEEPER_MODELS.md, 1.10, "the last film".
        let lossy = |narrow: [f64; 2], long: [f64; 2]| {
            let lost = |k: f64, narrow: f64, wide: f64| (1.0 - k) * HALF * rho * (1.0 / (narrow * narrow) - 1.0 / (wide * wide)).max(0.0);
            // (the sections' viscous resistance; and the losses out into the trachea, between the sections up and
            // down, and out into the pharynx)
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
            flow: f64,
            ends: [f64; 2],
            drop: f64,
            lost: f64,
            transfer: f64,
            leftover: [f64; 2],
            half: [f64; 2],
            weight: [f64; 2],
            work: f64,
            scale: [f64; 2],
            pressed: [f64; 2],
            cushioned: [f64; 2],
        }
        // One round: the forces at a move, and the move the two masses' system then gives -- with what that move
        // leaves the system unmet by, which is nothing where the move is the step's.
        let round = |moved: [f64; 2]| -> ([f64; 2], Found) {
            let next = [x[0] + moved[0], x[1] + moved[1]];
            let place = [x[0] + MIDDLE_OF_A_STEP * moved[0], x[1] + MIDDLE_OF_A_STEP * moved[1]];
            let whole = [moved[0] + last[0], moved[1] + last[1]];
            let half = [MIDDLE_OF_A_STEP * whole[0], MIDDLE_OF_A_STEP * whole[1]];
            let v = [moved[0] / dt, moved[1] / dt];
            let g = laid.glottal(place);
            let [below, above] = air.corrected(g.light);
            // the edge's own step: the flow between the sections at its middle, each half's losses on its own flows
            let transfer = g.transfer[0] * v[0] + g.transfer[1] * v[1];
            let mean_transfer = HALF * (transfer + transfer_was);
            let (inertia, flow_was) = (2.0 / (g.light * dt), g.light * momentum);
            let sections: [f64; 2] = std::array::from_fn(|i| g.film[i] * laid.volume_between(i, |at| laid.section(i, at), x[i], next[i], moved[i]));
            // (each half's: its sections' slopes, their resistance and the joins' losses, and the rates its walls
            // displace at, at the masses' mean speeds)
            let halves = [(sections_was, lossy_was), (sections, lossy(g.narrow, thickness))].map(|(slope, (resist, c))| (slope, resist, c, [slope[0] * half[0] / dt, slope[1] * half[1] / dt]));
            let mut losses = [Loss { c: 0.0, with: 0.0, up: true }; 8];
            let (mut lin, mut drive) = (inertia, -(above - below) - pushed - inertia * (mean_transfer - flow_was));
            for (h, (_, resist, c, rate)) in halves.iter().enumerate() {
                losses[4 * h] = Loss { c: HALF * c[0], with: rate[0], up: false };
                losses[4 * h + 1] = Loss { c: HALF * c[1], with: 0.0, up: true };
                losses[4 * h + 2] = Loss { c: HALF * c[2], with: 0.0, up: false };
                losses[4 * h + 3] = Loss { c: HALF * c[3], with: -rate[1], up: true };
                lin += HALF * (resist[0] + resist[1]);
                drive += A_QUARTER * (resist[1] * rate[1] - resist[0] * rate[0]);
            }
            let y = middle_flow(lin, &losses, drive);
            // (each half's flows -- into the lower section, along it, between the two, along the upper, out of it --
            // its drops on them and each drop's slope by its flow; then the edge's whole drop, what is lost, and
            // what pushes each mass's walls)
            let square = |q: f64| q * q.abs();
            let (mut drop, mut lost_all, mut ends, mut react) = (0.0, 0.0, [0.0; 2], [0.0; 2]);
            let (mut answering, mut lower, mut upper, mut steep) = (inertia, 0.0, 0.0, [0.0; 2]);
            for (slope, resist, c, rate) in &halves {
                let flows = [y + rate[0], y + HALF * rate[0], y, y - HALF * rate[1], y - rate[1]];
                let drops = [if flows[0] < 0.0 { c[0] * square(flows[0]) } else { 0.0 }, resist[0] * flows[1], if y > 0.0 { c[1] * square(y) } else { c[2] * square(y) }, resist[1] * flows[3], if flows[4] > 0.0 { c[3] * square(flows[4]) } else { 0.0 }];
                let slopes = [if flows[0] < 0.0 { 2.0 * c[0] * flows[0].abs() } else { 0.0 }, resist[0], 2.0 * if y > 0.0 { c[1] } else { c[2] } * y.abs(), resist[1], if flows[4] > 0.0 { 2.0 * c[3] * flows[4].abs() } else { 0.0 }];
                drop += HALF * drops.iter().sum::<f64>();
                lost_all += HALF * (0..5).map(|j| drops[j] * flows[j]).sum::<f64>();
                ends = [ends[0] + HALF * flows[0], ends[1] + HALF * flows[4]];
                react = [react[0] - HALF * (drops[0] + HALF * drops[1]) * slope[0], react[1] + HALF * (drops[4] + HALF * drops[3]) * slope[1]];
                answering += HALF * slopes.iter().sum::<f64>();
                lower += HALF * (slopes[0] + HALF * slopes[1]) * slope[0];
                upper += HALF * (HALF * slopes[3] + slopes[4]) * slope[1];
                steep = [steep[0] + HALF * slope[0] * slope[0] * (slopes[0] + A_QUARTER * slopes[1]), steep[1] + HALF * slope[1] * slope[1] * (slopes[4] + A_QUARTER * slopes[3])];
            }
            let centred = y + mean_transfer;
            let after = (2.0 * centred - flow_was) / g.light;
            // the forces on the two coordinates, both folds' together
            let walls: [f64; 2] = std::array::from_fn(|i| laid.volume_between(i, |at| laid.walls(i, at), before[i], next[i], whole[i]));
            let carried = |at: [f64; 2]| {
                let g = laid.glottal(at);
                -air.relaid(g.light) + HALF * (g.added[0] * was[0] * v[0] + g.added[1] * (was[0] * v[1] + was[1] * v[0]) + g.added[2] * was[1] * v[1]) + HALF * (g.transfer[0] * (after * was[0] + momentum * v[0]) + g.transfer[1] * (after * was[1] + momentum * v[1]))
            };
            let moving = shared_between(carried, middle, place, half);
            let touch: [f64; 2] = std::array::from_fn(|i| laid.contact_between(i, middle[i], place[i], half[i]));
            let aired = [below * walls[0] + moving[0] + react[0], above * walls[1] + moving[1] + react[1]];
            let push = [aired[0] - BOTH_FOLDS * touch[0], aired[1] - BOTH_FOLDS * touch[1]];
            // the two masses' system: their momentum with the squeezed air's mass, their springs' part of this move
            // and their damping on it
            let m = heavy(&g, &mass);
            // (and the squeezed air's own damping of the walls, in the system and not in the push alone: each drop's
            // slope by its flow -- the sections' viscous resistance, twice a join's loss over its flow -- as the walls'
            // speeds move the flows, the flow between the sections answering them through the edge's equation. Where
            // the folds are nearly shut it outweighs their inertia over a step tenfold, and a push taken at the last
            // round's speeds then never settles)
            let squeezed = [HALF * (steep[0] - lower * lower / answering), HALF * lower * upper / answering, HALF * (steep[1] - upper * upper / answering)];
            let (a, b, d) = (m[0] / dt + HALF * HALF * dt * k[0] + r[0] + squeezed[0], m[1] / dt - HALF * HALF * dt * k[2] + squeezed[1], m[2] / dt + HALF * HALF * dt * k[1] + r[1] + squeezed[2]);
            let mut det = a * d - b * b;
            if det.abs() < TRIANGULAR_EPSILON {
                det = TRIANGULAR_EPSILON;
            }
            let e = carried_on[0] - g.transfer[0] * after - dt * sprung[0] - r[0] * last[0] + dt * push[0] + squeezed[0] * moved[0] + squeezed[1] * moved[1];
            let f = carried_on[1] - g.transfer[1] * after - dt * sprung[1] - r[1] * last[1] + dt * push[1] + squeezed[1] * moved[0] + squeezed[2] * moved[1];
            let solved = [(e * d - b * f) / det, (a * f - e * b) / det];
            let leftover = [a * moved[0] + b * moved[1] - e, b * moved[0] + d * moved[1] - f];
            let work = push[0].abs() * half[0].abs() + push[1].abs() * half[1].abs();
            // (the size of each mass's equation's own terms, against which what a move leaves unmet is held)
            let scale = [a.abs() * moved[0].abs() + b.abs() * moved[1].abs() + e.abs(), b.abs() * moved[0].abs() + d.abs() * moved[1].abs() + f.abs()];
            // (the air's push on each mass's walls over their area: the walls' slope holds the wedge's, never nothing)
            let pressed = [aired[0] / walls[0], aired[1] / walls[1]];
            let cushioned = [(moving[0] + react[0]) / walls[0], (moving[1] + react[1]) / walls[1]];
            (solved, Found { next, place, laid: g, pressures: [below, above], edge: [centred, after], flow: y, ends, drop, lost: lost_all, transfer, leftover, half, weight: [m[0], m[2]], work, scale, pressed, cushioned })
        };
        // The step's move, found: from the last move carried on, plain rounds while each brings it nearer by half at
        // the least (the masses' inertia over a step is some ten thousand times most forces' slope, and a round then
        // brings it that many times nearer); where they slow or their count is spent -- pressed folds parting by
        // under a micron, the air squeezed from between them resisting by a law steep in the gap -- Newton's on what
        // the system is left unmet by, its slopes taken across EXCHANGE_NEWTON_STEP of the move, the whole of its
        // step taken or the half, the quarter ... that leaves less unmet.
        let settle = |from: [f64; 2], spent: u32| -> ([f64; 2], Found, u32) {
            let (mut moved, mut rounds, mut reach) = (from, spent + 1, f64::INFINITY);
            let (mut solved, mut found) = round(moved);
            loop {
                let within = |share: f64| (0..2).all(|i| (solved[i] - moved[i]).abs() <= share * (solved[i].abs() + moved[i].abs()) + EXCHANGE_SETTLED_CM);
                let step = (solved[0] - moved[0]).abs().max((solved[1] - moved[1]).abs());
                // (the move stands: two rounds agree; or they have come to rounding's floor, a round bringing it no nearer
                // and what the two differ by worth, at the masses' mean speeds, under EXCHANGE_FLOOR_ERG and
                // EXCHANGE_FLOOR of the forces' own work over the move -- the moving air's push is the change of its
                // energy over the move, and that energy is held to its own last places)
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
        // (a move meets the masses' system where what it leaves each mass's equation unmet by is under EXCHANGE_FLOOR
        // of that equation's own terms)
        let met = |f: &Found| (0..2).all(|i| f.leftover[i].abs() <= EXCHANGE_FLOOR * f.scale[i]);
        // The resort, where rounds do not find the move: each mass's own equation along its own move, the other's
        // held. Where a mass's middle crosses the place the folds meet, the squeezed air's resistance climbs by
        // hundreds of times across a tenth of a micron: Newton's, which takes the half and the quarter of its step by
        // what is left unmet, stands beside that cliff at the least it finds, and a plain round begun on the cliff
        // walks off it. So its two sides are looked for from the move as it stands, by steps doubled from
        // EXCHANGE_SCAN_CM, and the move found between them by halving; each mass in turn, EXCHANGE_TURNS times or
        // until the move meets the system, and the move is taken as the halving left it.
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
                    // (the equation rises with the move where the masses' inertia rules it: the other side is looked
                    // for that way first)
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
                    // (of the two sides, the one that leaves the less unmet)
                    moved[i] = if unmet(same, moved).leftover[i].abs() < unmet(other, moved).leftover[i].abs() { same } else { other };
                }
                found = round(moved).1;
            }
            (moved, found)
        };
        // A mass meets the other fold only where the air squeezed out from between them cannot stop it short. Where
        // this move would bring one to meet -- its swing at or past where the folds touch, from short of it -- the
        // forces are asked at a move that leaves them EXCHANGE_GRAZE_CM apart, where the squeezed air resists as much
        // as it can: if the mass's own equation would there have it move less far, the air stops it, and its move is
        // found between that one and none at all (halving, the other mass's held), then the other's by the resort.
        // Parallel faces closing at speed squeeze their air out through a gap closing to nothing, and the move that
        // takes them through is one the air's own drops, taken at the least area, leave no answer to at the next.
        let mut grazed = false;
        for i in 0..2 {
            let meets = -rest[i];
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
        let Found { next, place, laid: g, pressures: [below, above], edge: [centred, after], flow, ends: flows, drop, lost: lost_all, transfer, leftover, pressed, cushioned, .. } = found;
        self.pressed = [self.pressed[0].max(pressed[0]), self.pressed[1].max(pressed[1])];
        self.cushioned = [self.cushioned[0].max(cushioned[0]), self.cushioned[1].max(cushioned[1])];
        let whole = [moved[0] + last[0], moved[1] + last[1]];
        let v = [moved[0] / dt, moved[1] / dt];
        // the books. What their damping took; the muscles' work on the folds (their masses, the squeezed air's and
        // the transfer changed where the folds stood, their springs and contact too) and through them on the air
        // (the volumes the walls bound and the edge's inertance, changed where the folds stood); their energy now;
        // what the air gave them, all told
        let lost = (r[0] * whole[0] * whole[0] + r[1] * whole[1] * whole[1]) / (2.0 * dt);
        let (now, then) = (heavy(&stood, &mass), weighed);
        let mixed = |m: [f64; 3], a: [f64; 2], b: [f64; 2]| m[0] * a[0] * b[0] + m[1] * (a[0] * b[1] + a[1] * b[0]) + m[2] * a[1] * b[1];
        let relaid = [stood.transfer[0] - kept.air.transfer[0], stood.transfer[1] - kept.air.transfer[1]];
        // (with the escape law, the folds' own masses laid again are the muscles'; what the squeezed air shed at the
        // speeds held, what it cost to take up at the momentum held, and its part of the edge's momentum laid again --
        // the product of that change and the edge's over the step -- are what escaped)
        let (reweighed, escaped) = if laid.escape {
            let folds = [BOTH_FOLDS * (mass[0] - kept.laid.mass[0]), 0.0, BOTH_FOLDS * (mass[1] - kept.laid.mass[1])];
            (HALF * mixed(folds, was, v), HALF * (mixed(shed, was, was) + mixed(grown, was, v) + (relaid[0] * was[0] + relaid[1] * was[1]) * (after - momentum)))
        } else {
            (HALF * mixed([now[0] - then[0], now[1] - then[1], now[2] - then[2]], was, v) + HALF * (relaid[0] * (after * was[0] + momentum * v[0]) + relaid[1] * (after * was[1] + momentum * v[1])), 0.0)
        };
        let onto_folds = -reweighed + BOTH_FOLDS * (laid.stored(middle) - kept.laid.stored(middle));
        let stood_at = laid.volumes(before);
        let onto_air = -HALF * (below * (stood_at[0] - kept.ends[1][0]) + above * (stood_at[1] - kept.ends[1][1])) + air.relaid(stood.light);
        let energy = laid.energy(&g, v, place);
        let given = energy - kept.energy + lost + escaped - onto_folds;
        let residual = HALF * (leftover[0] * whole[0] + leftover[1] * whole[1]) / dt;
        // (the edge's losses and sources, the air's side of them -- on its centred flow -- and all of them: each loss
        // on its own flow, the sources on the flow between the sections)
        let edge = GlottisStep { centred, momentum: after, lost: dt * centred * drop, supplied: -dt * pushed * centred };
        let beyond = [dt * lost_all - edge.lost, -dt * pushed * flow - edge.supplied];
        let ends = laid.volumes(next);
        let sunk = [ends[0] - kept.ends[0][0] - transfer * dt, ends[1] - kept.ends[0][1] + transfer * dt];
        self.kept = Some(Kept { laid, air: g, ends: [ends, kept.ends[0]], flows, energy });
        (self.before, self.now, self.moved, self.middle) = (x, next, moved, place);
        self.steps += 1;
        self.read_cycle(dt, fluttered);
        let mut parts = Parts::default();
        for i in 0..2 {
            [parts.open_length[i], parts.contact_length[i], parts.mean_open_width[i], parts.mean_contact_z[i]] = part_of(cord, rest[i], place[i]);
        }
        let geometry = Geometry { lengths: thickness, areas: [laid.area(0, place[0]).0, laid.area(1, place[1]).0], cord_length: cord, parts };
        Exchanged { geometry, sunk, edge, energy, lost, muscles: [onto_folds, onto_air], given, residual, beyond, rounds, escaped }
    }
}

/// A symmetric two-by-two matrix (its first diagonal, its off-diagonal, its second diagonal) split into what of it
/// grows and what shrinks: two matrices with no negative eigenvalue, the first less the second the whole -- by its
/// eigenvalues, the larger's direction in the first where they differ in sign.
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

/// Where in its step a centred stepping takes what it takes between two instants (its middle), and Newmark's beta for
/// his average acceleration, the share of each of the next and the last displacement in the springs' mean (Newmark
/// 1959; the rule that adds no damping of its own at any step).
pub const MIDDLE_OF_A_STEP: f64 = 0.5;
const NEWMARK_BETA: f64 = 0.25;

#[cfg(test)]
mod tests {
    use super::*;

    /// The law from measured larynges, for the rules' man: his folds' length is bounded by his strain (the paper's
    /// 0.85 to 1.45 of rest with the thyroarytenoid at a quarter and the lateral cricoarytenoid at a half); his cover's
    /// mass hardly changes over it where its springs rise many times; its lowest own frequency rises with the strain
    /// and is read back from the pitch; and a woman's folds, 1.0 cm to his 1.6, have her thickness and depths.
    #[test]
    fn the_law_from_measured_larynges_bounds_the_folds() {
        let law = MeasuredLaw::on_a_still_body(1.0);
        let (least, most) = law.strains();
        assert!((least + 0.15).abs() < 1e-12 && (most - 0.45).abs() < 1e-12, "the strains {least} to {most}");
        let (slack, taut) = (law.cover(least), law.cover(most));
        assert!((slack.length - 1.6 * 0.85).abs() < 1e-12 && (taut.length - 1.6 * 1.45).abs() < 1e-12);
        let whole = |c: &Cover| c.mass[0] + c.mass[1];
        assert!((whole(&taut) / whole(&slack) - 1.0).abs() < 0.2, "its mass {} to {} g", whole(&slack), whole(&taut));
        assert!(taut.spring[0] > 20.0 * slack.spring[0], "its lower spring {} to {} dyn/cm", slack.spring[0], taut.spring[0]);
        // (the spring between them is the shear's alone: it moves with the cover's shape, some three times over the
        // range, where the masses' own springs move with the fibres' stress, hundreds of times)
        assert!(slack.coupling > 0.0 && taut.coupling / slack.coupling < 5.0 && taut.spring[0] / slack.spring[0] > 10.0 * taut.coupling / slack.coupling, "the spring between them: {} to {}", slack.coupling, taut.coupling);
        // (With the mucosa's exponential part begun at a strain of 0.35, as the paper's Table I prints it and the
        // owner reads it, 21 November 2026: 54 to 691 Hz. Taken as -0.35 until then it reached from 110 Hz.)
        let (low, high) = law.reach();
        assert!(low > 50.0 && low < 60.0 && high > 650.0 && high < 720.0, "it reaches {low} to {high} Hz");
        for hz in [150.0, 220.0, 440.0] {
            let back = law.cover(law.strain_for(hz)).lowest_hz();
            assert!((back / hz - 1.0).abs() < 1e-3, "{hz} Hz read back as {back}");
        }
        assert_eq!(law.strain_for(10.0), least, "held at its least strain under its reach");
        let woman = MeasuredLaw::on_a_still_body(1.0 / 1.6);
        assert!((woman.rest_length - 1.0).abs() < 1e-12 && (woman.rest_thickness - 0.20).abs() < 1e-12 && (woman.mucosa_depth - 0.15).abs() < 1e-12 && (woman.ligament_depth - 0.15).abs() < 1e-12);
        assert!(woman.reach().0 > low, "her folds begin higher: {} Hz", woman.reach().0);
    }

    /// The body under the cover, for the rules' man at the paper's speaking setting (the cricothyroid 0.2, the
    /// thyroarytenoid 0.25, the lateral cricoarytenoid 0.5: a strain of -0.03): its depth the paper's eq. 60, its mass
    /// its eq. 50, its spring its eq. 49 with the muscle's stress, active and passive, and the ligament's lateral
    /// half's (53, 51) -- each worked here by hand from the paper's constants; the three masses' own frequencies in
    /// their order, the lowest under the cover's own on a body held still; and a woman's muscle 0.3 cm deep.
    #[test]
    fn the_body_under_the_cover_is_the_papers() {
        let law = MeasuredLaw::for_size(1.0);
        assert!(law.body && (law.muscle_depth - 0.4).abs() < 1e-12);
        let strain: f64 = 0.2 * (3.0 * 0.2 - 0.25) - 0.2 * 0.5;
        assert!((strain + 0.03).abs() < 1e-12);
        let body = law.body_at(strain);
        let (length, thickness, depth) = (1.6 * 0.97, 0.3 / (1.0 - 0.8 * 0.03), (0.25 * 0.4 + 0.5 * 0.2) / (1.0 - 0.2 * 0.03));
        assert!((body.mass - 1.04 * length * thickness * depth).abs() < 1e-12, "its mass {} g", body.mass);
        // (the muscle's stress, kPa: a quarter of 105 by 1 - 1.07 (strain - 0.4)^2, and its passive stress, which
        // past -0.05 has its exponential part; the ligament's, linear under no strain)
        let past = 6.5 * (strain + 0.05);
        let muscle = 0.25 * 105.0 * (1.0 - 1.07 * (strain - 0.4) * (strain - 0.4)) + 2.0 * (strain + 0.5) + 1.5 * (past.exp() - past - 1.0);
        let ligament = 0.8 * (strain + 0.5);
        let stress = 1.0e4 * (0.5 * ligament * 0.2 + muscle * 0.4) / depth;
        let spring = 2.0 * 1.0e4 * length * thickness / depth + PI * PI * stress * (depth / length) * thickness;
        assert!((body.spring / spring - 1.0).abs() < 1e-12, "its spring {} dyn/cm, by hand {spring}", body.spring);
        let [first, second, third] = modes(&law.cover(strain), &body);
        assert!(first < second && second < third && first < law.cover(strain).lowest_hz(), "its modes {first}, {second} and {third} Hz");
        assert!((law.lowest_hz_at(strain) - first).abs() < 1e-12);
        // (the three's lowest read back from the pitch, as the cover's is)
        let hz = 0.5 * (law.reach().0 + law.reach().1);
        assert!((law.lowest_hz_at(law.strain_for(hz)) / hz - 1.0).abs() < 1e-3);
        assert!((MeasuredLaw::for_size(1.0 / 1.6).muscle_depth - 0.3).abs() < 1e-12);
    }

    /// The cover as measured on human covers (covertissue=measured): slack at or under its rest length and stiffening
    /// steeply stretched, its modulus at rest the six covers' mean; with it the rules' man's lowest own frequency at
    /// rest is a man's speaking pitch, his body moving with his cover (the paper's own account of its model: its first
    /// mode from some 100 Hz, its second about twice it), where the table's row read with a second strain of 0.35
    /// leaves the cover on a body all but still at half that pitch; and a woman's begins higher.
    #[test]
    fn the_cover_as_measured_sings_a_speaking_pitch_on_its_body() {
        // (its stress on the section as it stands, by hand at a strain of 0.1: 2 mu / alpha (lambda^14 - lambda^-8.5) lambda)
        let by_hand = 1.0e4 * (2.0 * 100.0 / 15.0) * (1.1f64.powi(14) - 1.1f64.powf(-8.5)) * 1.1;
        assert!((measured_cover_stress(0.1) / by_hand - 1.0).abs() < 1e-12 && measured_cover_stress(0.0) == 0.0 && measured_cover_stress(-0.1) == 0.0);
        // (its modulus at rest: the stress over a small strain)
        let small = 1e-6;
        assert!((measured_cover_stress(small) / small / (1.0e4 * LAW_COVER_MODULUS_KPA) - 1.0).abs() < 1e-4);
        let mut table = MeasuredLaw::for_size(1.0);
        let mut measured = MeasuredLaw { cover_measured: true, ..table.clone() };
        measured.tabulate();
        table.tabulate();
        // (the paper's speaking setting: the cricothyroid 0.2, a strain of -0.03)
        let strain = -0.03;
        let shape = |law: &MeasuredLaw| {
            // (how far the body moves with the cover in the lowest mode: the body's own swing over the cover's, from
            // the three masses' equations at that mode's frequency, the cover's two taken together)
            let (cover, body) = (law.cover(strain), law.body_at(strain));
            let w2 = (2.0 * PI * modes(&cover, &body)[0]).powi(2);
            let (k, m) = (cover.spring[0] + cover.spring[1], cover.mass[0] + cover.mass[1]);
            (k - m * w2) / k
        };
        // (its second mode its two masses rocking, the body still: across its fibres the cover is soft, and at rest
        // that mode stands within a fifth or so of its first)
        let (own, rocking) = (modes(&measured.cover(strain), &measured.body_at(strain))[0], modes(&measured.cover(strain), &measured.body_at(strain))[1]);
        assert!(own > 100.0 && own < 140.0, "its lowest own frequency at rest, {own} Hz");
        assert!(rocking / own > 1.3 && rocking / own < 1.8, "its masses rock at {rocking} Hz, its first mode {own}");
        // (the cover's moduli across its fibres: pressed, the measured modulus over its depth; rocked, that modulus's shear)
        let c = measured.cover(strain);
        let (thick, deep) = (c.thickness[0] + c.thickness[1], (measured.mucosa_depth + LAW_LIGAMENT_SHARE * measured.ligament_depth) / (1.0 + LAW_DEPTH_STRAIN * strain));
        let pressed = DYN_CM2_PER_PA * LAW_COVER_TRANSVERSE_MODULUS_PA * c.length * thick / deep;
        // (its fibres' term: the ligament's half's stress -- the cover's own none, slack -- and each one's shear along its fibres)
        let along = DYN_CM2_PER_PA * (LAW_COVER_SHEAR_ALONG_PA * measured.mucosa_depth + LAW_LIGAMENT_SHARE * LAW_LIGAMENT_SHEAR_ALONG_PA * measured.ligament_depth);
        let strung = PI * PI * (LAW_LIGAMENT_SHARE * passive_stress(&LAW_LIGAMENT, strain) * measured.ligament_depth + along) / c.length * thick;
        assert!(((c.spring[0] + c.spring[1]) / (pressed + strung) - 1.0).abs() < 1e-9 && c.strung == [0.0; 2], "its springs to the body {} dyn/cm, by hand {}", c.spring[0] + c.spring[1], pressed + strung);
        let rocked = DYN_CM2_PER_PA * LAW_COVER_TRANSVERSE_MODULUS_PA / (MODULUS_PER_SHEAR * (1.0 + LAW_COVER_TRANSVERSE_POISSON));
        let (share, split) = (c.thickness[0] / thick, c.thickness[0] * c.thickness[1] / (thick * thick));
        assert!((share - (1.0 + measured.ta) / LAW_NODAL_SHARE).abs() < 1e-12);
        let between = (HALF * rocked * (c.length * deep / thick) / (A_THIRD - split) - pressed) * split;
        assert!((c.coupling / between - 1.0).abs() < 1e-9 && c.coupling > 0.0 && c.coupling < 0.2 * (c.spring[0] + c.spring[1]), "the spring between its masses {} dyn/cm, by hand {between}", c.coupling);
        assert!(shape(&measured) > 0.4, "its body moves with its cover: {} of its swing", shape(&measured));
        let read = modes(&table.cover(strain), &table.body_at(strain))[0];
        assert!(read < 0.5 * own && shape(&table) < 0.15, "the table's row: {read} Hz, its body {} of its cover's swing", shape(&table));
        // (its reach a man's, chest to the top of his falsetto; a woman's folds begin higher)
        let (low, high) = measured.reach();
        assert!(low > 100.0 && low < 140.0 && high > 400.0, "it reaches {low} to {high} Hz");
        let mut woman = MeasuredLaw { cover_measured: true, ..MeasuredLaw::for_size(1.0 / 1.6) };
        woman.tabulate();
        assert!(woman.reach().0 > 1.3 * low && woman.reach().1 > 1.3 * high, "a woman's {:?}", woman.reach());
    }

    /// The cover's fibres strung between the cartilages (MeasuredLaw::strung_to_wall): each mass's whole stiffness as
    /// it was, its fibres' part to the wall; slack, the folds near what the paper's lumping has them; stretched, the cover's
    /// two modes -- its masses together and rocking -- within a few hundredths of each other where the paper's
    /// lumping leaves the rocking one at more than twice the pitch's, and the pitch read off the mode the cover moves
    /// in, which is no longer the lowest once the cover's own string passes its body's.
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
        // (slack: the cover's fibres bear nothing but their shear along them, and the two lumpings' modes stand near
        // one another's)
        let slack = -0.1;
        let (a, b) = (modes(&hung.cover(slack), &hung.body_at(slack)), modes(&strung.cover(slack), &strung.body_at(slack)));
        assert!((0..3).all(|k| (b[k] / a[k] - 1.0).abs() < 0.2), "slack: {a:?} hung, {b:?} strung");
        assert!((cover_mode(&strung.cover(slack), &strung.body_at(slack)) - b[0]).abs() < 1e-9, "slack, the cover's mode is the lowest");
        // (stretched: hung on its body the cover's masses rock at more than twice the pitch's mode; strung to the
        // wall, within a few hundredths of the mode they move together in, which is not the lowest)
        let taut = 0.3;
        let a = modes(&hung.cover(taut), &hung.body_at(taut));
        assert!(a[1] / a[0] > 2.0, "hung, stretched: its modes {a:?}");
        let (cover, body) = (strung.cover(taut), strung.body_at(taut));
        let (b, together) = (modes(&cover, &body), cover_mode(&cover, &body));
        assert!(b.iter().any(|hz| (hz - together).abs() < 1e-9) && together > 1.3 * b[0], "strung, stretched: the cover's mode {together} Hz of {b:?}");
        assert!(b.iter().any(|hz| *hz > together && hz / together < 1.06), "its masses rock within a few hundredths of it: {b:?}");
        // (its tables rise, and reach a man's whole voice)
        let (low, high) = strung.reach();
        assert!(low > 100.0 && low < 140.0 && high > 1000.0, "strung, it reaches {low} to {high} Hz");
        for hz in [120.0, 200.0, 500.0, 900.0] {
            let strain = strung.strain_for(hz);
            assert!(strain > strung.strains().0 - 1e-12 && strain < strung.strains().1 + 1e-12);
        }
        // (the masses take it: the fibres' springs to the wall, none where they hang on the body)
        let m = Masses { centred: true, measured: Some(strung.clone()), ..Masses::default() };
        let q = m.tension(300.0);
        assert!(m.strung_by_tension(q).0.iter().all(|k| *k > 0.0));
        let m = Masses { centred: true, measured: Some(hung.clone()), ..Masses::default() };
        assert_eq!(m.strung_by_tension(m.tension(300.0)), ([0.0; 2], 0.0));
    }

    /// Each note's muscles (`Muscles`; MeasuredLaw::lay_muscles, at_note, posture; Masses::rested): the table read
    /// between its rows and its registers; the law's strain for a pitch read at the note's own thyroarytenoid
    /// activity, within what the cricothyroid reaches; the folds' rest laid by the paper's two rules in the place of
    /// the speaker's modal shape's, what the controls ask beyond that shape added to it; and with no table the law as
    /// it was.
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
        // (the paper's two rules: touching at half the lateral cricoarytenoid's activity and rectangular at a third
        // of the thyroarytenoid's; at rest a quarter of the folds' length apart, narrowing upward by 0.05 of their
        // thickness; pressed and widening upward by 0.1 of it with both muscles at work)
        let mut law = MeasuredLaw::for_size(1.0).with_the_cover_as_measured().strung_between_the_cartilages();
        let thickness = 0.3;
        let rectangular = law.posture(1.0 / 3.0, 0.5, thickness);
        assert!(rectangular[1] == 0.0 && rectangular[0].abs() < 1e-15, "touching and rectangular: {rectangular:?}");
        let slack = law.posture(0.0, 0.0, thickness);
        assert!((slack[1] - 0.25 * law.rest_length).abs() < 1e-15 && (slack[0] - slack[1] - 0.05 * thickness).abs() < 1e-15, "at rest {slack:?}");
        let bulged = law.posture(1.0, 0.6, thickness);
        assert!(bulged[1] < 0.0 && (bulged[0] - bulged[1] + 0.1 * thickness).abs() < 1e-15, "pressed {bulged:?}");
        // (no table: the law as it was, whatever pitch is asked)
        for register in [0.0, 0.4, 1.0] {
            let (strain, ta) = law.at_register(300.0, register);
            assert_eq!(law.at_note(123.0, 300.0, register), (strain, ta, law.lc));
        }
        let m = Masses { centred: true, measured: Some(law.clone()), modal_rest: [0.0074, 0.0067], asked_hz: 220.0, ..Masses::default() };
        assert_eq!(m.rested([0.01, 0.02]), [0.01, 0.02], "no muscles laid: the controls' own rest");
        // (the table laid: each note's two activities its own, its strain within the cricothyroid's reach there and,
        // inside it, the one at which the cover's mode is the pitch told)
        law.lay_muscles(muscles.clone());
        for (asked, register) in [(160.0, 0.0), (220.0, 1.0), (200.0, 0.5)] {
            let [ta, lc] = muscles.at(asked, register);
            let (strain, got_ta, got_lc) = law.at_note(asked, asked, register);
            assert_eq!((got_ta, got_lc), (ta, lc));
            let (least, most) = (law.strain_of(0.0, ta, lc), law.strain_of(1.0, ta, lc));
            assert!(strain >= least && strain <= most, "{asked} Hz: a strain of {strain} within {least} to {most}");
            if strain > least && strain < most {
                let back = law.lowest_hz_with(strain, ta);
                assert!((back / asked - 1.0).abs() < 0.03, "{asked} Hz at a register of {register} read back as {back}");
            }
        }
        // (and the masses rest where the law's posture has them, a breathy line's gap or a consonant's opening added)
        let m = Masses { centred: true, measured: Some(law.clone()), modal_rest: [0.0074, 0.0067], asked_hz: 220.0, ..Masses::default() };
        let [ta, lc] = muscles.at(220.0, 0.0);
        let strain = law.at_note(220.0, m.pitch_at(m.tension(220.0)), 0.0).0;
        let laid = law.posture(ta, lc, law.rest_thickness / (1.0 + LAW_THICKNESS_STRAIN * strain));
        let (modal, opened) = (m.rested([0.0074, 0.0067]), m.rested([0.0574, 0.0567]));
        assert!((0..2).all(|i| (modal[i] - laid[i]).abs() < 1e-15 && (opened[i] - laid[i] - 0.05).abs() < 1e-15), "in the modal shape {modal:?}, opened {opened:?}; the law's posture {laid:?}");
    }

    /// The upper margin's wave carried off (`margin_radiates`): the cover's plate held at its upper edge, from the
    /// wall, by the resistance a shear wave meets on the cover's section. Driven from below at a speaking pitch, the
    /// folds apart, its upper mass then swings later behind its lower than on a plate that ends at its margin;
    /// unforced it dies away and gains nothing; and the law's masses and springs are as they were.
    #[test]
    fn the_upper_margin_s_wave_is_carried_off() {
        let free = MeasuredLaw::for_size(1.0).with_the_cover_as_measured().strung_between_the_cartilages();
        let radiating = free.clone().with_the_margin_radiating();
        let (strain, ta) = (0.05, free.ta);
        let (a, b) = (free.cover_with(strain, ta, 1.0), radiating.cover_with(strain, ta, 1.0));
        let depth = (free.mucosa_depth + LAW_LIGAMENT_SHARE * free.ligament_depth) / (1.0 + LAW_DEPTH_STRAIN * strain);
        let shear = DYN_CM2_PER_PA * LAW_COVER_TRANSVERSE_MODULUS_PA / (MODULUS_PER_SHEAR * (1.0 + LAW_COVER_TRANSVERSE_POISSON));
        assert_eq!(a.radiated, 0.0);
        assert!((b.radiated - (LAW_TISSUE_DENSITY * shear).sqrt() * b.length * depth).abs() < 1e-9 && b.radiated > 50.0 && b.radiated < 100.0, "its resistance {} g/s", b.radiated);
        assert_eq!((a.mass, a.spring, a.strung, a.coupling), (b.mass, b.spring, b.strung, b.coupling));
        // (a pressure swinging at 150 Hz on the lower mass's face alone; each mass's phase over the last tenth of a
        // second, fifteen cycles, by its sums against the pressure's sine and cosine)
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
        // (31 and 63 degrees as laid)
        assert!(carried > plate + 20.0 && carried < 90.0, "the upper mass behind the lower: {plate} degrees on the plate, {carried} with its wave carried off");
        // (set swinging together and left alone, the folds apart: the mode that outlasts the others dies away at a
        // damping ratio within what folds are measured at, 0.1 to 0.2 -- its lower mass's peaks from the third to the
        // sixth; 0.11 on the plate and 0.19 with its wave carried off, as laid)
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
        assert!(plate > 0.09 && plate < 0.13 && carried > 0.16 && carried < 0.2, "the lasting mode's damping ratio: {plate} on the plate, {carried} with its wave carried off");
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

    /// The register is the thyroarytenoid's (MeasuredLaw::at_register): at a share of 0 the law as laid, to the bit;
    /// at 1 the muscle slack -- the body its ligament's half alone, half as deep, the nodal point at a third of the
    /// thickness -- and every share between its own activity, the strain for a pitch read between the tables about
    /// it; a pitch low in a man's overlap, which his muscle carries in chest, falsetto reaches at a greater strain,
    /// the folds longer; and thinner by the register's own thinning besides, laid from a measured fold's thickness
    /// in chest and in head voice.
    #[test]
    fn the_register_slackens_the_thyroarytenoid() {
        let mut law = MeasuredLaw { cover_measured: true, ..MeasuredLaw::for_size(1.0) };
        law.tabulate();
        assert_eq!(law.thinned_at_register(1.0), 1.0, "none until laid");
        // (one soprano's medial thickness, chest and head: voices/measured-singing.json register.thickness)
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
        // (each read back: the three masses' lowest own frequency at its strain and activity is the pitch)
        for register in [0.0, 0.3, 0.5, 1.0] {
            let (strain, ta) = law.at_register(hz, register);
            assert!((ta - law.ta * (1.0 - register)).abs() < 1e-15);
            let back = modes(&law.cover_with(strain, ta, law.thinned_at_register(register)), &law.body_with(strain, ta, law.thinned_at_register(register)))[0];
            assert!((back / hz - 1.0).abs() < 0.02, "{hz} Hz at a register of {register} read back as {back}");
        }
        // (a pitch under chest's reach: the muscle let go to where the folds' lowest own frequency at rest is that
        // pitch, the cricothyroid at rest; under the law's foot, none of it)
        let (foot, least) = (law.reach().0, law.reach_at_register(1.0).0);
        let low = 0.5 * (foot + least);
        let (strain, ta) = law.at_register(low, 0.0);
        assert!(ta > 0.0 && ta < law.ta && (strain - law.strains_with(ta).0).abs() < 1e-15, "{low} Hz: the thyroarytenoid at {ta}");
        let back = modes(&law.cover_with(strain, ta, 1.0), &law.body_with(strain, ta, 1.0))[0];
        assert!((back / low - 1.0).abs() < 0.02, "{low} Hz under chest's reach read back as {back}");
        assert_eq!(law.at_register(0.5 * least, 0.0).1, 0.0);
        // (the masses take it: their body lighter at a register of 1)
        let mut m = Masses { centred: true, measured: Some(law.clone()), ..Masses::default() };
        let q = m.tension(hz);
        let chest_body = m.body_by_tension(q).unwrap().0;
        m.register = 1.0;
        assert!(m.body_by_tension(q).unwrap().0.mass < 0.6 * chest_body.mass);
    }

    /// The three masses stepped centred ring and die away unforced: the cover's two and the body set swinging, no
    /// pressure on them, lose their swing at their damping's rate and gain none (Newmark's rule adds no energy).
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

    /// The paper's own contact (`paper_contact`, vtl-stream closure=paper): folds pressed together (their rest under
    /// nothing) are pressed over their closed part by the mean of the pressures below and above them, and by no spring
    /// of their contact's, where 2.4's contact presses them by its spring's force over the part's area (`met`); folds
    /// standing apart are stepped by either to the bit.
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

    /// With the law the masses take the cover's own at the pitch told: lighter and longer they are not, as 2.4's are.
    #[test]
    fn the_masses_take_the_law() {
        let mut m = Masses::default();
        let own = m.length_and_thickness(m.tension(400.0)).0;
        m.measured = Some(MeasuredLaw::on_a_still_body(1.0));
        let (length, thickness) = m.length_and_thickness(m.tension(400.0));
        assert!(length < own && length < 1.6 * 1.45, "at 400 Hz the cords {length} cm, 2.4's {own}");
        let (mass, spring, contact, _) = m.by_tension(m.tension(400.0));
        assert!((mass[0] + mass[1]) > 0.1, "the cover's mass {} g", mass[0] + mass[1]);
        assert!((contact[0] / spring[0] - 3.0).abs() < 1e-9 && (thickness[0] + thickness[1]) < 0.3);
    }

    /// The triangle's parts: folds swung out are open along their whole length, their mean width the back's and the
    /// front's together; swung in by half their rest they are closed over the front half; swung in past their rest,
    /// closed whole, the chink alone left; pressed (their rest under nothing) they are parallel.
    /// The folds' numbers for a step of the exchange, 2.4's own folds at their natural pitch: their rests as given.
    fn laid_at(rest: [f64; 2], chink: f64) -> Laid {
        let m = Masses::default();
        let q = m.tension(m.statics[NATURAL_F0]);
        let (mass, spring, contact, coupling) = m.by_tension(q);
        let (cord, thickness) = m.length_and_thickness(q);
        Laid { cord, thickness, mass, spring, contact, coupling, rest, chink, inlet: m.statics[INLET_LENGTH], outlet: m.statics[OUTLET_LENGTH], wave: 0.0, swing: [0.0; 2], escape: false }
    }

    /// The exchange's pieces, each held to what the step's energy asks of it (`step_exchange`): a volume's and the
    /// contact's change over a move times the move is the change itself, on one piece of the area and across pieces
    /// (the folds apart, a triangle closing to the front, pressed folds meeting); the contact's push is its energy's
    /// slope; a change shared between the two masses is the whole change; and the squeezed air's mass is never under
    /// nothing, within the film and out of it.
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
                    // (the contact's slope across a nanometre either side: where two of its pieces join, the slope's
                    // own change across that, the contact's spring times it, is between the two)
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

    /// The glottis's edge's own step with the walls moving: the flow between the sections that `middle_flow` gives
    /// meets its equation, whichever of its pieces it lies on -- each loss awake or asleep, the walls closing or
    /// opening, the drive either way.
    #[test]
    fn the_edge_s_own_step_meets_its_equation() {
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
                        let left = value(lin, c0, c1, c2, w, y);
                        // (within the rounding of its own largest term)
                        let largest = (lin * y).abs().max(c0 * (y + w[0]) * (y + w[0])).max(c1[0].max(c1[1]) * y * y).max(c2 * (y - w[1]) * (y - w[1])).max(g.abs());
                        assert!((left - g).abs() <= 1e-9 * largest + 1e-12, "lin {lin}, losses {c0} {c1:?} {c2}, walls {w:?}, drive {g}: the flow {y:e} leaves {:e}", left - g);
                    }
                }
            }
        }
    }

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
        // (met in front with a gap behind: apart to the flow, in contact to an electroglottograph)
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

    /// Left alone from a displacement, with no pressure on them, the masses swing about their rest and die away, the
    /// lower near its own spring's pitch.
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
        // (0.2 s: the lower mass on its spring alone would swing at sqrt(k/m)/2pi = 130 Hz, 26 times)
        assert!((20..=40).contains(&crossings), "{crossings} swings in 0.2 s");
        assert!(peak_late < 0.001, "still {peak_late} cm after 0.15 s");
    }

    /// The reader reads a lower mass's swing about a drifting mean, stepped at five times 48 kHz, to its pitch within a
    /// hundredth of a cent; the hold takes PITCH_HOLD_GAIN of each cycle's error (within a tenth of a cent over thirty
    /// cycles) once the voice has sung
    /// PITCH_HOLD_SETTLE_CYCLES, and lets go once the swing has stopped for PITCH_HOLD_LOST_CYCLES of the pitch asked.
    /// A swing under CYCLE_LEAST_SWING_CM is no voice.
    #[test]
    fn the_reader_reads_a_swing_and_the_hold_takes_its_error() {
        let (dt, hz, asked) = (1.0 / 240_000.0, 217.3, 220.0);
        let swing = |m: &mut Masses, k: u64, amplitude: f64| {
            let t = k as f64 * dt;
            m.before = m.now;
            m.now = [0.02 + 0.01 * t + amplitude * (2.0 * PI * hz * t).sin(), 0.0];
            m.steps = k;
            m.read_cycle(dt, asked);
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

    /// The map read as measured: at a row's pitch and pressure its cents; between, joined straight in octaves of
    /// each; beyond, held at the last; refused where its rows or pressures do not rise. With it the masses are told
    /// the pitch asked moved by its cents and the hold's together, and without either, the pitch asked to the bit.
    #[test]
    fn the_map_is_read_between_its_rows_and_moves_the_pitch_told() {
        let map = PitchMap::parse("200:1000:10:4000:30,400:1000:-20:4000:-40").unwrap();
        let near = |a: f64, b: f64| (a - b).abs() < 1e-9;
        assert!(near(map.cents(200.0, 1000.0), 10.0) && near(map.cents(400.0, 4000.0), -40.0), "at its points");
        assert!(near(map.cents(200.0, 2000.0), 20.0), "a pressure an octave between two, half way: {}", map.cents(200.0, 2000.0));
        let between = map.cents(200.0 * 2f64.sqrt(), 2000.0);
        assert!(near(between, (20.0 - 30.0) / 2.0), "and a pitch half an octave between: {between}");
        assert!(near(map.cents(100.0, 500.0), 10.0) && near(map.cents(800.0, 16000.0), -40.0) && near(map.cents(300.0, 0.0), map.cents(300.0, 1000.0)), "held beyond");
        for wrong in ["400:1000:0,200:1000:0", "200:4000:0:1000:0", "200:1000", "200:1000:0:4000", "200:-1:0", "x:1:2"] {
            assert!(PitchMap::parse(wrong).is_err(), "{wrong} refused");
        }
        let mut m = Masses::default();
        assert_eq!(m.told(220.0), 220.0);
        m.map = Some(PitchMap::parse("100:1000:120,1000:1000:120").unwrap());
        m.lung_dpa = 8000.0;
        assert!(near(m.told(220.0), 220.0 * 2f64.powf(0.1)), "the map's cents");
        m.hold = Some(PitchHold { cents: -120.0 });
        assert_eq!(m.told(220.0), 220.0, "the map's and the hold's together");
    }
}
