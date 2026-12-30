/*
    VocalTractLab 2.4's "Geometric glottis 2025" (GeometricGlottis2025.cpp; Glottis.cpp's reading of it): the folds'
    edges displaced at F0, the lower leading the upper by the phase lag; their amplitude from the transglottal pressure
    (none under 1000 dPa, growing to 2000, scaled by the rest length and the relative amplitude); each edge's motion a
    cosine held at closure by two exponential approaches whose timing the pulse shape skews; the areas integrated along the
    folds' length with the chink's; F0 with flutter (three sinusoids) and jitter (a random step of the phase each sample).
    Each expression in the C++'s order. Found: its jitter draws from the C library's rand() -- one global, unseeded state,
    and a different generator on each platform (Windows' is not macOS's), so that VocalTractLab sounds otherwise on each;
    the port draws macOS's (Park and Miller's minimal standard, from 1), its own state per glottis. Its areas are 3.2%
    large, as 2.3's are (32 intervals each a 31st of the folds' length); `mended` takes 32nds. Found too, stepping it
    faster than 2.4 does: the supraglottal pressure's 25 Hz filter, one recursion of a four-pole polynomial, loses its
    digits as the rate rises against its cutoff -- at 240 kHz a change of one part in 1e13 of the pressure moves its
    output by 1.6e-4, the folds' amplitude with it, and the voice's sound by some 4e-5 of its peak (2e-5 by 2.4's
    network at 192 kHz): a floor of rounding under every sung sound, which no two arithmetics share. Wherever the
    glottis is not 2.4's own bit for bit (mended, or stepped at another rate than 2.4's) the same filter is stepped in
    sections that keep their digits (crate::iir::ChebyshevSections). */
use super::constants::{AUDIO_SAMPLING_RATE_HZ, PI};
use super::two_mass::{self, TwoMass};
use super::masses::{Exchanged, Masses, FLUTTER_HZ, FLUTTER_MEASURE, PERCENT, TRIANGULAR_LEAST_CHINK_CM2, TRIANGULAR_MOST_CHINK_CM2, TRIANGULAR_MOST_PRESSURE_DPA};
use super::passive::GlottisAir;
use crate::iir::{ChebyshevSections, IirFilter};
use crate::xml::Node;

/// A parameter's name, range and neutral value, and its value now.
#[derive(Clone, Debug)]
pub struct Parameter {
    pub name: String,
    pub min: f64,
    pub max: f64,
    pub neutral: f64,
    pub x: f64,
}

// (2.4's tables and constants, acoustics/tract.json "glottis2025".)
include!(concat!(env!("OUT_DIR"), "/tract-v24-glottis.rs"));

pub const FREQUENCY: usize = 0;
pub const PRESSURE: usize = 1;
pub const LOWER_END_X: usize = 2;
pub const UPPER_END_X: usize = 3;
pub const CHINK_AREA: usize = 4;
pub const PHASE_LAG: usize = 5;
pub const RELATIVE_AMPLITUDE: usize = 6;
pub const PULSE_SHAPE: usize = 7;
pub const FLUTTER: usize = 8;
/**
    The register, ours (research/VOCALWIND_DEEPER_MODELS.md, 1.12): a share from the first laryngeal mechanism (0: chest)
    to the second (1: falsetto, head voice), every share between -- a mixed voice, M1's or M2's quality toward the
    other's. 2.4's speakers name it nowhere, so that their shapes hold it at 0 and their folds sing as 2.4's. */
pub const REGISTER: usize = 9;
pub const NUM_CONTROL_PARAMS: usize = 10;

pub const REST_THICKNESS: usize = 0;
pub const REST_LENGTH: usize = 1;
pub const REST_F0: usize = 2;
pub const CHINK_LENGTH: usize = 3;
pub const JITTER: usize = 4;
pub const NUM_STATIC_PARAMS: usize = 5;

/**
    A singer's open quotient by effort (Titze & Sundberg 1992, "Vocal intensity in speakers and singers", JASA 91(5),
    2936-2946, doi:10.1121/1.402929): Qo = k2 + (1 - k2) Pth / PL, their eq. (34), the threshold Pth = kpa[0] + kpa[1]
    (F0 / f0_mean_hz)^2 kPa, their eq. (37) -- voices/measured-singing.json `threshold` and `openQuotient`.
    `gap_cm`: the rest gap at the vocal processes its sung vowels are sung at (0: any) -- the law is a sung vowel's,
    in force whole at that gap or under and not at all from three times it, so that a consonant's glottis, opened
    wider by its own shape, keeps its own (the fold law's rule: a phrase's controls take it as far as its glottis is
    in the modal shape).
    `m2`: the second mechanism, reached at a register (REGISTER) of 1 and laid between by the share.
    `softest`: the least lung pressure a trained singer sings at, over the threshold (voices/measured-singing.json
    `threshold.softest_over_threshold`) -- M2's floor.
    `m2_zone`: M2's soft end (SoftEnd), where its folds come to meet. */
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SungFolds {
    pub k2: f64,
    pub kpa: [f64; 2],
    pub f0_mean_hz: f64,
    pub gap_cm: f64,
    pub m2: SecondMechanism,
    pub softest: f64,
    pub m2_zone: SoftEnd,
}

/// The most pitches M2's soft end may be laid at (SungFolds is Copy: its points a fixed array).
pub const M2_ZONE_POINTS: usize = 12;

/**
    M2's soft end, as measured (S. Lamesch 2010, thesis, 5.4 and Table 5.4: from a singer's softest M2 on a pitch to
    where the electroglottograph first finds the folds touching, men's 0 to 14 dB, women's 0 to 18, in it the flow
    nearly sinusoidal and the harmonics over 1.5 kHz fallen, Fig. 5.6): the ratio of lung pressures from M2's floor (the
    least a trained singer sings at, `SungFolds::softest`) to where its contact reaches its level-free plateau
    (`SecondMechanism::quotient`), the folds meeting not at all at the floor and under it, more straight in the log of
    the pressure up to it -- each speaker's read on the engine at each pitch of its M2 table, so that its M2 there
    stands the measured singers' zone over its floor sung without contact (native/vocaltract/m2-zone.mjs,
    voices/sung-folds.json `m2.zone`). Its log at each of the first `points` pitches (`midi`, ascending), straight in
    MIDI between them and held beyond; none (no points, or a ratio of 1 or less) the plateau at every level (until 26
    November 2026), an infinite one no contact at any level. */
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct SoftEnd {
    pub midi: [f64; M2_ZONE_POINTS],
    pub ln_ratio: [f64; M2_ZONE_POINTS],
    pub points: usize,
}

impl SoftEnd {
    /// The soft end at each of `zone`'s pitches (MIDI, ascending, M2_ZONE_POINTS at most) at its ratio there (1 or more).
    pub fn new(zone: &[(f64, f64)]) -> Result<SoftEnd, String> {
        if zone.len() > M2_ZONE_POINTS || !zone.windows(2).all(|w| w[0].0 < w[1].0) || !zone.iter().all(|&(_, r)| r >= 1.0) {
            return Err(format!("M2's soft end: {M2_ZONE_POINTS} pitches at the most, ascending, each a ratio of 1 or more: {zone:?}"));
        }
        let mut end = SoftEnd { points: zone.len(), ..SoftEnd::default() };
        for (k, &(midi, ratio)) in zone.iter().enumerate() {
            end.midi[k] = midi;
            end.ln_ratio[k] = ratio.ln();
        }
        Ok(end)
    }

    /// One ratio at every pitch: 1 or less none, infinite no contact at any level.
    pub fn uniform(ratio: f64) -> SoftEnd {
        let mut end = SoftEnd { points: 1, ..SoftEnd::default() };
        end.ln_ratio[0] = ratio.max(1.0).ln();
        end
    }

    /// The log of its ratio at `midi`: straight between its points, held beyond them; 0 where it has none.
    pub fn ln_ratio_at(&self, midi: f64) -> f64 {
        let (x, y) = (&self.midi[..self.points], &self.ln_ratio[..self.points]);
        if self.points == 0 {
            return 0.0;
        }
        if midi <= x[0] {
            return y[0];
        }
        match x.windows(2).position(|w| midi < w[1]) {
            Some(i) if y[i].is_finite() && y[i + 1].is_finite() => y[i] + (y[i + 1] - y[i]) * (midi - x[i]) / (x[i + 1] - x[i]),
            Some(i) => y[i].max(y[i + 1]),
            None => y[self.points - 1],
        }
    }

    /**
        Several soft ends weighed (`parts`: each a weight and a soft end, the weights summing to 1): a body's, of its
        speakers' -- laid at every pitch any of them has, the log of the ratio weighed, one with none at 1. None: more
        pitches than M2_ZONE_POINTS. */
    pub fn blend(parts: &[(f64, SoftEnd)]) -> Option<SoftEnd> {
        let mut at: Vec<f64> = parts.iter().filter(|(w, _)| *w > 0.0).flat_map(|(_, e)| e.midi[..e.points].iter().copied()).collect();
        at.sort_by(f64::total_cmp);
        at.dedup();
        if at.len() > M2_ZONE_POINTS {
            return None;
        }
        let mut end = SoftEnd { points: at.len(), ..SoftEnd::default() };
        for (k, &midi) in at.iter().enumerate() {
            end.midi[k] = midi;
            end.ln_ratio[k] = parts.iter().filter(|(w, _)| *w > 0.0).map(|(w, e)| w * e.ln_ratio_at(midi)).sum();
        }
        Some(end)
    }
}

/// The least pressure a logarithm is taken of (dPa): none is no pressure at all.
const LEAST_PRESSURE_DPA: f64 = 1e-6;

impl SungFolds {
    /// The phonation threshold at `f0_hz` (dPa): the law as it is written once (`crate::fold_law::threshold_dpa`).
    pub fn threshold_dpa(&self, f0_hz: f64) -> f64 {
        crate::fold_law::threshold_dpa(self.kpa, self.f0_mean_hz, f0_hz)
    }

    /**
        M2's share of its contact at `f0_hz` and a lung pressure of `pressure_dpa`: none at its floor and under it, all
        from the top of its soft end (`m2_zone`), straight in the log of the pressure between. */
    pub fn m2_contact(&self, f0_hz: f64, pressure_dpa: f64) -> f64 {
        let ln_ratio = self.m2_zone.ln_ratio_at(midi_of(f0_hz));
        if !(ln_ratio > 0.0) {
            return 1.0;
        }
        let floor = self.softest * self.threshold_dpa(f0_hz);
        ((pressure_dpa.max(LEAST_PRESSURE_DPA) / floor).ln() / ln_ratio).clamp(0.0, 1.0)
    }

    /**
        The open quotient asked at `f0_hz`, a lung pressure of `pressure_dpa` and a register of `register`: (1 - r) of
        Titze & Sundberg's and r of M2's, M2's its plateau as far as its contact reaches it. */
    pub fn quotient(&self, f0_hz: f64, pressure_dpa: f64, register: f64) -> f64 {
        let threshold = self.threshold_dpa(f0_hz);
        let first = self.k2 + (1.0 - self.k2) * threshold / pressure_dpa.max(threshold);
        let second = 1.0 - self.m2_contact(f0_hz, pressure_dpa) * (1.0 - self.m2.quotient(f0_hz));
        (1.0 - register) * first + register * second
    }
}

/// The most points M2's open quotient's law may have (SungFolds is Copy: its points a fixed array).
pub const M2_LAW_POINTS: usize = 8;

/// A pitch's MIDI number (A4, MIDI 69, at 440 Hz; twelve to the octave).
fn midi_of(f0_hz: f64) -> f64 {
    69.0 + 12.0 * (f0_hz.max(1.0) / 440.0).log2()
}

/**
    The sung folds in the second laryngeal mechanism, as measured (voices/measured-singing.json `register`): their open
    quotient by the pitch, with no level in it -- M2's contact the same at every level (N. Henrich et al. 2005,
    doi:10.1121/1.1850031; N. Henrich Bernardoni, J. Smith & J. Wolfe 2014, doi:10.1121/1.4836255), its fall with the
    pitch the singers' (`register.openByPitch`: S. Lamesch 2010's and N. Henrich 2001's, read by program) -- and their
    thickness as a share of M1's at the same pitch. At a register r between, the open quotient (1 - r) Q + r
    `quotient(f0)`, Q Titze & Sundberg's, and the thickness and the edges' phase lag times 1 - r (1 - `thickness`): the
    lag the mucosal wave's time across the medial surface, which thins with it (in head voice no alternation of
    convergent and divergent: Z. Zhang et al. 2026, doi:10.1121/10.0044145).

    `midi`: The open quotient's law: at each of the first `points` pitches (`midi`, ascending) its value (`open`), straight
    in MIDI between them and held beyond. */
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SecondMechanism {
    pub midi: [f64; M2_LAW_POINTS],
    pub open: [f64; M2_LAW_POINTS],
    pub points: usize,
    pub thickness: f64,
}

impl SecondMechanism {
    /**
        M2 from what was measured: its open quotient's law (`law`: each point's MIDI and open quotient, ascending; one at
        the least, M2_LAW_POINTS at the most), and the folds' medial thickness in chest at `chest` (Hz, mm) and in head
        voice at `head` -- the register's own thinning the measured ratio over what these folds' own rule for the pitch
        gives between the two (calc_geometry: their thickness their length's inverse, their length the pitch's root), so
        that at the two pitches the folds thin as the measured ones did. */
    pub fn measured(law: &[(f64, f64)], chest: (f64, f64), head: (f64, f64)) -> SecondMechanism {
        assert!(!law.is_empty() && law.len() <= M2_LAW_POINTS && law.windows(2).all(|w| w[0].0 < w[1].0), "M2's law: 1 to {M2_LAW_POINTS} points, ascending: {law:?}");
        let own = (chest.0 / head.0).sqrt();
        let mut m2 = SecondMechanism { midi: [0.0; M2_LAW_POINTS], open: [0.0; M2_LAW_POINTS], points: law.len(), thickness: head.1 / chest.1 / own };
        for (k, &(midi, open)) in law.iter().enumerate() {
            m2.midi[k] = midi;
            m2.open[k] = open;
        }
        m2
    }

    /// The open quotient at `midi`: straight between the law's points, held beyond them.
    pub fn quotient_at_midi(&self, midi: f64) -> f64 {
        let (x, y) = (&self.midi[..self.points], &self.open[..self.points]);
        if midi <= x[0] {
            return y[0];
        }
        match x.windows(2).position(|w| midi < w[1]) {
            Some(i) => y[i] + (y[i + 1] - y[i]) * (midi - x[i]) / (x[i + 1] - x[i]),
            None => y[self.points - 1],
        }
    }

    /// The open quotient at `f0_hz`.
    pub fn quotient(&self, f0_hz: f64) -> f64 {
        self.quotient_at_midi(midi_of(f0_hz))
    }

    /**
        Several laws weighed (`parts`: each a weight and a law, the weights summing to 1): a body's, of its speakers'
        voices -- laid at every point any of them has, where the weighed sum, straight between each law's own points and
        held beyond them, is straight between these too. None: none given, or more points than M2_LAW_POINTS. */
    pub fn blend(parts: &[(f64, SecondMechanism)]) -> Option<SecondMechanism> {
        let mut at: Vec<f64> = parts.iter().flat_map(|(_, m)| m.midi[..m.points].iter().copied()).collect();
        at.sort_by(f64::total_cmp);
        at.dedup();
        if at.is_empty() || at.len() > M2_LAW_POINTS {
            return None;
        }
        let mut m2 = SecondMechanism { midi: [0.0; M2_LAW_POINTS], open: [0.0; M2_LAW_POINTS], points: at.len(), thickness: 0.0 };
        for (k, &midi) in at.iter().enumerate() {
            m2.midi[k] = midi;
            m2.open[k] = parts.iter().map(|(w, m)| w * m.quotient_at_midi(midi)).sum();
        }
        m2.thickness = parts.iter().map(|(w, m)| w * m.thickness).sum();
        Some(m2)
    }
}

/**
    What the folds' motion gives at an instant (the derived parameters). With masses: the cords' length, their two
    masses' thickness together, no amplitude, each mass's displacement at the vocal processes (rest and swing).

    `sections`: The glottis's two tube sections' lengths (cm): half the thickness each, or each mass's own.

    `contact_cm2`: The folds' contact area (cm^2): each mass's length in contact times its thickness, summed -- what an
    electroglottograph's current crosses, the closing and opening instants singers' open quotients are read by
    lying at its fastest rise and fall (Henrich et al. 2005's DECOM). Where the folds move themselves (the masses,
    the classical two-mass model), and for edges laid by a formula the part of each edge's length its formula
    shuts, times that edge's section (each where its displacement is at or under nothing, before any soft contact
    rounds it). For the trace alone (PassiveModel::set_folds_contact): what a click is judged by. */
#[derive(Clone, Copy, Debug, Default)]
pub struct Derived {
    pub length: f64,
    pub thickness: f64,
    pub amplitude: f64,
    pub lower_cord_x: f64,
    pub upper_cord_x: f64,
    pub lower_area: f64,
    pub upper_area: f64,
    pub chink_width: f64,
    pub sections: [f64; 2],
    pub contact_cm2: f64,
}

fn param(name: &str, min: f64, max: f64, neutral: f64) -> Parameter {
    Parameter { name: name.into(), min, max, neutral, x: neutral }
}

// (A parameter from its least, most and neutral values as acoustics/tract.json gives them.)
fn ranged(name: &str, r: [f64; 3]) -> Parameter {
    param(name, r[0], r[1], r[2])
}

/**
    The band-limited jitter's gain: jitter is the spread of the difference between consecutive periods, which follows
    the difference between the phase's wander over consecutive cycles. Through a first-order low-pass cut at 1/T, white
    noise's integral over a cycle keeps 1 - (1 - e^-2pi)/2pi of its variance, and two consecutive cycles' integrals share
    a covariance of (1 - e^-2pi)^2/4pi of it, so that their difference keeps 2 (1 - (1 - e^-2pi)/2pi - (1 - e^-2pi)^2/4pi)
    of the white's 2: the gain is the root of its inverse, 1.1457 (a simulation of the discrete process over 200,000
    cycles: 1.1458 +- 0.0036). */
const JITTER_GAIN: f64 = 1.145_667;

/// The folds' length in 32nds, along which their area is summed.

/**
    The pulse's two exponential approaches (calc_geometry, 2.4's): the level an edge's displacement is drawn toward once
    at its closing level, below it by this share of its swing, and how far the pulse shape moves an approach's start
    (the closing one earlier where it is below 0, the opening one later where above), at most this share of a cycle. */

/**
    The share of a cycle an edge of the laid folds stands at or below its closing level -- shut at the front -- that
    level `u` times its swing and its pulse shape `ps`: calc_geometry's own edge in its swing's units, a cosine held at
    closure by the two exponential approaches, each expression as it computes it, from where the edge falls to the level
    to where it rises past it again. (The front touches at a level lower by 0.05% of the folds' rest gap than the one
    the edge is laid by -- 32 sin(pi/32) where the formula takes pi -- some 1e-4 of the swing: not taken.) */
// (each approach passes the level where it has come from its start to the level's depth above its own floor)
fn shut_share(u: f64, ps: f64) -> f64 {
    const EPSILON: f64 = 0.000001;
    let (t2, t3) = if u > -1.0 { (u.acos() / (2.0 * PI), 1.0 - u.acos() / (2.0 * PI)) } else { (0.5 - EPSILON, 0.5 + EPSILON) };
    let (t1, t4) = if ps < 0.0 { (t2 + APPROACH_SPAN * ps, t3) } else { (t2, t3 + APPROACH_SPAN * ps) };
    let a3 = u - APPROACH_DEPTH;
    let (val_t1, val_t4) = ((t1 * 2.0 * PI).cos(), (t4 * 2.0 * PI).cos());
    let tau_t1 = (val_t1 - a3) / (2.0 * PI * (2.0 * PI * t1).sin());
    let tau_t4 = (val_t4 - a3) / (-2.0 * PI * (2.0 * PI * t4).sin());
    let from = t2.max(t1 + tau_t1 * ((val_t1 - a3) / APPROACH_DEPTH).ln());
    let to = t3.min(t4 - tau_t4 * ((val_t4 - a3) / APPROACH_DEPTH).ln());
    (to - from).max(0.0)
}

/**
    The pulse shapes `ClosingLevels` tables, evenly from -1 to 1, and the closing levels' arc cosines it tables at each,
    evenly from where an approach's start meets the cycle's (CLOSING_ANGLE_LEAST) to pi. */
const TABLED_PULSE_SHAPES: usize = 81;
const TABLED_ANGLES: usize = 1025;
const CLOSING_ANGLE_LEAST: f64 = 2.0 * PI * APPROACH_SPAN;

/**
    shut_share made once at each tabled pulse shape and closing angle, and the angle at which each pulse shape's edge
    is shut longest. Along a pulse shape an edge's closure falls from there as its level does; short of it, 2.4's
    approaches draw the closure in again as the level rises (at a pulse shape of 1, half a cycle at most), and a closure
    longer than a shape's most is laid at its most. */
struct ClosingLevels {
    shut: Vec<[f64; TABLED_ANGLES]>,
    most: Vec<usize>,
}

fn tabled_angle(i: usize) -> f64 {
    CLOSING_ANGLE_LEAST + (PI - CLOSING_ANGLE_LEAST) * i as f64 / (TABLED_ANGLES - 1) as f64
}

impl ClosingLevels {
    fn made() -> ClosingLevels {
        let (mut shut, mut most) = (Vec::new(), Vec::new());
        for j in 0..TABLED_PULSE_SHAPES {
            let ps = -1.0 + 2.0 * j as f64 / (TABLED_PULSE_SHAPES - 1) as f64;
            let s: [f64; TABLED_ANGLES] = std::array::from_fn(|i| shut_share(tabled_angle(i).cos(), ps));
            most.push((0..TABLED_ANGLES).fold(0, |m, i| if s[i] > s[m] { i } else { m }));
            shut.push(s);
        }
        ClosingLevels { shut, most }
    }

    /**
        The closing angle at which an edge is shut for `shut` of a cycle (its most, where more is asked), its pulse
        shape `w` of the way from tabled shape `j` to the next: the two shapes' closures at each angle taken straight
        between them, and straight between the two tabled angles about the closure asked. */
    /*
        (its most between the two shapes' own; beyond the later, the closure falls at both)

        (the last angle shut at least as long as asked: among the shapes' two mosts, else past them) */
    fn angle(&self, j: usize, w: f64, shut: f64) -> f64 {
        let at = |i: usize| (1.0 - w) * self.shut[j][i] + w * self.shut[j + 1][i];
        let (from, to) = (self.most[j].min(self.most[j + 1]), self.most[j].max(self.most[j + 1]));
        let most = (from..=to).fold(from, |m, i| if at(i) > at(m) { i } else { m });
        if shut >= at(most) {
            return tabled_angle(most);
        }
        let last = TABLED_ANGLES - 1;
        if shut <= at(last) {
            return tabled_angle(last);
        }
        let i = match (most..to).find(|&i| at(i + 1) < shut) {
            Some(i) => i,
            None => {
                let (mut lo, mut hi) = (to, last);
                while hi - lo > 1 {
                    let mid = (lo + hi) / 2;
                    if at(mid) >= shut { lo = mid } else { hi = mid }
                }
                lo
            }
        };
        let (a, b) = (at(i), at(i + 1));
        tabled_angle(i) + (tabled_angle(i + 1) - tabled_angle(i)) * (a - shut) / (a - b)
    }
}

/**
    The closing level (over its swing) at which an edge of pulse shape `ps` is shut at the front for `shut` of a cycle:
    shut_share inverted -- exactly where the pulse shape is 0 (an arc cosine), else from its table. */
fn closing_level(shut: f64, ps: f64) -> f64 {
    static TABLE: std::sync::OnceLock<ClosingLevels> = std::sync::OnceLock::new();
    if ps == 0.0 {
        return (PI * (1.0 - shut)).cos();
    }
    let table = TABLE.get_or_init(ClosingLevels::made);
    let x = (ps.clamp(-1.0, 1.0) + 1.0) / 2.0 * (TABLED_PULSE_SHAPES - 1) as f64;
    let j = (x as usize).min(TABLED_PULSE_SHAPES - 2);
    table.angle(j, x - j as f64, shut).cos()
}

/**
    `shapes`: Its named shapes: control values in the order of `control`.

    `mended`: Its area integrated in 32nds of the folds' length (2.4's bug mended).

    `jitter_band_limited`: Its jitter a cycle-to-cycle variation (VocalFork 3.0; research/VOCAL_TRACT_PASSIVE_CORE.md): 2.4's random kicks
    to the phase, 2 pi b xi sqrt(dt) each step, white to the step's Nyquist frequency, taken through a first-order
    low-pass at the voice's own f0, their gain (JITTER_GAIN) keeping the phase's wander over a cycle -- and so the
    period-to-period jitter -- as it was. Off, 2.4's as it is (its parity checks); its draws the same either way.
    (The owner, 13 November 2026, of the design: "Yes, proceed.")

    `jitter_rate`: The low-passed kicks' rate (rad/s).

    `rate_hz`: The rate it is stepped at (Hz), for its supraglottal pressure's 25 Hz filter: 2.4's 48 kHz or a multiple.

    `supraglottal_pressure_sections`: The same filter in sections that keep their digits: the glottis's wherever it is not 2.4's own bit for bit.

    `sines`: sin(t pi) at t = k/32 (k 0 to 32), as calcGeometry takes it at each, made once: the same numbers.

    `contact_cm`: How softly its folds meet (cm; 0: 2.4's own, each point of a fold's edge cut off at the midline the instant it
    touches). 2.4 sums the folds' gap along their length with every point's width held at nothing once it would
    cross the midline: a corner in the glottis's area at each point's contact and parting, 64 a cycle, which ring the
    tract's upper resonances -- measured 17 November 2026 on W02's /a/ at C5 beside TU Berlin's anechoic soprano
    (research/voice-listening/held-notes.mjs): her harmonics from 4 to 16 kHz 30 to 60 dB under the note, the
    engine's 15 to 35 with one partial to 12 (the owner, of the singers' "ooo": "what sounds to me like aliasing";
    "if you can trace the buzz, yes, do so"). Folds are tissue: their surfaces seal over a distance, not at a plane.
    Asked, a point's width w over the midline is taken as c ln(1 + exp(w / c)) -- w itself well apart, nothing well
    pressed, 0.69 c where it would just touch, as surfaces whose roughness is spread exponentially close
    (Greenwood & Williamson 1966, doi:10.1098/rspa.1966.0242) -- so that the area's corners are rounded over the
    time an edge takes to move c: a return phase that shortens as the folds move faster, with the pressure and with
    the pitch. VocalWind 4.0's fourth step (research/VOCAL_TRACT_REALTIME_PLAN.md, 6: "the glottis's contact
    soft"). Its value is the voice's configuration (voices/singing.json `contact`), fitted to measured singers'
    high band; what it counts as open (`open_steps`) is 2.4's, by the edges themselves.

    `sung`: The folds held apart as a singer's are at each effort (None: 2.4's own). 2.4's folds touch from where their
    swing reaches the gap at the vocal processes, so that the only way they stay apart longer is a wider gap
    behind -- a leak through the whole cycle, which damps the tube above the folds (a singer's formant with it:
    measured 17 November 2026, the bass's [u] 12 dB weaker at its third resonance for its modal shape's gap) and
    makes breath noise at every dynamic. A singer's folds stay apart longer when soft and close firmly when loud
    (Titze & Sundberg's open quotient, 0.8 at 1.5 times a tenor's threshold, 0.55 at 4), and at rest stand apart
    in a spindle, widest at their middle, where a soft voice's are seen not to meet (M. Södersten & P.-Å.
    Lindestad 1990, "Glottal closure and perceived breathiness during phonation in normally speaking subjects",
    J Speech Hear Res 33(3), 601-611, doi:10.1044/jshr.3303.601: its spindle-shaped closure). Asked, each edge's
    swing is taken about a spindle offset b sin(pi s) along the folds, b the least that keeps the two edges apart
    together for the open quotient the law gives at the lung pressure and the pitch -- the edges' own quotient
    longer than the flow's by their phase lag -- and none where 2.4's own gap already
    does (b >= 0: no fold pressed further than 2.4 presses it, a voiceless glottis as it was). Pressed as 2.4
    presses them, the folds then close along their length as before: the leak is the gap's alone.

    `open_steps`: The steps whose geometry it has made since this was last cleared, and of them those in which its folds were
    apart at the front, on both edges: their ratio its open quotient (the fold fit's, native/vocaltract/fold-fit.mjs).
    Its folds meet first and part last at the front, the first of the 32nds past the anterior commissure, where the
    displacement reaches its closing value a2 = -abduction/pi (calc_geometry: t2, t3); while either edge touches there
    the flow is held to what the vocal processes' gap and the chink let through, which inverse filtering reads as
    the closed phase (Titze & Sundberg 1992's Qo) and the electroglottograph as contact (Henrich et al. 2005's).
    Counting changes none of its numbers.

    `masses`: Folds moved by the air (src/v24/masses.rs: VocalTractLab 2.4's triangular glottis), where set, in place of
    edges laid down by a formula (`attach_masses`). The same nine controls move them: the pitch asked sets their
    tension, the lung pressure is the trachea's, the lower and upper end x are the two masses' rest displacements
    at the vocal processes, the chink's area the arytenoids' gap, the flutter Klatt's on the pitch; the phase lag,
    the relative amplitude and the pulse shape are a formula's and not read. Nor are the contact, the sung folds'
    open quotient and the jitter, which act on the formula's edges. Its open steps count those in which both masses
    stand apart somewhere along the folds.

    `classical`: VocalTractLab's classical two-mass model in their place (src/v24/two_mass.rs), where set (`attach_classical`):
    the same controls move it -- the pitch asked, the lung pressure, the two rest displacements, the chink's area
    as its extra arytenoid area -- its damping factor left at its own rest, and its flutter its own. The
    triangular glottis's witness (research/VOCALWIND_DEEPER_MODELS.md, 5); never both. */
#[derive(Clone)]
pub struct Glottis2025 {
    pub control: Vec<Parameter>,
    pub statics: Vec<Parameter>,
    pub derived: Derived,
    pub shapes: Vec<(String, Vec<f64>)>,
    pub mended: bool,
    pub jitter_band_limited: bool,
    jitter_rate: f64,
    pub phase: f64,
    pub rate_hz: f64,
    time_s: f64,
    supraglottal_pressure_dpa: f64,
    supraglottal_pressure_filter: IirFilter,
    supraglottal_pressure_sections: ChebyshevSections,
    rand_state: u64,
    sines: [f64; NUM_SAMPLES + 1],
    pub contact_cm: f64,
    pub sung: Option<SungFolds>,
    pub open_steps: (u64, u64),
    pub masses: Option<Masses>,
    pub classical: Option<TwoMass>,
}

impl Default for Glottis2025 {
    fn default() -> Self {
        Glottis2025::new()
    }
}

impl Glottis2025 {
    pub fn new() -> Glottis2025 {
        let control = vec![
            ranged("f0", F0_RANGE),
            ranged("Subglottal pressure", PRESSURE_RANGE),
            ranged("Lower displacement", LOWER_DISPLACEMENT_RANGE),
            ranged("Upper displacement", UPPER_DISPLACEMENT_RANGE),
            ranged("Chink area", CHINK_AREA_RANGE),
            ranged("Phase lag", PHASE_LAG_RANGE),
            ranged("Relative amplitude", RELATIVE_AMPLITUDE_RANGE),
            ranged("Pulse shape", PULSE_SHAPE_RANGE),
            ranged("Flutter", FLUTTER_RANGE),
            ranged("Register", REGISTER_RANGE),
        ];
        let statics = vec![ranged("Rest thickness", REST_THICKNESS_RANGE), ranged("Rest length", REST_LENGTH_RANGE), ranged("Rest f0", REST_F0_RANGE), ranged("Chink length", CHINK_LENGTH_RANGE), ranged("Jitter", JITTER_RANGE)];
        let shapes = vec![("default".to_string(), control.iter().map(|p| p.neutral).collect())];
        let mut g = Glottis2025 {
            control,
            statics,
            derived: Derived::default(),
            shapes,
            mended: false,
            contact_cm: 0.0,
            sung: None,
            jitter_band_limited: false,
            jitter_rate: 0.0,
            phase: 0.0,
            rate_hz: AUDIO_SAMPLING_RATE_HZ as f64,
            time_s: 0.0,
            supraglottal_pressure_dpa: 0.0,
            supraglottal_pressure_filter: IirFilter::default(),
            supraglottal_pressure_sections: ChebyshevSections::default(),
            rand_state: 1,
            sines: std::array::from_fn(|k| (k as f64 / NUM_SAMPLES as f64 * PI).sin()),
            open_steps: (0, 0),
            masses: None,
            classical: None,
        };
        g.reset_motion();
        g.calc_geometry();
        g
    }

    /**
        Folds moved by the air from here on, at rest: the controls' ranges widened to the triangular glottis's where
        its are wider (a range opened further already, as VocalFork opens the pressure's, kept). */
    // (The triangular glottis's control ranges where they are wider than the geometric's, TriangularGlottis.cpp's.)
    pub fn attach_masses(&mut self, masses: Masses) {
        let pressure = &mut self.control[PRESSURE];
        pressure.max = pressure.max.max(TRIANGULAR_MOST_PRESSURE_DPA);
        let chink = &mut self.control[CHINK_AREA];
        chink.min = chink.min.min(TRIANGULAR_LEAST_CHINK_CM2);
        chink.max = chink.max.max(TRIANGULAR_MOST_CHINK_CM2);
        self.masses = Some(masses);
        self.classical = None;
        self.reset_motion();
        self.calc_geometry();
    }

    /// The classical two-mass model's folds from here on, at rest, in place of any others moved by the air.
    pub fn attach_classical(&mut self, folds: TwoMass) {
        self.masses = None;
        self.classical = Some(folds);
        self.reset_motion();
        self.calc_geometry();
    }

    /**
        A speaker file's "Geometric glottis 2025" (Glottis::readFromXml): its static parameters' values; its control
        parameters' names checked, their ranges the model's own and their neutral values the file's `default`s -- the
        model's own in each of VocalTractLab's files, and a child's folds' in a child's (src/children.rs lay_folds: the
        neutral gaps go with the folds' size, else a child's glottis at its neutral values stands twice as far open
        for its folds as a man's, and breathy); its shapes by parameter index. */
    pub fn from_xml(node: &Node) -> Result<Glottis2025, String> {
        let mut g = Glottis2025::new();
        if let Some(list) = node.child("static_params") {
            for p in &list.children {
                let index = p.num("index")? as usize;
                let name = p.attr("name").unwrap_or("");
                let q = g.statics.get_mut(index).ok_or_else(|| format!("static parameter {index} out of range"))?;
                if q.name != name {
                    return Err(format!("static parameter {index} is '{name}', not '{}'", q.name));
                }
                q.x = p.num("value")?;
            }
        }
        if let Some(list) = node.child("control_params") {
            for p in &list.children {
                let index = p.num("index")? as usize;
                let name = p.attr("name").unwrap_or("");
                let q = g.control.get_mut(index).ok_or_else(|| format!("control parameter {index} out of range"))?;
                if q.name != name {
                    return Err(format!("control parameter {index} is '{name}', not '{}'", q.name));
                }
                if p.attr("default").is_some() {
                    q.neutral = p.num("default")?;
                }
            }
        }
        if let Some(list) = node.child("shapes") {
            g.shapes.clear();
            for s in list.children_named("shape") {
                let name = s.attr("name").filter(|n| !n.is_empty()).ok_or("a glottis shape without a name")?;
                let mut values: Vec<f64> = g.control.iter().map(|p| p.neutral).collect();
                for c in s.children_named("control_param") {
                    let index = c.num("index")? as usize;
                    *values.get_mut(index).ok_or("a shape's parameter index out of range")? = c.num("value")?;
                }
                g.shapes.push((name.to_string(), values));
            }
        }
        g.reset_motion();
        g.calc_geometry();
        Ok(g)
    }

    /**
        Its static parameters' values, its control parameters' neutral values and its shapes written into a speaker
        file's "Geometric glottis 2025" as `from_xml` reads them, whatever else the element holds kept
        (src/children.rs: a speaker made with folds of its own). Read again, it is this glottis. */
    pub fn write_xml(&self, node: &mut Node) -> Result<(), String> {
        if let Some(list) = node.child_mut("static_params") {
            for p in list.children.iter_mut() {
                let index = p.num("index")? as usize;
                let q = self.statics.get(index).ok_or_else(|| format!("static parameter {index} out of range"))?;
                p.set("value", q.x);
            }
        }
        if let Some(list) = node.child_mut("control_params") {
            for p in list.children.iter_mut() {
                let index = p.num("index")? as usize;
                let q = self.control.get(index).ok_or_else(|| format!("control parameter {index} out of range"))?;
                p.set("default", q.neutral);
            }
        }
        let list = node.child_mut("shapes").ok_or("a glottis without shapes")?;
        for (name, values) in &self.shapes {
            let shape = list.children.iter_mut().find(|c| c.name == "shape" && c.attr("name") == Some(name.as_str())).ok_or_else(|| format!("the file has no glottis shape {name}"))?;
            for c in shape.children.iter_mut().filter(|c| c.name == "control_param") {
                let index = c.num("index")? as usize;
                c.set("value", values.get(index).ok_or("a shape's parameter index out of range")?);
            }
        }
        Ok(())
    }

    pub fn shape(&self, name: &str) -> Option<&[f64]> {
        self.shapes.iter().find(|(n, _)| n == name).map(|(_, v)| v.as_slice())
    }

    pub fn reset_motion(&mut self) {
        self.supraglottal_pressure_filter.create_chebyshev(SUPRAGLOTTAL_CUTOFF_HZ / self.rate_hz, false, SUPRAGLOTTAL_POLES);
        self.supraglottal_pressure_filter.reset_buffers(0.0);
        self.supraglottal_pressure_sections = ChebyshevSections::lowpass(SUPRAGLOTTAL_CUTOFF_HZ / self.rate_hz, SUPRAGLOTTAL_POLES);
        self.time_s = 0.0;
        self.phase = 0.0;
        self.jitter_rate = 0.0;
        self.supraglottal_pressure_dpa = 0.0;
        if let Some(m) = self.masses.as_mut() {
            m.reset_motion();
        }
        if let Some(m) = self.classical.as_mut() {
            m.reset_motion();
        }
    }

    fn restrict(p: &mut [Parameter]) {
        for q in p.iter_mut() {
            if q.x < q.min {
                q.x = q.min;
            }
            if q.x > q.max {
                q.x = q.max;
            }
        }
    }

    /*
        (the lung pressure, at which their pitch's map is read)

        (and the register, by which the law from measured larynges lays the thyroarytenoid)

        (and the pitch asked, at which it reads each note's muscles where they are laid -- its rest with them)

        (each mass shut along the whole of the cords' length, or not at all)

        (The register, where the sung folds are asked: M2's thinner folds and shorter lag, 1 at none.)

        (A singer's open quotient, where asked: the edges' own, longer than the flow's by their lag -- measured on the
        engine, M01's /u/ at B-flat3: its modal shape's edges apart 0.61 to 0.65 of a cycle, both together 0.45. The
        flow is shut while either edge is, so that the two edges' closures give the quotient only while each outlasts
        the lag between them: beyond, they part into two contacts a cycle, or none, which no fold makes -- a fold's
        contact runs up its medial surface without a break, or is brief and in one place (Z. Zhang et al. 2026, JASA
        Express Lett. 6(6), 065202, doi:10.1121/10.0044145, 3.1 and 3.2). The lag is held to half the closed phase:
        the upper edge shuts at the latest as the lower parts. Each edge is then shut for the closed phase less the
        lag, its closing level the one at which it is, its pulse shape's approaches with it -- they shorten its
        closure beyond the cosine's, by up to a third of it: closing_level.)

        (the spindle's offset: the swing's level at which the edge first touches lowered by it, the edge's width
        raised by it, so that pressed it lies as 2.4 presses it)

        (each edge's length its formula shuts: the samples at or under nothing, before a soft contact rounds them)

        (soft contact: within thirty of its lengths of touching; beyond, itself or nothing) */
    pub fn calc_geometry(&mut self) {
        Self::restrict(&mut self.control);
        Self::restrict(&mut self.statics);
        if let Some(m) = self.masses.as_mut() {
            m.lung_dpa = self.control[PRESSURE].x;
            m.register = self.control[REGISTER].x;
            m.asked_hz = self.control[FREQUENCY].x;
            let rest = m.rested([self.control[LOWER_END_X].x, self.control[UPPER_END_X].x]);
            let chink_area = self.control[CHINK_AREA].x;
            let g = m.geometry(self.control[FREQUENCY].x, rest, chink_area);
            let back = m.back(rest);
            self.open_steps.0 += 1;
            if g.apart() {
                self.open_steps.1 += 1;
            }
            let chink_length = self.statics[CHINK_LENGTH].x.max(LEAST_CHINK_LENGTH_CM);
            self.derived = Derived {
                length: g.cord_length,
                thickness: g.lengths[0] + g.lengths[1],
                amplitude: 0.0,
                lower_cord_x: back[0],
                upper_cord_x: back[1],
                lower_area: g.areas[0],
                upper_area: g.areas[1],
                chink_width: chink_area.max(0.0) / chink_length,
                sections: g.lengths,
                contact_cm2: g.contact_area(),
            };
            return;
        }
        if let Some(m) = self.classical.as_mut() {
            m.control[two_mass::FREQUENCY] = self.control[FREQUENCY].x;
            m.control[two_mass::PRESSURE] = self.control[PRESSURE].x;
            m.control[two_mass::REST_DISP_1] = self.control[LOWER_END_X].x;
            m.control[two_mass::REST_DISP_2] = self.control[UPPER_END_X].x;
            m.control[two_mass::ARY_AREA] = self.control[CHINK_AREA].x;
            let d = m.geometry();
            self.open_steps.0 += 1;
            if d.absolute[0] > 0.0 && d.absolute[1] > 0.0 {
                self.open_steps.1 += 1;
            }
            self.derived = Derived {
                length: d.cord_length,
                thickness: d.thickness[0] + d.thickness[1],
                amplitude: 0.0,
                lower_cord_x: d.absolute[0],
                upper_cord_x: d.absolute[1],
                lower_area: d.areas[0],
                upper_area: d.areas[1],
                chink_width: d.chink_width,
                sections: d.thickness,
                contact_cm2: (0..2).filter(|&i| d.absolute[i] <= 0.0).map(|i| d.cord_length * d.thickness[i]).sum(),
            };
            return;
        }
        let c = |k: usize| self.control[k].x;
        let s = |k: usize| self.statics[k].x;
        let length = s(REST_LENGTH) * (c(FREQUENCY) / s(REST_F0)).sqrt();
        let register = c(REGISTER).clamp(0.0, 1.0);
        let thinned = self.sung.map_or(1.0, |law| 1.0 - register * (1.0 - law.m2.thickness));
        let thickness = (s(REST_THICKNESS) * s(REST_LENGTH)) / length * thinned;
        let mut lag = c(PHASE_LAG) * thinned;
        let mut trans = c(PRESSURE) - self.supraglottal_pressure_dpa;
        if trans < 0.0 {
            trans = 0.0;
        }
        let mut amplitude = AMPLITUDE_CM_PER_ROOT_DPA * (s(REST_LENGTH) / AMPLITUDE_REST_LENGTH_CM) * trans.sqrt();
        let [onset, full] = AMPLITUDE_ONSET_DPA;
        if trans < onset {
            amplitude = 0.0;
        } else if trans < full {
            amplitude *= (trans - onset) / (full - onset);
        }
        let mut rel_amp = c(RELATIVE_AMPLITUDE);
        if rel_amp < 0.0 {
            rel_amp = 0.0;
        }
        amplitude *= rel_amp;
        let pulse_shape = c(PULSE_SHAPE);
        let closing = match &self.sung {
            Some(law) if amplitude > 0.0 => {
                let quotient = law.quotient(c(FREQUENCY), c(PRESSURE), register);
                lag = lag.min(PI * (1.0 - quotient));
                Some(closing_level((1.0 - quotient - lag / (2.0 * PI)).max(0.0), pulse_shape))
            }
            _ => None,
        };
        let mut edge = [self.phase, self.phase + 2.0 * PI - lag];
        for e in edge.iter_mut() {
            let n = (*e / (2.0 * PI)) as i64;
            *e -= n as f64 * 2.0 * PI;
        }
        let mut displacement = [0.0; 2];
        for k in 0..2 {
            let t = edge[k] / (2.0 * PI);
            let a1 = amplitude;
            let mut abduction = if k == 0 { c(LOWER_END_X) } else { c(UPPER_END_X) };
            if abduction < 0.0 {
                abduction = 0.0;
            }
            let whole = self.sung.map_or(1.0, |law| if law.gap_cm > 0.0 { (1.0 - (abduction - law.gap_cm) / (2.0 * law.gap_cm)).clamp(0.0, 1.0) } else { 1.0 });
            let spindle = whole * closing.map_or(0.0, |u| (-abduction / PI - a1 * u).max(0.0));
            let a2 = -abduction / PI - spindle;
            let a3 = a2 - APPROACH_DEPTH * amplitude;
            const EPSILON: f64 = 0.000001;
            let mut t2 = 0.5 - EPSILON;
            let mut t3 = 0.5 + EPSILON;
            if a2 > -a1 {
                t2 = (a2 / a1).acos() / (2.0 * PI);
                t3 = 1.0 - t2;
            }
            let mut t1 = t2;
            let mut t4 = t3;
            if pulse_shape < 0.0 {
                t1 = t2 + APPROACH_SPAN * pulse_shape;
            } else {
                t4 = t3 + APPROACH_SPAN * pulse_shape;
            }
            let val_t1 = a1 * (t1 * 2.0 * PI).cos();
            let grad_t1 = -a1 * 2.0 * PI * (2.0 * PI * t1).sin();
            let tau_t1 = -(val_t1 - a3) / grad_t1;
            let val_t4 = a1 * (t4 * 2.0 * PI).cos();
            let grad_t4 = -a1 * 2.0 * PI * (2.0 * PI * t4).sin();
            let tau_t4 = (val_t4 - a3) / grad_t4;
            let mut value = a1 * (t * 2.0 * PI).cos();
            if t >= t1 && t < t4 {
                let y = a3 + (val_t1 - a3) * (-(t - t1) / tau_t1).exp();
                if y > value {
                    value = y;
                }
                let y = a3 + (val_t4 - a3) * (-(t4 - t) / tau_t4).exp();
                if y > value {
                    value = y;
                }
            }
            displacement[k] = value + spindle;
        }
        let mut chink_area = c(CHINK_AREA);
        if chink_area < 0.0 {
            chink_area = 0.0;
        }
        let delta_length = length / if self.mended { NUM_SAMPLES } else { NUM_SAMPLES - 1 } as f64;
        let end_x = [c(LOWER_END_X), c(UPPER_END_X)];
        let mut area = [0.0; 2];
        let mut apart = true;
        let mut shut = [0.0; 2];
        for i in 0..2 {
            let mut prev_x = 0.0;
            area[i] = chink_area;
            for k in 1..=NUM_SAMPLES {
                let t = k as f64 / NUM_SAMPLES as f64;
                let mut x = end_x[i] * t + displacement[i] * self.sines[k as usize];
                if k == 1 && x <= 0.0 {
                    apart = false;
                }
                if x <= 0.0 {
                    shut[i] += delta_length;
                }
                if self.contact_cm > 0.0 {
                    let u = x / self.contact_cm;
                    if u < SOFT_CONTACT_REACH {
                        x = if u > -SOFT_CONTACT_REACH { self.contact_cm * u.exp().ln_1p() } else { 0.0 };
                    }
                } else if x < 0.0 {
                    x = 0.0;
                }
                area[i] += delta_length * (prev_x + x);
                prev_x = x;
            }
        }
        self.open_steps.0 += 1;
        if apart {
            self.open_steps.1 += 1;
        }
        let mut chink_length = s(CHINK_LENGTH);
        if chink_length < LEAST_CHINK_LENGTH_CM {
            chink_length = LEAST_CHINK_LENGTH_CM;
        }
        let h = thickness * 0.5;
        self.derived = Derived { length, thickness, amplitude, lower_cord_x: displacement[0], upper_cord_x: displacement[1], lower_area: area[0], upper_area: area[1], chink_width: chink_area / chink_length, sections: [h, h], contact_cm2: (shut[0] + shut[1]) * h };
    }

    /// macOS's rand(): Park and Miller's minimal standard generator, from 1.
    fn rand(&mut self) -> i64 {
        self.rand_state = (self.rand_state * 16807) % 2147483647;
        self.rand_state as i64
    }

    /*
        (2.4's own recursion where the glottis is 2.4's bit for bit; else the same filter in its sections)

        (The masses moved by the pressures about them; they have no phase to wander. The filter above is the
        laid glottis's, kept stepped so that the supraglottal pressure it gives reads the same either way.)

        (its controls as calc_geometry laid them this step)

        (the kicks as a rate, 2 pi b xi / sqrt(dt), low-passed at f0 and integrated: below f0 the walk 2.4's) */
    pub fn inc_time(&mut self, dt: f64, pressure_dpa: &[f64; 4]) {
        let own = !self.mended && self.rate_hz == AUDIO_SAMPLING_RATE_HZ as f64;
        let mut supraglottal = if own { self.supraglottal_pressure_filter.output_sample(pressure_dpa[3]) } else { self.supraglottal_pressure_sections.output_sample(pressure_dpa[3]) };
        let mut f0 = self.control[FREQUENCY].x;
        if supraglottal > SUPRAGLOTTAL_BOUND_DPA {
            supraglottal = SUPRAGLOTTAL_BOUND_DPA;
        }
        if supraglottal < -SUPRAGLOTTAL_BOUND_DPA {
            supraglottal = -SUPRAGLOTTAL_BOUND_DPA;
        }
        self.supraglottal_pressure_dpa = supraglottal;
        let flutter_percent = self.control[FLUTTER].x;
        if let Some(m) = self.masses.as_mut() {
            m.lung_dpa = self.control[PRESSURE].x;
            m.register = self.control[REGISTER].x;
            m.asked_hz = self.control[FREQUENCY].x;
            m.traced_dpa = [pressure_dpa[0], pressure_dpa[3]];
            let rest = m.rested([self.control[LOWER_END_X].x, self.control[UPPER_END_X].x]);
            if m.centred {
                m.step_centred(dt, f0, flutter_percent, rest, pressure_dpa);
            } else {
                m.step(dt, f0, flutter_percent, rest, pressure_dpa);
            }
            self.time_s += dt;
            return;
        }
        if let Some(m) = self.classical.as_mut() {
            m.step(dt, pressure_dpa);
            self.time_s += dt;
            return;
        }
        let t = self.time_s;
        let [flutter_1, flutter_2, flutter_3] = FLUTTER_HZ;
        f0 += (flutter_percent / FLUTTER_MEASURE) * (f0 / PERCENT) * ((2.0 * PI * flutter_1 * t).sin() + (2.0 * PI * flutter_2 * t).sin() + (2.0 * PI * flutter_3 * t).sin());
        self.phase += f0 * dt * 2.0 * PI;
        const MAX_B: f64 = 0.28;
        let b = MAX_B * self.statics[JITTER].x / 100.0;
        const RAND_MAX: i64 = 2147483647;
        let mut xi = if self.rand() >= RAND_MAX / 2 { 1.0 } else { -1.0 };
        if self.jitter_band_limited && f0 > 0.0 {
            let a = (-2.0 * PI * f0 * dt).exp();
            self.jitter_rate = a * self.jitter_rate + (1.0 - a) * JITTER_GAIN * 2.0 * PI * b * xi / dt.sqrt();
            self.phase += self.jitter_rate * dt;
        } else {
            xi *= dt.sqrt();
            self.phase += 2.0 * PI * b * xi;
        }
        self.time_s += dt;
    }

    /**
        A step of folds stepped as one body with the air (Masses::step_exchange; its controls as set): the folds'
        places after it found from the air as it stands (`air`), the glottis laid at the middle of their move -- its
        derived parameters and its sections, as calc_geometry lays them -- and its time advanced, as calc_geometry and
        inc_time do together for the others. `supraglottal_dpa`: the pharynx's first section's pressure, for the laid
        glottis's filter, kept stepped so that what it gives reads the same either way. */
    // (their rest as the other steppings lay it: the law's own posture at the note wherever the law lays them)
    pub fn step_exchange(&mut self, dt: f64, air: &GlottisAir, supraglottal_dpa: f64) -> Exchanged {
        self.step_against(dt, air, supraglottal_dpa, None)
    }

    pub(crate) fn step_against(&mut self, dt: f64, air: &GlottisAir, supraglottal_dpa: f64, model: Option<&mut super::passive::PassiveModel>) -> Exchanged {
        Self::restrict(&mut self.control);
        Self::restrict(&mut self.statics);
        let own = !self.mended && self.rate_hz == AUDIO_SAMPLING_RATE_HZ as f64;
        let supraglottal = if own { self.supraglottal_pressure_filter.output_sample(supraglottal_dpa) } else { self.supraglottal_pressure_sections.output_sample(supraglottal_dpa) };
        self.supraglottal_pressure_dpa = supraglottal.clamp(-SUPRAGLOTTAL_BOUND_DPA, SUPRAGLOTTAL_BOUND_DPA);
        let (f0, flutter_percent) = (self.control[FREQUENCY].x, self.control[FLUTTER].x);
        let chink_area = self.control[CHINK_AREA].x;
        let m = self.masses.as_mut().expect("folds moved by the air");
        m.lung_dpa = self.control[PRESSURE].x;
        m.register = self.control[REGISTER].x;
        m.asked_hz = f0;
        let rest = m.rested([self.control[LOWER_END_X].x, self.control[UPPER_END_X].x]);
        let advance = |m: &mut Masses, drive: &GlottisAir| {
            m.traced_dpa = drive.now;
            m.step_exchange(dt, f0, flutter_percent, rest, chink_area, drive)
        };
        let moved = match model {
            Some(p) => p.fold_step(m, air, advance),
            None => advance(m, air),
        };
        let (g, back) = (moved.geometry, m.back(rest));
        self.open_steps.0 += 1;
        if g.apart() {
            self.open_steps.1 += 1;
        }
        let chink_length = self.statics[CHINK_LENGTH].x.max(LEAST_CHINK_LENGTH_CM);
        self.derived = Derived {
            length: g.cord_length,
            thickness: g.lengths[0] + g.lengths[1],
            amplitude: 0.0,
            lower_cord_x: back[0],
            upper_cord_x: back[1],
            lower_area: g.areas[0],
            upper_area: g.areas[1],
            chink_width: chink_area.max(0.0) / chink_length,
            sections: g.lengths,
            contact_cm2: g.contact_area(),
        };
        self.time_s += dt;
        moved
    }

    /// The supraglottal pressure as its filter last gave it (dPa).
    pub fn supraglottal_pressure(&self) -> f64 {
        self.supraglottal_pressure_dpa
    }

    pub fn tube_data(&self) -> ([f64; 2], [f64; 2]) {
        (self.derived.sections, [self.derived.lower_area, self.derived.upper_area])
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::fold_law::FoldLaw;

    /**
        The share of its steps in which the laid sung folds of `voice` stand apart at the front on both edges -- the
        flow's open quotient -- held at `f0` (Hz) and `over` times the threshold there, in `register`, the law's controls
        laid as a phrase lays them, no flutter, no jitter and nothing above the folds; its last `CYCLES` cycles. */
    // (no more than the laid glottis takes)
    fn open_share(voice: &str, f0: f64, over: f64, register: f64) -> (f64, f64) {
        const CYCLES: f64 = 40.0;
        let law = FoldLaw::read_sung(voice).expect("the sung folds' law");
        let (gap, contact, folds) = law.sung().expect("its sung folds");
        let threshold = (folds.kpa[0] + folds.kpa[1] * (f0 / folds.f0_mean_hz).powi(2)) * 1e4;
        let mut g = Glottis2025::new();
        let pressure = (over * threshold).min(g.control[PRESSURE].max);
        let at = law.at4(f0, pressure);
        g.sung = Some(folds);
        g.contact_cm = contact;
        g.statics[JITTER].x = 0.0;
        for (k, x) in [(FREQUENCY, f0), (PRESSURE, pressure), (LOWER_END_X, gap), (UPPER_END_X, gap), (CHINK_AREA, at[3]), (RELATIVE_AMPLITUDE, at[0]), (PHASE_LAG, at[1]), (PULSE_SHAPE, at[2]), (FLUTTER, 0.0), (REGISTER, register)] {
            g.control[k].x = x;
        }
        let dt = 1.0 / g.rate_hz;
        let steps = (CYCLES / f0 / dt) as usize;
        for i in 0..2 * steps {
            if i == steps {
                g.open_steps = (0, 0);
            }
            g.calc_geometry();
            g.inc_time(dt, &[0.0; 4]);
        }
        (g.open_steps.1 as f64 / g.open_steps.0 as f64, folds.quotient(f0, pressure, register))
    }

    /*
        (at every pulse shape, tabled or between, each closure from none to its most: within 2e-4 of a cycle, under a
        tenth of a step even at a soprano's C6, 1047 Hz, stepped at eight times 48 kHz) */
    #[test]
    fn an_edges_closing_level_gives_the_closure_asked() {
        const NEAR: f64 = 2e-4;
        for j in 0..=320 {
            let ps = -1.0 + j as f64 / 160.0;
            let most = (0..=4000).map(|i| shut_share((2.0 * PI * APPROACH_SPAN + (PI - 2.0 * PI * APPROACH_SPAN) * i as f64 / 4000.0).cos(), ps)).fold(0.0, f64::max);
            for i in 1..60 {
                let shut = i as f64 / 100.0;
                let got = shut_share(closing_level(shut, ps), ps);
                assert!((got - shut.min(most)).abs() < NEAR, "pulse shape {ps}: shut {got} for {shut} (its most {most})");
            }
        }
    }

    /*
        (a cycle at the highest pitch is some 120 steps, each edge's closing and opening counted to its step, and each
        edge's closing level read off its table within 2e-4: within two of a hundred. Up to 30 times the threshold,
        where the law's closure comes nearest the most its pulse shape allows -- a closure asked past it would be laid
        short, the flow open longer than asked: none was, over the law's whole span, the nearest 0.17 of a cycle
        within it, W02's at D4 in chest (26 November 2026; research/VOCALWIND_DEEPER_MODELS.md 1.12, *A closure past
        a pulse shape of 0.75*).) */
    #[test]
    fn the_sung_folds_part_for_the_quotient_asked_in_either_register() {
        const NEAR: f64 = 0.02;
        let mut missed = Vec::new();
        for (voice, pitches) in [("JD2:1", [110.0, 247.0, 370.0]), ("M01:1", [110.0, 247.0, 370.0]), ("W02:1", [165.0, 294.0, 392.0])] {
            for f0 in pitches {
                for over in [1.5, 2.0, 3.0, 5.0, 8.0, 16.0, 30.0] {
                    for register in [0.0, 0.5, 1.0] {
                        let (open, asked) = open_share(voice, f0, over, register);
                        if (open - asked).abs() >= NEAR {
                            missed.push(format!("{voice} at {f0} Hz, {over} times the threshold, register {register}: open {open:.3} of the cycle, asked {asked:.3}"));
                        }
                    }
                }
            }
        }
        assert!(missed.is_empty(), "{}", missed.join("\n"));
    }

    /*
        (a soft end of 1.5 at MIDI 60 and of 2 at 72: none at the floor and under it, half at the root of the ratio,
        all from it up, the ratio's log straight in MIDI between the pitches and held beyond them; a body's speakers'
        weighed in the log, one with none at 1; the switch's one ratio at every pitch) */
    #[test]
    fn m2s_contact_comes_from_none_at_its_floor_to_its_plateau_at_its_soft_ends_top() {
        let law = FoldLaw::read_sung("JD2:1").expect("the sung folds' law");
        let (_, _, folds) = law.sung().expect("its sung folds");
        let folds = SungFolds { m2_zone: SoftEnd::new(&[(60.0, 1.5), (72.0, 2.0)]).expect("a soft end"), ..folds };
        let hz = |midi: f64| 440.0 * 2f64.powf((midi - 69.0) / 12.0);
        for (midi, ratio) in [(60.0, 1.5f64), (66.0, 3f64.sqrt()), (72.0, 2.0), (50.0, 1.5), (80.0, 2.0)] {
            let floor = folds.softest * folds.threshold_dpa(hz(midi));
            for (over, share) in [(0.5, 0.0), (1.0, 0.0), (ratio.sqrt(), 0.5), (ratio, 1.0), (2.0 * ratio, 1.0)] {
                let contact = folds.m2_contact(hz(midi), floor * over);
                assert!((contact - share).abs() < 1e-9, "MIDI {midi}, {over} times the floor: contact {contact}, not {share}");
            }
            assert_eq!(folds.quotient(hz(midi), floor, 1.0), 1.0, "MIDI {midi}: M2 open throughout at its floor");
            assert!((folds.quotient(hz(midi), floor * ratio, 1.0) - folds.m2.quotient(hz(midi))).abs() < 1e-9, "MIDI {midi}: M2's plateau at its soft end's top");
        }
        let blended = SoftEnd::blend(&[(0.5, SoftEnd::new(&[(60.0, 2.0)]).expect("a soft end")), (0.5, SoftEnd::default())]).expect("a blend");
        assert!((blended.ln_ratio_at(60.0) - 0.5 * 2f64.ln()).abs() < 1e-12 && (blended.ln_ratio_at(80.0) - 0.5 * 2f64.ln()).abs() < 1e-12);
        for (ratio, share) in [(0.0, 1.0), (1.0, 1.0), (f64::INFINITY, 0.0)] {
            let one = SungFolds { m2_zone: SoftEnd::uniform(ratio), ..folds };
            for midi in [50.0, 66.0, 80.0] {
                let floor = one.softest * one.threshold_dpa(hz(midi));
                assert_eq!(one.m2_contact(hz(midi), floor * 100.0), share, "m2zone={ratio} at MIDI {midi}");
            }
        }
    }
}
