/*!
    The fold law (design C of .claude/handoffs/trunk-vocalwind.md; 16 November 2026, adopt design
    C): the modal shape's three controls of the Geometric glottis 2025 -- its relative amplitude, phase lag and
    pulse shape -- read at each moment from the pitch and the lung pressure over the threshold at that pitch, from the
    table the fold fit made for each speaker (native/vocaltract/fold-fit.mjs: the level 8.5 dB a doubling of the
    pressure over threshold, Titze & Sundberg 1992; their open quotient; Sundberg & Nordenberg 2006's alpha), so that a
    soft note is soft and a loud one loud and bright where 2.4's glottis swings its folds alike at every pressure.
    voices/fold-law.json (written by fold-law.mjs from the fit's results); the threshold Titze & Sundberg's,
    voices/measured-singing.json `threshold`. Between the fitted points straight along each pitch's pressures, in the log
    of the pressure over threshold, then straight between the pitches (MIDI), the relative amplitude in dB as the fit
    moved it; held at the nearest beyond them, no reach. The speakers' weighed by a body's blend, as its other values
    are. A phrase's controls take it as far as the glottis is in its modal shape (`apply`), so that a consonant's
    glottis keeps its own. Off unless asked (vtl-stream foldlaw=SPEAKER:WEIGHT,...): no default until it is heard.

    The sung folds (17 November 2026; trace the buzz on sung /u/ and adapt the available fitting
    tools): the same law made again by the source fit
    (native/vocaltract/source-fit.mjs) on a glottis that holds its folds apart as a singer's are at each effort
    (Glottis2025::sung) and meets softly (Glottis2025::contact_cm), its folds' rest gap closed and the chink behind
    them a fourth control -- voices/sung-folds.json (written by sung-folds.mjs), asked by vtl-stream
    sungfolds=SPEAKER:WEIGHT,... (`read_sung`): the table's four controls, each speaker's gap and contact softness,
    and the open quotient's law, a body's its speakers' weighed.

    The second laryngeal mechanism's own table (23 November 2026; research/VOCALWIND_DEEPER_MODELS.md 1.12, *M2's own
    law*): a speaker's `m2`, the same four controls fitted by the source fit at a register of 1 (source-fit.mjs
    --register) to what was measured of M2 against M1 on the same notes; a moment at a register r takes (1 - r) of
    M1's table and r of M2's, the amplitude in dB, the glottis laying M2's contact, thickness and lag on them
    (Glottis2025::sung). A speaker with none sings M1's table in either register. */

use crate::parting::along;
use crate::constants::WRITTEN;
use crate::v24::constants::AMBIENT_DENSITY_CGS;
use crate::v24::glottis::{SecondMechanism, SoftEnd, SungFolds, M2_LAW_POINTS, CHINK_AREA, FREQUENCY, LOWER_END_X, PHASE_LAG, PRESSURE, PULSE_SHAPE, REGISTER, RELATIVE_AMPLITUDE, UPPER_END_X};
use serde_json::Value;
use musebots_registry::arithmetic::{FOUR, PAIR};
use musebots_registry::units::{DB_AMPLITUDE, DECADE, DPA_PER_CM_H2O};
use std::f64::consts::PI;

include!(concat!(env!("OUT_DIR"), "/registry-level.rs"));

/// The controls the law gives, in the glottis's order: relative amplitude, phase lag, pulse shape.
pub const CONTROLS: [usize; 3] = [RELATIVE_AMPLITUDE, PHASE_LAG, PULSE_SHAPE];
/// The least relative amplitude the fit moved to (fold-fit.mjs RANGES, 40 dB under the folds' full swing).
const LEAST_DB: f64 = -40.0;

/**
    A pitch's fitted points: their pressures over threshold (logs) and each one's controls (the amplitude in dB; the
    fourth the chink, the sung folds' alone). */
#[derive(Clone)]
struct Pitch {
    midi: f64,
    over: Vec<f64>,
    shapes: Vec<[f64; 4]>,
}

/**
    A speaker's table and its threshold's law; the sung folds' rest gap, contact softness and open quotient's k2, and
    their second mechanism's table (`m2`; empty: M1's in either register). */
#[derive(Clone)]
struct Table {
    pitches: Vec<Pitch>,
    m2: Vec<Pitch>,
    kpa: [f64; 2],
    f0_mean_hz: f64,
    sung: Option<Sung>,
}

/**
    What the sung folds add to a speaker's table: its voice's second mechanism as measured singers' of that voice among
    them, and the speaker's own M2 soft end (SungFolds::m2_zone; none where it has none read) above the least a singer
    sings at (`softest`). */
#[derive(Clone, Copy)]
struct Sung {
    gap_cm: f64,
    contact_cm: f64,
    k2: f64,
    m2: SecondMechanism,
    softest: f64,
    m2_zone: SoftEnd,
}

/// The law for a body: its speakers' tables and their weights (summing to 1).
#[derive(Clone)]
pub struct FoldLaw {
    speakers: Vec<(String, f64, Table)>,
}

/// The phonation threshold's two constants (kPa): voices/measured-singing.json `threshold.kpa`, Titze & Sundberg 1992's eq. (37).
pub fn threshold_kpa() -> Result<[f64; PAIR], String> {
    kpa_of(&voices_file("measured-singing.json")?["threshold"])
}

fn kpa_of(threshold: &Value) -> Result<[f64; PAIR], String> {
    numbers(&threshold["kpa"]).and_then(|k| k.try_into().ok()).ok_or_else(|| "voices/measured-singing.json: threshold.kpa, two numbers".to_string())
}

/**
    The least lung pressure a trained singer sings at, over the threshold (voices/measured-singing.json
    `threshold.softest_over_threshold`: Titze & Sundberg 1992) -- the floor of a pitch's pressures. */
pub fn softest_over_threshold() -> Result<f64, String> {
    softest_of(&voices_file("measured-singing.json")?["threshold"])
}

fn softest_of(threshold: &Value) -> Result<f64, String> {
    threshold["softest_over_threshold"].as_f64().filter(|x| *x >= 1.0).ok_or_else(|| "voices/measured-singing.json: threshold.softest_over_threshold, 1 or more".to_string())
}

/**
    A fold's medial thickness as measured in chest and in head voice (voices/measured-singing.json
    `register.thickness`): each its pitch and its thickness (Hz, mm), chest's then head's. */
pub fn measured_thickness() -> Result<((f64, f64), (f64, f64)), String> {
    let measured = voices_file("measured-singing.json")?;
    let at = |which: &str| -> Result<(f64, f64), String> {
        let m = &measured["register"]["thickness"][which];
        match (m["hz"].as_f64(), m["mm"].as_f64()) {
            (Some(hz), Some(mm)) if hz > 0.0 && mm > 0.0 => Ok((hz, mm)),
            _ => Err(format!("voices/measured-singing.json: register.thickness.{which}, its hz and mm")),
        }
    };
    Ok((at("chest")?, at("head")?))
}

/**
    The second laryngeal mechanism as measured on singers of `voice` (men, women: voices/measured-singing.json
    `register`): its open quotient's law by the pitch (`openByPitch`), and its folds' thinning. */
pub fn second_mechanism(voice: &str) -> Result<SecondMechanism, String> {
    let measured = voices_file("measured-singing.json")?;
    let law = &measured["register"]["openByPitch"][voice];
    let points: Vec<(f64, f64)> = match (numbers(&law["midi"]), numbers(&law["open"])) {
        (Some(midi), Some(open)) if !midi.is_empty() && midi.len() == open.len() && midi.len() <= M2_LAW_POINTS && midi.windows(2).all(|w| w[0] < w[1]) && open.iter().all(|q| (0.0..1.0).contains(q)) => {
            midi.into_iter().zip(open).collect()
        }
        _ => return Err(format!("voices/measured-singing.json: register.openByPitch.{voice}: its midi, ascending, and as many open quotients, each a share, 1 to {M2_LAW_POINTS} of them")),
    };
    let (chest, head) = measured_thickness()?;
    Ok(SecondMechanism::measured(&points, chest, head))
}

/**
    How loud untrained men or women are (voices/measured-singing.json): their level `cm` before their mouths at a lung
    pressure, their pitch making no difference (`loudness`), and the loudest they get at a pitch, with its spread among them
    (`sulter1995`). */
#[derive(Clone, Debug)]
pub struct Loudness {
    cm: f64,
    dpa: f64,
    db: f64,
    doubled_db: f64,
    loudest_at: Vec<f64>,
    loudest_db: Vec<f64>,
    spread_db: Vec<f64>,
}

impl Loudness {
    /// The rise in level for this pressure ratio, before the pitch-dependent ceiling.
    pub(crate) fn rise_db(&self, ratio: f64) -> f64 {
        self.doubled_db * ratio.log2()
    }

    /// How much louder they are for each doubling of their breath's pressure (dB).
    pub fn doubled_db(&self) -> f64 {
        self.doubled_db
    }

    /// Their level at a pitch (Hz) and a lung pressure (dPa), and its spread (dB): what that pressure gives, no louder than they get at that pitch.
    pub fn at(&self, hz: f64, dpa: f64) -> (f64, f64) {
        let there = |row: &[f64]| along(&self.loudest_at, row, hz.log2());
        ((self.db + self.rise_db(dpa / self.dpa)).min(there(&self.loudest_db)), there(&self.spread_db))
    }

    /// What a meter there reads of a voice's sound `level_db` re full scale (dB SPL): a point source's pressure, its flow growing by the sound over WRITTEN.
    pub fn metered_db(&self, level_db: f64) -> f64 {
        let dpa = AMBIENT_DENSITY_CGS / (FOUR * PI * self.cm * WRITTEN);
        level_db + DB_AMPLITUDE * (dpa / (DECADE * HEARING_PA)).log10()
    }
}

/// How loud untrained speakers are, `voice` men or women.
pub fn loudness(voice: &str) -> Result<Loudness, String> {
    let measured = voices_file("measured-singing.json")?;
    let (law, loudest) = (&measured["loudness"], &measured["sulter1995"]["groups"][format!("{voice} untrained")]);
    let number = |of: &Value, name: &str| of[name].as_f64().filter(|x| *x > 0.0).ok_or_else(|| format!("voices/measured-singing.json: loudness, {name} for {voice}"));
    let row = |name: &str| numbers(&loudest[name]).filter(|row| !row.is_empty() && numbers(&loudest["hz"]).is_some_and(|hz| hz.len() == row.len())).ok_or_else(|| format!("voices/measured-singing.json: sulter1995, {name} of {voice} untrained, one a pitch"));
    Ok(Loudness {
        cm: number(law, "cm")?,
        dpa: DPA_PER_CM_H2O * number(law, "cm_h2o")?,
        db: number(&law[voice], "db")?,
        doubled_db: number(&law[voice], "doubled_db")?,
        loudest_at: row("hz")?.into_iter().map(f64::log2).collect(),
        loudest_db: row("max")?,
        spread_db: row("max_sd")?,
    })
}

fn voices_file(name: &str) -> Result<Value, String> {
    let path = format!("{}/voices/{name}", crate::home());
    crate::read_json(&path)
}

fn numbers(v: &Value) -> Option<Vec<f64>> {
    v.as_array()?.iter().map(|x| x.as_f64()).collect()
}

/// Where `x` falls along `grid` (ascending): the point before it and how far toward the next (0 to 1), held at the ends.
fn place(grid: &[f64], x: f64) -> (usize, f64) {
    let n = grid.len();
    if n < 2 || x <= grid[0] {
        return (0, 0.0);
    }
    if x >= grid[n - 1] {
        return (n - 2, 1.0);
    }
    let i = grid.windows(2).position(|w| x < w[1]).unwrap_or(n - 2);
    (i, (x - grid[i]) / (grid[i + 1] - grid[i]))
}

fn between(a: [f64; 4], b: [f64; 4], s: f64) -> [f64; 4] {
    std::array::from_fn(|k| a[k] + s * (b[k] - a[k]))
}

impl Pitch {
    fn at(&self, over: f64) -> [f64; 4] {
        let (j, s) = place(&self.over, over);
        between(self.shapes[j], self.shapes[(j + 1).min(self.shapes.len() - 1)], s)
    }
}

/**
    The phonation threshold at `f0_hz` (dPa): Titze & Sundberg 1992's eq. (37), from its two constants (kPa) and the
    voice's mean F0 -- the one place Rust writes it (the sung folds' law and the glottis's sung folds read it; JavaScript's:
    public/shared/vocal/sung-pressure.js thresholdDpa). */
pub fn threshold_dpa(kpa: [f64; 2], f0_mean_hz: f64, f0_hz: f64) -> f64 {
    (kpa[0] + kpa[1] * (f0_hz / f0_mean_hz).powi(2)) * crate::constants::DPA_PER_KPA
}

impl Table {
    /// The phonation threshold at `f0_hz` (dPa).
    fn threshold_dpa(&self, f0_hz: f64) -> f64 {
        threshold_dpa(self.kpa, self.f0_mean_hz, f0_hz)
    }

    /**
        A table's controls (`pitches`, M1's or M2's) at `f0_hz` and a lung pressure of `pressure_dpa`, the relative
        amplitude in dB. */
    fn read(&self, pitches: &[Pitch], f0_hz: f64, pressure_dpa: f64) -> [f64; 4] {
        let f0 = f0_hz.max(1.0);
        let midi = 69.0 + 12.0 * (f0 / 440.0).log2();
        let over = (pressure_dpa.max(1e-6) / self.threshold_dpa(f0)).ln();
        let grid: Vec<f64> = pitches.iter().map(|p| p.midi).collect();
        let (i, s) = place(&grid, midi);
        let near = pitches[i].at(over);
        let far = pitches[(i + 1).min(pitches.len() - 1)].at(over);
        between(near, far, s)
    }

    /**
        The controls at `f0_hz`, a lung pressure of `pressure_dpa` and a register of `register` (0, M1, to 1, M2: M1's
        table toward M2's by the share, where the speaker has one), the relative amplitude as a factor. */
    fn at(&self, f0_hz: f64, pressure_dpa: f64, register: f64) -> [f64; 4] {
        let mut out = self.read(&self.pitches, f0_hz, pressure_dpa);
        if register > 0.0 && !self.m2.is_empty() {
            out = between(out, self.read(&self.m2, f0_hz, pressure_dpa), register.min(1.0));
        }
        out[0] = 10f64.powf(out[0] / 20.0);
        out
    }
}

/**
    A table's pitches as a law's file gives them (`pitches`: each its MIDI, its pressures over threshold and a shape
    of `width` controls at each), the relative amplitude taken into dB. */
fn pitches_of(v: &Value, name: &str, id: &str, width: usize) -> Result<Vec<Pitch>, String> {
    let mut pitches = Vec::new();
    for p in v.as_array().ok_or_else(|| format!("{name}: {id}'s pitches"))? {
        let midi = p["midi"].as_f64().ok_or_else(|| format!("{name}: {id}: a pitch's midi"))?;
        let over: Vec<f64> = numbers(&p["overThreshold"]).ok_or_else(|| format!("{name}: {id} {midi}: its pressures"))?.iter().map(|x| x.ln()).collect();
        let shapes: Vec<[f64; 4]> = p["shapes"]
            .as_array()
            .and_then(|a| a.iter().map(|x| numbers(x).filter(|v| v.len() == width).map(|v| [(20.0 * v[0].max(1e-12).log10()).max(LEAST_DB), v[1], v[2], v.get(3).copied().unwrap_or(0.0)])).collect())
            .ok_or_else(|| format!("{name}: {id} {midi}: its shapes, {width} controls each"))?;
        if shapes.is_empty() || shapes.len() != over.len() {
            return Err(format!("{name}: {id} {midi}: a shape for each pressure"));
        }
        pitches.push(Pitch { midi, over, shapes });
    }
    if pitches.is_empty() {
        return Err(format!("{name}: {id}: no pitches"));
    }
    pitches.sort_by(|a, b| a.midi.total_cmp(&b.midi));
    Ok(pitches)
}

impl FoldLaw {
    /**
        The law for a body of `weights`, SPEAKER:WEIGHT,... (each a speaker voices/fold-law.json has), the weights taken
        over their sum. */
    pub fn read(weights: &str) -> Result<FoldLaw, String> {
        FoldLaw::read_from("fold-law.json", "foldlaw", weights)
    }

    /**
        The sung folds' law for a body of `weights` (voices/sung-folds.json): its table's four controls, each speaker's
        rest gap and contact softness, the open quotient's law. */
    pub fn read_sung(weights: &str) -> Result<FoldLaw, String> {
        FoldLaw::read_from("sung-folds.json", "sungfolds", weights)
    }

    fn read_from(name: &str, switch: &str, weights: &str) -> Result<FoldLaw, String> {
        FoldLaw::read_law(&voices_file(name)?, name, switch, weights)
    }

    /// The law for a body of `weights` from a law's file as read (`law`, voices/`name`, asked by vtl-stream `switch`).
    /*
        (the sung folds': four controls a shape, a gap and a contact softness a speaker, the open quotient's k2 a voice)

        (the sung folds' second mechanism, where the speaker has its own table: its `m2`; one whose every point the
        register fit left out, M1's in either register, as one with none)

        (its M2 soft end where it has one read: m2.zone, its ratio, 1 or more, at each of its pitches) */
    fn read_law(law: &Value, name: &str, switch: &str, weights: &str) -> Result<FoldLaw, String> {
        let sung = law["openQuotient"].is_object();
        let measured = voices_file("measured-singing.json")?;
        let threshold = &measured["threshold"];
        let kpa = kpa_of(threshold)?;
        let softest = softest_of(threshold)?;
        let mut speakers = Vec::new();
        for part in weights.split(',').filter(|p| !p.is_empty()) {
            let (id, w) = part.split_once(':').ok_or_else(|| format!("{switch}={weights}: SPEAKER:WEIGHT,..."))?;
            let w: f64 = w.parse().ok().filter(|w: &f64| *w >= 0.0 && w.is_finite()).ok_or_else(|| format!("{switch}: {part}: a weight, 0 or more"))?;
            let s = &law["speakers"][id];
            let voice = s["voice"].as_str().ok_or_else(|| format!("{switch}: no speaker {id} in voices/{name}"))?;
            let f0_mean_hz = threshold["f0_mean_hz"][voice].as_f64().ok_or_else(|| format!("voices/measured-singing.json: threshold.f0_mean_hz.{voice}"))?;
            let width = if sung { 4 } else { 3 };
            let pitches = pitches_of(&s["pitches"], name, id, width)?;
            let none = s["m2"].is_null() || s["m2"]["pitches"].as_array().is_some_and(|a| a.is_empty());
            let m2 = if sung && !none { pitches_of(&s["m2"]["pitches"], name, &format!("{id}'s m2"), width)? } else { Vec::new() };
            let folds = if sung {
                let number = |v: &Value, what: &str| v.as_f64().filter(|x| *x >= 0.0).ok_or_else(|| format!("{name}: {id}: its {what}"));
                let zone = &s["m2"]["zone"];
                let m2_zone = if zone.is_null() {
                    SoftEnd::default()
                } else {
                    match (numbers(&zone["midi"]), numbers(&zone["ratio"])) {
                        (Some(midi), Some(ratio)) if !midi.is_empty() && midi.len() == ratio.len() => SoftEnd::new(&midi.into_iter().zip(ratio).collect::<Vec<_>>()).map_err(|e| format!("{name}: {id}: its m2.zone: {e}"))?,
                        _ => return Err(format!("{name}: {id}: its m2.zone, its midi and as many ratios")),
                    }
                };
                Some(Sung { gap_cm: number(&s["gap_cm"], "gap_cm")?, contact_cm: number(&s["contact_cm"], "contact_cm")?, k2: number(&law["openQuotient"]["k2"][voice], "voice's k2 (openQuotient.k2)")?, m2: second_mechanism(voice)?, softest, m2_zone })
            } else {
                None
            };
            speakers.push((id.to_string(), w, Table { pitches, m2, kpa: [kpa[0], kpa[1]], f0_mean_hz, sung: folds }));
        }
        let total: f64 = speakers.iter().map(|s| s.1).sum();
        if !(total > 0.0) {
            return Err(format!("{switch}={weights}: no weight"));
        }
        for s in speakers.iter_mut() {
            s.1 /= total;
        }
        Ok(FoldLaw { speakers })
    }

    /**
        The modal shape's controls at `f0_hz` and a lung pressure of `pressure_dpa`: relative amplitude, phase lag,
        pulse shape. */
    pub fn at(&self, f0_hz: f64, pressure_dpa: f64) -> [f64; 3] {
        let v = self.at4(f0_hz, pressure_dpa);
        [v[0], v[1], v[2]]
    }

    /// The same with the chink (cm2), the sung folds' fourth control (nothing in the first law's).
    pub fn at4(&self, f0_hz: f64, pressure_dpa: f64) -> [f64; 4] {
        self.at_register(f0_hz, pressure_dpa, 0.0)
    }

    /**
        The four at a register of `register` (REGISTER: 0, M1, to 1, M2): each speaker's M1 table toward its M2 table by
        the share, where it has one. */
    pub fn at_register(&self, f0_hz: f64, pressure_dpa: f64, register: f64) -> [f64; 4] {
        let mut out = [0.0; 4];
        for (_, w, table) in &self.speakers {
            let v = table.at(f0_hz, pressure_dpa, register);
            for k in 0..4 {
                out[k] += w * v[k];
            }
        }
        out
    }

    /// Whether any of its speakers has a second mechanism's own table.
    pub fn has_m2(&self) -> bool {
        self.speakers.iter().any(|(_, _, t)| !t.m2.is_empty())
    }

    /**
        The sung folds' rest gap at the vocal processes (cm) and contact softness (cm), the body's speakers' weighed; and
        the open quotient's law on its glottis (k2, the threshold's mean pitch and the second mechanism's, each speaker's
        voice's, weighed alike: `second_mechanism`, SecondMechanism::blend), M2's soft end the speakers' weighed in the
        log of its ratio (one with none at 1: SoftEnd::blend). None: the first law. */
    pub fn sung(&self) -> Option<(f64, f64, SungFolds)> {
        let (mut gap, mut contact, mut k2, mut f0_mean_hz, mut kpa, mut m2) = (0.0, 0.0, 0.0, 0.0, [0.0; 2], Vec::new());
        let (mut softest, mut zones) = (0.0, Vec::new());
        for (_, w, table) in &self.speakers {
            let s = table.sung?;
            gap += w * s.gap_cm;
            contact += w * s.contact_cm;
            k2 += w * s.k2;
            f0_mean_hz += w * table.f0_mean_hz;
            kpa = table.kpa;
            m2.push((*w, s.m2));
            softest = s.softest;
            zones.push((*w, s.m2_zone));
        }
        Some((gap, contact, SungFolds { k2, kpa, f0_mean_hz, gap_cm: gap, m2: SecondMechanism::blend(&m2)?, softest, m2_zone: SoftEnd::blend(&zones)? }))
    }

    /**
        A phrase's glottis curves (v24::gestural::Curves glottis: F0 in Hz, the lung pressure in dPa, the register as
        laid: so lay it first) given the law: each sample's three controls moved by its share in the modal shape
        (`modal_weight`, GesturalScore::glottal_shape_weight) of the law's values at its register less the modal shape's
        own (`modal`, the glottis's controls). */
    // (the sung folds': the chink the law's, the rest gap the speaker's sung one, on both edges)
    pub fn apply(&self, glottis: &mut [Vec<f64>], modal_weight: &[f64], modal: &[f64]) {
        let n = modal_weight.len().min(glottis[FREQUENCY].len());
        let sung = self.sung();
        for i in 0..n {
            let w = modal_weight[i].clamp(0.0, 1.0);
            if w == 0.0 {
                continue;
            }
            let register = glottis.get(REGISTER).and_then(|r| r.get(i)).copied().unwrap_or(0.0);
            let law = self.at_register(glottis[FREQUENCY][i], glottis[PRESSURE][i], register);
            for (k, &c) in CONTROLS.iter().enumerate() {
                glottis[c][i] += w * (law[k] - modal[c]);
            }
            if let Some((gap, _, _)) = sung {
                glottis[CHINK_AREA][i] += w * (law[3] - modal[CHINK_AREA]);
                for c in [LOWER_END_X, UPPER_END_X] {
                    glottis[c][i] += w * (gap - modal[c]);
                }
            }
        }
    }

    /// The speakers and their weights, as read.
    pub fn weights(&self) -> Vec<(String, f64)> {
        self.speakers.iter().map(|(id, w, _)| (id.clone(), *w)).collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /*
        (At each fitted point, the fit's controls.)

        (Beyond its pitches and pressures, held at the nearest.)

        (Two speakers half each: half of each one's.)

        (A sample half in the modal shape moved half the way to the law; one out of it not at all.)

        (The first law gives no sung folds.) */
    #[test]
    fn the_law_meets_its_points_and_holds_beyond_them() {
        let law = FoldLaw::read("JD2:1").expect("JD2's law");
        let file = voices_file("fold-law.json").unwrap();
        let measured = voices_file("measured-singing.json").unwrap();
        let (kpa, mean) = (numbers(&measured["threshold"]["kpa"]).unwrap(), measured["threshold"]["f0_mean_hz"]["men"].as_f64().unwrap());
        let hz = |midi: f64| 440.0 * 2f64.powf((midi - 69.0) / 12.0);
        let threshold = |f0: f64| (kpa[0] + kpa[1] * (f0 / mean).powi(2)) * 1e4;
        for p in file["speakers"]["JD2"]["pitches"].as_array().unwrap() {
            let f0 = hz(p["midi"].as_f64().unwrap());
            for (over, shape) in numbers(&p["overThreshold"]).unwrap().iter().zip(p["shapes"].as_array().unwrap()) {
                let want = numbers(shape).unwrap();
                let got = law.at(f0, over * threshold(f0));
                assert!((got[0] - want[0].max(0.01)).abs() < 1e-9 && (got[1] - want[1]).abs() < 1e-9 && (got[2] - want[2]).abs() < 1e-9, "{got:?} against {want:?}");
            }
        }
        let near = |a: [f64; 3], b: [f64; 3]| (0..3).all(|k| (a[k] - b[k]).abs() < 1e-9);
        assert!(near(law.at(hz(30.0), 0.5 * threshold(hz(30.0))), law.at(hz(45.0), 1.5 * threshold(hz(45.0)))));
        assert!(near(law.at(hz(90.0), 100.0 * threshold(hz(90.0))), law.at(hz(66.0), 1e3 * threshold(hz(66.0)))));
        let (a, b, both) = (FoldLaw::read("JD2:1").unwrap(), FoldLaw::read("M01:1").unwrap(), FoldLaw::read("JD2:0.5,M01:0.5").unwrap());
        let (x, y, z) = (a.at(150.0, 6000.0), b.at(150.0, 6000.0), both.at(150.0, 6000.0));
        for k in 0..3 {
            assert!((z[k] - 0.5 * (x[k] + y[k])).abs() < 1e-12);
        }
        let mut curves: Vec<Vec<f64>> = vec![vec![0.0; 2]; crate::v24::glottis::NUM_CONTROL_PARAMS];
        curves[FREQUENCY] = vec![150.0; 2];
        curves[PRESSURE] = vec![6000.0; 2];
        let modal: Vec<f64> = (0..crate::v24::glottis::NUM_CONTROL_PARAMS).map(|k| if k == RELATIVE_AMPLITUDE { 1.0 } else { 0.25 }).collect();
        for &c in &CONTROLS {
            curves[c] = vec![modal[c]; 2];
        }
        a.apply(&mut curves, &[0.5, 0.0], &modal);
        for (k, &c) in CONTROLS.iter().enumerate() {
            assert!((curves[c][0] - (modal[c] + 0.5 * (x[k] - modal[c]))).abs() < 1e-12);
            assert_eq!(curves[c][1], modal[c]);
        }
        assert!(a.sung().is_none());
    }

    /*
        (At each fitted point, the fit's four controls.)

        (Its gap, its contact softness, and the open quotient's law for its glottis: the file's.)

        (Its second mechanism the measured singers' of her voice: M2's open quotient the women's law at each of its
        pitches, straight between them, held beyond; the folds' thinning the measured ratio over the laid folds' own
        between the two pitches, a root of the pitches' ratio.)

        (A body of a man and a woman, half each: at every pitch the mean of the two voices' laws, beyond the men's last
        point too, where theirs is held.)

        (A phrase's sample in the modal shape takes the law's chink and the sung gap on both edges; one out of it none.
        Both in M1, as at4: her m2 is read at its own register, below.) */
    #[test]
    fn the_sung_folds_law_meets_its_points_and_gives_the_glottis_its_gap_contact_and_quotient() {
        let law = FoldLaw::read_sung("W02:1").expect("W02's sung folds");
        let file = voices_file("sung-folds.json").unwrap();
        let measured = voices_file("measured-singing.json").unwrap();
        let (kpa, mean) = (numbers(&measured["threshold"]["kpa"]).unwrap(), measured["threshold"]["f0_mean_hz"]["women"].as_f64().unwrap());
        let hz = |midi: f64| 440.0 * 2f64.powf((midi - 69.0) / 12.0);
        let threshold = |f0: f64| (kpa[0] + kpa[1] * (f0 / mean).powi(2)) * 1e4;
        let own = &file["speakers"]["W02"];
        for p in own["pitches"].as_array().unwrap() {
            let f0 = hz(p["midi"].as_f64().unwrap());
            for (over, shape) in numbers(&p["overThreshold"]).unwrap().iter().zip(p["shapes"].as_array().unwrap()) {
                let want = numbers(shape).unwrap();
                let got = law.at4(f0, over * threshold(f0));
                assert!((got[0] - want[0].max(0.01)).abs() < 1e-9 && (1..4).all(|k| (got[k] - want[k]).abs() < 1e-9), "{got:?} against {want:?}");
            }
        }
        let (gap, contact, folds) = law.sung().expect("the sung folds'");
        assert_eq!(gap, own["gap_cm"].as_f64().unwrap());
        assert_eq!(contact, own["contact_cm"].as_f64().unwrap());
        assert_eq!(folds.k2, file["openQuotient"]["k2"]["women"].as_f64().unwrap());
        assert_eq!((folds.f0_mean_hz, folds.kpa, folds.gap_cm), (mean, [kpa[0], kpa[1]], gap));
        let register = &measured["register"];
        let women = &register["openByPitch"]["women"];
        let (midi, open) = (numbers(&women["midi"]).unwrap(), numbers(&women["open"]).unwrap());
        for k in 0..midi.len() {
            assert!((folds.m2.quotient(hz(midi[k])) - open[k]).abs() < 1e-12, "{} at {}", folds.m2.quotient(hz(midi[k])), midi[k]);
            if k + 1 < midi.len() {
                let half = folds.m2.quotient(hz((midi[k] + midi[k + 1]) / 2.0));
                assert!((half - (open[k] + open[k + 1]) / 2.0).abs() < 1e-12, "{half} between {} and {}", midi[k], midi[k + 1]);
            }
        }
        assert_eq!((folds.m2.quotient(hz(midi[0] - 12.0)), folds.m2.quotient(hz(midi[midi.len() - 1] + 12.0))), (open[0], open[open.len() - 1]));
        let (chest, head) = (&register["thickness"]["chest"], &register["thickness"]["head"]);
        let thinning = head["mm"].as_f64().unwrap() / chest["mm"].as_f64().unwrap() / (chest["hz"].as_f64().unwrap() / head["hz"].as_f64().unwrap()).sqrt();
        assert!((folds.m2.thickness - thinning).abs() < 1e-15 && folds.m2.thickness > 0.7 && folds.m2.thickness < 0.8, "{:?}", folds.m2);
        let (_, _, both) = FoldLaw::read_sung("JD2:1,W02:1").unwrap().sung().unwrap();
        let (men, women) = (second_mechanism("men").unwrap(), second_mechanism("women").unwrap());
        for j in 0..=60 {
            let m = 45.0 + 0.75 * j as f64;
            let want = (men.quotient_at_midi(m) + women.quotient_at_midi(m)) / 2.0;
            assert!((both.m2.quotient_at_midi(m) - want).abs() < 1e-12, "MIDI {m}: {} for {want}", both.m2.quotient_at_midi(m));
        }
        let n = crate::v24::glottis::NUM_CONTROL_PARAMS;
        let mut curves: Vec<Vec<f64>> = vec![vec![0.05; 2]; n];
        curves[FREQUENCY] = vec![300.0; 2];
        curves[PRESSURE] = vec![9000.0; 2];
        curves[REGISTER] = vec![0.0; 2];
        let modal: Vec<f64> = vec![0.05; n];
        law.apply(&mut curves, &[1.0, 0.0], &modal);
        let at = law.at4(300.0, 9000.0);
        assert!((curves[CHINK_AREA][0] - at[3]).abs() < 1e-12 && (curves[LOWER_END_X][0] - gap).abs() < 1e-12 && (curves[UPPER_END_X][0] - gap).abs() < 1e-12);
        assert_eq!((curves[CHINK_AREA][1], curves[LOWER_END_X][1]), (0.05, 0.05));
    }

    /*
        (At each point of a speaker's m2 in the file, at a register of 1, the register fit's four controls.)

        (A speaker with no m2, or one whose every point the fit left out, sings M1's in either register.)

        (An m2 as sung-folds.mjs --m2 writes one: at a register of 0, M1's bit for bit; at 1, its own, twice the
        threshold halfway between its two pressures in the log; between, straight, the amplitude in dB; beyond 1,
        held.)

        (A phrase's samples take the law at their own register: one in M2, one in M1.)

        (A body of two, one with an m2: in M2, half of its M2 and half of the other's M1.) */
    #[test]
    fn the_second_mechanism_sings_its_own_table_by_the_register_and_m1_where_a_speaker_has_none() {
        let hz = |midi: f64| 440.0 * 2f64.powf((midi - 69.0) / 12.0);
        let db = |x: f64| 20.0 * x.log10();
        let file = voices_file("sung-folds.json").unwrap();
        for (id, s) in file["speakers"].as_object().unwrap() {
            let Some(m2) = s["m2"]["pitches"].as_array().filter(|a| !a.is_empty()) else { continue };
            let law = FoldLaw::read_sung(&format!("{id}:1")).unwrap();
            for p in m2 {
                let f0 = hz(p["midi"].as_f64().unwrap());
                for (over, shape) in numbers(&p["overThreshold"]).unwrap().iter().zip(p["shapes"].as_array().unwrap()) {
                    let want = numbers(shape).unwrap();
                    let got = law.at_register(f0, over * law.speakers[0].2.threshold_dpa(f0), 1.0);
                    assert!((got[0] - want[0].max(0.01)).abs() < 1e-9 && (1..4).all(|k| (got[k] - want[k]).abs() < 1e-9), "{id}: {got:?} against {want:?}");
                }
            }
        }
        let mut file = file;
        let mut read = |m2: Value| {
            file["speakers"]["W02"]["m2"] = m2;
            FoldLaw::read_law(&file, "sung-folds.json", "sungfolds", "W02:1").unwrap()
        };
        let (none, emptied) = (read(Value::Null), read(serde_json::json!({ "pitches": [], "leftOut": [] })));
        let f0 = hz(62.0);
        let dpa = 2.0 * none.speakers[0].2.threshold_dpa(f0);
        let m1 = none.at4(f0, dpa);
        for law in [&none, &emptied] {
            assert!(!law.has_m2());
            assert_eq!(law.at_register(f0, dpa, 1.0), m1);
        }
        let (a, b) = ([0.5, 0.3, 0.2, 0.01], [1.0, 0.1, 0.4, 0.02]);
        let m2 = serde_json::json!({ "pitches": [{ "midi": 62.0, "overThreshold": [1.0, 4.0], "shapes": [a, b] }], "leftOut": [] });
        let law = read(m2.clone());
        assert!(law.has_m2());
        assert_eq!(law.at_register(f0, dpa, 0.0), m1);
        let own: [f64; 4] = std::array::from_fn(|k| if k == 0 { 10f64.powf((db(a[0]) + db(b[0])) / 40.0) } else { 0.5 * (a[k] + b[k]) });
        let head = law.at_register(f0, dpa, 1.0);
        assert!((0..4).all(|k| (head[k] - own[k]).abs() < 1e-12), "{head:?} against {own:?}");
        let half = law.at_register(f0, dpa, 0.5);
        let want: [f64; 4] = std::array::from_fn(|k| if k == 0 { 10f64.powf((db(m1[0]) + db(own[0])) / 40.0) } else { 0.5 * (m1[k] + own[k]) });
        assert!((0..4).all(|k| (half[k] - want[k]).abs() < 1e-12), "{half:?} against {want:?}");
        assert_eq!(law.at_register(f0, dpa, 1.5), head);
        let n = crate::v24::glottis::NUM_CONTROL_PARAMS;
        let mut curves: Vec<Vec<f64>> = vec![vec![0.05; 2]; n];
        curves[FREQUENCY] = vec![f0; 2];
        curves[PRESSURE] = vec![dpa; 2];
        curves[REGISTER] = vec![1.0, 0.0];
        law.apply(&mut curves, &[1.0, 1.0], &vec![0.05; n]);
        for (k, &c) in CONTROLS.iter().enumerate().chain([(3, &CHINK_AREA)]) {
            assert!((curves[c][0] - head[k]).abs() < 1e-12 && (curves[c][1] - m1[k]).abs() < 1e-12, "{c}: {:?}", (curves[c][0], curves[c][1]));
        }
        file["speakers"]["JD2"]["m2"] = m2;
        file["speakers"]["M01"]["m2"] = Value::Null;
        let body = FoldLaw::read_law(&file, "sung-folds.json", "sungfolds", "JD2:0.5,M01:0.5").unwrap();
        let (f, p) = (hz(50.0), 8000.0);
        let (x, y, z) = (body.speakers[0].2.at(f, p, 1.0), body.speakers[1].2.at(f, p, 0.0), body.at_register(f, p, 1.0));
        assert!((0..4).all(|k| (z[k] - 0.5 * (x[k] + y[k])).abs() < 1e-12) && body.speakers[1].2.at(f, p, 1.0) == y);
    }

    /// People are as loud as measured at the pressure it was measured at, louder by so much for each doubling of it, and nowhere louder than they get at a pitch; and a meter reads a flow growing by a litre a second in a millisecond 30 cm off as 3 Pa, 103.6 dB.
    #[test]
    fn people_are_as_loud_as_measured() {
        let men = loudness("men").unwrap();
        let cm = |cm: f64| cm * DPA_PER_CM_H2O;
        assert_eq!(men.at(200.0, cm(10.0)).0, 80.0);
        assert!((men.at(200.0, cm(20.0)).0 - 89.3).abs() < 1e-9 && (men.at(200.0, cm(5.0)).0 - 70.7).abs() < 1e-9);
        assert_eq!(men.at(107.1, cm(20.0)), (77.2, 6.71));
        assert_eq!(men.at(50.0, cm(10.0)), (59.2, 10.15));
        assert!((men.metered_db(0.0) - 103.6).abs() < 0.05, "{}", men.metered_db(0.0));
        assert_eq!(loudness("women").unwrap().at(440.0, cm(10.0)).0, 78.1);
    }
}
