/*!
    What the tract's walls are of, and how much each gives (research/VOCALWIND_DEEPER_MODELS.md, 7, *A wall gives as its
    tissue was measured to*). VocalTractLab lays one wall round every section, whatever bounds it and whatever is said:
    2.0 g/cm2 on a spring of 50,000 dyn/cm3. A tongue gives more than that as a voiced stop is said, and less in a
    voiceless one, for which people tense it (Svirsky et al. 1997); a cheek less, a neck far less (Ishizaka, French &
    Flanagan 1975), and bone nothing. Under a breath held behind a closure it is this that says how long air goes on
    through the folds, so whether the voice does.

    The springs alone are these: the walls' mass and damping stay VocalTractLab's, whose closed tract resonates where
    people's do (acoustics/tract.json, "walls"), and over the voice's own range it is they that move.

    Each cutting plane tells what share of its outline is the tongue's and what share bone's, each section has the mean of
    its planes', and the rest is a cheek's in the mouth and a neck's in the pharynx. */
use crate::hisses;
use crate::parting::{approached, HALF_WAY_TAUS};
use crate::v24::constants::WALL_STIFFNESS_PER_UNIT_AREA_CGS;
use crate::v24::gestural::{Curves, CURVE_SAMPLING_RATE, DEFAULT_TIME_CONSTANT_S as TAU_S};
use crate::v24::segments::{Laid, Stretch};

/*
    (as measured: registry/physics/constants.json, read by build.rs) */
include!(concat!(env!("OUT_DIR"), "/registry-tissue.rs"));
include!(concat!(env!("OUT_DIR"), "/tract-v24-tissue.rs"));

/// Pa/m of a dyn/cm3.
const PA_M_OF_CGS: f64 = 10.0;

/// The shares of an outline that are the tongue's and bone's; the rest is soft.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Tissue {
    pub tongue: f64,
    pub bone: f64,
}

/// An outline's lengths added up by what they are of (cm).
#[derive(Clone, Copy, Debug, Default)]
pub struct Outline {
    pub round: f64,
    pub tongue: f64,
    pub bone: f64,
}

impl Outline {
    pub fn shares(&self) -> Tissue {
        if self.round > 0.0 { Tissue { tongue: self.tongue / self.round, bone: self.bone / self.round } } else { Tissue::default() }
    }
}

/**
    How fast a wall comes to where its muscles ask it, by its own weight and stiffness (1/s; v24::flesh): the tensed cheek's,
    which rings at 60 Hz, the one wall measured under its own muscle. Nobody has measured a tongue's or a lip's weight and
    loss: theirs are taken as its. */
pub fn muscled_per_s() -> f64 {
    (CHEEK_TENSE_PA_M / CHEEK_TENSE_KG_M2).sqrt()
}

/// How much of the roof of the mouth is bone `ahead_cm` in front of where the hard palate begins.
pub fn palate(ahead_cm: f64) -> f64 {
    (1.0 + ahead_cm / PALATE_THICKENS_CM).clamp(0.0, 1.0)
}

/**
    How much more a wall of this tissue gives under a pressure than VocalTractLab's, as a share of that
    (`Section::gives_more`): tensed by `tense`, from none, a voiced stop's, to 1, a voiceless one's. */
pub fn gives_more(tissue: Tissue, in_pharynx: bool, tense: f64) -> f64 {
    separate(tissue, in_pharynx, tense, tense)
}

/** Separately recruited tissue at a fixed posture. Each contribution
retains its measured relaxed and tensed compliance and surface share. */
pub(super) fn separate(Tissue { tongue, bone }: Tissue, in_pharynx: bool, lingual: f64, cheek: f64) -> f64 {
    let flesh = |relaxed: f64, tensed: f64, tense: f64| relaxed + tense * (tensed - relaxed);
    let soft = if in_pharynx { 1.0 / NECK_PA_M } else { flesh(1.0 / CHEEK_RELAXED_PA_M, 1.0 / CHEEK_TENSE_PA_M, cheek) };
    let gives = tongue * flesh(TONGUE_RELAXED_M_PA, TONGUE_TENSE_M_PA, lingual) + (1.0 - tongue - bone).max(0.0) * soft;
    (gives * PA_M_OF_CGS * WALL_STIFFNESS_PER_UNIT_AREA_CGS).max(LEAST_GIVE) - 1.0
}

/**
    How tense the walls are along a score's curves, one number a sample: 1 through each voiceless sound that shuts the mouth
    or hisses in it, there by the time its voice is to stop -- a tongue is measured stiff from a closure's beginning, as its
    pressure rises -- and let go as its last sound is: at a plosive's release, half gone at a hiss's end, or at the end of
    the run it ends. */
pub fn tensions(laid: &Laid, curves: &Curves) -> Vec<f64> {
    let rate = CURVE_SAMPLING_RATE as f64;
    let mut tense = vec![0.0f64; curves.tract[0].len()];
    let in_the_mouth = |s: &&Stretch| s.shuts || s.hisses.iter().any(|name| hisses::at_folds().all(|(at, _)| at != name));
    for s in laid.stretches.iter().filter(in_the_mouth) {
        let begin_s = s.stops_s - TENSES_TAUS * TAU_S;
        let ends_s = || laid.run_at(s.stops_s).map_or(f64::INFINITY, |k| laid.runs[k].fades_s);
        let lets_go_s = s.back_s.map_or_else(ends_s, |back_s| back_s - s.onset_s.unwrap_or(HALF_WAY_TAUS * TAU_S)).max(begin_s);
        for (i, x) in tense.iter_mut().enumerate() {
            let t = i as f64 / rate;
            let toward = approached((t.min(lets_go_s) - begin_s) / TAU_S);
            *x = x.max(toward * (1.0 - approached((t - lets_go_s) / TAU_S)));
        }
    }
    tense
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::v24::segments::Run;

    /** Each tissue gives as it was measured to, against VocalTractLab's one wall: a tongue more as a voiced stop is said and less in a voiceless one, a cheek less either way, a neck least of the flesh, bone nothing; and between two tensions all lies between. */
    #[test]
    fn each_tissue_gives_as_measured() {
        let (tongue, bone, soft) = (Tissue { tongue: 1.0, bone: 0.0 }, Tissue { tongue: 0.0, bone: 1.0 }, Tissue::default());
        let times = |tissue, in_pharynx, tense| 1.0 + gives_more(tissue, in_pharynx, tense);
        for (tissue, in_pharynx, tense, gives) in [(tongue, false, 0.0, 3.4), (tongue, false, 1.0, 0.775), (soft, false, 0.0, 0.5917), (soft, false, 1.0, 0.2345), (soft, true, 0.0, 0.1018), (soft, true, 1.0, 0.1018), (bone, false, 0.0, LEAST_GIVE)] {
            assert!((times(tissue, in_pharynx, tense) - gives).abs() < 1e-3, "{tissue:?}, tensed {tense}: {} of VocalTractLab's", times(tissue, in_pharynx, tense));
        }
        let mixed = Tissue { tongue: 0.4, bone: 0.3 };
        let between: Vec<f64> = (0..=10).map(|k| times(mixed, false, k as f64 / 10.0)).collect();
        assert!(between.windows(2).all(|pair| pair[1] < pair[0] && pair[0] - pair[1] < 0.2 * between[0]));
    }

    /** The walls are tense through a voiceless stop from when its voice is to stop, slack before and after, and never for an [h] alone; one that ends its run is let go with it. */
    #[test]
    fn walls_tense_for_what_shuts_the_mouth_without_voice() {
        const SECONDS: f64 = 2.0;
        let curves = Curves { tract: vec![vec![0.0; (SECONDS * CURVE_SAMPLING_RATE as f64) as usize]], glottis: Vec::new() };
        let stop = |stops_s: f64, back_s: Option<f64>| Stretch { stops_s, back_s, onset_s: Some(0.05), shuts: true, ..Stretch::default() };
        let run = Run { breath_s: 0.1, rises_s: 0.1, let_go_s: 1.4, fades_s: 1.5, ..Run::default() };
        let at = |stretches: Vec<Stretch>, s: f64| tensions(&Laid { stretches, runs: vec![run], ..Laid::default() }, &curves)[(s * CURVE_SAMPLING_RATE as f64) as usize];
        let within = |s: f64| at(vec![stop(0.5, Some(0.65))], s);
        assert!(within(0.3) == 0.0 && within(0.5) > 0.85 && within(0.6) > 0.99 && within(0.8) < 0.01, "{:?}", [0.3, 0.5, 0.6, 0.8].map(within));
        let last = |s: f64| at(vec![stop(1.4, None)], s);
        assert!(last(1.49) > 0.99 && last(1.75) < 0.01, "{:?}", [1.49, 1.75].map(last));
        let breathed = Stretch { stops_s: 0.5, back_s: Some(0.6), hisses: vec!["h".into()], open: true, ..Stretch::default() };
        assert_eq!(at(vec![breathed], 0.55), 0.0);
    }
}
