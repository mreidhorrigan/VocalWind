/*! A cheek the tongue pushes out (research/VOICE_ACCENTS_AND_LAUGH_PLAN.md, "A tongue's whole range"). A tongue bent to a side goes between the
    rows of teeth and stands past them; the cheek there goes out before it, and stands as a tent does, straight from the tongue to where it is held: the
    mouth's corner in front, the last teeth behind. What the tent holds beside the tongue is air of the mouth's own, open to it between the teeth.

    A relaxed cheek gives a centimetre to 8.5 kPa (registry/physics/constants.json, tract-wall-relaxed-cheek-stiffness), a sixth of what a tongue's front
    presses with at most (acoustics/tract.json `strength`), so that it is the tongue's reach that ends it, not the cheek. */
use crate::geometry::P2;
use crate::v24::tract::*;
use musebots_registry::arithmetic::{HALF, TWO};

/** The point of a rib of the teeth that is their outer edge. */
const OUTER_EDGE: usize = 2;

/// The tongue's edge past the outer teeth on the side it goes to, rib by rib from its root: where each is along the mouth and how far past (cm); the cheek's furthest of them, and where it is held behind and before.
#[derive(Clone, Debug)]
pub(crate) struct Cheek {
    past: Vec<(f64, f64)>,
    out: (f64, f64),
    held: (f64, f64),
}

/// A line through places along the mouth, read at `x`: none beyond its ends.
fn along(line: impl Iterator<Item = (f64, f64)> + Clone, x: f64) -> Option<f64> {
    line.clone().zip(line.skip(1)).find(|(a, b)| (a.0.min(b.0)..=a.0.max(b.0)).contains(&x) && a.0 != b.0).map(|(a, b)| a.1 + (b.1 - a.1) * (x - a.0) / (b.0 - a.0))
}

impl VocalTract {
    /// The furthest its tip goes to a side (cm): a tongue bent evenly until its tip points straight there, its free part as long as the palate over it.
    #[cfg(any(test, feature = "espeak"))]
    pub(crate) fn aside_travel_cm(&self) -> f64 {
        let palate = &self.anatomy.palate_points;
        std::f64::consts::FRAC_2_PI * (palate[NUM_JAW_RIBS - 1].x - palate[0].x)
    }

    /// The teeth's outer edges at a place along the mouth: the upper row's lower edge's height, the lower's upper edge's, and how far they are from the middle (cm).
    fn outer_teeth(&self, x: f64) -> Option<(f64, f64, f64)> {
        let edge = |row: usize| (0..NUM_TEETH_RIBS).map(move |rib| self.surface[row].get(rib, OUTER_EDGE));
        let height = |row: usize| along(edge(row).map(|q| (q.x, q.y)), x);
        Some((height(UPPER_TEETH)?, height(LOWER_TEETH)?, along(edge(UPPER_TEETH).map(|q| (q.x, q.z.abs())), x)?))
    }

    /// The cheek as the tongue has it now; none where it is bent to neither side or reaches past no teeth.
    pub(crate) fn cheek(&self) -> Option<Cheek> {
        let aside = self.one_sided[0];
        if aside == 0.0 {
            return None;
        }
        let tongue = &self.surface[TONGUE];
        let edge = if aside > 0.0 { NUM_TONGUE_POINTS - 1 } else { 0 };
        let round = TWO * self.anatomy.tongue_tip_radius_cm;
        let past: Vec<(f64, f64)> = (1..NUM_TONGUE_RIBS).map(|rib| tongue.get(rib, edge)).filter_map(|q| {
            let (upper, lower, wide) = self.outer_teeth(q.x)?;
            let enters = 1.0 - (1.0 - ((upper - lower) / round).clamp(0.0, 1.0).powi(2)).sqrt();
            Some((q.x, (q.z.abs() - wide).max(0.0) * enters))
        }).collect();
        let out = past.iter().copied().max_by(|a, b| a.1.total_cmp(&b.1)).filter(|(_, out)| *out > 0.0)?;
        let held = (self.surface[UPPER_TEETH].get(0, OUTER_EDGE).x, self.surface[UPPER_LIP].get(0, 0).x);
        Some(Cheek { past, out, held })
    }

    /// The cheek's own air in the plane through `p` along `v`: its area (cm2) and its share of the plane's edge (cm).
    pub(crate) fn cheeks_air(&self, cheek: &Cheek, p: P2, v: P2) -> (f64, f64) {
        if v.y == 0.0 || p.x < cheek.held.0 {
            return (0.0, 0.0);
        }
        let Some((upper, lower, _)) = self.outer_teeth(p.x) else { return (0.0, 0.0) };
        let x = p.x + v.x * (HALF * (upper + lower) - p.y) / v.y;
        let Some((upper, lower, _)) = self.outer_teeth(x) else { return (0.0, 0.0) };
        let beside = cheek.stands_cm(x) - cheek.past_cm(x);
        ((beside * (upper - lower)).max(0.0), if upper > lower { TWO * beside } else { 0.0 })
    }
}

impl Cheek {
    /// How far past the teeth the tongue stands here (cm).
    fn past_cm(&self, x: f64) -> f64 {
        along(self.past.iter().copied(), x).unwrap_or(0.0)
    }

    /// How far out the cheek stands here (cm): straight from where the tongue has it furthest to where it is held, and nowhere inside the tongue.
    fn stands_cm(&self, x: f64) -> f64 {
        let (at, out) = self.out;
        let from = if x < at { self.held.0 } else { self.held.1 };
        let tent = if from == at { 0.0 } else { out * ((x - from) / (at - from)).clamp(0.0, 1.0) };
        tent.max(self.past_cm(x))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::v24::speaker::Speaker;

    /** A tongue bent to a side goes past open teeth and takes the cheek out, as far on either side, and comes there without a leap; not
    through teeth that are shut, nor at all while it is bent to none. */
    #[test]
    fn a_tongue_goes_into_a_cheek() {
        const STEPS: usize = 40;
        const LEAP_CM2: f64 = 0.25;
        let voices = crate::blend::Voices::read(&crate::blend::voices_file()).unwrap();
        for id in ["JD2", "M01", "W02"] {
            let file = voices.file(&crate::blend::synthesis_home(), id).unwrap();
            if !std::path::Path::new(&file).exists() {
                eprintln!("skipped: {id}'s file is not on this machine");
                continue;
            }
            let mut tract = Speaker::read(&file).unwrap().tract;
            tract.mended = true;
            let shape = tract.shape("a").unwrap();
            let mut laid = |aside: f64, jaw: f64| {
                let mut asked = shape.to_vec();
                asked[JA] = jaw;
                asked.resize(TONGUE_ONE_SIDED + 1, 0.0);
                asked[TONGUE_ONE_SIDED] = aside;
                tract.calculate(&asked);
                let cheek = tract.cheek();
                let air = cheek.as_ref().map_or(0.0, |c| (0..NUM_CENTERLINE_POINTS).map(|i| tract.cheeks_air(c, tract.center_line[i].point, tract.center_line[i].normal).0).fold(0.0, f64::max));
                (cheek.map_or(0.0, |c| c.out.1), air, tract.tube().area_cm2, tract.aside_travel_cm())
            };
            let (none, _, plain, reach) = laid(0.0, shape[JA]);
            let ((right, air, there, _), (left, other, _, _)) = (laid(reach, shape[JA]), laid(-reach, shape[JA]));
            println!("{id}: reach {reach:.2} cm, the cheek out by {right:.2} cm, its air {air:.2} cm2; areas from {:.2?} to {:.2?}", &plain[NUM_PHARYNX_SECTIONS..], &there[NUM_PHARYNX_SECTIONS..]);
            assert_eq!(none, 0.0);
            assert!(right > 0.5 && air > 0.2, "{id}: the cheek stands out by {right:.2} cm, with {air:.2} cm2 beside the tongue");
            assert!((right - left).abs() < PROFILE_SAMPLE_LENGTH && (air - other).abs() < LEAP_CM2, "{id}: {right:.2} and {left:.2} cm, {air:.2} and {other:.2} cm2");
            let (shut, _, _, _) = laid(reach, 0.0);
            assert!(shut < right, "{id}: {shut:.2} cm through shut teeth");
            let mut before = 0.0;
            for step in 0..=STEPS {
                let (_, air, _, _) = laid(reach * step as f64 / STEPS as f64, shape[JA]);
                assert!((air - before).abs() < LEAP_CM2, "{id}: {before:.2} to {air:.2} cm2 at step {step}");
                before = air;
            }
        }
    }
}
