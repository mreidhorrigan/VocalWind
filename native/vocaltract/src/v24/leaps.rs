/*!
    Where the tract leaps (research/VOCALWIND_DEEPER_MODELS.md, 7, *An edge is where it is*).

    Flesh goes from one place to another through all that lies between, so that the nearer two postures are the nearer is the
    air in each slice of the tract. Where it is not, the tract has been laid on the other side of some edge of the laying's own, and the
    air of a slice that comes or goes at once is a puff no speaker makes. `leaps` finds every one along any movement:
    wherever a slice's air changes from a frame to the next, the way between them is halved, and the half that holds the
    more of the change halved again, until the change has gone with the way, a movement, or stands there still, a leap. */
use crate::v24::tract::{VocalTract, NUM_CENTERLINE_POINTS, NUM_PARAMS, NUM_TUBE_SECTIONS};
use std::collections::BTreeMap;
use musebots_registry::arithmetic::PAIR;

// (What is a leap, and how near two postures are brought: acoustics/tract.json "leaps".)
include!(concat!(env!("OUT_DIR"), "/tract-v24-leaps.rs"));

/// How many parts a frame's way is halved into.
const PARTS: usize = 1 << LEAP_HALVINGS;

/// The tract's parameters at one moment.
pub type Posture = [f64; NUM_PARAMS];

/**
    A slice whose air leaps: between which two postures, `at` of the frame's way on from the frame; how much (cm3), and
    what of the laying leaps with it: the tract's length (cm), and the cutting plane whose walls' area does so the most (cm2). */
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Leap {
    pub frame: usize,
    pub at: [f64; PAIR],
    pub slice: usize,
    pub air_cm3: f64,
    pub length_cm: f64,
    pub plane: usize,
    pub plane_cm2: f64,
}

/// What of a posture's laying is looked at.
struct Laid {
    air_cm3: [f64; NUM_TUBE_SECTIONS],
    walls_cm2: [f64; NUM_CENTERLINE_POINTS],
    length_cm: f64,
}

impl Laid {
    fn of(tract: &mut VocalTract, posture: &Posture) -> Laid {
        tract.calculate(posture);
        Laid {
            air_cm3: std::array::from_fn(|k| (tract.tube_section[k].area + tract.tube_section[k].cut_off) * tract.tube_section[k].length),
            walls_cm2: std::array::from_fn(|k| tract.cross_section[k].whole),
            length_cm: tract.center_line_length,
        }
    }
}

fn between(from: &Posture, to: &Posture, share: f64) -> Posture {
    std::array::from_fn(|k| from[k] + share * (to[k] - from[k]))
}

/// Every leap of a tract's slices along a movement, in its frames' order.
pub fn leaps(tract: &mut VocalTract, movement: &[Posture]) -> Vec<Leap> {
    let mut found = Vec::new();
    let Some(first) = movement.first() else { return found };
    let mut last = Laid::of(tract, first);
    for (frame, ends) in movement.windows(PAIR).enumerate() {
        let mut laid = BTreeMap::from([(0, last), (PARTS, Laid::of(tract, &ends[1]))]);
        for slice in 0..NUM_TUBE_SECTIONS {
            let (mut from, mut to) = (0, PARTS);
            let change = |laid: &BTreeMap<usize, Laid>, from: usize, to: usize| laid[&to].air_cm3[slice] - laid[&from].air_cm3[slice];
            while to - from > 1 && change(&laid, from, to).abs() >= LEAP_CM3 {
                let middle = (from + to) / 2;
                laid.entry(middle).or_insert_with(|| Laid::of(tract, &between(&ends[0], &ends[1], middle as f64 / PARTS as f64)));
                if change(&laid, from, middle).abs() >= change(&laid, middle, to).abs() {
                    to = middle;
                } else {
                    from = middle;
                }
            }
            let air_cm3 = change(&laid, from, to);
            if air_cm3.abs() >= LEAP_CM3 {
                let walls = |k: usize| laid[&to].walls_cm2[k] - laid[&from].walls_cm2[k];
                let plane = (0..NUM_CENTERLINE_POINTS).max_by(|&a, &b| walls(a).abs().total_cmp(&walls(b).abs())).unwrap_or(0);
                let length_cm = laid[&to].length_cm - laid[&from].length_cm;
                found.push(Leap { frame, at: [from, to].map(|k| k as f64 / PARTS as f64), slice, air_cm3, length_cm, plane, plane_cm2: walls(plane) });
            }
        }
        last = laid.remove(&PARTS).unwrap_or_else(|| Laid::of(tract, &ends[1]));
    }
    found
}

impl Leap {
    /// The parameter that makes it going its own way alone, the others where they were before it; none where it takes several.
    pub fn made_by(&self, tract: &mut VocalTract, movement: &[Posture]) -> Option<usize> {
        let [from, to] = self.at.map(|share| between(&movement[self.frame], &movement[self.frame + 1], share));
        let before = Laid::of(tract, &from).air_cm3[self.slice];
        let alone = |tract: &mut VocalTract, k: usize| {
            let mut posture = from;
            posture[k] = to[k];
            (Laid::of(tract, &posture).air_cm3[self.slice] - before).abs()
        };
        (0..NUM_PARAMS).map(|k| (k, alone(tract, k))).filter(|(_, leapt)| *leapt >= LEAP_CM3).max_by(|a, b| a.1.total_cmp(&b.1)).map(|(k, _)| k)
    }
}

/// The leaps along a movement of frames `frame_s` apart, begun at `from_s`, as a table: when (s), which slice, and what leapt.
pub fn told(tract: &mut VocalTract, movement: &[Posture], from_s: f64, frame_s: f64) -> String {
    let found = leaps(tract, movement);
    let mut out = String::from("time_s\tslice\tair_cm3\tlength_cm\tplane\tplane_cm2\tparameter\n");
    for leap in &found {
        let by = leap.made_by(tract, movement).map_or("several", |k| tract.param[k].name.as_str()).to_string();
        let time_s = from_s + frame_s * (leap.frame as f64 + leap.at[0]);
        out.push_str(&format!("{time_s:.4}\t{}\t{:+.4}\t{:+.4}\t{}\t{:+.3}\t{by}\n", leap.slice, leap.air_cm3, leap.length_cm, leap.plane, leap.plane_cm2));
    }
    out.push_str(&format!("# {} leaps, {:.3} cm3 in all, over {} frames\n", found.len(), found.iter().map(|leap| leap.air_cm3.abs()).sum::<f64>(), movement.len()));
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::blend::{synthesis_home, voices_file, Voices};
    use crate::v24::speaker::Speaker;

    /// JD2's movement through shapes that take its tongue's body, tip and lips to their limits and back, as evenly begun and ended as a smooth step.
    fn movement(tract: &VocalTract) -> Vec<Posture> {
        const FRAMES: usize = 24;
        let through = ["a", "tt-alveolar-closure(a)", "i", "tb-velar-closure(i)", "u", "ll-labial-closure(u)", "a"].map(|name| tract.shape(name).unwrap());
        let smooth = |x: f64| x * x * (3.0 - 2.0 * x);
        through.windows(2).flat_map(|pair| (0..FRAMES).map(|k| between(&pair[0], &pair[1], smooth(k as f64 / FRAMES as f64)))).collect()
    }

    /** VocalTractLab's own tract leaps as its tongue goes from sound to sound; mended, a third of that at the most is left, and what is
        left is told by what makes it. */
    #[test]
    fn a_mended_tract_leaps_less() {
        const LEFT_SHARE: f64 = 1.0 / 3.0;
        let file = Voices::read(&voices_file()).unwrap().file(&synthesis_home(), "JD2").unwrap();
        if !std::path::Path::new(&file).exists() {
            eprintln!("skipped: {file} is not there");
            return;
        }
        let mut tract = Speaker::read(&file).unwrap().tract;
        let movement = movement(&tract);
        let mut in_all = |mended: bool| {
            tract.mended = mended;
            let found = leaps(&mut tract, &movement);
            (found.len(), found.iter().map(|leap| leap.air_cm3.abs()).sum::<f64>())
        };
        let (own, mended) = (in_all(false), in_all(true));
        assert!(own.0 > 0 && mended.1 < LEFT_SHARE * own.1, "(leaps, cm3 in all) unmended {own:?}, mended {mended:?}");
    }

    /// A tract that stands leaps nowhere, nor one asked for the same posture again.
    #[test]
    fn a_standing_tract_does_not_leap() {
        let file = Voices::read(&voices_file()).unwrap().file(&synthesis_home(), "JD2").unwrap();
        if !std::path::Path::new(&file).exists() {
            eprintln!("skipped: {file} is not there");
            return;
        }
        let mut tract = Speaker::read(&file).unwrap().tract;
        let standing = tract.shape("a").unwrap();
        assert_eq!(leaps(&mut tract, &[standing; 4]), Vec::new());
    }
}
