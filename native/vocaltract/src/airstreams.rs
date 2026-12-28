/*!
    What moves a sound's air beside the lungs (languages/phones.json `airstreams`; research/VOCALWIND_LANGUAGES.md, "The
    IPA's chart"): the larynx, raised under shut folds behind a shut mouth until the air between is squeezed, an
    ejective, or lowered as they swing until it is thinned, an implosive; the walls round that air pressed in on it by their
    own muscles, or drawn out from it; or the tongue drawn down between two closures by its muscles, a click. The larynx's
    movement is laid on the tract's own course, and the muscles are forces on the engine's walls, which displace the air
    they move through and give under its pressure as their tissue does: so the pressures are what those make of the body's
    own cavities. */
use crate::inventory::inventory;
use crate::parting::approached;
use crate::v24::gestural::{Curves, CURVE_SAMPLING_RATE};
use crate::v24::segments::Moved;
use crate::v24::tract::{VocalTract, HY, PRESSES};
use musebots_registry::arithmetic::TRIPLE;

/**
    Each sound's movement on the tract's course: toward its place from its beginning, and back once its mouth is open; as far as
    the tract's parameter goes. How hard its throat's muscles press on its air goes with it, its mouth's, and those of what
    its two closures shut in, three rows after how tense the walls are, where that is said: held on until its folds open,
    where they are shut, so that the walls come in behind the air they let out. */
pub fn lay(moved: &[Moved], curves: &mut Curves, tract: &VocalTract) {
    let how = &inventory().airstreams;
    let rate = CURVE_SAMPLING_RATE as f64;
    let mut presses: [Vec<f64>; TRIPLE] = std::array::from_fn(|_| vec![0.0; curves.tract[HY].len()]);
    for m in moved {
        let tau_s = (m.until_s - m.begin_s) / how.there_in_taus;
        let there = |i: usize, until_s: f64| {
            let s = i as f64 / rate;
            approached((s.min(until_s) - m.begin_s) / tau_s) * (1.0 - approached((s - until_s) / how.back_tau_s))
        };
        if m.by.larynx_cm != 0.0 {
            let range = &tract.param[HY];
            curves.tract[HY].iter_mut().enumerate().for_each(|(i, x)| *x = (*x + m.by.larynx_cm * there(i, m.until_s)).clamp(range.min.min(*x), range.max.max(*x)));
        }
        for (row, by) in presses.iter_mut().zip(m.by.presses_cm_h2o).filter(|(_, by)| *by != 0.0) {
            row.iter_mut().enumerate().for_each(|(i, x)| *x += by * there(i, m.lets_go_s));
        }
    }
    if curves.tract.len() == PRESSES {
        curves.tract.extend(presses);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::inventory::{Airstream, Articulator};
    use crate::v24::tract::NUM_ASKED;
    use crate::v24::speaker::Speaker;

    /** The larynx is at its place about as the mouth opens, within its range, and at rest again before long; nothing else moves. */
    #[test]
    fn a_larynx_has_its_place_as_the_mouth_opens() {
        let file = crate::blend::Voices::read(&crate::blend::voices_file()).unwrap().file(&crate::blend::synthesis_home(), "JD2").unwrap();
        if !std::path::Path::new(&file).exists() {
            return eprintln!("skipped: JD2's file is not on this machine");
        }
        let tract = Speaker::read(&file).unwrap_or_else(|e| panic!("{e}")).tract;
        let rest: Vec<f64> = tract.param.iter().map(|p| 0.5 * (p.min + p.max)).collect();
        let laid = |by: Airstream| {
            let mut curves = Curves { tract: rest.iter().map(|x| vec![*x; CURVE_SAMPLING_RATE as usize]).collect(), glottis: Vec::new() };
            lay(&[Moved { by, begin_s: 0.2, until_s: 0.3, lets_go_s: 0.3 }], &mut curves, &tract);
            curves.tract
        };
        let at = |s: f64| (s * CURVE_SAMPLING_RATE as f64) as usize;
        for cm in [0.5, -0.3] {
            let moved = laid(Airstream { larynx_cm: cm, ..Airstream::default() });
            assert_eq!(moved[HY][at(0.2)], rest[HY]);
            assert!((moved[HY][at(0.3)] - rest[HY] - 0.9 * cm).abs() < 0.02, "{}", moved[HY][at(0.3)] - rest[HY]);
            assert!((moved[HY][at(0.6)] - rest[HY]).abs() < 0.01);
            assert!((0..rest.len()).filter(|k| *k != HY).all(|k| moved[k].iter().all(|x| *x == rest[k])));
        }
        let far = laid(Airstream { larynx_cm: 9.0, ..Airstream::default() });
        assert!(far[HY].iter().all(|x| *x <= tract.param[HY].max));
    }

    /** What the walls press with is laid after how tense they are, where that is said, and nowhere else: there about as the mouth opens, held until the folds let go and gone before long, the mouth's of a sound the tongue's back shuts none. */
    #[test]
    fn the_walls_press_as_the_larynx_moves() {
        let file = crate::blend::Voices::read(&crate::blend::voices_file()).unwrap().file(&crate::blend::synthesis_home(), "JD2").unwrap();
        if !std::path::Path::new(&file).exists() {
            return eprintln!("skipped: JD2's file is not on this machine");
        }
        let tract = Speaker::read(&file).unwrap_or_else(|e| panic!("{e}")).tract;
        let presses = Airstream { presses_cm_h2o: [30.0, -10.0, -60.0], ..Airstream::default() };
        let laid = |rows: usize, articulator: Articulator| {
            let mut curves = Curves { tract: vec![vec![0.0; CURVE_SAMPLING_RATE as usize]; rows], glottis: Vec::new() };
            lay(&[Moved { by: presses.behind(Some(articulator)), begin_s: 0.2, until_s: 0.3, lets_go_s: 0.35 }], &mut curves, &tract);
            curves.tract
        };
        let at = |s: f64| (s * CURVE_SAMPLING_RATE as f64) as usize;
        assert_eq!(laid(PRESSES - 1, Articulator::Lips).len(), PRESSES - 1);
        for (articulator, mouth) in [(Articulator::Lips, -10.0), (Articulator::TongueBody, 0.0)] {
            let rows = laid(PRESSES, articulator);
            assert_eq!(rows.len(), NUM_ASKED);
            for (row, most) in rows[PRESSES..].iter().zip([30.0, mouth, -60.0]) {
                let stands = [0.2, 0.3, 0.35, 0.65].map(|s| row[at(s)] / 30.0);
                let asked = [0.0, 0.9, 1.0, 0.0].map(|share| share * most / 30.0);
                assert!(stands.iter().zip(asked).all(|(x, asked)| (x - asked).abs() < 0.05), "{stands:?} for {asked:?}");
            }
        }
    }
}
