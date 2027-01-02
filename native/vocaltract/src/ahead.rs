/*!
    How far an articulograph's record runs ahead of the sound recorded with it. The two are written by different machines, and a record
    that begins with its sound need not keep time with it: USC-TIMIT's runs some 29 ms ahead in each of three speakers, a third of a
    consonant. Whatever is read of when a mouth moves, against when a sound was said, is read on one clock or is wrong.

    A sound follows the shape of its mouth at once, so where the coils stand tells its spectrum best at the instant it was made: the shift at
    which they tell it best is how far the one record runs ahead of the other. Nothing of that rests on when a mouth is taken to have shut. The
    spectrum is a vowel's, a glide's or a liquid's, in the bands in which one sound is told to give way to the next (measures.rs
    `band_levels`), less their mean, and is told from the coils' places by a line each; learned on some sentences and judged on the others
    (languages/corpora.json `ahead`).

    It is checked on voices of ours that say the same sentences in the same times, whose shape and sound are made together: they are to read as
    running ahead by nothing. Read up to their ends, vowels lean: they are heard until they shut and hardly as they open, and a spectrum gives
    way late in a shutting. So nothing is read near the end of one. */
use crate::cholesky::{cholesky_factor, cholesky_solved};
use musebots_registry::arithmetic::{HALF, PAIR};
use serde::Deserialize;

/** How it is looked for: among which shifts (s, the later the further ahead), how far inside a sound it is read (s), each how many sentences is
judged on and not learned from, and how much is added to each place's own sum of squares, a share of the instants' number (cm2), so that two
coils that go together are told apart no further than they are. */
#[derive(Clone, Debug, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Ahead {
    #[allow(dead_code)]
    about: String,
    #[allow(dead_code)]
    replicate: serde_json::Value,
    shifts_s: [f64; PAIR],
    pub inside_s: f64,
    judged: usize,
    ridge: f64,
}

/// A sentence: where its coils stand at each step of their record, and, at some of those steps by the sound's own clock, its levels in each band less their mean (dB).
pub struct Said {
    pub places: Vec<Vec<f64>>,
    pub told: Vec<(usize, Vec<f64>)>,
}

/// How far ahead of the sound the record runs (s), and how much of the spectrum it then tells (a share of its variance).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Found {
    pub ahead_s: f64,
    pub tells: f64,
}

impl Ahead {
    /// By sentences whose records go a step in so long.
    pub fn of(&self, said: &[Said], step_s: f64) -> Option<Found> {
        let ends = self.shifts_s.map(|s| (s / step_s).round() as isize);
        let first = ends[0];
        let tells: Vec<f64> = (first..=ends[1]).map(|shift| self.tells(said, shift, ends)).collect::<Option<_>>()?;
        let best = (1..tells.len().checked_sub(1)?).max_by(|&a, &b| tells[a].total_cmp(&tells[b]))?;
        let [before, here, after] = [tells[best - 1], tells[best], tells[best + 1]];
        let bends = before - here - here + after;
        let steps = (first + best as isize) as f64 + HALF * (before - after) / bends;
        Some(Found { ahead_s: step_s * steps, tells: here }).filter(|_| bends < 0.0 && here >= before && here >= after)
    }

    /// How much of the sentences' spectra their places tell, read so many steps earlier, at the instants that have a row at every shift between the two. None where there is too little to learn it from.
    fn tells(&self, said: &[Said], shift: isize, [first, last]: [isize; PAIR]) -> Option<f64> {
        let within = |said: &Said, at: usize| at as isize - last >= 0 && at as isize - first < said.places.len() as isize;
        let each = |judged: bool| {
            let some = said.iter().enumerate().filter(move |(k, _)| (k % self.judged == 0) == judged);
            some.flat_map(move |(_, s)| s.told.iter().filter(move |(at, _)| within(s, *at)).map(move |(at, levels)| (&s.places[(*at as isize - shift) as usize], levels)))
        };
        let (places, bands) = each(false).next().map(|(x, y)| (x.len(), y.len()))?;
        let number = each(false).count() as f64;
        let mean = |of: &dyn Fn(usize) -> f64, many: usize| -> Vec<f64> { (0..many).map(|k| of(k) / number).collect() };
        let stands = mean(&|k| each(false).map(|(x, _)| x[k]).sum(), places);
        let level = mean(&|k| each(false).map(|(_, y)| y[k]).sum(), bands);
        let (mut squares, mut products) = (vec![0.0; places * places], vec![vec![0.0; places]; bands]);
        for (x, y) in each(false) {
            for i in 0..places {
                let own = x[i] - stands[i];
                (0..places).for_each(|j| squares[i * places + j] += own * (x[j] - stands[j]));
                products.iter_mut().zip(y.iter().zip(&level)).for_each(|(line, (y, level))| line[i] += own * (y - level));
            }
        }
        (0..places).for_each(|i| squares[i * places + i] += self.ridge * number);
        cholesky_factor(&mut squares, places)?;
        let lines: Vec<Vec<f64>> = products.iter().map(|line| cholesky_solved(&squares, line, places)).collect();
        let (mut left, mut whole) = (0.0, 0.0);
        for (x, y) in each(true) {
            for ((line, y), level) in lines.iter().zip(y).zip(&level) {
                let said: f64 = line.iter().zip(x).zip(&stands).map(|((slope, x), stands)| slope * (x - stands)).sum();
                left += (y - level - said).powi(PAIR as i32);
                whole += (y - level).powi(PAIR as i32);
            }
        }
        (whole > 0.0).then(|| 1.0 - left / whole)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::corpora;
    use std::f64::consts::TAU;

    /** Sentences whose three coils wander as a mouth's do, some steps ahead of the sound, whose two bands follow them and something else no coil
        tells: the shift is found within a tenth of a step or so, and none where the bands follow nothing. */
    #[test]
    fn a_records_lead_is_found_by_the_sound_it_tells() {
        const STEP_S: f64 = 0.01;
        let place = |k: usize, coil: usize, t: f64| (1..4).map(|n| ((TAU * n as f64 * t / (37.0 + 5.0 * coil as f64)) + (k * (coil + n)) as f64).sin() / n as f64).sum::<f64>();
        let said = |ahead: f64, follows: f64| -> Vec<Said> {
            let of = |k: usize| {
                let places = (0..200).map(|t| (0..3).map(|coil| place(k, coil, t as f64 + ahead)).collect()).collect();
                let told = (20..180).map(|t| (t, (0..2).map(|band| follows * (place(k, band, t as f64) - 0.5 * place(k, 2, t as f64)) + (TAU * (t * (band + 2)) as f64 / 7.3 + k as f64).sin()).collect())).collect();
                Said { places, told }
            };
            (0..12).map(of).collect()
        };
        for ahead in [-1.2, 0.0, 2.9] {
            let found = corpora::ahead().of(&said(ahead, 1.0), STEP_S).unwrap();
            assert!((found.ahead_s / STEP_S - ahead).abs() < 0.15 && found.tells > 0.3, "{ahead}: {found:?}");
        }
        assert!(corpora::ahead().of(&said(2.9, 0.0), STEP_S).is_none_or(|found| found.tells < 0.05));
    }

    /// Every corpus whose coils are read says how far each speaker's run ahead of their sound.
    #[test]
    fn a_record_read_against_its_sound_says_how_far_ahead_it_runs() {
        let corpus = corpora::corpus("usc-timit").unwrap();
        assert!(corpus.speakers.keys().all(|speaker| corpus.coils_ahead_s(speaker).is_ok()));
        assert!(corpora::corpus("cmu-arctic").unwrap().coils_ahead_s("bdl").is_err());
    }
}
