/*! Acoustic description of a held vowel or a bout. Both a recording and a render
take the same path without access to the speaker's internal state. */
use super::{component, line, measures, muscles, yin, DB_PER_BEL, HALF, PAIR, TWO};
use musebots_registry::{arithmetic::TRIPLE, pitch::semitone_ratio, units::PERCENT};
use musebots_vocaltract::{technique::{laugh_runs, RecordedCall, RecordedLaugh}, v24::constants::{LAUGH_CALL_S, LAUGH_LEAP_ST, LAUGH_NOTE_S}};
use std::io::{self, Read};
use std::mem::size_of;

pub(super) fn mono() -> Result<Vec<f64>, String> {
    let mut bytes = Vec::new();
    io::stdin().read_to_end(&mut bytes).map_err(|e| e.to_string())?;
    let mut chunks = bytes.chunks_exact(size_of::<f64>());
    let samples: Vec<_> = chunks.by_ref().map(|s| f64::from_le_bytes(s.try_into().unwrap())).collect();
    if !chunks.remainder().is_empty() || samples.is_empty() || samples.iter().any(|x| !x.is_finite()) {
        return Err("expected intact finite mono f64le samples".into());
    }
    Ok(samples)
}

/** Compare the period picked on the whole signal with half and twice
that period in the same frame. No octave selection or pitch correction.
The harmonic levels are direct projections on a Hann window. */
fn alternatives(signal: &[f64], times: &[f64], track: &[Option<f64>], begin: f64, end: f64) {
    let rate = measures::READ_RATE;
    let half = (measures::HARMONIC_WINDOW_S * rate) as usize / PAIR;
    println!("alternatives s Hz r(T/2) r(T) r(2T) dB(F/2:F) dB(2F:F)");
    for (&t, &st) in times.iter().zip(track).filter(|(t, _)| **t >= begin && **t < end) {
        let Some(hz) = st.map(semitone_ratio) else { continue };
        let at = (t * rate).round() as usize;
        if at < half || at + half > signal.len() { continue }
        let frame = &signal[at-half..at+half];
        let mean = frame.iter().sum::<f64>() / frame.len() as f64;
        let ac: Vec<_> = frame.iter().map(|x| x - mean).collect();
        let [fast, once, slow] = [HALF, 1., TWO].map(|n| muscles::repeats(&ac, (n * rate / hz).round() as usize));
        let [under, here, over] = [HALF, 1., TWO].map(|n| {
            let [x, y] = component(&ac, rate, n * hz);
            x*x + y*y
        });
        let db = |x: f64| DB_PER_BEL * (x / here).log10();
        if here > 0. {
            println!("alternatives {t:.3} {hz:.3} {fast:.5} {once:.5} {slow:.5} {:.2} {:.2}", db(under), db(over));
        }
    }
}

fn median(mut x: Vec<f64>) -> Option<f64> {
    x.sort_by(f64::total_cmp);
    x.get(x.len() / PAIR).copied()
}

/** A laugh of these runs, the frames of their calls' crests. A call lasts from midway since the one before to midway to the
next, as far as LAUGH_CALL_S on a side with none. Voice shorter than half a note does not say its pitch: else the medians of its first,
middle and last thirds, against the laugh's median call; but not of a call, nor of a third of one, that leaps as a reader of pitch does
from a note to its harmonic (LAUGH_LEAP_ST from the calls about it, or from its middle). */
fn laughed(track: &[Option<f64>], db: &[f64], runs: &[Vec<usize>]) -> Option<RecordedLaugh> {
    let dt = yin::TIME_STEP_S;
    let reach = (LAUGH_CALL_S / dt) as usize;
    let calls: Vec<usize> = runs.concat();
    let melody = |k: usize| {
        let at = calls[k];
        let near = |beside: Option<&usize>| beside.map_or(reach, |&other| (at.abs_diff(other) / PAIR).min(reach));
        let voiced: Vec<f64> = track[at.saturating_sub(near(k.checked_sub(1).map(|k| &calls[k])))..(at + near(calls.get(k + 1))).min(track.len())].iter().flatten().copied().collect();
        let third = |i: usize| median(voiced[i * voiced.len() / TRIPLE..(i + 1) * voiced.len() / TRIPLE].to_vec());
        let voiced_s = voiced.len() as f64 * dt;
        let st = [third(0), third(1), third(2)];
        (voiced_s, st[0].zip(st[1]).zip(st[2]).map(|((a, b), c)| [a, b, c]).filter(|_| voiced_s >= HALF * LAUGH_NOTE_S))
    };
    let mut melodies: Vec<_> = (0..calls.len()).map(melody).collect();
    let middles: Vec<Option<f64>> = melodies.iter().map(|m| m.1.map(|st| st[1])).collect();
    for (k, (_, told)) in melodies.iter_mut().enumerate() {
        let about = median(middles[k.saturating_sub(PAIR)..(k + TRIPLE).min(middles.len())].iter().flatten().copied().collect());
        let leaps = |a: f64, b: f64| (a - b).abs() > LAUGH_LEAP_ST;
        *told = told.filter(|st| !about.is_some_and(|about| leaps(st[1], about))).map(|st| st.map(|x| if leaps(x, st[1]) { st[1] } else { x }));
    }
    let level = median(calls.iter().map(|&at| db[at]).collect())?;
    let middle = median(melodies.iter().filter_map(|m| m.1.map(|st| st[1])).collect());
    let (tenth, hundredth) = (|x: f64| (x * DB_PER_BEL).round() / DB_PER_BEL, |x: f64| (x * PERCENT).round() / PERCENT);
    let read = |k: usize| RecordedCall {
        wait_s: hundredth(k.checked_sub(1).map_or(0., |before| (calls[k] - calls[before]) as f64 * dt)),
        db: tenth(db[calls[k]] - level),
        st: melodies[k].1.zip(middle).map(|(st, middle)| st.map(|x| hundredth(x - middle))),
        voiced_s: hundredth(melodies[k].0),
    };
    let mut k = 0..;
    let runs = runs.iter().map(|run| run.iter().filter_map(|_| k.next()).map(read).collect()).collect();
    Some(RecordedLaugh { hz: middle.map(|st| tenth(semitone_ratio(st))), runs })
}

/** Find a pulse train without assuming either periodicity or a fixed
call rate. Keep amplitude intervals and pitch intervals independent.
Consecutive frames need no assumption about breath direction. */
fn bout(signal: &[f64], track: &[Option<f64>]) -> Result<(), String> {
    let (db, quiet, high) = measures::breath_levels(signal).ok_or("no complete level frame")?;
    let top = db.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let dt = yin::TIME_STEP_S;
    let n = db.len().min(track.len());
    println!("bout frames {n} peak_dBFS {top:.2} quiet_dBFS {quiet:.2} high_dBFS {high:.2}");
    for i in 0..n {
        let hz = track[i].map_or(0., semitone_ratio);
        println!("event {:.4} {:.3} {:.2}", i as f64 * dt, db[i] - top, hz);
    }
    for name in ["sound", "peak", "pitched", "unpitched"] {
        let frames: Vec<_> = db.iter().zip(track).map(|(&level, pitch)| {
            let selected = match name {
                "sound" => level > quiet,
                "peak" => level > high,
                "pitched" => level > quiet && pitch.is_some(),
                _ => level > quiet && pitch.is_none(),
            };
            selected.then_some(level)
        }).collect();
        let spans: Vec<_> = line::voiced_runs(&frames).map(|run| {
            let i = run.start;
            let j = run.end;
            let k = run.max_by(|&a, &b| db[a].total_cmp(&db[b])).unwrap();
            (i as f64 * dt, (j - i) as f64 * dt, k as f64 * dt, db[k] - top)
        }).collect();
        println!("{name} (onset_s duration_s peak_at_s relative_dB) {spans:.3?}");
    }
    let relative: Vec<f64> = db.iter().map(|level| level - top).collect();
    if let Some(laugh) = laughed(track, &relative, &laugh_runs(&relative, dt)) {
        println!("laugh {}", serde_json::to_string(&laugh).map_err(|e| e.to_string())?);
    }
    Ok(())
}

/** Report coverage on the complete input. Take the middle half of the
longest uninterrupted run by pitch alone. Ties favour the first run.
The vowel label only selects which measurements the reader can report. */
pub(super) fn measure(phone: &str) -> Result<(), String> {
    let signal = mono()?;
    let rate = measures::READ_RATE;
    let n = (signal.len() as f64 / (rate * yin::TIME_STEP_S)) as usize;
    if n == 0 {
        return Err("no full pitch interval in the input".into());
    }
    let times: Vec<_> = (0..=n).map(|i| i as f64 * yin::TIME_STEP_S).collect();
    let track = measures::pitches(&signal, rate, &times)?;
    if phone == "bout" { return bout(&signal, &track); }
    let voiced = track.iter().flatten().count();
    let mut runs = 0;
    let longest = line::voiced_runs(&track).inspect(|_| runs += 1).max_by_key(|r| (r.len(), std::cmp::Reverse(r.start)));
    println!("coverage {voiced}/{} in {runs} runs, hop {} s", track.len(), yin::TIME_STEP_S);
    let Some(longest) = longest else { return Ok(()) };
    let (from, until) = (times[longest.start], times[longest.end]);
    let (begin, end) = line::middle(from, until);
    let vowel = measures::Segment::of(phone, 1, begin, end);
    if vowel.part != measures::Part::Nucleus {
        return Err(format!("expected one vowel of the reader, got {phone}"));
    }
    let read = measures::measured(&signal, rate, &[vowel])?;
    println!("longest {from:.4}..{until:.4}, middle {begin:.4}..{end:.4}");
    alternatives(&signal, &times, &track, begin, end);
    println!("{}", serde_json::to_string(&read).map_err(|e| e.to_string())?);
    Ok(())
}
