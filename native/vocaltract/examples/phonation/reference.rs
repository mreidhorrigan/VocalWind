/*! Acoustic description of a held vowel or a bout. Both a recording and a render
take the same path without access to the speaker's internal state. */
use super::{component, line, measures, muscles, yin, DB_PER_BEL, HALF, PAIR, TWO};
use musebots_registry::pitch::semitone_ratio;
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
