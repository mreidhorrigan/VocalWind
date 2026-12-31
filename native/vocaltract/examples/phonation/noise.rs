/*! Full-band, power-weighted centre of the noise above a constriction.
The 16 kHz speech comparison cannot represent the upper part of [s].
Use the middle of the fricative, or the actual release up to the end
of frication on an affricate, before a separate aspiration.
The additional frication row measures right up to voicing. */
use super::{fs, hann, line, measures, mono, Plan, PAIR};
use musebots_vocaltract::segments::is_affricate;

include!(concat!(env!("OUT_DIR"), "/registry-frication.rs"));

fn powers(signal: &[f64], rate: f64) -> Option<impl Iterator<Item = (f64, f64)>> {
    if signal.len() <= PAIR {
        return None;
    }
    let n = signal.len().next_power_of_two();
    let mean = signal.iter().sum::<f64>() / signal.len() as f64;
    let mut re = vec![0.; n];
    let mut im = vec![0.; n];
    for (i, &x) in signal.iter().enumerate() {
        re[i] = (x - mean) * hann(i, signal.len() - 1);
    }
    Plan::new(n, false).transform(&mut re, &mut im);
    Some((1..=n / PAIR).map(move |k| (rate * k as f64 / n as f64, re[k] * re[k] + im[k] * im[k])))
}

fn moments(signal: &[f64], rate: f64) -> Option<(f64, f64)> {
    let mut total = 0.;
    let mut first = 0.;
    let mut upper = 0.;
    let old_top = measures::READ_RATE / super::TWO;
    for (hz, power) in powers(signal, rate)? {
        total += power;
        first += hz * power;
        if hz > old_top {
            upper += power
        }
    }
    (total > 0.).then(|| (first / total, upper / total))
}

fn middle(signal: &[f64], n: usize) -> Option<&[f64]> {
    let start = signal.len().checked_sub(n)? / PAIR;
    signal.get(start..start + n)
}

/** Li and Gu (2015), section 2.2. The strongest bin in a
fixed window centred within the sound. Keep the fraction of the
window's energy within the search band too. A short burst gives
no reading here. */
fn peak(signal: &[f64], rate: f64) -> Option<(f64, f64)> {
    let n = (WINDOW_MS * rate / musebots_registry::units::MS_PER_SECOND).round() as usize;
    if rate / super::TWO < HIGH_HZ {
        return None;
    }
    let bins = powers(middle(signal, n)?, rate)?;
    let (mut total, mut in_band, mut strongest, mut where_hz) = (0., 0., 0., 0.);
    for (hz, power) in bins {
        total += power;
        if (LOW_HZ..=HIGH_HZ).contains(&hz) {
            in_band += power;
            if power > strongest {
                strongest = power;
                where_hz = hz;
            }
        }
    }
    (strongest > 0. && total.is_finite()).then(|| (where_hz, in_band / total))
}

fn core(signal: &[f64], rate: f64) -> Option<(f64, f64)> {
    let n = (signal.len() as f64 * CENTRE_PERCENT / musebots_registry::units::PERCENT).round() as usize;
    moments(middle(signal, n)?, rate)
}

/** The interval to the returning voice, including any separate
aspiration. A missing burst, return or band is explicit. */
fn frication(audio: &[f64], rate: f64, s: &measures::Segment, b: &measures::Break) {
    let slice = b.release_s.zip(b.starts_s).and_then(|(a, z)| {
        let at = |t: f64| ((s.begin_s + t) * rate).round() as usize;
        audio.get(at(a)..at(z))
    });
    let shown = |m: Option<(f64, f64)>| m.map_or_else(|| "-\t-".into(), |(hz, p)| format!("{hz:.1}\t{p:.5}"));
    println!(
        "frication\t{}\t{}\t{}",
        s.phone,
        shown(slice.and_then(|v| core(v, rate))),
        shown(slice.and_then(|v| peak(v, rate)))
    );
}

pub fn spectrum(audio: &[f64], rate: f64, s: &measures::Segment, release: Option<&measures::Break>) {
    let span = if s.fricative {
        Some(line::middle(s.begin_s, s.end_s))
    } else if is_affricate(&s.phone) {
        release.and_then(|b| {
            b.release_s.map(|t| {
                (
                    s.begin_s + t,
                    b.starts_s.map_or(s.end_s, |v| s.end_s.min(s.begin_s + v)),
                )
            })
        })
    } else {
        return;
    };
    let at = |t: f64| (t * rate).round() as usize;
    if let Some((a, b)) = span {
        if let Some((hz, share)) = audio.get(at(a)..at(b)).and_then(|x| moments(x, rate)) {
            println!("noise\t{}\t{a:.5}\t{b:.5}\t{hz:.1}\t{share:.4}", s.phone);
            return;
        }
    }
    println!("noise\t{}\t-\t-\t-\t-", s.phone);
}

/** Level between the detected release and first periodic voice,
relative to three periods about the vowel's peak. Li and Gu (2015),
Section 2 and Table 3. Our two times are acoustic proxies for their
burst offset and F2 onset. Keep the full sample rate for both levels.
Return no level when the vowel's peak has no pitch. */
fn relative(audio: &[f64], rate: f64, burst: f64, voice: f64, end: f64) -> Option<(f64, f64, f64)> {
    use musebots_registry::pitch::semitone_ratio;
    if !(burst >= 0. && burst < voice && voice < end) {
        return None;
    }
    let sample = |t: f64| (t * rate).round() as usize;
    let hiss = audio.get(sample(burst)..sample(voice))?;
    let vowel = audio.get(sample(voice)..sample(end))?;
    let peak = (0..vowel.len()).max_by(|&a, &b| vowel[a].abs().total_cmp(&vowel[b].abs()))?;
    let middle = (peak + sample(voice)) as f64 / rate;
    let hop = super::yin::TIME_STEP_S;
    let bounds = [(middle - hop).max(voice), (middle + hop).min(end)];
    let st = measures::pitches(audio, rate, &bounds)
        .ok()?
        .first()
        .copied()
        .flatten()?;
    let length = (super::TRIPLE as f64 * rate / semitone_ratio(st)).round() as usize;
    let from = peak.saturating_sub(length / PAIR).min(vowel.len().checked_sub(length)?);
    let level = |s: &[f64]| s.iter().map(|v| v * v).sum::<f64>() / s.len() as f64;
    let db = super::DB_PER_BEL * (level(hiss) / level(&vowel[from..from + length])).log10();
    let left = (sample(voice) + from) as f64 / rate;
    db.is_finite().then_some((db, left, left + length as f64 / rate))
}

pub fn compared(audio: &[f64], rate: f64, words: &[measures::Segment], b: &measures::Break) {
    let Some(s) = words.first().filter(|s| is_affricate(&s.phone)) else {
        return;
    };
    frication(audio, rate, s, b);
    let vowel = words
        .iter()
        .skip(1)
        .skip_while(|p| matches!(p.phone.as_str(), "i_^" | "H" | "w" | "j"))
        .next()
        .filter(|s| s.part == measures::Part::Nucleus);
    let found = b
        .release_s
        .zip(b.starts_s)
        .zip(vowel)
        .and_then(|((burst, voiced), v)| relative(audio, rate, s.begin_s + burst, s.begin_s + voiced, v.end_s));
    if let Some((db, from, to)) = found {
        println!("relative_db\t{}\t{db:.3}\t{from:.5}\t{to:.5}", s.phone)
    } else {
        println!("relative_db\t{}\t-\t-\t-", s.phone)
    }
}

/** A saved performance and the corresponding timed rows printed by
phones=1. A dash reads mono f64le at the engine's output rate from
standard input. In either case, no synthesizer or body is needed. */
pub fn review(wav: &str, trace: &str) -> Result<(), String> {
    let (sound, rate) = if wav == "-" {
        (super::reference::mono()?, super::AUDIO_SAMPLING_RATE_HZ as u32)
    } else {
        let (samples, rate) = mono::samples(&fs::read(wav).map_err(|e| format!("{wav}: {e}"))?)?;
        (samples.into_iter().map(f64::from).collect(), rate)
    };
    let mut sounds = Vec::new();
    let rows = fs::read_to_string(trace).map_err(|e| format!("{trace}: {e}"))?;
    for row in rows.lines().filter_map(|line| line.strip_prefix("timed\t")) {
        let mut fields = row.split('\t');
        let time = |t: Option<&str>| {
            t.and_then(|s| s.parse::<f64>().ok())
                .filter(|x| x.is_finite() && *x >= 0.)
                .ok_or("invalid phone time")
        };
        let (a, b) = (time(fields.next())?, time(fields.next())?);
        let phone = fields.next().ok_or("missing phone")?;
        if b < a || b * f64::from(rate) > sound.len() as f64 + 1. || fields.next().is_some() {
            return Err(format!("invalid timed row {row}"));
        }
        sounds.push(measures::Segment::of(phone, 0, a, b));
    }
    if sounds.is_empty() {
        return Err("no timed rows".into());
    }
    line::listened(&sounds, &sound, f64::from(rate))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn level_between_release_and_voice_uses_three_periods_and_survives_one_gain() {
        let rate = 48000.;
        let mut samples: Vec<_> = (0..12000)
            .map(|i| {
                let (hz, level) = if i < 2400 { (4800., 0.5) } else { (200., 1.) };
                level * (std::f64::consts::TAU * hz * i as f64 / rate).sin()
            })
            .collect();
        for gain in [1., 0.03] {
            samples.iter_mut().for_each(|x| *x *= gain);
            let (db, a, b) = relative(&samples, rate, 0., 0.05, 0.25).unwrap();
            assert!((db + 6.0206).abs() < 0.1, "{db}");
            assert!(a >= 0.05 && b <= 0.25 && (b - a - 0.015).abs() < 0.0002, "{a} {b}");
        }
        assert!(relative(&samples, rate, 0.05, 0.05, 0.25).is_none());
        assert!(relative(&[0.; 12000], rate, 0., 0.05, 0.25).is_none());
    }

    #[test]
    fn keep_short_bursts_out_of_the_peak_search_and_measure_the_right_band() {
        let rate = 48000.;
        let sine = |i: usize, hz: f64| (std::f64::consts::TAU * hz * i as f64 / rate).sin();
        let pure = (0..1920).map(|i| sine(i, 9000.)).collect::<Vec<_>>();
        assert!(peak(&pure[..1919], rate).is_none());
        assert!((core(&pure[..1919], rate).unwrap().0 - 9000.).abs() < 1.);
        let both = (0..1920)
            .map(|i| 2. * sine(i, 750.) + sine(i, 9000.))
            .collect::<Vec<_>>();
        let (hz, share) = peak(&both, rate).unwrap();
        assert!((hz - 9000.).abs() < 1. && (share - 0.2).abs() < 1e-4);
        let mut broad = vec![0.; 2400];
        broad[..240].fill(1000.);
        broad[240..2160].copy_from_slice(&pure);
        broad[2160..].fill(-1000.);
        assert!((core(&broad, rate).unwrap().0 - 9000.).abs() < 1.);
        assert!(peak(&both, 16000.).is_none());
        assert!(peak(&vec![0.; 1920], rate).is_none());
    }

    #[test]
    fn the_upper_octave_survives_the_noise_measurement() {
        let rate = 48000.;
        let tone = |hz: f64| {
            (0..2400)
                .map(|i| (std::f64::consts::TAU * hz * i as f64 / rate).sin())
                .collect::<Vec<_>>()
        };
        for hz in [4200., 9600.] {
            let (centroid, upper) = moments(&tone(hz), rate).unwrap();
            assert!((centroid - hz).abs() < 1.);
            assert_eq!(upper > 0.5, hz > 8000.);
        }
        let both: Vec<_> = tone(4000.)
            .into_iter()
            .zip(tone(10000.))
            .map(|(a, b)| 2. * a + b)
            .collect();
        let (centroid, upper) = moments(&both, rate).unwrap();
        assert!((centroid - 5200.).abs() < 1. && (upper - 0.2).abs() < 1e-3);
        assert!(moments(&[0.; 64], rate).is_none());
    }
}
