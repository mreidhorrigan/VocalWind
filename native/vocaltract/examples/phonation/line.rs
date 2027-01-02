//! Measurements on the phones of a continuous performance.
use super::{measures, parting, yin, HALF, OCTAVE_CENTS};
use musebots_registry::{units::MS_PER_SECOND, wave::Recording};
use musebots_vocaltract::ssml::Held;
use musebots_vocaltract::v24::{gestural::CURVE_SAMPLING_RATE, glottis::{FLUTTER, FREQUENCY, PRESSURE}, passive::{Breath, JetSources}, performed::Performed};
use std::fs;

/** Report the audible burst, the return of periodic voice and each
    nucleus's thirds. A separate aspiration gesture belongs to the
    preceding affricate for this measurement. Read the samples alone
    inside those windows. */
pub fn listened(segments: &[measures::Segment], audio: &[f64], rate: f64) -> Result<(), String> {
    use musebots_vocaltract::segments::{is_affricate, is_plosive};
    let mut sounds: Vec<measures::Segment> = Vec::new();
    let initial = |name: &str| is_plosive(name) || is_affricate(name);
    let mut main = Vec::new();
    for s in segments {
        if let Some(prior) = sounds.last_mut().filter(|p| s.phone == "h" && initial(&p.phone)) {
            prior.end_s = s.end_s;
        } else {
            main.push(s);
            sounds.push(s.clone());
        }
    }
    let releases = measures::breaks(audio, rate, &sounds)?;
    let peaks = measures::formants(audio, rate, &sounds)?;
    let tones = measures::accents(audio, rate, &sounds).ok();
    let shown = |x: Option<f64>| x.map_or_else(|| "-".into(), |x| format!("{x:.4}"));
    for (i, (s, release)) in sounds.iter().zip(releases).enumerate() {
        super::noise::spectrum(audio, rate, main[i], release.as_ref());
        if let Some(b) = release.filter(|_| initial(&s.phone)) {
            let delay = b.starts_s.zip(b.release_s).map(|(voice, burst)| voice - burst);
            let at = |time: Option<f64>| shown(time.map(|t| s.begin_s + t));
            println!("release\t{}\t{}\t{}\t{}", s.phone, at(b.release_s), at(b.starts_s), shown(delay));
            super::noise::compared(audio, rate, &sounds[i..], &b);
        }
        if s.part == measures::Part::Nucleus {
            let bands = peaks[i][1].map(|p| p.map(|x| Some(x.hz))).unwrap_or_default();
            println!("resonances\t{}\t{:.4}\t{:.4}\t{}", s.phone, s.begin_s, s.end_s, bands.map(shown).join("\t"));
            let thirds = tones.as_ref().map(|a| a[i].st).unwrap_or_default();
            println!("heard_st\t{}\t{:.4}\t{:.4}\t{}", s.phone, s.begin_s, s.end_s, thirds.map(shown).join("\t"));
        }
    }
    Ok(())
}

#[derive(Default)]
struct Pitch {
    cents2: f64,
    signed: f64,
    error2: f64,
    voiced: usize,
    frames: usize,
}

impl Pitch {
    /** Centre each nucleus separately so a change of note does not count as
    variation within a note. Always report coverage beside dispersion. */
    fn add(&mut self, frames: &[Option<f64>], hz: f64) -> Option<f64> {
        self.frames += frames.len();
        let n = frames.iter().flatten().count();
        self.voiced += n;
        if n == 0 { return None }
        let mean = frames.iter().flatten().sum::<f64>() / n as f64;
        let s = frames.iter().flatten().map(|x| ((x - mean) * parting::CENTS_ST).powi(2)).sum::<f64>();
        let off = mean * parting::CENTS_ST - OCTAVE_CENTS * hz.log2();
        self.signed += n as f64 * off;
        self.error2 += s + n as f64 * off * off;
        self.cents2 += s;
        Some((s / n as f64).sqrt())
    }

    fn report(&self, name: &str) {
        if self.frames == 0 { return }
        print!("{name} sung middle halves {} of {} voiced frames", self.voiced, self.frames);
        if self.voiced == 0 { println!(); return }
        let n = self.voiced as f64;
        println!(", within-vowel RMS {:.2} cents, vs centre command {:+.2} mean, {:.2} RMS", (self.cents2 / n).sqrt(), self.signed / n, (self.error2 / n).sqrt());
    }
}

/** Peak pressure on a sliding mean of one pitch-analysis hop. A
closed tap cannot read the air. Use only complete windows. */
fn peak_span(samples: &[JetSources], hz: f64, read: fn(&JetSources) -> Option<f64>) -> Option<(std::ops::Range<usize>, f64)> {
    let n = ((hz * yin::TIME_STEP_S).round() as usize).max(1);
    let mut best = f64::NEG_INFINITY;
    let mut peak = None;
    let (mut sum, mut count) = (0., 0);
    for (i, sample) in samples.iter().enumerate() {
        if let Some(p) = read(sample) {
            if count == n {
                sum -= read(&samples[i - n])?;
            } else {
                count += 1;
            }
            sum += p;
            if count == n && sum > best {
                best = sum;
                peak = Some((i + 1 - n..i + 1, best / n as f64));
            }
        } else {
            (sum, count) = (0., 0);
        }
    }
    peak
}

fn peak_mean(samples: &[JetSources], hz: f64, read: fn(&JetSources) -> Option<f64>) -> Option<f64> {
    peak_span(samples, hz, read).map(|(_, peak)| peak)
}

/** Follow Meynadier 2015 at peak oral pressure. The last pharyngeal
section approximates the tap under the uvula. The ratio dPa/(cm³/s)
has the same numerical value as hPa/(L/s). Keep nasal escape visible. */
fn resistance(phone: &str, b: &[Breath], d: &[JetSources], hz: f64) {
    let Some((span, oral)) = peak_span(d, hz, |p| p.below_velum) else {
        println!("resistance {phone} closed tap or short interval");
        return;
    };
    let n = span.len() as f64;
    let flow = d[span.clone()].iter().map(|p| p.mouth).sum::<f64>() / n;
    let nose = d[span.clone()].iter().map(|p| p.nostrils).sum::<f64>() / n;
    let under = b[span.clone()].iter().map(|p| p.under).sum::<f64>() / n;
    let gap = b[span.clone()].iter().map(|p| p.gap).sum::<f64>() / n;
    let glottal = if flow > 0. { (under - oral) / flow } else { f64::NAN };
    let above = if flow > 0. { oral / flow } else { f64::NAN };
    let at = (span.start as f64 + HALF * n) / hz;
    println!("resistance {phone} at_s {at:.4} oral_dPa {oral:.2} under_dPa {under:.2} mouth_cm3_s {flow:.2} nose_cm3_s {nose:.2} gap_cm2 {gap:.5} glottal {glottal:.3} duct {above:.3} hPa/(L/s)");
}

/** Where each outward tongue jet strikes, weighted by its squared
driving pressure. The first is the narrower tongue passage when
there are two. Keep both indices free to change sides between
steps. The last two pressures report each contribution and the
residual including the inward jets. */
fn aim(label: &str, phone: &str, at: f64, samples: &[JetSources]) {
    let residual = samples.iter().map(|j| (j.tongue - j.outward.iter().sum::<f64>()).powi(2)).sum::<f64>();
    for k in 0..musebots_registry::arithmetic::PAIR {
        let Some((jet, known)) = JetSources::aimed(samples, k) else { continue };
        let outward = samples.iter().map(|j| j.outward[k].powi(2)).sum::<f64>();
        print!("{label}\t{phone}\t{at:.5}\t{:.5}\t{:.5}", jet.behind_incisors_cm, jet.to_lips_cm);
        print!("\t{:.5}\t{:.5}", jet.area_cm2, jet.struck_cm2);
        print!("\t{:.5}\t{:.5}\t{known:.5}", jet.on_teeth, jet.grown);
        println!("\t{}\t{:.4}\t{:.4}", k + 1, (outward / samples.len() as f64).sqrt(), (residual / samples.len() as f64).sqrt());
    }
}

/** Locate the release of a stop into a fricative. Compare the last
closed section and the peak tongue jet directly with the burst in the
sound. Include a following [h] to show how much of the jet arrives
during aspiration. Only the acoustic measurement uses the microphone. */
fn affricate(s: &measures::Segment, end: f64, breath: &[Breath], drives: &[JetSources], hz: f64) -> Result<(), String> {
    let at = |t: f64| (t * hz).round() as usize;
    let span = at(s.begin_s)..at(end);
    let body = breath.get(span.clone()).ok_or("missing breath at an affricate")?;
    let stream = drives.get(span.clone()).ok_or("missing jets at an affricate")?;
    let when = |i: usize| (span.start + i) as f64 / hz;
    let closed = |a: &Breath| a.least <= musebots_vocaltract::v24::tube::MIN_AREA_CM2;
    let duration = body.iter().copied().filter(closed).count() as f64 / hz;
    let last = body.iter().rposition(closed).map(|i| when(i + 1));
    fn jet(j: &JetSources) -> f64 { j.tongue * j.tongue }
    let sum = stream.iter().map(jet).sum::<f64>();
    let show = |v: Option<f64>| v.map_or_else(|| "-".to_string(), |x| format!("{x:.5}"));
    print!("jet\t{}\t{:.5}\t{:.5}\t{end:.5}\t{duration:.5}\t{}", s.phone, s.begin_s, s.end_s, show(last));
    if let Some((peak, power)) = peak_span(stream, hz, |j| Some(jet(j))).filter(|(_, p)| *p > 0.) {
        let centre_s = HALF * (when(peak.start) + when(peak.end));
        let lip_cm = body[peak.clone()].iter().map(|v| v.from_lips_cm).sum::<f64>() / peak.len() as f64;
        let early = drives[span.start..at(s.end_s)].iter().map(jet).sum::<f64>() / sum;
        println!("\t{centre_s:.5}\t{:.3}\t{lip_cm:.4}\t{early:.5}", power.sqrt());
        aim("impact", &s.phone, centre_s, &stream[peak]);
    } else {
        println!("\t-\t-\t-\t-");
    }
    Ok(())
}

/** Follow the narrowest point, air and noise by the burst detector's
clock, across the boundary into the next vowel. The time of the
acoustic release still comes solely from `measures::breaks`. */
fn stop(said: &Performed, s: &measures::Segment, end: f64, high: &[f64], breath: &[Breath], drives: &[JetSources], hz: f64) -> Result<(), String> {
    use musebots_vocaltract::v24::{gestural::params_at, tract::{LD, LP}};
    let hop = measures::BREAK_HOP_S;
    let frame = |t: f64| (t / hop).round() as usize;
    let at = |t: f64| (t.max(0.) * hz).round() as usize;
    let last = frame(end).min(high.len());
    for (k, hiss) in high.iter().enumerate().take(last).skip(frame(s.begin_s)) {
        let t = k as f64 * hop;
        let span = at(t - HALF * hop)..at(t + HALF * hop).min(breath.len());
        let b = breath.get(span.clone()).filter(|b| !b.is_empty()).ok_or("missing breath at a stop")?;
        let d = drives.get(span).ok_or("missing drives at a stop")?;
        let mean = |get: fn(&Breath) -> f64| b.iter().map(get).sum::<f64>() / b.len() as f64;
        let flow = d.iter().map(|v| v.mouth).sum::<f64>() / d.len() as f64;
        let rms = |get| JetSources::rms(d, get);
        aim("course", &s.phone, t, d);
        let shut = b.iter().filter(|v| v.least <= musebots_vocaltract::v24::tube::MIN_AREA_CM2).count();
        print!("stop\t{}\t{t:.4}\t{hiss:.2}\t{shut}\t{:.6}\t{:.2}", s.phone, mean(|v| v.least), mean(|v| v.from_lips_cm));
        let (mouth, _) = params_at(&said.curves, t);
        print!("\t{:.1}\t{:.1}\t{flow:.2}\t{:.2}\t{:.2}", mean(|v| v.under), mean(|v| v.over), rms(|v| v.tongue), rms(|v| v.lips));
        println!("\t{:.5}\t{:.5}", mouth[LD], mouth[LP]);
    }
    Ok(())
}

/** Compare the constrictions in each phone's middle half. Give the
incoming and outgoing work separately, since feeding a region of
turbulence can result in very little pressure downstream. */
pub fn sources(said: &Performed, audio: &[f64], rate: f64, breath: &[Breath], drives: &[JetSources], steps: usize) -> Result<(), String> {
    if breath.len() != drives.len() {
        return Err(format!("{} steps of breath but {} of turbulence", breath.len(), drives.len()));
    }
    let hz = rate * steps as f64;
    let signal = measures::thinned(audio, rate)?;
    let high = measures::hissing(audio, rate)?;
    println!("course/impact/middle phone at_s behind_incisors_cm to_lips_cm tongue_cm² struck_cm² on_teeth width_ratio known rank outward_dPa residual_dPa");
    println!("stop phone time_s hiss_dB closed_steps duct_cm² from_lips_cm under_dPa above_dPa mouth_cm³_s tongue_dPa lips_dPa LD_cmd LP_cmd");
    println!("jet phone start_s frication_end_s end_s closed_s last_closed_s peak_s peak_dPa from_lips_cm fraction_before_aspiration");
    println!("sources phone level_dB flow_cc_s transglottal_dPa above_dPa opening_cm² duct_cm² from_lips_cm port_cm² rms_dPa(exit wall tongue lips velum) erg_s(supply_glottal supply_duct work_glottal work_duct)");
    for (i, s) in said.sounds.iter().enumerate().filter(|(_, s)| !s.phone.is_empty()) {
        let (first, last) = middle(s.begin_s, s.end_s);
        let span = (first * hz).round() as usize..(last * hz).round() as usize;
        let Some(b) = breath.get(span.clone()).filter(|v| !v.is_empty()) else { return Err(format!("missing breath at {first}")) };
        let d = &drives[span];
        aim("middle", &s.phone, HALF * (first + last), d);
        let affricated = musebots_vocaltract::segments::is_affricate(&s.phone);
        if affricated || musebots_vocaltract::segments::is_plosive(&s.phone) {
            let aspiration = said.sounds.get(i + 1).filter(|p| p.phone == "h");
            let end = aspiration.map_or(s.end_s, |h| h.end_s);
            let next = said.sounds.get(i + 1 + usize::from(aspiration.is_some()));
            let until = next.filter(|p| p.part == measures::Part::Nucleus).map_or(end, |p| HALF * (p.begin_s + p.end_s));
            stop(said, s, until, &high, breath, drives, hz)?;
            if affricated { affricate(s, end, breath, drives, hz)?; }
        }
        if matches!(s.phone.as_str(), "f" | "v" | "s" | "z" | "S" | "Z" | "ʃ" | "ʒ") {
            let full = (s.begin_s * hz).round() as usize..(s.end_s * hz).round() as usize;
            resistance(&s.phone, breath.get(full.clone()).ok_or("missing fricative breath")?, drives.get(full).ok_or("missing pharyngeal tap")?, hz);
        }
        if matches!(s.phone.as_str(), "p" | "b" | "f" | "v") {
            let full = (s.begin_s * hz).round() as usize..(s.end_s * hz).round() as usize;
            let pressure = peak_mean(drives.get(full.clone()).ok_or("missing oral tap")?, hz, |v| v.oral);
            let end = said.sounds.get(i + 1).filter(|p| p.part == measures::Part::Nucleus).map_or(s.end_s, |p| HALF * (p.begin_s + p.end_s));
            let release = full.start..(end * hz).round() as usize;
            let out = peak_mean(drives.get(release).ok_or("missing mouth flow")?, hz, |v| Some(v.mouth));
            let closed = breath[full].iter().filter(|v| v.least <= musebots_vocaltract::v24::tube::MIN_AREA_CM2).count() as f64 / hz;
            println!("labial {} duration_s {:.4} closure_s {closed:.4} peak_dPa {pressure:.2?} peak_out_cm3_s {out:.2?}", s.phone, s.end_s - s.begin_s);
        }
        let n = b.len() as f64;
        let mean = |get: fn(&Breath) -> f64| b.iter().map(get).sum::<f64>() / n;
        let rms = |get| JetSources::rms(d, get);
        let power = |get: fn(&JetSources) -> f64| d.iter().map(get).sum::<f64>() * hz / n;
        let level = measures::loudness(&signal, measures::READ_RATE, (first, last))?;
        print!("source {} {level:.2} {:.1} {:.1} {:.1} {:.4} {:.4} {:.2} {:.3}", s.phone,
            mean(|v| v.flow), mean(|v| v.under - v.over), mean(|v| v.over), mean(|v| v.gap), mean(|v| v.least), mean(|v| v.from_lips_cm), mean(|v| v.port));
        print!(" {:.3} {:.3} {:.3} {:.3} {:.3}", rms(|v| v.exit), rms(|v| v.wall), rms(|v| v.tongue), rms(|v| v.lips), rms(|v| v.velum));
        println!(" {:.2e} {:.2e} {:.2e} {:.2e}", power(|v| v.glottal_supply), power(|v| v.duct_supply), power(|v| v.glottal_work), power(|v| v.duct_work));
    }
    Ok(())
}

/** Middle halves on the same bands as the project's speech comparisons. */
pub fn bands(said: &Performed, audio: &[f64], rate: f64) -> Result<(), String> {
    let phones: Vec<_> = said.sounds.iter().filter(|p| !p.phone.is_empty()).collect();
    let spans: Vec<_> = phones.iter().map(|p| middle(p.begin_s, p.end_s)).collect();
    println!("bands edges_Hz {:?}", measures::BANDS_HZ);
    for (phone, row) in phones.into_iter().zip(measures::banded(audio, rate, &spans)?) {
        if let Some(db) = row { println!("bands {} {:.2?}", phone.phone, db); }
    }
    Ok(())
}

/** Include a run ending on the last measured frame. */
pub(super) fn voiced_runs(f0: &[Option<f64>]) -> impl Iterator<Item = std::ops::Range<usize>> + '_ {
    let mut start = None;
    f0.iter().map(Option::is_some).chain([false]).enumerate().filter_map(move |(i, seen)| {
        if seen {
            start.get_or_insert(i);
            None
        } else {
            start.take().map(|at| at..i)
        }
    })
}

pub(super) fn middle(begin: f64, end: f64) -> (f64, f64) {
    let mid = HALF * (begin + end);
    (HALF * (mid + begin), HALF * (mid + end))
}

/** YIN in consonant centres can pick up a neighbouring vowel or a
resonant whistle. Compare its pitch with the repetition of the aperture
alone. Average substeps before looking for a peak in the correlation. */
#[derive(Default)]
struct Consonants {
    voiced: usize,
    frames: usize,
}

impl Consonants {
    fn add(&mut self, phone: &str, track: &[Option<f64>], breath: &[Breath], rate: f64, steps: usize) {
        let n = track.iter().flatten().count();
        self.frames += track.len();
        self.voiced += n;
        if n == 0 { return }
        let st = track.iter().flatten().sum::<f64>() / n as f64;
        let hz = (st * parting::CENTS_ST / OCTAVE_CENTS).exp2();
        let gap: Vec<_> = breath.chunks_exact(steps).map(|b| b.iter().map(|p| p.gap).sum::<f64>() / steps as f64).collect();
        let (lag, peak) = super::muscles::cycle(&gap, rate / hz);
        let area_hz = (peak > 0.).then_some(rate / lag);
        println!("consonant {phone} voiced {n}/{} acoustic_Hz {hz:.2} area_Hz {area_hz:.2?} repeat {peak:.4}", track.len());
    }
}

/** Only a fully pitched note supplies a tuning reference. A laugh can
occupy a group of vowels between sung words in the same part. */
pub struct Tuning<'a> {
    pub notes: &'a [Held],
    pub laugh: Option<&'a musebots_vocaltract::technique::Laugh>,
}

impl Tuning<'_> {
    fn applies(&self, nucleus: usize, from_s: f64, to_s: f64) -> bool {
        if self.laugh.is_some_and(|l| l.nuclei.is_none_or(|[a, b]| (a..=b).contains(&nucleus))) {
            return false;
        }
        self.notes.iter().any(|n| n.sung_through(from_s * MS_PER_SECOND, to_s * MS_PER_SECOND))
    }
}

#[test]
fn a_laugh_among_notes_has_no_tuning_error() {
    let n = Held { until_ms: MS_PER_SECOND, ..Held::default() };
    let mut laugh = musebots_vocaltract::technique::Laugh::default();
    assert!(!Tuning { notes: &[], laugh: None }.applies(0, 0.1, 0.2));
    assert!(!Tuning { notes: &[n.clone()], laugh: Some(&laugh) }.applies(0, 0.1, 0.2));
    laugh.nuclei = Some([1, 2]);
    let check = Tuning { notes: &[n], laugh: Some(&laugh) };
    assert_eq!([0, 1, 2, 3].map(|i| check.applies(i, 0.1, 0.2)), [true, false, false, true]);
}

pub fn measure(said: &Performed, audio: &[f64], rate: f64, breath: &[Breath], steps: usize, before: Option<&str>, tuning: Tuning<'_>) -> Result<(), String> {
    let signal = measures::thinned(audio, rate)?;
    let r = measures::READ_RATE;
    let times: Vec<_> = (0..=(signal.len() as f64 / (r * yin::TIME_STEP_S)) as usize).map(|i| i as f64 * yin::TIME_STEP_S).collect();
    let now = measures::pitches(&signal, r, &times)?;
    let old = before.map(|file| -> Result<_, String> {
        let bytes = fs::read(file).map_err(|e| e.to_string())?;
        let recording = Recording::read(&bytes).map_err(|e| e.to_string())?;
        let fmt = recording.info.format;
        if fmt.channels != 1 || fmt.rate as f64 != r || recording.frames().len() != signal.len() || recording.info.truncated {
            return Err(format!("need one intact mono comparison at {r} Hz with {} frames", signal.len()));
        }
        measures::pitches(&recording.mono(), r, &times)
    }).transpose()?;
    let (mut after, mut prior) = (Pitch::default(), Pitch::default());
    let mut consonants = Consonants::default();
    let thirds = measures::voicing(&signal, r, &said.sounds)?;
    let mut nucleus = 0;
    println!("phone begin_s end_s level_dB voiced_thirds command_Hz pressure_dPa flutter_pct flow_cc_s area_cm² area_sd contact_cm² prior_sung_cent_rms now_sung_cent_rms");
    for (s, v) in said.sounds.iter().zip(thirds).filter(|(s, _)| !s.phone.is_empty()) {
        let mid = HALF * (s.begin_s + s.end_s);
        let (first, last) = middle(s.begin_s, s.end_s);
        let span = |r: f64| (first * r).round() as usize..(last * r).round() as usize;
        let Some(window) = breath.get(span(rate * steps as f64)).filter(|w| !w.is_empty()) else { return Err(format!("missing breath at {mid}")) };
        let n = window.len() as f64;
        let mean = |f: fn(&Breath) -> f64| window.iter().map(f).sum::<f64>() / n;
        let area = mean(|p| p.gap);
        let sd = (window.iter().map(|p| (p.gap - area).powi(2)).sum::<f64>() / n).sqrt();
        let level = measures::loudness(&signal, r, (first, last))?;
        let [hz, pressure, flutter] = [FREQUENCY, PRESSURE, FLUTTER].map(|k| said.curves.glottis[k][(mid * CURVE_SAMPLING_RATE as f64).round() as usize]);
        let rms = |summary: &mut Pitch, track: &[Option<f64>]| {
            if s.part != measures::Part::Nucleus { return None }
            if !tuning.applies(nucleus, said.origin_s + first, said.origin_s + last) { return None }
            summary.add(track.get(span(yin::TIME_STEP_S.recip()))?, hz)
        };
        let was = old.as_ref().and_then(|f| rms(&mut prior, f));
        let is = rms(&mut after, &now);
        if s.part == measures::Part::Nucleus { nucleus += 1; }
        if s.part == measures::Part::Consonant {
            let pitch = now.get(span(yin::TIME_STEP_S.recip())).ok_or("missing consonant frames")?;
            consonants.add(&s.phone, pitch, window, rate, steps);
        }
        println!("{} {:.3} {:.3} {level:.2} {v:.2?} {hz:.2} {pressure:.2} {flutter:.2} {:.1} {area:.5} {sd:.6} {:.5} {was:.2?} {is:.2?}",s.phone, s.begin_s, s.end_s, mean(|p| p.flow), mean(|p| p.contact));
    }
    if old.is_some() { prior.report("earlier"); }
    after.report("now");
    if consonants.frames > 0 {
        println!("consonant middle halves {} of {} voiced frames", consonants.voiced, consonants.frames);
    }
    Ok(())
}

/** Voice activity on the whole bout, in separate runs at YIN's native time
step. Report the motor excursions and the resulting glottal ventilation
independently. Silence, turbulent flow and voiced bursts are all possible. */
pub fn bout(said: &Performed, sound: &[f64], rate: f64, breath: &[Breath], steps: usize) -> Result<(), String> {
    use musebots_vocaltract::v24::{
        glottis::{LOWER_END_X, UPPER_END_X},
        tract::{HY, JA, LP, LD, VO, TCY, PARAM_NAMES},
    };
    let mut vowels = said.sounds.iter().filter(|p| p.part == measures::Part::Nucleus);
    let Some(first) = vowels.next() else { return Ok(()) };
    let (from, to) = (first.begin_s, vowels.next_back().unwrap_or(first).end_s);
    let r = CURVE_SAMPLING_RATE as f64;
    let width = |x: &[f64]| {
        let part = &x[(from * r) as usize..((to * r) as usize).min(x.len())];
        let low = part.iter().copied().fold(f64::INFINITY, f64::min);
        let high = part.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        high - low
    };
    let change = [HY, JA, LP, LD, VO, TCY].map(|k| format!("{} {:.4}", PARAM_NAMES[k], width(&said.curves.tract[k])));
    let command: Vec<_> = (0..said.curves.glottis[PRESSURE].len()).map(|i| said.curves.pressure_dpa(i)).collect();
    let g = [width(&command), width(&said.curves.glottis[LOWER_END_X]), width(&said.curves.glottis[UPPER_END_X])];
    use musebots_vocaltract::v24::glottis::NUM_CONTROL_PARAMS;
    use musebots_registry::arithmetic::TRIPLE;
    if let Some(wall) = said.curves.glottis.get(NUM_CONTROL_PARAMS..NUM_CONTROL_PARAMS + TRIPLE) {
        let spans: Vec<_> = wall.iter().map(|row| width(row)).collect();
        println!("chest effort excursions rib/abdomen/diaphragm {spans:.2?} dPa");
    }
    use musebots_vocaltract::v24::tract::{CORNER_OUT, CORNER_UP};
    if let (Some(out), Some(up)) = (said.curves.tract.get(CORNER_OUT), said.curves.tract.get(CORNER_UP)) {
        let peak = |row: &[f64]| row.iter().copied().map(f64::abs).fold(0., f64::max);
        println!("corner commands maximum outward {:.4} cm, vertical {:.4} cm", peak(out), peak(up));
    }
    let hz = rate * steps as f64;
    let expired = breath.iter().map(|p| p.flow.max(0.)).sum::<f64>() / hz;
    let inspired = breath.iter().map(|p| (-p.flow).max(0.)).sum::<f64>() / hz;
    let cc = expired - inspired;
    println!("excursions {}, pressure, lower and upper position {g:.4?}, net glottal flow {cc:.1} cm³, out {expired:.1}, in {inspired:.1}", change.join(", "));
    let times: Vec<_> = (0..=((to - from) / yin::TIME_STEP_S) as usize).map(|i| from + i as f64 * yin::TIME_STEP_S).collect();
    let mut inward = Vec::new();
    let sample = |s: f64| ((s * hz).round() as usize).min(breath.len());
    let mut volume = 0.;
    let mut begin = from;
    for w in times.windows(musebots_registry::arithmetic::PAIR) {
        let net = breath[sample(w[0])..sample(w[1])].iter().map(|p| p.flow).sum::<f64>() / hz;
        if net < 0. {
            if volume == 0. { begin = w[0]; }
            volume -= net;
        } else if volume > 0. {
            inward.push((begin - from, w[0] - begin, volume));
            volume = 0.;
        }
    }
    if volume > 0. {
        inward.push((begin - from, times.last().unwrap() - begin, volume));
    }
    println!("inward glottal intervals (onset from first vowel {from:.3} s, duration, cm³) {inward:.3?}");
    let pressures: Vec<_> = times.windows(musebots_registry::arithmetic::PAIR).map(|w| {
        let trace = &breath[sample(w[0])..sample(w[1])];
        trace.iter().map(|v| v.under).sum::<f64>() / trace.len().max(1) as f64 / musebots_registry::units::DPA_PER_KPA
    }).collect();
    if let Some((j, high)) = pressures.iter().enumerate().max_by(|a, b| a.1.total_cmp(b.1)) {
        println!("subglottal maximum frame mean {high:.4} kPa at {:.3} s after first vowel", times[j] - from);
    }
    let mut bursts = Vec::new();
    let f0 = measures::pitches(sound, rate, &times)?;
    for run in voiced_runs(&f0) {
        let (at, i) = (run.start, run.end);
        let interval = (times[at] - from, times[i] - times[at]);
        let trace = &breath[sample(times[at])..sample(times[i])];
        if !trace.is_empty() {
            let air = trace.iter().map(|v| v.flow).sum::<f64>() / hz;
            let dp = trace.iter().map(|v| v.under - v.over).sum::<f64>() / trace.len() as f64;
            let voiced = &f0[at..i];
            let pitch = voiced.iter().flatten().map(|s| (s * parting::CENTS_ST / OCTAVE_CENTS).exp2()).sum::<f64>() / voiced.len() as f64;
            let sample_at = |s: f64| ((s * rate).round() as usize).min(sound.len());
            let audio = &sound[sample_at(times[at])..sample_at(times[i])];
            let level = super::DB_PER_BEL * (audio.iter().map(|x| x * x).sum::<f64>() / audio.len().max(1) as f64).log10();
            let gap: Vec<_> = trace.chunks_exact(steps).map(|b| b.iter().map(|p| p.gap).sum::<f64>() / steps as f64).collect();
            let (lag, repeat) = super::muscles::cycle(&gap, rate / pitch);
            let cycles = gap.len() as f64 / lag;
            println!("periodic\t{:.5}\t{:.5}\t{level:.3}\t{air:.4}\t{cycles:.3}\t{repeat:.4}", times[at], times[i]);
            let onset = pressures[at];
            let one = 1. / (voiced[0].unwrap() * parting::CENTS_ST / OCTAVE_CENTS).exp2();
            let around = |mid: f64| {
                let r = &breath[sample((mid - HALF * one).max(0.))..sample(mid + HALF * one)];
                r.iter().map(|p| p.under).sum::<f64>() / r.len().max(1) as f64 / musebots_registry::units::DPA_PER_KPA
            };
            let nearby = [-one, 0., one].map(|d| around(times[at] + d));
            let crest = pressures[at..i].iter().copied().fold(f64::NEG_INFINITY, f64::max);
            let pitch_min = voiced.iter().flatten().copied().fold(f64::INFINITY, f64::min);
            let pitch_max = voiced.iter().flatten().copied().fold(f64::NEG_INFINITY, f64::max);
            let extent = (pitch_max - pitch_min) * parting::CENTS_ST;
            println!("voiced at {:.3} s for {:.3} s, mean {pitch:.2} Hz range {extent:.1} cents, subglottal first {onset:.4} max {crest:.4} kPa, drop {dp:.1} dPa, integrated {air:.2} cm³, onset ±period {nearby:.3?} kPa", interval.0, interval.1);
        }
        bursts.push(interval);
    }
    println!("acoustic voiced intervals (onset from first vowel, duration) s {bursts:.3?}");
    Ok(())
}

/** Sample the commanded and reached tract, before the air moves.
The final column gives the lip passage if walls there still adhere
to one another. Track the thinnest lip section independently of the
global constriction. */
pub fn shapes(said: &Performed, mut tract: musebots_vocaltract::v24::tract::VocalTract, switches: &[String]) {
    use musebots_vocaltract::v24::{
        gestural::{params_at, TONGUE_TIP, TONGUE_BODY, VOWEL, LIP},
        tube::Articulator, tract::{JA, LD, LP, TTX, TTY, TCX, TCY, TS2, TS3, VO},
    };
    use musebots_registry::arithmetic::{QUARTER, TRIPLE};
    let mut still = super::Still::new(&tract, switches);
    println!("tongue part begin_s end_s goal held tau_s neutral");
    println!("mouth part begin_s end_s goal held tau_s neutral");
    for (kind, part, tier) in [("tongue", "tip", TONGUE_TIP), ("tongue", "body", TONGUE_BODY), ("mouth", "vowel", VOWEL), ("mouth", "lip", LIP)] {
        let mut from = 0.;
        for g in &said.score.seq[tier].gestures {
            let until = from + g.duration_s;
            println!("{kind}\t{part}\t{from:.5}\t{until:.5}\t{}\t{:.5}\t{:.5}\t{}", g.s_val, g.d_val, g.tau_s, g.neutral);
            from = until;
        }
    }
    println!("channel phone at_s TS2 TS3 body_cm² tip_cm²");
    println!("shape phone at_s LD_cmd LD LP JA TTX TTY TCX TCY tightest area_cm² lip_cm² lip_if_met_cm² tongue_cm² behind_incisors_cm to_lips_cm");
    for s in said.sounds.iter().filter(|s| !s.phone.is_empty()) {
        for share in [QUARTER, HALF, 1. - QUARTER] {
            let t = s.begin_s + (s.end_s - s.begin_s) * share;
            let v = params_at(&said.curves, t).0;
            tract.calculate(&v);
            let tube = tract.tube();
            if musebots_vocaltract::segments::is_affricate(&s.phone) {
                let [body, tip] = [TS2, TS3].map(|k| tract.param[k].x);
                println!("channel\t{}\t{t:.5}\t{body:.6}\t{tip:.6}\t{:.6}\t{:.6}", s.phone, tract.side_channel_cm2(body), tract.side_channel_cm2(tip));
            }
            if share == HALF && s.part == measures::Part::Nucleus {
                let poles = still.resonances(&tube, TRIPLE);
                print!("resting_hz\t{}\t{t:.4}", s.phone);
                for hz in poles { print!("\t{hz:.2}"); }
                println!();
            }
            let area = &tube.area_cm2;
            let mouth = (0..area.len()).min_by(|&i, &j| area[i].total_cmp(&area[j])).unwrap();
            let lip = |held: f64| (0..area.len()).filter(|&i| tube.articulator[i] == Articulator::LowerLip)
                .map(|i| area[i] - tube.pressed_cm2[i] - held * tube.clings_cm2[i]).fold(f64::INFINITY, f64::min);
            print!("shape {} {t:.4} {:.5}", s.phone, v[LD]);
            for i in [LD, LP, JA, TTX, TTY, TCX, TCY] { print!(" {:.5}", tract.param[i].x); }
            print!(" {:?} {:.5} {:.5} {:.5}", tube.articulator[mouth], area[mouth], lip(0.), lip(1.));
            let tongue = (0..area.len()).filter(|&i| tube.articulator[i] == Articulator::Tongue).min_by(|&i, &j| area[i].total_cmp(&area[j]));
            if let Some(i) = tongue {
                let place = tube.length_cm[..i].iter().sum::<f64>() + HALF * tube.length_cm[i];
                let teeth = if tube.incisor_found { tube.incisor_pos_cm - place } else { f64::NAN };
                println!(" {:.5} {teeth:.5} {:.5}", area[i], tube.length_cm.iter().sum::<f64>() - place);
            } else {
                println!(" NaN NaN NaN");
            }
        }
    }
    println!("silence at_s tightest cm_above_folds area_cm² nose_cm²");
    for s in said.sounds.iter().filter(|s| s.phone.is_empty()) {
        let reads = ((s.end_s - s.begin_s) / yin::TIME_STEP_S).ceil() as usize;
        for k in 0..reads {
            let t = s.begin_s + k as f64 * yin::TIME_STEP_S;
            tract.calculate(&params_at(&said.curves, t).0);
            let tube = tract.tube();
            let i = (0..tube.area_cm2.len()).min_by(|&i, &j| tube.area_cm2[i].total_cmp(&tube.area_cm2[j])).unwrap();
            println!("silence\t{t:.3}\t{:?}\t{:.2}\t{:.4}\t{:.4}", tube.articulator[i], tube.length_cm[..i].iter().sum::<f64>(), tube.area_cm2[i], tract.param[VO].x);
        }
    }
}

/** Kinematics of the midline, measured between the facing points of
the two lips. Follow each labial from the middle of its predecessor
to the middle of its successor. Report actual openings after contact
and geometric limits, and velocities over one pitch-analysis hop. */
pub fn lips(said: &Performed, mut tract: musebots_vocaltract::v24::tract::VocalTract) {
    use musebots_vocaltract::v24::{gestural::params_at, tract::{UPPER_LIP, LOWER_LIP, NUM_LIP_RIBS, NUM_INNER_LIP_POINTS, NUM_LIP_POINTS, UPPER_TEETH, NUM_TEETH_RIBS}};
    let rate = CURVE_SAMPLING_RATE as f64;
    let step = ((yin::TIME_STEP_S * rate).round() as usize).max(1);
    let dt = step as f64 / rate;
    for (i, s) in said.sounds.iter().enumerate() {
        if !matches!(s.phone.as_str(), "p" | "b" | "f" | "v") { continue }
        let prev = i.checked_sub(1).map(|j| &said.sounds[j]).filter(|p| !p.phone.is_empty());
        let next = said.sounds.get(i + 1).filter(|p| !p.phone.is_empty());
        let begin = prev.map_or(s.begin_s, |p| HALF * (p.begin_s + p.end_s));
        let end = next.map_or(s.end_s, |p| HALF * (p.begin_s + p.end_s));
        let mid = HALF * (s.begin_s + s.end_s);
        let mut peak = 0.0_f64;
        let openings: Vec<_> = ((begin * rate).round() as usize..=(end * rate).round() as usize).map(|j| {
            let t = j as f64 / rate;
            tract.calculate(&params_at(&said.curves, t).0);
            let at = |k: usize| tract.surface[k].get(NUM_LIP_RIBS - 1, NUM_INNER_LIP_POINTS).y;
            let opening = (at(UPPER_LIP) - at(LOWER_LIP)).max(0.);
            if t >= mid { peak = peak.max(opening); }
            opening
        }).collect();
        let (mut close, mut open) = (0.0_f64, 0.0_f64);
        for (a, b) in openings.iter().zip(openings.iter().skip(step)) {
            close = close.max((a - b) / dt);
            open = open.max((b - a) / dt);
        }
        println!("lips {} onset_s {:.3} close_cm_s {close:.3} open_cm_s {open:.3} after_cm {peak:.4}", s.phone, s.begin_s);
        tract.calculate(&params_at(&said.curves, mid).0);
        let at = |lip: usize, k: usize| tract.surface[lip].get(NUM_LIP_RIBS - 1, k);
        let [u, l] = [UPPER_LIP, LOWER_LIP].map(|lip| at(lip, NUM_INNER_LIP_POINTS - 1));
        let tooth = |k: usize| tract.surface[UPPER_TEETH].get(NUM_TEETH_RIBS - 1, k);
        let [back, tip] = [tooth(1), tooth(super::PAIR)];
        let mut clear = None;
        for j in 1..NUM_LIP_POINTS - 1 {
            let (a, b) = (at(LOWER_LIP, j), at(LOWER_LIP, j + 1));
            for x in [a.x, b.x, back.x, tip.x] {
                if x < back.x || x > tip.x || x < a.x.min(b.x) || x > a.x.max(b.x) { continue }
                let y = if a.x == b.x { a.y.max(b.y) } else { a.y + (b.y - a.y) * ((x - a.x) / (b.x - a.x)) };
                clear = Some(clear.map_or(tip.y - y, |c: f64| c.min(tip.y - y)));
            }
        }
        let gap = clear.map_or("none".to_owned(), |c| format!("{c:.4}"));
        println!("fronts {} mid_s {mid:.4} xy_cm upper {:.4} {:.4} lower {:.4} {:.4} tooth {:.4} {:.4} below_tooth_cm {gap}", s.phone, u.x, u.y, l.x, l.y, tip.x, tip.y);
    }
}

/** Report the two margins independently. Read periodicity only on
a peak in the aperture estimator's lag window. Retain the displacement
even when there is no period to report. */
pub fn edges(t: f64, rows: &[musebots_vocaltract::v24::passive::EdgeMotion], rate: f64, hz: f64) {
    if rows.is_empty() || hz <= 0. { return }
    let closed = rows.iter().filter(|r| r.closed).count() as f64 / rows.len() as f64;
    print!("edges {t:.4} {closed:.5}");
    for k in 0..super::PAIR {
        let values: Vec<_> = rows.iter().map(|r| r.offset_cm[k]).collect();
        let low = values.iter().copied().fold(f64::INFINITY, f64::min);
        let high = values.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        let (lag, score) = super::muscles::cycle(&values, rate / hz);
        let frequency = if score > 0. { rate / lag } else { 0. };
        print!(" {:.7} {frequency:.2} {score:.5}", HALF * (high - low));
    }
    println!();
}

pub fn aligned_slit<T>(openings: &[T], frames: usize) -> Result<&[T], String> {
    let start = openings.len().checked_sub(frames).ok_or("incomplete slit trace")?;
    Ok(&openings[start..])
}

/** Inspect the motion, flow and sound on the same clock. F0 is YIN
at the interval centre. The pressure, volume flow, area and contact are
means over the interval. Each intrinsic pair gives the fraction of the
calibration replaced, then the contribution added to what remains. */
pub fn profile(said: &Performed, sound: &[f64], rate: f64, breath: &[Breath], steps: usize, period: f64, core: &musebots_vocaltract::v24::passive::PassiveModel,
    mut inlet: Option<musebots_vocaltract::v24::tract::VocalTract>, mut cavity: Option<musebots_vocaltract::v24::tract::VocalTract>) -> Result<(), String> {
    use musebots_registry::arithmetic::{PAIR, TRIPLE};
    use musebots_vocaltract::v24::synth::STIFFNESS_AT;
    let trace = &core.trace;
    use super::FoldSite;
    let mut slits = Vec::new();
    for site in FoldSite::BOTH {
        if let Some((_, rows)) = core.slit_openings(site) {
            let touching = core.slit_touches(site).ok_or("missing slit contact trace")?;
            let label = if site == FoldSite::Ventricular { "slit" } else { "rim" };
            let loads = core.slit_loads(site).map(|r| aligned_slit(r, breath.len())).transpose()?;
            slits.push((label, site.at(), aligned_slit(rows, breath.len())?, aligned_slit(touching, breath.len())?, loads));
        }
    }
    use musebots_vocaltract::v24::glottis::NUM_CONTROL_PARAMS;
    let hz = rate * steps as f64;
    let ends = said.sounds.iter().map(|s| s.end_s).fold(0., f64::max);
    let count = (ends.min(breath.len() as f64 / hz) / period) as usize;
    if inlet.is_some() {
        println!("aditus midpoint_s tilt_deg forward_cm angle_deg clearance_cm span_cm first_four_areas_cm²_before_ventricular_motion");
    }
    for (label, .., loads) in &slits {
        if loads.is_some() {
            println!("{label}-load midpoint_s lower_then_upper_flow_cm³/s_drop_dPa_steady_dPa_air_on_tissue_dPa_inward_dPa_active_Hz");
        }
        println!("{label} midpoint_s lower_min_mean_max_cm² upper_min_mean_max_cm² [target_lower_cm target_upper_cm adduction] samples_contact_lower samples_contact_upper");
    }
    let times: Vec<_> = (0..count).map(|k| (k as f64 + HALF) * period).collect();
    let pitches = measures::pitches(sound, rate, &times)?;
    println!("profile midpoint_s Hz command_dPa under_dPa over_dPa cm³/s gap_cm² SD_cm² contact_cm² CT TA LCA PCA edge_fraction");
    println!("tension midpoint_s requested_hz told_hz lung_dPa map_cents correction_cents");
    println!("cavity midpoint_s air_over_the_folds_cm³");
    println!("posture midpoint_s note_hz register CT TA LCA PCA target_strain reached_strain edge_fraction height_cm correction_cents");
    if let Some(rows) = trace.sources() {
        if rows.len() != breath.len() { return Err("incomplete jet trace for mouth and nose".into()); }
        println!("route midpoint_s mouth_cm³/s nose_cm³/s port_cm² narrowest_cm² target_HY target_JA target_LD target_VO target_TCY nasal_valve_cm² nares_cm²");
    }
    if trace.edges().is_some() {
        println!("edges midpoint_s front_closed lower_half_range_cm lower_Hz lower_repeat upper_half_range_cm upper_Hz upper_repeat");
    }
    for (k, (t, f)) in times.into_iter().zip(pitches).enumerate() {
        let row = (t * CURVE_SAMPLING_RATE as f64).round() as usize;
        let frame = |i: usize| ((i as f64 * period * hz).round() as usize).min(breath.len());
        let b = &breath[frame(k)..frame(k + 1)];
        if b.is_empty() || row >= said.curves.glottis[PRESSURE].len() { continue }
        let avg = |x: fn(&Breath) -> f64| b.iter().map(x).sum::<f64>() / b.len() as f64;
        let area = avg(|p| p.gap);
        let sd = (b.iter().map(|v| (v.gap - area).powi(2)).sum::<f64>() / b.len() as f64).sqrt();
        let pitch = f.map_or(0., |s| (s * parting::CENTS_ST / OCTAVE_CENTS).exp2());
        print!("profile {t:.4} {pitch:.2} {:.1} {:.1} {:.1} {:.2} {area:.5} {sd:.5} {:.5}", said.curves.pressure_dpa(row), avg(|p| p.under), avg(|p| p.over), avg(|p| p.flow), avg(|p| p.contact));
        if let Some(muscles) = said.curves.glottis.get(NUM_CONTROL_PARAMS + TRIPLE..STIFFNESS_AT) {
            for m in muscles.chunks_exact(PAIR) { print!(" {:.4}/{:.4}", m[0][row], m[1][row]); }
        }
        println!();
        if let Some(tract) = cavity.as_mut() {
            tract.calculate(&musebots_vocaltract::v24::gestural::params_at(&said.curves, t).0);
            let tube = tract.tube();
            println!("cavity {t:.4} {:.4}", tube.area_cm2.iter().zip(&tube.length_cm).map(|(cm2, cm)| cm2 * cm).sum::<f64>());
        }
        if let Some(tract) = inlet.as_mut() {
            use musebots_vocaltract::v24::{gestural::params_at, tract::ADITUS, tube::FOSSA_COUPLING_SECTION};
            let pose = params_at(&said.curves, t).0;
            tract.calculate(&pose);
            let [angle, gap, span] = tract.inlet_landmarks();
            print!("aditus {t:.4} {:.5} {:.5} {angle:.5} {gap:.6} {span:.6}", pose[ADITUS], pose[ADITUS + 1]);
            for a in &tract.tube().area_cm2[..FOSSA_COUPLING_SECTION] { print!(" {a:.6}"); }
            println!();
        }
        for &(label, at, rows, touching, loads) in &slits {
            let values = &rows[frame(k)..frame(k + 1)];
            print!("{label} {t:.4}");
            for j in 0..PAIR {
                let seq = values.iter().map(|v| v[j]);
                let least = seq.clone().fold(f64::INFINITY, f64::min);
                let most = seq.clone().fold(f64::NEG_INFINITY, f64::max);
                let mean = seq.sum::<f64>() / values.len() as f64;
                print!(" {least:.6} {mean:.6} {most:.6}");
            }
            if let Some(commands) = said.curves.glottis.get(at..at + TRIPLE) {
                for v in commands { print!(" {:.6}", v[row]); }
            }
            let hit = &touching[frame(k)..frame(k + 1)];
            for j in 0..PAIR { print!(" {}", hit.iter().filter(|t| t[j]).count()); }
            println!();
            if sd >= musebots_vocaltract::v24::tube::MIN_AREA_CM2 {
                super::cycles::Interval {
                    breath: b, rows: values, contact: hit, rate: hz,
                    edges: trace.edges().map(|e| &e[frame(k)..frame(k + 1)]),
                    loads: loads.map(|x| &x[frame(k)..frame(k + 1)]),
                }.adjacent(&format!("{label}@{t:.4}"), musebots_registry::arithmetic::FIVE as usize);
            }
            if let Some(data) = loads {
                let window = &data[frame(k)..frame(k + 1)];
                print!("{label}-load {t:.4}");
                for j in 0..PAIR {
                    let mean = |f: fn(musebots_vocaltract::v24::passive::SlitLoad) -> f64|
                        window.iter().map(|x| f(x[j])).sum::<f64>() / window.len() as f64;
                    print!(" {:.3} {:.3} {:.3} {:.3} {:.3} {:.3}", mean(|x| x.flow_cm3_s), mean(|x| x.drop_dpa), mean(|x| x.steady_dpa), mean(|x| x.on_tissue_dpa), mean(|x| x.inward_dpa), mean(|x| x.local_hz));
                }
                println!();
            }
        }
        if let Some(rows) = trace.sources() {
            use musebots_vocaltract::v24::tract::{HY, JA, LD, VO, TCY};
            let currents = &rows[frame(k)..frame(k + 1)];
            let out = |x: fn(&JetSources) -> f64| currents.iter().map(x).sum::<f64>() / currents.len() as f64;
            print!("route {t:.4} {:.2} {:.2} {:.5} {:.5}", out(|j| j.mouth), out(|j| j.nostrils), avg(|p| p.port), avg(|p| p.least));
            for k in [HY, JA, LD, VO, TCY] { print!(" {:.5}", said.curves.tract[k][row]); }
            println!(" {:.5} {:.5}", out(|j| j.nasal_areas_cm2[0]), out(|j| j.nasal_areas_cm2[1]));
        }
        if let Some(p) = trace.posture((t * hz).round() as usize) {
            let [ct, ta, lca, pca] = p.activity;
            println!("tension {t:.4} {:.3} {:.3} {:.1} {:.3} {:.3}", p.note_hz, p.told_hz, p.lung_dpa, p.map_cents, p.hold_cents);
            println!("posture {t:.4} {:.3} {:.5} {ct:.6} {ta:.6} {lca:.6} {pca:.6} {:.7} {:.7} {:.6} {:.7} {:.3}", p.note_hz, p.register, p.target, p.strain, p.edge_fraction, p.thickness_cm, p.hold_cents);
            if let Some(margin) = trace.edges().filter(|_| p.note_hz > 0.) {
                let pair = trace.margins().and_then(|m| m.get(frame(k)..frame(k + 1)));
                if pair.is_some() || sd >= musebots_vocaltract::v24::tube::MIN_AREA_CM2 {
                    super::motion_peaks(&format!("true@{t:.4}"), &margin[frame(k)..frame(k + 1)], hz, b, rate, None, pair)?;
                }
                let half = (super::TWO * super::CYCLE_MEAN_CYCLES * hz / p.note_hz).ceil() as usize;
                let centre = (t * hz).round() as usize;
                if let Some(a) = centre.checked_sub(half).and_then(|start| margin.get(start..centre + half)) {
                    edges(t, a, hz, p.note_hz);
                }
            }
        }
    }
    Ok(())
}

/** Breath and acoustic level over the whole take, including the intake
before a vowel and the release after it. Give direction from the net
volume moved in a frame. Within-cycle reversals are not new breaths.
Keep the actual sample levels, including silence. */
pub fn flow(audio: &[f64], rate: f64, breath: &[Breath], steps: usize) -> Result<(), String> {
    let hop = (rate * yin::TIME_STEP_S).round() as usize;
    let hz = rate * steps as f64;
    let mut frames = Vec::new();
    for (a, b) in audio.chunks(hop).zip(breath.chunks(hop * steps)) {
        let volume = b.iter().map(|s| s.flow).sum::<f64>() / hz;
        let direction = if volume < 0. {
            "in"
        } else if volume > 0. {
            "out"
        } else {
            "still"
        };
        let power = a.iter().map(|s| s * s).sum::<f64>();
        let peak = a.iter().map(|s| s.abs()).fold(0., f64::max);
        frames.push((direction, volume, power, peak, a.len()));
    }
    if frames.is_empty() {
        return Err("no simultaneous breath and sound".into());
    }
    let mut position = 0;
    for part in frames.chunk_by(|a, b| a.0 == b.0) {
        let samples: usize = part.iter().map(|s| s.4).sum();
        let volume = part.iter().map(|s| s.1).sum::<f64>();
        let power = part.iter().map(|s| s.2).sum::<f64>() / samples as f64;
        let level = super::DB_PER_BEL * power.log10();
        let peak = part.iter().map(|s| s.3).fold(0., f64::max);
        let from = position as f64 / rate;
        position += samples;
        let until = position as f64 / rate;
        println!("air\t{}\t{from:.5}\t{until:.5}\t{volume:.4}\t{level:.3}\t{peak:.7}", part[0].0);
    }
    Ok(())
}
