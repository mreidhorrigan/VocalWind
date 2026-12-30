//! Measurements on the phones of a continuous performance.
use super::{measures, parting, yin, HALF, OCTAVE_CENTS};
use musebots_registry::wave::Recording;
use musebots_vocaltract::v24::{gestural::CURVE_SAMPLING_RATE, glottis::{FLUTTER, FREQUENCY, PRESSURE}, passive::{Breath, JetSources}, performed::Performed};
use std::fs;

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
        print!("{name} middle halves {} of {} voiced frames", self.voiced, self.frames);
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

/** Compare the constrictions in each phone's middle half. Give the
incoming and outgoing work separately, since feeding a region of
turbulence can result in very little pressure downstream. */
pub fn sources(said: &Performed, audio: &[f64], rate: f64, breath: &[Breath], drives: &[JetSources], steps: usize) -> Result<(), String> {
    if breath.len() != drives.len() {
        return Err(format!("{} steps of breath but {} of turbulence", breath.len(), drives.len()));
    }
    let hz = rate * steps as f64;
    let signal = measures::thinned(audio, rate)?;
    println!("sources phone level_dB flow_cc_s transglottal_dPa above_dPa opening_cm² duct_cm² from_lips_cm port_cm² rms_dPa(exit wall tongue lips velum) erg_s(supply_glottal supply_duct work_glottal work_duct)");
    for (i, s) in said.sounds.iter().enumerate().filter(|(_, s)| !s.phone.is_empty()) {
        let (first, last) = middle(s.begin_s, s.end_s);
        let span = (first * hz).round() as usize..(last * hz).round() as usize;
        let Some(b) = breath.get(span.clone()).filter(|v| !v.is_empty()) else { return Err(format!("missing breath at {first}")) };
        let d = &drives[span];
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
        let rms = |get: fn(&JetSources) -> f64| (d.iter().map(|v| get(v).powi(2)).sum::<f64>() / n).sqrt();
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

pub fn measure(said: &Performed, audio: &[f64], rate: f64, breath: &[Breath], steps: usize, before: Option<&str>) -> Result<(), String> {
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
    println!("phone begin_s end_s level_dB voiced_thirds command_Hz pressure_dPa flutter_pct flow_cc_s area_cm² area_sd contact_cm² prior_cent_rms now_cent_rms");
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
            summary.add(track.get(span(yin::TIME_STEP_S.recip()))?, hz)
        };
        let was = old.as_ref().and_then(|f| rms(&mut prior, f));
        let is = rms(&mut after, &now);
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
pub fn shapes(said: &Performed, mut tract: musebots_vocaltract::v24::tract::VocalTract) {
    use musebots_vocaltract::v24::{gestural::params_at, tube::Articulator, tract::{JA, LD, LP, TTX, TTY, TCX, TCY}};
    use musebots_registry::arithmetic::QUARTER;
    println!("shape phone at_s LD_cmd LD LP JA TTX TTY TCX TCY tightest area_cm² lip_cm² lip_if_met_cm²");
    for s in said.sounds.iter().filter(|s| !s.phone.is_empty()) {
        for share in [QUARTER, HALF, 1. - QUARTER] {
            let t = s.begin_s + (s.end_s - s.begin_s) * share;
            let v = params_at(&said.curves, t).0;
            tract.calculate(&v);
            let tube = tract.tube();
            let area = &tube.area_cm2;
            let mouth = (0..area.len()).min_by(|&i, &j| area[i].total_cmp(&area[j])).unwrap();
            let lip = |held: f64| (0..area.len()).filter(|&i| tube.articulator[i] == Articulator::LowerLip)
                .map(|i| area[i] - tube.pressed_cm2[i] - held * tube.clings_cm2[i]).fold(f64::INFINITY, f64::min);
            print!("shape {} {t:.4} {:.5}", s.phone, v[LD]);
            for i in [LD, LP, JA, TTX, TTY, TCX, TCY] { print!(" {:.5}", tract.param[i].x); }
            println!(" {:?} {:.5} {:.5} {:.5}", tube.articulator[mouth], area[mouth], lip(0.), lip(1.));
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
    mut inlet: Option<musebots_vocaltract::v24::tract::VocalTract>) -> Result<(), String> {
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
