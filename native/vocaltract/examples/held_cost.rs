/*!
    A held-vowel trial of the body fitter at the body's resting pitch. Run with the feature
    `tally` and a body name, for example `held_cost JD2`. Add `warm` for a preceding lighter breath. Count a single trial, with the same pressure,
    muscle settings and voice as the fit. The geometry thread's instructions are reported separately.
*/
use musebots_vocaltract::blend::{synthesis_home, voices_file, Voices};
use musebots_vocaltract::counters::Counts;
use musebots_vocaltract::fold_law;
use musebots_vocaltract::gestural::{f0_hz, f0_st};
use musebots_vocaltract::muscles::{self, File};
use musebots_vocaltract::tally;
use musebots_vocaltract::v24::constants::AUDIO_SAMPLING_RATE_HZ;
use musebots_vocaltract::v24::glottis::REST_F0;
use musebots_vocaltract::v24::masses::Muscles;
use musebots_vocaltract::v24::voice::Voice;

fn main() -> Result<(), String> {
    let body = std::env::args().nth(1).ok_or("give a speaker name")?;
    let path = Voices::read(&voices_file())?.file(&synthesis_home(), &body)?;
    let file = File::open()?;
    let speaker = file.speakers.get(&body).ok_or("no measured muscles for this body")?;
    let note = speaker.notes.iter().find(|n| n.st == 0.0 && n.register == 0.0).ok_or("no chest setting at rest")?;
    let mut voice = Voice::asked(&path, &file.settings)?;
    let hz = f0_hz(f0_st(voice.speaker.glottis.statics[REST_F0].x) + note.st);
    let measured = voice.speaker.glottis.masses.as_mut().and_then(|m| m.measured.as_mut()).ok_or("expected the measured fold law")?;
    measured.lay_muscles(Muscles::default());
    measured.muscles = Some(Muscles::of(vec![(hz, vec![(note.register, [note.ta, note.lc])])]));
    let breaths = &file.sought.over_threshold;
    let dpa = breaths[breaths.len() / 2] * muscles::threshold_dpa(fold_law::threshold_kpa()?, note.st);
    if std::env::args().nth(2).as_deref() == Some("warm") {
        let lower = breaths[0] * muscles::threshold_dpa(fold_law::threshold_kpa()?, note.st);
        muscles::hold(&voice.clone(), &file.sought, (hz, note.register, lower))?;
    }
    let _ = tally::json();
    let start = Counts::now();
    let (heard, samples) = muscles::held_samples(&voice, &file.sought, (hz, note.register, dpa))?;
    let work = Counts::now().zip(start).map(|(end, start)| end.since(&start).instructions());
    let seconds = samples.len() as f64 / f64::from(AUDIO_SAMPLING_RATE_HZ);
    if !samples.iter().all(|x| x.is_finite()) || !samples.iter().any(|x| *x != 0.0) {
        return Err("the trial must have a finite, non-silent response".into());
    }
    println!("{body} {hz} Hz, {dpa} dPa, {heard:?}");
    println!("{} f64 samples, {seconds} s, local comparison {:016x}", samples.len(), tally::sample_bits(&samples));
    if let Some(work) = work {
        println!("calling thread {work} instructions, {:.0} per second of sound", work as f64 / seconds);
    }
    println!("counted {}", tally::json());
    Ok(())
}
