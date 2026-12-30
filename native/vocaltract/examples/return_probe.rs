/*! Inspect a window of one continuous reading, including its run-up.
All articulatory and pitch gestures are prepared on the full sentence. */
use musebots_registry::{arithmetic::HALF, units::DB_PER_BEL};
use musebots_vocaltract::{
    blend, hisses, parting, ssml,
    v24::{
        constants::AUDIO_SAMPLING_RATE_HZ,
        gestural::CURVE_SAMPLING_RATE,
        glottis::{CHINK_AREA, FREQUENCY, LOWER_END_X, PRESSURE, REST_LENGTH, UPPER_END_X},
        passive::{Breath, Trace},
        performed::Performed,
        segments::Laid,
        voice::{asked, number, Voice},
    },
};
use std::{env, fs};

/** Experimental preparation of the voiced fricatives. Leave the
voiceless gestures and the rest of the record alone. */
fn voiced_parting(settings: &mut ssml::Settings, share: f64) -> Result<(), String> {
    if !(0.0..=1.0).contains(&share) { return Err("voiced_parting must be between 0 and 1".into()) }
    let table = settings.returns.as_mut().ok_or("need measured returns")?;
    for (name, widths) in &mut table.hisses_cm {
        if hisses::voiceless(name) != name { widths.iter_mut().for_each(|w| *w *= share); }
    }
    Ok(())
}

/** Route a share of the extra triangular area at resting length
through the posterior aperture instead. The membranes and the
posterior gap still face the same pressure in this core. */
fn posterior(p: &mut Performed, voice: &Voice, settings: &ssml::Settings, reading: &ssml::Reading, table: &parting::Returns, share: f64) -> Result<(), String> {
    let g = &voice.speaker.glottis;
    let modal = g.shape("modal").ok_or("need modal shape")?[LOWER_END_X];
    let area = share * g.statics[REST_LENGTH].x;
    let breathed = Laid { breathy: p.laid.breathy.iter().filter(|b| hisses::voiceless(&b.name) != b.name).cloned().collect(), ..Laid::default() };
    let at = |t: f64| table.at(settings.pressure() * reading.pressed(settings, p.origin_s + t) * p.laid.risen(t));
    let mut alone = p.curves.clone();
    alone.glottis[LOWER_END_X].fill(modal);
    parting::lay(&parting::partings(&breathed, &at, g)?, &mut alone, g)?;
    for (opening, &width) in p.curves.glottis[CHINK_AREA].iter_mut().zip(&alone.glottis[LOWER_END_X]) {
        let asked = *opening + (width - modal) * area;
        if asked > g.control[CHINK_AREA].max { return Err("posterior aperture out of range".into()) }
        *opening = asked;
    }
    Ok(())
}

fn main() -> Result<(), String> {
    let args = env::args().skip(1).collect::<Vec<_>>();
    let [id, path, options @ ..] = args.as_slice() else { return Err("return_probe SPEAKER SSML from_s= until_s= frame_s= ...".into()) };
    let (from, to) = (number(options, "from_s")?, number(options, "until_s")?);
    let rate = AUDIO_SAMPLING_RATE_HZ as f64;
    let hop = (number(options, "frame_s")? * rate).round() as usize;
    if hop == 0 || from < 0. || to <= from { return Err("need a positive frame and increasing times".into()) }
    let file = blend::Voices::read(&blend::voices_file())?.file(&blend::synthesis_home(), id)?;
    let (voice, mut settings) = Voice::reader(&file, options)?;
    let table = settings.returns.clone().ok_or("need measured returns")?;
    let share = |name| asked(options, name).map(|_| number(options, name)).transpose();
    let behind = share("posterior")?.unwrap_or_default();
    let front = share("voiced_parting")?.unwrap_or(1. - behind);
    if behind < 0. || behind + front > 1. { return Err("excessive total opening".into()) }
    voiced_parting(&mut settings, front)?;
    if let Some(lead) = share("return_s")? {
        let returns = settings.returns.as_mut().unwrap();
        for time in returns.back_s.iter_mut().flatten() { *time = time.max(lead); }
    }
    let mut reading = ssml::read(&fs::read_to_string(path).map_err(|e| e.to_string())?, &settings)?;
    if let Some(manner) = &settings.manner { reading.retime(manner); }
    let mut tract = voice.speaker.tract.clone();
    let mut performed = voice.perform(&mut reading, &settings, &mut tract, number(options, "tail")?)?;
    let p = performed.first_mut().ok_or("no score")?;
    if behind > 0. { posterior(p, &voice, &settings, &reading, &table, behind)?; }
    let origin = reading.reach_s + p.origin_s;
    if from < origin || to > origin + p.score.duration_s() { return Err("window outside the first utterance".into()) }
    for g in &mut p.score.seq {
        let mut left = to - origin;
        for t in &mut g.gestures {
            t.duration_s = t.duration_s.min(left);
            left -= t.duration_s;
        }
    }
    let (audio, mut synth) = voice.sound(&tract, &p.score, &p.curves, Trace::breath());
    let breath = synth.passive.as_mut().ok_or("use VocalWind acoustics")?.trace.take_breath();
    let steps = voice.steps() as usize;
    let step = hop * steps;
    let power = |x: &[f64]| x.iter().map(|v| v * v).sum::<f64>() / x.len() as f64;
    let loudest = audio.chunks_exact(hop).map(power).fold(0., f64::max);
    if loudest <= 0. { return Err("silent reading".into()) }
    println!("time_s phone target_Hz pressure_dPa lower_cm upper_cm under_dPa drop_dPa gap_cm2 gap_sd_cm2 contact_cm2 flow_cm3_s min_cm2 relative_dB chink_cm2");
    for (i, (x, b)) in audio.chunks_exact(hop).zip(breath.chunks_exact(step)).enumerate() {
        let at = (i as f64 + HALF) * hop as f64 / rate;
        let t = origin + at;
        if !(from..to).contains(&t) { continue }
        let phone = reading.phones.iter().find(|p| {
            let start = p.start_s + reading.reach_s;
            (start..start+p.duration_s).contains(&t)
        }).map_or("-", |p| p.ipa.as_str());
        let row = (at * CURVE_SAMPLING_RATE as f64).round() as usize;
        let [hz, pressure, l, u] = [FREQUENCY, PRESSURE, LOWER_END_X, UPPER_END_X].map(|k| p.curves.glottis[k][row]);
        let mean = |f: &dyn Fn(&Breath) -> f64| b.iter().map(f).sum::<f64>() / b.len() as f64;
        let gap = mean(&|v| v.gap);
        let sd = mean(&|v| (v.gap - gap) * (v.gap - gap)).sqrt();
        let db = DB_PER_BEL * (power(x) / loudest).log10();
        println!("{t:.4} {phone} {hz:.2} {pressure:.1} {l:.6} {u:.6} {:.1} {:.1} {gap:.6} {sd:.6} {:.6} {:.1} {:.5} {db:.2} {:.6}",
            mean(&|v| v.under), mean(&|v| v.under - v.over), mean(&|v| v.contact), mean(&|v| v.flow), mean(&|v| v.least), p.curves.glottis[CHINK_AREA][row]);
    }
    Ok(())
}
