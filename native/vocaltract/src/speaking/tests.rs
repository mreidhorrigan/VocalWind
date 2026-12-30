//! Recorded speech controls, without starting the synthesizer or writing audio.
use super::*;

fn args(text: &str) -> Vec<String> {
    text.split_whitespace().map(str::to_owned).collect()
}

fn near(actual: f64, expected: f64) {
    assert!((actual - expected).abs() < 1e-10, "{actual} != {expected}");
}

#[test]
fn every_recorded_actor_has_a_neutral_voice_and_every_state_and_way_can_be_read() {
    let Data { rules, actors } = data().unwrap();
    assert_eq!(actors.len(), 10);
    assert_eq!(rules.states.len(), 6);
    assert_eq!(rules.model.ways.len(), 7);
    for (id, actor) in actors {
        let speaker = speaker_of(id).unwrap();
        assert_eq!(speaker.sex, actor.sex);
        for key in &rules.keys.neutral {
            if let Some(value) = actor.neutral.get(key).and_then(Value::as_f64) {
                near(speaker.neutral[key], value);
            }
        }
        for state in &rules.states {
            for way in rules.model.ways.keys() {
                let reading = manner_of(&speaker, state, way, None).unwrap();
                let m = reading.manner;
                assert!(m.whole);
                assert_eq!(m.breath_lead_s, None);
                assert_eq!(m.breath_hold_s, Some(rules.model.breath.hold_s));
                assert!(m.voiceless_plosive_s > m.voiced_plosive_s);
                assert!((rules.steepness[0]..=rules.steepness[1]).contains(&m.steepness));
            }
        }
    }
}

#[test]
fn shares_operate_on_ratios_and_differences_only_where_recorded() {
    let a = speaker_of("03").unwrap();
    let b = speaker_of("10").unwrap();
    let mixed = speaker_of("03:1,10:3").unwrap();
    near(a.neutral["rate"], 6.63);
    near(a.emotions["anger"]["f0St"], 9.996);
    near(mixed.actors["10"], 0.75);
    near(mixed.neutral["rate"], a.neutral["rate"].powf(0.25) * b.neutral["rate"].powf(0.75));
    near(
        mixed.emotions["anger"]["f0St"],
        a.emotions["anger"]["f0St"] * 0.25 + b.emotions["anger"]["f0St"] * 0.75,
    );
    assert_eq!(b.emotions["sadness"]["f0St"], ZERO);
    assert_eq!(b.emotions["sadness"]["vowelS"], ONE);
    near(mixed.emotions["sadness"]["f0St"], a.emotions["sadness"]["f0St"]);
    near(mixed.emotions["sadness"]["vowelS"], a.emotions["sadness"]["vowelS"]);
}

#[test]
fn a_measured_shout_whisper_and_fry_do_not_replace_the_larynx() {
    for (id, shift, stretch, hz) in [("03", 16.09, 1.24, 49.1), ("08", 9.32, 1.2, 48.1)] {
        let s = speaker_of(id).unwrap();
        let plain = manner_of(&s, "", "", None).unwrap().manner;
        let shout = manner_of(&s, "", "shout", None).unwrap().manner;
        near(shout.level_st, shift);
        near(shout.stressed / plain.stressed, stretch);
        near(shout.unstressed / plain.unstressed, stretch);
        near(shout.pressure, 2.8);
        let whisper = manner_of(&s, "", "whisper", None).unwrap().manner;
        near(whisper.gap_cm, ZERO);
        near(whisper.chink_cm2, ZERO);
        near(whisper.whisper, ONE);
        near(manner_of(&s, "", "whisper:0.4", None).unwrap().manner.whisper, 0.4);
        assert!(manner_of(&s, "", "whisper:1.1", None).is_err());
        let fry = manner_of(&s, "", "fry:0.4", None).unwrap().manner;
        near(fry.fry, 0.4);
        near(fry.fry_hz, hz);
        near(fry.fry_pressure, 0.667);
    }
}

/** The three readings of the previous speaker, to its four decimal places.
They use the two readers and include an actor with no recorded sadness.
A whisper has been a pose of its own since (whisper.rs), so it adds nothing to the gap and the chink read here. */
#[test]
fn the_previous_reader_agrees_for_two_sexes_and_a_mix() {
    for (args_text, reference) in [
        (
            "actors=03 state=anger:0.5 way=breathy:0.5,shout:0.3",
            [
                121.283, 0.9918, 0.9352, 1.0154, 0.8361, 0.8425, 1.1537, 0.0407, 0.0655, 9.825, 2.2479, -2.176, -2.8714, 1.0176, 1.0, 0.8944,
                1.0549, 0.01, 0.0, 0.0,
            ],
        ),
        (
            "actors=08 state=boredom way=whisper",
            [
                197.212, 1.342, 1.1283, 1.0565, 1.0938, 0.9333, 1.49, 0.0481, 0.0774, -1.887, 2.1663, -3.3842, -0.4051, 0.7992, 0.8, 0.5, 1.0,
                0.0, 0.0, 0.0,
            ],
        ),
        (
            "actors=03:1,10:3 state=sadness:0.4,anger:0.15 way=pressed:0.4,fry:0.2",
            [
                105.9707, 0.9191, 0.9177, 0.9765, 0.964, 0.8663, 1.0879, 0.0456, 0.0734, 0.5114, 1.5616, -1.0573, -0.0489, 1.2233, 1.0, 0.9671,
                1.1761, -0.004, 0.0, 0.2,
            ],
        ),
    ] {
        let r = requested(&args(args_text)).unwrap().unwrap();
        let m = r.manner;
        let values = [
            r.base_hz,
            m.stressed,
            m.unstressed,
            m.last,
            m.consonant,
            m.pause,
            m.onset,
            m.voiced_plosive_s,
            m.voiceless_plosive_s,
            m.level_st,
            m.span,
            m.tilt_st_s,
            m.final_st,
            m.steepness,
            m.stressed_reach,
            m.unstressed_reach,
            m.pressure,
            m.gap_cm,
            m.chink_cm2,
            m.fry,
        ];
        for (x, y) in values.into_iter().zip(reference) {
            assert!((x - y).abs() <= 0.000_050_001, "{args_text}: {x} vs {y}");
        }
    }
}

#[test]
fn unknown_or_ambiguous_controls_are_refused() {
    for text in [
        "actors=",
        "actors=wrong",
        "actors=03:NaN",
        "actors=03:-1",
        "actors=03:0",
        "actors=03,03",
        "actors=03 state=unknown",
        "actors=08 way=unknown",
        "actors=03 reader=unknown",
        "actors=03 manner=pressure:1",
        "state=anger",
        "way=soft",
        "actors=03 way=loud:1e308",
    ] {
        assert!(requested(&args(text)).is_err(), "{text}");
    }
    assert!(requested(&args("manner=gap:0.01")).unwrap().is_none());
}

#[cfg(feature = "espeak")]
#[test]
fn ssml_uses_measured_pitch_unless_overridden_and_preserves_a_direct_manner() {
    use crate::ssml::Settings;
    let asked = |text: &str| {
        Settings::asked(&args(&format!(
            "pitch_levels=-6,-3,0,3,6 volume_levels=-12,-6,0,6,12 f0_tau=0.03 intonation=none {text}"
        )))
    };
    let by = asked("actors=03 way=soft").unwrap();
    near(by.base_hz, 121.283);
    near(by.manner.unwrap().pressure, 0.6);
    near(asked("actors=03 base_hz=120").unwrap().base_hz, 120.0);
    near(asked("base_hz=110 manner=pressure:1.4").unwrap().manner.unwrap().pressure, 1.4);
    assert!(asked("").is_err());
}
