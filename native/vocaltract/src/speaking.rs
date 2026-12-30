/*! Speaking as measured actors do. A speaker supplies habits. A reading
uses their differences from the reader's neutral delivery. The engine itself
sets the breath lead and the fold movements through unvoiced consonants. */
use crate::manner::Manner;
use crate::v24::voice::asked;
use musebots_registry::arithmetic::{ONE, PAIR, ZERO};
use serde::Deserialize;
use serde_json::Value;
use std::collections::BTreeMap;
use std::sync::OnceLock;

type Measures = BTreeMap<String, f64>;
type Observed = BTreeMap<String, Value>;

#[derive(Deserialize)]
struct Actor {
    sex: String,
    neutral: Observed,
    emotions: BTreeMap<String, Observed>,
}

#[derive(Deserialize)]
struct Collection {
    emodb: Actors,
}

#[derive(Deserialize)]
struct Actors {
    actors: BTreeMap<String, Actor>,
}

#[derive(Deserialize)]
struct Keys {
    neutral: Vec<String>,
    ratios: Vec<String>,
    differences: Vec<String>,
}

#[derive(Deserialize)]
#[serde(rename_all = "camelCase")]
struct Reader {
    rate: f64,
    sd_st: f64,
    declination_st_s: f64,
    final_st: f64,
    rise_st_s: f64,
}

#[derive(Deserialize)]
#[serde(rename_all = "camelCase")]
struct Plosives {
    voiced_plosive_s: f64,
    voiceless_plosive_s: f64,
}

#[derive(Deserialize)]
struct Reach {
    states: BTreeMap<String, Measures>,
}

#[derive(Deserialize)]
struct Model {
    bodies: BTreeMap<String, String>,
    ways: BTreeMap<String, Way>,
    breath: Breath,
}

#[derive(Deserialize)]
#[serde(rename_all = "camelCase")]
struct Breath {
    hold_s: f64,
    tail_s: f64,
}

#[derive(Deserialize)]
struct Way {
    pressure: Option<f64>,
    gap: Option<f64>,
    chink: Option<f64>,
    measured: Option<String>,
    #[serde(default)]
    fry: bool,
}

#[derive(Deserialize)]
struct Ways {
    shout: BTreeMap<String, Shout>,
    fry: Fry,
}

#[derive(Deserialize)]
#[serde(rename_all = "camelCase")]
struct Shout {
    f0_st: f64,
    longer: f64,
}

#[derive(Deserialize)]
struct Fry {
    hz: Measures,
    pressure: f64,
}

#[derive(Deserialize)]
struct Rules {
    keys: Keys,
    states: Vec<String>,
    reader: Reader,
    readers: BTreeMap<String, Reader>,
    reach: Reach,
    consonants: Plosives,
    steepness: [f64; PAIR],
    model: Model,
    ways: Ways,
}

struct Data {
    rules: Rules,
    actors: BTreeMap<String, Actor>,
}

fn read<T: serde::de::DeserializeOwned>(name: &str) -> Result<T, String> {
    let path = format!("{}/voices/{name}.json", crate::home());
    let bytes = std::fs::read(&path).map_err(|e| format!("{path}: {e}"))?;
    serde_json::from_slice(&bytes).map_err(|e| format!("{path}: {e}"))
}

fn data() -> Result<&'static Data, String> {
    static DATA: OnceLock<Result<Data, String>> = OnceLock::new();
    DATA.get_or_init(|| {
        let actors = read::<Collection>("measured-speech")?.emodb.actors;
        Ok(Data {
            rules: read("speaking")?,
            actors,
        })
    })
    .as_ref()
    .map_err(Clone::clone)
}

/** The neutral observations and the changes relative to them. Missing
observations are left out of each weighted mean independently. */
#[derive(Debug)]
pub struct Speaker {
    pub sex: String,
    pub actors: Measures,
    pub neutral: Measures,
    pub emotions: BTreeMap<String, Measures>,
}

fn shares<'a>(what: &str, text: &'a str) -> Result<Vec<(&'a str, f64)>, String> {
    let mut parts = Vec::new();
    for item in text.split(',').map(str::trim).filter(|s| !s.is_empty()) {
        let (name, w) = match item.split_once(':') {
            None => (item, ONE),
            Some((name, weight)) => (
                name,
                weight.trim().parse::<f64>().map_err(|_| format!("{what}: invalid weight in {item}"))?,
            ),
        };
        let name = name.trim();
        if !w.is_finite() || w < ZERO || name.is_empty() || parts.iter().any(|&(n, _)| n == name) {
            return Err(format!("{what}: expected distinct names and finite nonnegative weights, got {item}"));
        }
        parts.push((name, w));
    }
    parts.retain(|&(_, w)| w > ZERO);
    Ok(parts)
}

fn mean(values: impl Iterator<Item = (Option<f64>, f64)>, ratio: bool) -> Option<f64> {
    let (mut sum, mut total) = (ZERO, ZERO);
    for (value, weight) in values {
        if let Some(v) = value.filter(|x| x.is_finite() && (!ratio || *x > ZERO)) {
            sum += weight * if ratio { v.ln() } else { v };
            total += weight;
        }
    }
    (total > ZERO).then(|| if ratio { (sum / total).exp() } else { sum / total })
}

/** Ratios are interpolated geometrically, differences in their measured units.
Where no one was recorded in a state it leaves the neutral value alone. */
pub fn speaker_of(actors: &str) -> Result<Speaker, String> {
    let Data { rules, actors: measured } = data()?;
    let ids = shares("actors", actors)?;
    let total = ids.iter().map(|(_, w)| w).sum::<f64>();
    if !total.is_finite() || total <= ZERO || ids.iter().any(|&(id, _)| !measured.contains_key(id)) {
        return Err(format!("actors: choose from the measured speakers {:?}", measured.keys()));
    }
    let sex = measured[ids[0].0].sex.clone();
    let actors: Measures = ids.iter().map(|&(id, weight)| (id.to_owned(), weight / total)).collect();
    let mut neutral = Measures::new();
    for key in &rules.keys.neutral {
        let ratio = key == "f0Hz" || key == "rate" || rules.keys.ratios.contains(key);
        let values = actors.iter().map(|(id, &w)| (measured[id].neutral.get(key).and_then(Value::as_f64), w));
        if let Some(value) = mean(values, ratio) {
            neutral.insert(key.to_owned(), value);
        }
    }
    let mut emotions = BTreeMap::new();
    for state in &rules.states {
        let mut change = Measures::new();
        for (keys, ratio, unchanged) in [(&rules.keys.ratios, true, ONE), (&rules.keys.differences, false, ZERO)] {
            for key in keys {
                let values = actors.iter().map(|(id, &w)| {
                    let observation = measured[id].emotions.get(state).and_then(|row| row.get(key));
                    (observation.and_then(Value::as_f64), w)
                });
                change.insert(key.to_owned(), mean(values, ratio).unwrap_or(unchanged));
            }
        }
        emotions.insert(state.to_owned(), change);
    }
    Ok(Speaker {
        sex,
        actors,
        neutral,
        emotions,
    })
}

#[derive(Debug)]
pub struct Reading {
    pub base_hz: f64,
    pub manner: Manner,
    pub tail_s: f64,
}

fn required(measures: &Measures, key: &str) -> Result<f64, String> {
    measures.get(key).copied().ok_or_else(|| format!("unmeasured speech feature {key}"))
}

/** The measured pace and pitch movement, states mixed at their own shares
and ways applied to a single physical larynx. The optional reader names a
body's measured baseline, such as JD2:plain. */
pub fn manner_of(speaker: &Speaker, states: &str, ways: &str, reader: Option<&str>) -> Result<Reading, String> {
    let rules = &data()?.rules;
    let baseline = match reader {
        Some(name) => rules.readers.get(name).ok_or_else(|| format!("unknown reader {name}"))?,
        None => &rules.reader,
    };
    let states = shares("state", states)?;
    for &(name, _) in &states {
        if !speaker.emotions.contains_key(name) {
            return Err(format!("unknown state {name}"));
        }
    }
    let ratio = |key| {
        states
            .iter()
            .try_fold(ONE, |x, &(name, share)| required(&speaker.emotions[name], key).map(|v| x * v.powf(share)))
    };
    let added = |key| {
        states
            .iter()
            .try_fold(ZERO, |x, &(name, share)| required(&speaker.emotions[name], key).map(|v| x + share * v))
    };
    let reach = |part: &str| {
        states.iter().fold(ONE, |x, &(name, share)| {
            let portion = rules.reach.states.get(name).and_then(|row| row.get(part)).copied().unwrap_or(ONE);
            x * portion.powf(share)
        })
    };
    let n = &speaker.neutral;
    let tempo = baseline.rate / required(n, "rate")?;
    let span = required(n, "sdSt")? / baseline.sd_st;
    let consonants = ratio("consonantS")?;
    let mut manner = Manner {
        stressed: tempo * ratio("stressedS")?,
        unstressed: tempo * ratio("unstressedS")?,
        last: ratio("lastS")? / ratio("vowelS")?,
        consonant: tempo * consonants,
        pause: tempo,
        onset: ratio("onsetS")?,
        whole: true,
        voiced_plosive_s: rules.consonants.voiced_plosive_s * consonants,
        voiceless_plosive_s: rules.consonants.voiceless_plosive_s * consonants,
        level_st: added("f0St")?,
        span: span * ratio("sdSt")?,
        tilt_st_s: required(n, "declinationStS")? - baseline.declination_st_s + added("declinationStS")?,
        final_st: required(n, "finalSt")? - baseline.final_st + added("finalSt")?,
        steepness: required(n, "riseStS")? / baseline.rise_st_s / span * ratio("riseStS")? / ratio("sdSt")?,
        stressed_reach: reach("stressed"),
        unstressed_reach: reach("unstressed"),
        breath_hold_s: Some(rules.model.breath.hold_s),
        ..Manner::default()
    };
    let [low, high] = rules.steepness;
    if low <= ZERO || low > high {
        return Err("invalid speaking steepness limits".into());
    }
    manner.steepness = manner.steepness.clamp(low, high);
    for (name, share) in shares("way", ways)? {
        let way = rules.model.ways.get(name).ok_or_else(|| format!("unknown way {name}"))?;
        if name == "whisper" {
            if share > ONE {
                return Err("whisper takes a share from zero to one".into());
            }
            manner.whisper = share;
            continue;
        }
        manner.pressure *= way.pressure.unwrap_or(ONE).powf(share);
        manner.gap_cm += share * way.gap.unwrap_or(ZERO);
        manner.chink_cm2 += share * way.chink.unwrap_or(ZERO);
        if let Some(measured) = &way.measured {
            if measured != "shout" {
                return Err(format!("unknown measured way {measured}"));
            }
            let by = rules.ways.shout.get(&speaker.sex).ok_or("missing shout measurement")?;
            manner.level_st += share * by.f0_st;
            manner.stressed *= by.longer.powf(share);
            manner.unstressed *= by.longer.powf(share);
        }
        if way.fry {
            manner.fry = share.min(ONE);
            manner.fry_hz = required(&rules.ways.fry.hz, &speaker.sex)?;
            manner.fry_pressure = rules.ways.fry.pressure;
        }
    }
    let base_hz = required(n, "f0Hz")?;
    for value in [
        base_hz,
        manner.stressed,
        manner.unstressed,
        manner.last,
        manner.consonant,
        manner.pause,
        manner.span,
        manner.onset,
        manner.steepness,
        manner.stressed_reach,
        manner.unstressed_reach,
        manner.pressure,
    ] {
        if !value.is_finite() || value <= ZERO {
            return Err("speaking factors must be finite and positive".into());
        }
    }
    for value in [manner.level_st, manner.tilt_st_s, manner.final_st, manner.gap_cm, manner.chink_cm2] {
        if !value.is_finite() {
            return Err("speaking offsets must be finite".into());
        }
    }
    Ok(Reading {
        base_hz,
        manner,
        tail_s: rules.model.breath.tail_s,
    })
}

/** The recorded habits belong to the performer, independent of the body
selected by the caller. Preserve direct manner settings when none are asked. */
pub fn requested(args: &[String]) -> Result<Option<Reading>, String> {
    let Some(actors) = asked(args, "actors") else {
        if asked(args, "state").is_some() || asked(args, "way").is_some() || asked(args, "reader").is_some() {
            return Err("state, way and reader require actors=".into());
        }
        return Ok(None);
    };
    if asked(args, "manner").is_some() {
        return Err("choose actors= or explicit manner=".into());
    }
    let speaker = speaker_of(actors)?;
    let default = data()?.rules.model.bodies.get(&speaker.sex).map(|id| format!("{id}:plain"));
    let reader = asked(args, "reader").or(default.as_deref());
    manner_of(
        &speaker,
        asked(args, "state").unwrap_or_default(),
        asked(args, "way").unwrap_or_default(),
        reader,
    )
    .map(Some)
}

#[cfg(test)]
mod tests;
