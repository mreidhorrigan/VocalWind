/*!
    How a sound leans where it stands: what its neighbours, its stress and its place make of it beyond its own shape and its
    speakers' timing (research/VOCALWIND_FITS.md, "How sounds lean"). Its mouth's parts moved, its voice louder, its folds
    further apart, its voice, its closure, its breath and its nose sooner or later: a number for each lever, none by default.

    A reading gives each of its sounds its own (`ssml::Reading::lean`). They are laid where each lever is: the shapes and the
    times by its segment's labels (`v24::segments`), the loudness on the lungs and the folds' rest on their margins
    (`v24::performed`). Whatever says speech, sung or spoken, is leant alike.

    A voice's own are a table (`Table`): what each thing that is said of where a sound stands (`stand`) adds to each lever. It is
    found by a program from the voice's own sayings of recorded sentences (native/voice-tuner, `vtl-tune lean`), and names no sound's
    lean by hand; a sound in a place never met leans by what is known of it elsewhere, and of its kind there. */
use crate::environment::sound;
use crate::inventory::{phone, Kind};
use crate::segments::Segment;
use crate::timing::Sound;
use crate::v24::segments::Breaks;
use crate::v24::tract::{JA, LD, LP, TBX, TBY, TCX, TCY, TTX, TTY};
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;

/**
    What a sound may lean by: a part of its mouth, by its place among the tract's parameters and in its unit; how much louder it
    is (dB) and how much further apart its folds rest (cm); by how much later (s) its voice stops, is back, comes after a release,
    its closure is let go and its breath; how much sooner its nose opens (s), and how much wider, in doublings. */
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Lever {
    Mouth(usize),
    Louder,
    Apart,
    Stops,
    Back,
    Onset,
    Closed,
    Breath,
    NoseSooner,
    NoseWider,
}

/// Every lever by its name, in the order `Leans` holds them.
pub const LEVERS: [(&str, Lever); 18] = [
    ("JA", Lever::Mouth(JA)),
    ("LP", Lever::Mouth(LP)),
    ("LD", Lever::Mouth(LD)),
    ("TCX", Lever::Mouth(TCX)),
    ("TCY", Lever::Mouth(TCY)),
    ("TBX", Lever::Mouth(TBX)),
    ("TBY", Lever::Mouth(TBY)),
    ("TTX", Lever::Mouth(TTX)),
    ("TTY", Lever::Mouth(TTY)),
    ("louder", Lever::Louder),
    ("apart", Lever::Apart),
    ("stops", Lever::Stops),
    ("back", Lever::Back),
    ("onset", Lever::Onset),
    ("closed", Lever::Closed),
    ("breath", Lever::Breath),
    ("noseSooner", Lever::NoseSooner),
    ("noseWider", Lever::NoseWider),
];

/// A segment's label for how it leans.
const LEANS: &str = "leans";
/// What stands between a shape's own name and how it leans.
const LEANT: char = '~';

/// The name of the shape a leaning one is made from (`Leans::named`); a shape's own where it does not lean.
pub fn upright(shape: &str) -> &str {
    shape.split(LEANT).next().unwrap_or(shape)
}

/// How much a sound leans by each of `LEVERS`, in their order.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Leans(pub [f64; LEVERS.len()]);

impl Leans {
    pub fn by(&self, lever: Lever) -> f64 {
        LEVERS.iter().zip(&self.0).find(|((_, own), _)| *own == lever).map_or(0.0, |(_, x)| *x)
    }

    /// What it leans by of the mouth: each part's place among the tract's parameters, and how far.
    pub fn mouth(&self) -> impl Iterator<Item = (usize, f64)> + '_ {
        LEVERS.iter().zip(&self.0).filter_map(|((_, lever), x)| match lever {
            Lever::Mouth(param) if *x != 0.0 => Some((*param, *x)),
            _ => None,
        })
    }

    fn written(&self, of: impl Fn(&Lever) -> bool) -> String {
        LEVERS.iter().zip(&self.0).filter(|((_, lever), x)| **x != 0.0 && of(lever)).map(|((name, _), x)| format!("{name}:{x}")).collect::<Vec<_>>().join(",")
    }

    /// As a segment's labels: none where it does not lean.
    pub fn labels(&self) -> Vec<(String, String)> {
        Some(self.written(|_| true)).filter(|said| !said.is_empty()).map(|said| (LEANS.to_string(), said)).into_iter().collect()
    }

    /// What a segment's labels say.
    pub fn of(segment: &Segment) -> Leans {
        segment.label(LEANS).map(Leans::read).unwrap_or_default()
    }

    /// As it is written: each lever that leans by its name, and by how much ("TCX:0.1,louder:1.5").
    pub fn read(said: &str) -> Leans {
        let mut out = Leans::default();
        for (name, x) in said.split(',').filter_map(|one| one.split_once(':')) {
            if let (Some(k), Ok(x)) = (LEVERS.iter().position(|(own, _)| *own == name), x.parse()) {
                out.0[k] = x;
            }
        }
        out
    }

    /// The name a shape has on a tract as it leans so; its own where its mouth does not lean.
    pub fn named(&self, shape: &str) -> String {
        let moved = self.written(|lever| matches!(lever, Lever::Mouth(_)));
        if moved.is_empty() { shape.to_string() } else { format!("{shape}{LEANT}{moved}") }
    }

    /// How a voice is broken for it, each time so much later.
    pub fn timed(&self, breaks: Breaks) -> Breaks {
        let later = |s: Option<f64>, lever: Lever| s.map(|s| (s + self.by(lever)).max(0.0));
        Breaks {
            stops_s: breaks.stops_s + self.by(Lever::Stops),
            back_s: breaks.back_s + self.by(Lever::Back),
            onset_s: later(breaks.onset_s, Lever::Onset),
            closed_s: later(breaks.closed_s, Lever::Closed),
            breath_s: later(breaks.breath_s, Lever::Breath),
            ..breaks
        }
    }
}

/// No sound: a pause, or a sentence's edge.
const NONE: &str = "#";

/// What kind of sound one is: a vowel, a glide, or a consonant by its manner and whether it is voiced.
pub fn kind(name: &str) -> String {
    match phone(name) {
        None => NONE.into(),
        Some(p) => match p.kind {
            Kind::Vowel | Kind::Diphthong => "vowel".into(),
            Kind::Glide => "glide".into(),
            Kind::Consonant => format!("{}{}", if p.voiced == Some(false) { "voiceless " } else { "" }, p.manner.map_or("consonant".into(), |m| format!("{m:?}").to_lowercase())),
        },
    }
}

/// Where a mouth is for a sound as its neighbour meets it, at its beginning (`first`) or at its end: a consonant's passage by its shape's name, a vowel or a glide itself, a diphthong by that end's shape.
pub fn place(name: &str, first: bool) -> String {
    let Some(p) = phone(name) else { return NONE.into() };
    let end = usize::from(!first);
    if let Some(shapes) = &p.shapes {
        return shapes[end].clone();
    }
    if let Some(parts) = &p.parts {
        return place(&parts[end], first);
    }
    [&p.closure, &p.oral, &p.strike].into_iter().flatten().next().cloned().unwrap_or_else(|| sound(name).into())
}

/**
    What is said of where the sound at `k` stands among `sounds`, each `lasts_s` long, and how much of it: the sound itself; beside
    what it stands, by the places, the kinds and the names of the two next to it; its stress, whether its word begins or ends
    with it, and how long it is (its logarithm); and the same of its kind, so that a sound seldom met somewhere is told by its kind there. */
pub fn stand(sounds: &[Sound], lasts_s: &[f64], k: usize) -> Vec<(String, f64)> {
    let here = &sounds[k];
    let own = sound(&here.phone);
    let beside = |k: Option<usize>| k.and_then(|k| sounds.get(k)).map_or("", |s| s.phone.as_str());
    let (before, after) = (beside(k.checked_sub(1)), beside(Some(k + 1)));
    let edge = |k: Option<usize>| k.and_then(|k| sounds.get(k)).is_none_or(|s| s.word != here.word);
    let is = [("stressed", here.stress > 0), ("first", edge(k.checked_sub(1))), ("last", edge(Some(k + 1)))];
    let kind_of = |name: &str| kind(name);
    let mut out = vec![own.to_string(), format!("{own} < {}", sound(before)), format!("{own} > {}", sound(after))];
    for who in [own.to_string(), kind_of(own)] {
        out.extend([format!("{who} <at {}", place(before, false)), format!("{who} >at {}", place(after, true)), format!("{who} <as {}", kind_of(before)), format!("{who} >as {}", kind_of(after))]);
        out.extend(is.iter().filter(|(_, so)| *so).map(|(what, _)| format!("{who} {what}")));
    }
    let long = |who: String| (format!("{who} long"), lasts_s[k].max(f64::MIN_POSITIVE).ln());
    out.into_iter().map(|what| (what, 1.0)).chain([long(own.into()), long(kind_of(own))]).collect()
}

/// How a voice's sounds lean by where they stand: what each thing `stand` says adds to each of `LEVERS`, and the most any leans by each, either way.
#[derive(Clone, Debug, Default, Deserialize, PartialEq, Serialize)]
#[serde(deny_unknown_fields)]
pub struct Table {
    pub about: String,
    pub most: BTreeMap<String, f64>,
    pub adds: BTreeMap<String, Vec<f64>>,
}

impl Table {
    pub fn open(path: &str) -> Result<Table, String> {
        let text = std::fs::read_to_string(path).map_err(|e| format!("{path}: {e}"))?;
        let table: Table = serde_json::from_str(&text).map_err(|e| format!("{path}: {e}"))?;
        let whole = LEVERS.iter().all(|(name, _)| table.most.contains_key(*name)) && table.adds.values().all(|by| by.len() == LEVERS.len());
        whole.then_some(table).ok_or_else(|| format!("{path}: a number for each of the {} levers", LEVERS.len()))
    }

    /// How each of `sounds`, `lasts_s` long, leans; a pause not at all.
    pub fn leans(&self, sounds: &[Sound], lasts_s: &[f64]) -> Vec<Leans> {
        let most: [f64; LEVERS.len()] = std::array::from_fn(|l| self.most.get(LEVERS[l].0).copied().unwrap_or(0.0));
        let one = |k: usize| {
            let mut out = Leans::default();
            for (what, much) in stand(sounds, lasts_s, k) {
                if let Some(by) = self.adds.get(&what) {
                    out.0.iter_mut().zip(by).for_each(|(x, y)| *x += much * y);
                }
            }
            Leans(std::array::from_fn(|l| out.0[l].clamp(-most[l], most[l])))
        };
        (0..sounds.len()).map(|k| if sounds[k].phone.is_empty() { Leans::default() } else { one(k) }).collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::v24::gestural::{params_at, GesturalScore};
    use crate::v24::segments::Laying;

    /** How a sound leans is what its segment's labels say, to the last bit; one that does not lean has no label, and its shape its own name. */
    #[test]
    fn a_segment_leans_as_its_labels_say() {
        let mut leans = Leans::default();
        assert!(leans.labels().is_empty() && leans.named("E(1)") == "E(1)");
        leans.0[3] = -0.1 / 3.0;
        leans.0[9] = 1.5;
        leans.0[12] = 0.007;
        let segment = Segment { name: "E".into(), duration_s: 0.1, labels: leans.labels() };
        assert_eq!(Leans::of(&segment), leans);
        assert_eq!(leans.mouth().collect::<Vec<_>>(), [(TCX, -0.1 / 3.0)]);
        assert!(leans.named("E(1)").starts_with("E(1)~TCX:-0.03") && !leans.named("E(1)").contains("louder"));
        assert_eq!(leans.timed(Breaks::default()), Breaks { back_s: 0.007, ..Breaks::default() });
    }

    /** A table's sounds lean by what is said of where each stands, one never met there by its kind, none past the most; a pause does not. */
    #[test]
    fn a_table_tells_a_sound_by_where_it_stands() {
        let said = |phone: &str, stress: u8, word: Option<i32>| Sound { phone: phone.into(), stress, word, closes: None };
        let sounds = [said("k", 1, Some(0)), said("{", 1, Some(0)), said("t", 0, Some(0)), said("", 0, None), said("E", 1, Some(1))];
        let lasts = [0.08; 5];
        let first = stand(&sounds, &lasts, 1);
        let has = |what: &str| first.iter().any(|(own, much)| own == what && *much == 1.0);
        assert!(has("{") && has("{ < k") && has("{ > t") && has("{ <at tb-velar-closure") && has("vowel >at tt-alveolar-closure") && has("{ stressed") && !has("{ first"), "{first:?}");
        assert!(stand(&sounds, &lasts, 4).iter().any(|(what, _)| what == "E <as #"));
        let by = |lever: usize, x: f64| (0..LEVERS.len()).map(|l| if l == lever { x } else { 0.0 }).collect::<Vec<f64>>();
        let most = LEVERS.iter().map(|(name, _)| (name.to_string(), 0.3)).collect();
        let adds = BTreeMap::from([("{ < k".to_string(), by(3, 0.1)), ("vowel stressed".to_string(), by(3, 0.05)), ("vowel first".to_string(), by(4, 9.0))]);
        let leans = Table { about: String::new(), most, adds }.leans(&sounds, &lasts);
        assert!((leans[1].0[3] - 0.15).abs() < 1e-12 && leans[1].0[4] == 0.0 && leans[0] == Leans::default() && leans[3] == Leans::default());
        assert!((leans[4].0[3] - 0.05).abs() < 1e-12 && leans[4].0[4] == 0.3, "{:?}", leans[4]);
    }

    /** A vowel that leans is gone to where it leans, and leaves the others and an utterance where nothing leans as they were. */
    #[test]
    fn a_vowel_goes_where_it_leans() {
        const FURTHER: f64 = 0.2;
        const A_AT: f64 = 0.28;
        const I_AT: f64 = 0.6;
        let Some(speaker) = crate::parting::tests::jd2() else { return };
        let went = |by: f64| {
            let mut leans = Leans::default();
            leans.0[3] = by;
            let sounds: Vec<Segment> = [("", 0.2, false), ("a", 0.15, true), ("b", 0.07, false), ("i", 0.2, false), ("", 0.2, false)]
                .map(|(name, duration_s, leaning)| Segment { name: name.into(), duration_s, labels: if leaning { leans.labels() } else { Vec::new() } })
                .into();
            let (mut score, mut tract) = (GesturalScore::new(), speaker.tract.clone());
            score.from_segments_with(&sounds, &mut tract, &mut |_, _| {}, &Laying { standing: true, ..Laying::default() });
            let curves = score.curves(&tract, &speaker.glottis);
            ([A_AT, I_AT].map(|s| params_at(&curves, s).0[TCX]), tract.shapes.len())
        };
        let ([a, i], shapes) = went(0.0);
        let ([a_leant, i_leant], leant) = went(FURTHER);
        assert!(shapes == speaker.tract.shapes.len() && leant == shapes + 1, "{shapes} shapes, {leant} with one that leans");
        assert!((0.8 * FURTHER..=FURTHER).contains(&(a_leant - a)) && (i_leant - i).abs() < 0.1 * FURTHER, "[a] {:.3} further, [i] {:.3}", a_leant - a, i_leant - i);
    }
}
