/*! The mouth shapes a speaker was found to say a measured language's sounds with (voices/mouths-ID.json), kept as data so that
what was found outlives the program that found it. A shape is read once on the engine as it is now: one that still sounds as
far from its sound as it was found to is taken; one that has moved, or whose sound or whose place in the mouth has, is brought to it from where it was
found, unless it already serves better as it was. The sounds are the language's (languages/resonances.json) and the shapes the speaker's, so either may be refined alone. A variety with
none of its own begins from those of the nearest it takes from (varieties.rs). */
use super::{Body, Goal};
use crate::carry;
use crate::coils;
use crate::pieces::{several, shared};
use crate::still::Still;
use crate::v24::tract::{VocalTract, NUM_PARAMS};
use crate::varieties;
use crate::vowel_space::{Begin, Heard, Stands};
use musebots_registry::arithmetic::PAIR;
use musebots_registry::units::CENTS_PER_OCTAVE;
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, BTreeSet};

/** One shape found.

`hz`: The sound it was brought to, its first resonances.

`cents`: How far it was left from them.

`held`: Where its coils and its throat were asked to be (coils.rs `At`); none where nobody was measured, or it was found before they were asked.

`shape`, `own`: Its parameters by name, and those of the speaker's own shape its moves were weighed from. */
#[derive(Clone, Debug, Deserialize, PartialEq, Serialize)]
pub struct Mouth {
    pub hz: Vec<f64>,
    pub cents: Vec<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub held: Option<coils::At>,
    pub shape: BTreeMap<String, f64>,
    pub own: BTreeMap<String, f64>,
}

/// A speaker's found shapes, by the name of the variety and of the shape.
pub type Mouths = BTreeMap<String, BTreeMap<String, Mouth>>;

/// A speaker's file of them. `about`: What it is, how it was made and may be again.
#[derive(Debug, Default, Deserialize, Serialize)]
pub struct Kept {
    #[serde(default)]
    pub about: serde_json::Value,
    #[serde(default)]
    pub varieties: Mouths,
}

pub fn file(speaker: &str) -> String {
    format!("{}/voices/mouths-{speaker}.json", crate::home())
}

/// A speaker's found shapes; none where it has no file.
pub fn read(speaker: &str) -> Result<Kept, String> {
    let file = file(speaker);
    if std::path::Path::new(&file).exists() { crate::read_json(&file) } else { Ok(Kept::default()) }
}

/// A speaker's file as written, a shape a line.
pub fn written(kept: &Kept) -> String {
    let exact = |x: &serde_json::Value| x.to_string();
    let mut out = format!("{{\n \"about\": {},\n \"varieties\": {{", exact(&kept.about));
    for (k, (variety, mouths)) in kept.varieties.iter().enumerate() {
        let lines: Vec<String> = mouths.iter().map(|(name, m)| format!("   {}: {}", serde_json::json!(name), serde_json::json!(m))).collect();
        out += &format!("{}\n  {}: {{\n{}\n  }}", if k > 0 { "," } else { "" }, serde_json::json!(variety), lines.join(",\n"));
    }
    out + "\n }\n}\n"
}

impl Mouth {
    pub fn of(tract: &VocalTract, hz: &[f64], held: coils::At, h: &Heard) -> Mouth {
        let named = |shape: &[f64; NUM_PARAMS]| tract.param.iter().map(|p| p.name.clone()).zip(*shape).collect();
        Mouth { hz: hz.to_vec(), cents: h.after.clone(), held: Some(held), shape: named(&h.shape), own: named(&h.own) }
    }

    /// Its shape and the one it was weighed from; none where the tract has a parameter it does not say.
    fn on(&self, tract: &VocalTract) -> Option<[[f64; NUM_PARAMS]; PAIR]> {
        let laid = |shape: &BTreeMap<String, f64>| -> Option<[f64; NUM_PARAMS]> {
            tract.param.iter().map(|p| Some(shape.get(&p.name)?.clamp(p.min, p.max))).collect::<Option<Vec<f64>>>()?.try_into().ok()
        };
        Some([laid(&self.shape)?, laid(&self.own)?])
    }

    /// Whether it was found with its mouth asked to be held where it is asked to be now (`coils::Asked::as_asked`), or nothing asks.
    fn asked_so(&self, now: &coils::Asked) -> bool {
        self.held.map_or(now.at == coils::At::default(), |was| now.as_asked(&was))
    }

    /// Whether a shape found for this one's sound and left `now` cents from `hz` is the one that was found: no resonance further from its sound than it was, by more than carry.json's `again_cents`.
    fn stands(&self, hz: &[f64], now: &[f64]) -> bool {
        let near = carry::settings().said.again_cents;
        let same = self.hz.len() == hz.len() && self.hz.iter().zip(hz).all(|(was, is)| (CENTS_PER_OCTAVE * (is / was).log2()).abs() <= near);
        same && now.len() == self.cents.len() && now.iter().zip(&self.cents).all(|(is, was)| is.abs() <= was.abs() + near)
    }
}

/// How a found shape stands: as it was found; further from its sound; or held as its language's speakers do not hold theirs.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) enum Standing {
    Settled,
    Further,
    Unheld,
}

impl Standing {
    /** How a shape brought to its sound from where it was found stands, by its furthest miss (cents) when it was found and now: of where its mouth is asked to be
        held, none where that is where it was asked then (`asked_so`), and of its sound. It is the one that was found where it misses its sound by no more than is heard, or than it
        did, and its mouth is no further from its place than it was by more than one sound's is told from another's (`coils::Measured::told_apart_by`, weighed as a miss just heard). */
    fn brought(asked_so: bool, held: [f64; PAIR], sounds: [f64; PAIR]) -> Standing {
        let said = &carry::settings().said;
        let as_near = held[1] <= held[0] + said.heard_cents && sounds[1] <= said.heard_cents.max(sounds[0] + said.again_cents);
        match (as_near, asked_so) {
            (true, _) => Standing::Settled,
            (false, true) => Standing::Further,
            (false, false) => Standing::Unheld,
        }
    }

    /// Whether a shape of the same sound found anew is said in its place.
    pub(super) fn gives_way(self, found: &Heard, anew: &Heard) -> bool {
        anew.weighs < found.weighs || self == Standing::Unheld && anew.furthest() <= carry::settings().said.heard_cents
    }
}

/**
    Of what a speaker is asked, the measured sounds it has a found shape of, each with that shape as it stands now, by its
    name, and whether that settles it. One that has moved on the engine, or whose sound or whose mouth's place (coils.rs) is measured otherwise
    than when it was found, is brought there from where it was, and settled where it then serves as well (`Standing::brought`). Else it is to be
    sought anew beside it, and the lighter of the two said; or, held elsewhere than it is asked to be, any that comes near its sound (`Standing::gives_way`).
    One narrower than any vowel of its speaker's is opened first (`Sounded::opened`): thrown away for that and sought as if it had never been found, a schwa went 3 cm to where its blade stood 2 cm before its own tip. */
pub(super) fn standing(body: &Body, asked: &[(String, Goal)], language: &str) -> Result<BTreeMap<String, (Heard, Standing)>, String> {
    let kept = read(&body.id)?;
    let Some(mouths) = varieties::found(&kept.varieties, language) else { return Ok(BTreeMap::new()) };
    let mut seen = BTreeSet::new();
    let jobs: Vec<(&String, &Begin, &[f64], &Mouth)> = asked.iter().filter_map(|(name, goal)| match goal {
        Goal::Sound(hz, begin) => mouths.get(name).filter(|_| seen.insert(name)).map(|m| (name, begin, &hz[..], m)),
        Goal::Place(_) => None,
    }).collect();
    let done = shared(several(jobs.len()), &jobs, || (body.tract.clone(), Still::new(&body.tract, std::slice::from_ref(&body.tissue))), |(tract, still), (name, begin, hz, mouth)| {
        let [found, own] = mouth.on(tract)?;
        let asked_so = mouth.asked_so(&begin.coils);
        let own = if asked_so { own } else { body.sounded.put(tract, &own, begin) };
        let begin = Begin { own: Some(own), stands: Stands::Already, ..(*begin).clone() };
        let begin = Begin { shape: Some(body.sounded.opened(tract, &found, &begin)), ..begin };
        let now = body.sounded.read_on(tract, still, hz, &begin).ok();
        if let Some(now) = now.as_ref().filter(|now| asked_so && mouth.stands(hz, &now.after)) {
            return Some(((*name).clone(), (now.clone(), Standing::Settled)));
        }
        let brought = now.into_iter().chain(body.sounded.said(tract, still, hz, &begin)).min_by(|a, b| a.weighs.partial_cmp(&b.weighs).expect("numbers"))?;
        let furthest = |misses: &[f64]| misses.iter().fold(0.0, |most: f64, c| most.max(c.abs()));
        let mut astray = |shape: &[f64; NUM_PARAMS], asked: &coils::Asked| {
            tract.calculate(shape);
            furthest(&coils::misses(tract, asked))
        };
        let then = coils::Asked { at: mouth.held.unwrap_or_default(), ..begin.coils.clone() };
        let held = if asked_so { [0.0; PAIR] } else { [astray(&found, &then), astray(&brought.shape, &begin.coils)] };
        let stands = Standing::brought(asked_so, held, [furthest(&mouth.cents), brought.furthest()]);
        Some(((*name).clone(), (brought, stands)))
    });
    Ok(done.into_iter().flatten().collect())
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A found shape stands while it sounds where it was found to, however far that was from its sound; not once it, or its sound, has moved.
    #[test]
    fn a_found_shape_stands_until_it_or_its_sound_moves() {
        let near = carry::settings().said.again_cents;
        let mouth = Mouth { hz: vec![500., 1500., 2500.], cents: vec![0., -100., 3.], held: None, shape: BTreeMap::new(), own: BTreeMap::new() };
        let moved = |k: usize, by: f64| { let mut hz = mouth.hz.clone(); hz[k] *= (by / CENTS_PER_OCTAVE).exp2(); hz };
        assert!(mouth.stands(&mouth.hz, &mouth.cents) && mouth.stands(&mouth.hz, &[near, 0., -near]));
        assert!(!mouth.stands(&mouth.hz, &[0., -101. - near, 3.]));
        assert!(mouth.stands(&moved(1, near * 0.9), &mouth.cents) && !mouth.stands(&moved(1, near * 1.1), &mouth.cents));
    }

    /** One asked to be held elsewhere is taken there from where it was found, and is the one that was found where it is then held and sounds as near as it was: a mouth's measured
        places read again must not send its speaker to another of the many shapes that make a sound. It is sought anew only where it cannot be brought. */
    #[test]
    fn a_shape_brought_to_where_it_is_asked_now_is_still_the_one_that_was_found() {
        let (near, apart) = (carry::settings().said.again_cents, carry::settings().said.heard_cents);
        assert_eq!(Standing::brought(false, [30.0, 30.0 + apart], [10.0, apart]), Standing::Settled);
        assert_eq!(Standing::brought(false, [30.0, 31.0 + apart], [10.0, 10.0]), Standing::Unheld);
        assert_eq!(Standing::brought(false, [30.0, 30.0], [2.0 * apart, 2.0 * apart + near]), Standing::Settled);
        assert_eq!(Standing::brought(false, [30.0, 30.0], [10.0, 1.0 + apart]), Standing::Unheld);
        assert_eq!(Standing::brought(true, [0.0; PAIR], [10.0, 1.0 + apart]), Standing::Further);
    }

    /// Every file kept reads back as it was written, and each of its shapes is of a variety the family has.
    #[test]
    fn what_is_kept_reads_back() {
        let voices = super::super::Voices::read(&super::super::voices_file()).unwrap();
        for id in voices.speakers.keys() {
            let kept = read(id).unwrap();
            let again: Kept = serde_json::from_str(&written(&kept)).unwrap();
            assert_eq!(again.varieties, kept.varieties, "{id}");
            assert!(kept.varieties.keys().all(|name| varieties::name(name) == Some(name.as_str())), "{id}");
        }
    }
}
