/*!
    How two consonants in a row are joined: "at five" is one movement, never "at" let go and then "five".

    Of three Americans under an articulograph, whose tongue and lips are seen whatever is heard: where a stop or a nasal is followed by a
    consonant that another part of the mouth makes, that one is in its place a little after the first is, however long the first lasts, and the
    first has gone half way from its own only after the second has begun, where before a vowel it has by its own end (languages/coils.json
    `together`). So no more is heard of its letting go than the second lets through: four recorded readers' stops are heard let go before
    another stop 19 to 75 times in a hundred, each their own, and before a vowel 80 to 96 (vtl-speech `releases`; research/VOICE_RUNNING_SPEECH.md).

    A language's speakers so measured have their own (`Together::joins`); the score lays each consonant as that says (v24/segments.rs). */
use crate::coils::Together;
use crate::inventory::{phone, Articulator, Manner, Phone};
use crate::segments::Segment;
use crate::timing::{follows, Next, Sound};

/// The labels of a segment's `Joined`.
const SOONER: &str = "in_place_sooner_s";
const HELD: &str = "held_into_next";

/// How a consonant is joined to those beside it: how long before its own beginning it is in its place (s), and whether it is held until the next has begun.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Joined {
    pub sooner_s: f64,
    pub held: bool,
}

impl Joined {
    pub fn of(segment: &Segment) -> Joined {
        Joined { sooner_s: segment.label(SOONER).and_then(|s| s.parse().ok()).unwrap_or_default(), held: segment.label(HELD).is_some() }
    }

    pub fn labels(&self) -> Vec<(String, String)> {
        let sooner = (self.sooner_s > 0.0).then(|| (SOONER.to_string(), self.sooner_s.to_string()));
        sooner.into_iter().chain(self.held.then(|| (HELD.to_string(), true.to_string()))).collect()
    }
}

/// The part of the mouth that makes a consonant; none of a vowel, a glide or a sound of the folds'.
fn made_by(p: &Phone) -> Option<Articulator> {
    p.articulator.filter(|by| p.manner.is_some() && *by != Articulator::Glottis)
}

/// Whether two sounds in a row are consonants that different parts of the mouth make, the first of them shut throughout.
pub fn parted(before: &str, after: &str) -> bool {
    let (Some(first), Some(second)) = (phone(before), phone(after)) else { return false };
    matches!(first.manner, Some(Manner::Plosive | Manner::Nasal)) && made_by(first).zip(made_by(second)).is_some_and(|(a, b)| a != b)
}

/**
    Whether the plosive `k` of `sounds` is held until the next sound has begun: before another closure, a nasal or a hiss, but for one it opens
    into in its own place ("its"); and before what opens the mouth, a glide or a lateral, where that begins another word. In its own word
    ("try", "play") it is let go into that with its breath, as it is into a vowel. */
fn held(sounds: &[Sound], k: usize) -> bool {
    follows(sounds, k).is_some_and(|after| match after.next {
        Next::Closure | Next::Nasal => true,
        Next::Hiss => !after.same,
        Next::Glide | Next::Lateral => after.across,
        Next::Vowel | Next::Pause => false,
    })
}

/// What a second consonant is timed as: a nasal's mouth is shut as a stop's is.
pub fn shut_or_not(next: Next) -> Next {
    if next == Next::Nasal { Next::Closure } else { next }
}

impl Together {
    /// How the sound `k` of `sounds` is joined to those beside it, the one before it lasting `before_s`.
    pub fn joins(&self, sounds: &[Sound], k: usize, before_s: f64) -> Joined {
        let after_s = k.checked_sub(1).filter(|&before| parted(&sounds[before].phone, &sounds[k].phone)).and_then(|_| self.next_s.get(&shut_or_not(Next::of(&sounds[k].phone))));
        Joined { sooner_s: after_s.map_or(0.0, |after_s| (before_s - after_s).max(0.0)), held: held(sounds, k) }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::BTreeMap;

    fn said(words: &[&[&str]]) -> Vec<Sound> {
        words.iter().enumerate().flat_map(|(w, phones)| phones.iter().map(move |p| Sound { phone: p.to_string(), stress: 1, word: (!p.is_empty()).then_some(w as i32), closes: None })).collect()
    }

    /** "At five" is one movement, and "apt", "act", "in case" and "good boy": the second is in its place soon after the first, which is held into
        it. "Its" opens in its place, "try" and "play" with their breath, where "at rest" and "stop last" are held; a hiss is let be until its end. */
    #[test]
    fn two_consonants_are_joined_as_speakers_join_them() {
        let by = Together { next_s: BTreeMap::from([(Next::Closure, 0.02), (Next::Hiss, 0.02), (Next::Lateral, 0.05)]), gone_s: 0.02, alone_s: -0.01, sayings: 1 };
        let joins = |words: &[&[&str]], k: usize| by.joins(&said(words), k, 0.06);
        let soon = |j: Joined| (j.sooner_s - 0.04).abs() < 1e-12;
        for (words, k) in [(&[&["{", "t"][..], &["f", "aI", "v"]][..], 1), (&[&["{", "p", "t"]], 1), (&[&["{", "k", "t"]], 1), (&[&["g", "U", "d"], &["b", "OI"]], 2)] {
            assert!(joins(words, k).held && soon(joins(words, k + 1)) && joins(words, k).sooner_s == 0.0, "{words:?}");
        }
        let nasal: &[&[&str]] = &[&["I", "n"], &["k", "eI", "s"]];
        assert!(!joins(nasal, 1).held && soon(joins(nasal, 2)));
        for (words, k, held) in [(&[&["I", "t", "s"][..]][..], 1, false), (&[&["t", "r\\", "aI"]], 0, false), (&[&["p", "l", "eI"]], 0, false), (&[&["{", "t"], &["r\\", "E", "s", "t"]], 1, true), (&[&["s", "t", "A", "p"], &["l", "{", "s", "t"]], 3, true), (&[&["{", "t"], &[""]], 1, false)] {
            assert_eq!(joins(words, k).held, held, "{words:?}");
        }
        assert!((joins(&[&["p", "l", "eI"]], 1).sooner_s - 0.01).abs() < 1e-12);
        assert_eq!(joins(&[&["@", "s", "p", "I"]], 2), Joined::default());
        let one = Joined { sooner_s: 0.04, held: true };
        assert_eq!(Joined::of(&Segment { name: "f".into(), duration_s: 0.1, labels: one.labels() }), one);
        assert!(Joined::default().labels().is_empty());
    }
}
