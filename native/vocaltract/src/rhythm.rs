/*!
    A rhythm is given, and its time is shared among the sounds said in it (decided 23 December 2026: a voice speaks in any
    rhythm asked of it, so that its times are relative to one, never written down).

    What is performed comes as notes (part.rs), one to a syllable, whose nucleus begins where its note does and whose
    onset stands before it. The time from one nucleus's beginning to the next's is thus the rhythm's to give: it holds the
    nucleus, what closes its syllable and what opens the next, the group between two perceptual centres (Morton, Marcus &
    Frankish 1976, 10.1037/0033-295x.83.5.405; Barbosa & Bailly 1994, 10.1016/0167-6393(94)90047-7). How it falls to
    those sounds is the voice's. Each has the length its speaker gives it there (timing.rs), and the least change to them
    all, by the square of each one's logarithm over as much time as it takes, is one factor for all of them: in a rhythm
    that asks for a speaker's own times they are said in them, and in another all stretch or shrink alike, as recorded
    speakers' do. (Where a phrase ends, ARCTIC's four say a stressed vowel 1.35 to 1.56 times as long as the same one
    before the same consonant elsewhere, and that consonant 1.43 to 1.86 times.)

    Each stays within the shortest and the longest it was heard in, but for a nucleus, which can be held as long as is
    asked: so that one rule serves for speech, for a held note and for what lies between. Where a rhythm leaves less than
    the shortest of them all, what follows comes late, and by how much is said. */

/// A sound's time (s): the length it naturally has, and the shortest and the longest it is said in, no end to a nucleus's.
use musebots_registry::arithmetic::PAIR;

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Elastic {
    pub natural_s: f64,
    pub shortest_s: f64,
    pub longest_s: f64,
}

impl Elastic {
    /// The shortest and the longest it may be here (s), its natural length always among them.
    fn within(&self) -> [f64; PAIR] {
        [self.shortest_s.min(self.natural_s), self.longest_s.max(self.natural_s)]
    }

    /// Its length where all are said so many times as long as they naturally are.
    fn at(&self, times: f64) -> f64 {
        let [shortest, longest] = self.within();
        (times * self.natural_s).max(shortest).min(longest)
    }

    /// So many times a part of it.
    pub fn part(&self, share: f64) -> Elastic {
        Elastic { natural_s: share * self.natural_s, shortest_s: share * self.shortest_s, longest_s: if share > 0.0 { share * self.longest_s } else { 0.0 } }
    }
}

/**
    The lengths (s) of sounds said one after another in `span_s`, and by how much their shortest lengths are longer than
    it. Their sum grows with the factor they share by straight lines, each from where one sound stops at its shortest or
    its longest to where the next does. Where all have a longest and the span is longer yet, all go on alike. */
pub fn share(sounds: &[Elastic], span_s: f64) -> (Vec<f64>, f64) {
    let total = |times: f64| sounds.iter().map(|s| s.at(times)).sum::<f64>();
    let least = total(0.0);
    if least >= span_s || sounds.iter().all(|s| s.natural_s <= 0.0) {
        return (sounds.iter().map(|s| s.at(0.0)).collect(), (least - span_s).max(0.0));
    }
    let mut corners: Vec<f64> = sounds.iter().filter(|s| s.natural_s > 0.0).flat_map(|s| s.within().map(|x| x / s.natural_s)).filter(|x| x.is_finite()).chain([0.0]).collect();
    corners.sort_by(f64::total_cmp);
    let passed = corners.partition_point(|&times| total(times) <= span_s);
    let from = corners[passed - 1];
    let over = corners.get(passed).copied().unwrap_or(from + 1.0);
    let grows = (total(over) - total(from)) / (over - from);
    if grows <= 0.0 {
        let all: f64 = total(from);
        return (sounds.iter().map(|s| s.at(from) * span_s / all).collect(), 0.0);
    }
    let times = from + (span_s - total(from)) / grows;
    (sounds.iter().map(|s| s.at(times)).collect(), 0.0)
}

/// A syllable's sounds from its nucleus on, the silence after them, the sounds that open the next one, and how late the next one's nucleus comes (s).
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Laid {
    pub syllable: Vec<f64>,
    pub silence_s: f64,
    pub next: Vec<f64>,
    pub late_s: f64,
}

/**
    A syllable's time and the next one's onset's, under a note of `note_s` and a rest of `rest_s` after it. The onset is
    said in the rest at its natural lengths, as far as the rest has room for it, and what it has no room for shares the
    note's time with the syllable; what is left of the rest is silent, and a syllable whose shortest is longer than its note
    runs on into it. */
pub fn lay(syllable: &[Elastic], next: &[Elastic], note_s: f64, rest_s: f64) -> Laid {
    let onset_s: f64 = next.iter().map(|s| s.natural_s).sum();
    let room = if onset_s > 0.0 { (rest_s / onset_s).clamp(0.0, 1.0) } else { 1.0 };
    let together: Vec<Elastic> = syllable.iter().copied().chain(next.iter().map(|s| s.part(1.0 - room))).collect();
    let (mut said, over_s) = share(&together, note_s);
    let begun = said.split_off(syllable.len());
    let left_s = (rest_s - room * onset_s).max(0.0) - over_s;
    Laid { syllable: said, silence_s: left_s.max(0.0), next: begun.iter().zip(next).map(|(s, whole)| s + room * whole.natural_s).collect(), late_s: (-left_s).max(0.0) }
}

#[cfg(test)]
mod tests {
    use super::*;

    const NUCLEUS: Elastic = Elastic { natural_s: 0.1, shortest_s: 0.03, longest_s: f64::INFINITY };
    const CONSONANTS: [Elastic; 2] = [Elastic { natural_s: 0.08, shortest_s: 0.05, longest_s: 0.16 }, Elastic { natural_s: 0.06, shortest_s: 0.04, longest_s: 0.09 }];

    fn group() -> Vec<Elastic> {
        [&[NUCLEUS][..], &CONSONANTS].concat()
    }

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() < 1e-9
    }

    #[test]
    fn a_speakers_own_time_is_said_in_their_own_lengths() {
        let sounds = group();
        let (said, late) = share(&sounds, sounds.iter().map(|s| s.natural_s).sum());
        assert!(late == 0.0 && said.iter().zip(&sounds).all(|(x, s)| close(*x, s.natural_s)), "{said:?}");
    }

    /** Whatever the span, its sounds fill it, unless their shortest are longer; all by one factor, but for those at their shortest or their longest; and none leaps as it grows. */
    #[test]
    fn a_span_is_filled_whatever_it_is() {
        let sounds = group();
        let mut last = sounds.iter().map(|s| s.shortest_s).collect::<Vec<_>>();
        for k in 0..3000 {
            let span = 0.121 + 0.001 * k as f64;
            let (said, late) = share(&sounds, span);
            assert!(late == 0.0 && close(said.iter().sum(), span), "{span}: {said:?}");
            for (x, s) in said.iter().zip(&sounds).skip(1) {
                assert!(*x == s.shortest_s || *x == s.longest_s || close(x / s.natural_s, said[0] / NUCLEUS.natural_s), "{span}: {said:?}");
            }
            assert!(said.iter().zip(&last).all(|(x, before)| (-1e-12..0.0011).contains(&(x - before))), "{span}: {said:?} after {last:?}");
            last = said;
        }
        assert!(last[1..] == [0.16, 0.09]);
    }

    /** A sound whose own length here is beyond the longest it was mostly heard in keeps it, and the others take the rest. */
    #[test]
    fn a_length_beyond_the_longest_heard_is_kept() {
        let last = Elastic { natural_s: 0.12, ..CONSONANTS[1] };
        for span in [0.2, 0.22, 0.3, 1.0] {
            let (said, _) = share(&[NUCLEUS, last], span);
            assert!(close(said.iter().sum(), span) && (span < 0.22 || close(said[1], 0.12)), "{span}: {said:?}");
        }
    }

    #[test]
    fn a_rhythm_too_quick_is_late_by_what_it_lacks() {
        let sounds = group();
        let (said, late) = share(&sounds, 0.1);
        assert!(said.iter().zip(&sounds).all(|(x, s)| *x == s.shortest_s) && close(late, 0.02), "{said:?} {late}");
    }

    /** An onset with a rest's room is said in it at its own lengths, right before its nucleus; with no rest it shares the note; and between them no leap. */
    #[test]
    fn an_onset_stands_in_the_rest_as_far_as_it_has_room() {
        let (syllable, next) = ([NUCLEUS, CONSONANTS[0]], [CONSONANTS[1]]);
        let rested = lay(&syllable, &next, 0.3, 0.5);
        assert!(close(rested.next[0], 0.06) && close(rested.silence_s, 0.44) && close(rested.syllable.iter().sum(), 0.3), "{rested:?}");
        let joined = lay(&syllable, &next, 0.3, 0.0);
        assert!(joined.silence_s == 0.0 && joined.next[0] > 0.06 && close(joined.syllable.iter().sum::<f64>() + joined.next[0], 0.3), "{joined:?}");
        let mut last = joined.next[0];
        for k in 1..=60 {
            let laid = lay(&syllable, &next, 0.3, 0.001 * k as f64);
            assert!((laid.next[0] - last).abs() < 0.002 && laid.silence_s < 1e-12, "{k}: {laid:?}");
            last = laid.next[0];
        }
        assert!(close(last, 0.06));
    }

    /** A note too short for its syllable, with a rest after it: the syllable runs on into the rest, and nothing is late. */
    #[test]
    fn a_short_note_runs_on_into_its_rest() {
        let laid = lay(&[NUCLEUS, CONSONANTS[0]], &[CONSONANTS[1]], 0.05, 0.5);
        assert!(laid.late_s == 0.0 && laid.syllable == [0.03, 0.05] && close(laid.syllable.iter().chain(&laid.next).sum::<f64>() + laid.silence_s, 0.55), "{laid:?}");
    }

    /** Sounds none of which can be held go on past their longest alike. */
    #[test]
    fn what_holds_nothing_goes_on_alike() {
        let (said, _) = share(&CONSONANTS, 1.0);
        assert!(close(said[0], 0.64) && close(said[1], 0.36), "{said:?}");
    }
}
