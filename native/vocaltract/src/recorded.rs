/*!
    A recorded sentence with the reader's own phones on it: what the reader would say (ssml.rs, its phones, their stress
    and their words), each sound at the time the recorded speaker said it (corpora.rs `beside`). So a measure of recorded
    speakers -- how long they make a sound (timing.rs), how high and how loud a stressed vowel stands -- is taken on the
    same phones under the same stress as the reader lays it by, and is read of the engine's own speech in the same way. */
use crate::accents::middle;
use crate::corpora::{beside, Performer, Recorded};
use crate::environment::placed;
use crate::fitting::read_wav;
use crate::inventory::{phone, Manner};
use crate::laws::median;
use crate::measures::{self, Accented, Break, Segment};
use crate::segments::is_nucleus;
use crate::ssml::{self, Intonation, Phone, Reading, Settings, Timing};
use crate::timing::{End, Sound, Token};
use musebots_registry::arithmetic::{PAIR, QUADRUPLE};
use musebots_registry::units::MS_PER_SECOND;

/// What `vtl-say` wrote: its sound (`sound`, 32-bit floats), its rate, and its report's phones as segments.
pub fn said(report: &str, sound: &str) -> Result<(Vec<f64>, f64, Vec<Segment>), String> {
    let text = std::fs::read_to_string(report).map_err(|e| format!("{report}: {e}"))?;
    let told: serde_json::Value = serde_json::from_str(&text).map_err(|e| format!("{report}: {e}"))?;
    let number = |of: &serde_json::Value, key: &str| of[key].as_f64().ok_or_else(|| format!("{report}: no {key}"));
    let one = |p: &serde_json::Value| {
        let begin_s = number(p, "start")?;
        Ok(Segment::of(crate::hisses::counted(p["sampa"].as_str().unwrap_or("")), number(p, "stress")? as u8, begin_s, begin_s + number(p, "duration")?))
    };
    let segments: Vec<Segment> = told["phones"].as_array().ok_or_else(|| format!("{report}: no phones"))?.iter().map(one).collect::<Result<_, String>>()?;
    let bytes = std::fs::read(sound).map_err(|e| format!("{sound}: {e}"))?;
    let samples = bytes.chunks_exact(QUADRUPLE).map(|b| f32::from_le_bytes([b[0], b[1], b[2], b[3]]) as f64).collect();
    Ok((samples, number(&told, "rate")?, segments.into_iter().filter(|s| s.end_s > s.begin_s).collect()))
}

/// A sound the reader says, and when the speaker said it (s): none for one they left out.
#[derive(Clone, Debug)]
pub struct Placed {
    pub sound: Sound,
    pub said: Option<(f64, f64)>,
}

/**
    A sentence as its speaker said it: the reader's phones, each when it was said, and the speaker's pauses among them,
    each ending a phrase as the text's punctuation does; and how long they paused (s, 0 not at all) at each phrase's end
    the text puts inside the sentence. */
#[derive(Clone, Debug, Default)]
pub struct Sentence {
    pub sounds: Vec<Placed>,
    pub pauses: Vec<f64>,
}

/// How much of a silence beside a plosive or an affricate is its closure's (s): what the four Americans' closures last (languages/timing.json); the least that is left for a pause, and for the sound beside it.
const CLOSURE_S: f64 = 0.06;
/// How far from its label's a boundary between two sounds is looked for (s): twice what most lie apart (`crossed`).
const CROSSED_WITHIN_S: f64 = 0.03;
const PAUSE_LEAST_S: f64 = 0.04;
const SAID_LEAST_S: f64 = 0.02;

/// The reader's document of a sentence in a language.
pub fn document(text: &str, language: &str) -> String {
    script([text], language)
}

/** A caption has its own time span. A zero-length break makes eSpeak begin a new word
even when it would pronounce successive cues as one phrase with one text position.
Only the editor's intervals can add silence. Escape the words before joining them. */
pub fn script<'a>(chunks: impl IntoIterator<Item = &'a str>, language: &str) -> String {
    let language = ssml::escape(language).replace('"', "&quot;");
    let mut doc = format!("<speak xml:lang=\"{language}\">");
    for (i, text) in chunks.into_iter().enumerate() {
        if i != 0 {
            doc.push_str(&format!(" <break time=\"0ms\"/><mark name=\"{i}\"/>"));
        }
        doc.push_str(&ssml::escape(text));
    }
    doc.push_str("</speak>");
    doc
}

/// The reader asked for its phones alone: nothing here is sounded, so its pitch and its levels are none's.
pub fn phones_alone() -> Settings {
    Settings { base_hz: 1.0, pitch_levels_st: [0.0; crate::ssml::LEVELS], volume_levels_db: [0.0; crate::ssml::LEVELS], f0_tau_s: 1.0, intonation: Intonation::None, timing: Timing::Espeak, manner: None, performer: Performer::default(), returns: None, leans: None, threshold_kpa: None }
}

/// Whether a sound begins with the mouth shut and nothing heard: a plosive or an affricate.
fn closes(p: &Placed) -> bool {
    phone(&p.sound.phone).is_some_and(|p| matches!(p.manner, Some(Manner::Plosive | Manner::Affricate)))
}

impl Sentence {
    /**
        `recorded` read in `language` and laid beside its labels, its pauses those heard in its sound, given with it and its
        rate: some of a corpus's labels mark no pause and give it to the sound beside it, others mark one at every comma, and
        a sentence's first may begin long before anything is heard; and each sound giving way to the next where it is heard to. */
    pub fn of(recorded: &Recorded, language: &str) -> Result<(Vec<f64>, f64, Sentence), String> {
        Sentence::laid(recorded, ssml::read_as_marked(&document(&recorded.text, language), &phones_alone())?.sounds())
    }

    /// The same of `read`, its reader's own sounds.
    fn laid(recorded: &Recorded, read: Vec<Sound>) -> Result<(Vec<f64>, f64, Sentence), String> {
        let named = |e: String| format!("{}: {e}", recorded.sound.display());
        let (sound, rate) = read_wav(&recorded.sound.to_string_lossy())?;
        let laid = Sentence::labelled(recorded, read);
        let placed = laid.at_silences(&sound, rate).map_err(named)?;
        let crossings = measures::crossings(&sound, rate, &placed.segments()).map_err(named)?;
        Ok((sound, rate, placed.crossed(&crossings)))
    }

    /** The same measurements for corpus labels and times interpolated
    from a listener's centres. A slow sound need not contain a pause. */
    fn at_silences(self, sound: &[f64], rate: f64) -> Result<Self, String> {
        let silences = measures::silences(sound, rate, &self.segments())?;
        Ok(self.paused(&silences).begun(&silences))
    }

    /// The sounds `read` of `recorded` laid beside its labels, a pause of theirs in the time neither sound beside it has.
    fn labelled(recorded: &Recorded, read: Vec<Sound>) -> Sentence {
        let read: Vec<Sound> = read.into_iter().filter(|s| !s.phone.is_empty()).collect();
        let phones: Vec<&str> = read.iter().map(|s| s.phone.as_str()).collect();
        let labels: Vec<&str> = recorded.labels.iter().map(|l| l.phone.as_str()).collect();
        let at = beside(&phones, &labels);
        let sounds = read.into_iter().zip(at).map(|(sound, label)| Placed { sound, said: label.map(|k| (recorded.labels[k].begin_s, recorded.labels[k].end_s)) }).collect();
        Sentence { sounds, pauses: Vec::new() }
    }

    /**
        Its sounds with a pause wherever one of `silences` lies between two words, within the first's last sound and the
        second's first but for `SAID_LEAST_S` of each, longer than a closure's (`CLOSURE_S`) where either is a plosive or an
        affricate: the sound before it ends as it begins, and the one after begins as it ends, a plosive a closure earlier.
        A pause ends a phrase, as the text's punctuation does. */
    fn paused(self, silences: &[(f64, f64)]) -> Sentence {
        let mut out = Sentence::default();
        for next in self.sounds {
            let before = out.sounds.iter().rposition(|p| p.said.is_some());
            let (Some(b), Some((begin, end))) = (before, next.said) else {
                out.sounds.push(next);
                continue;
            };
            let punctuated = out.sounds[b..].iter().any(|p| p.sound.closes.is_some());
            let (from, to) = out.sounds[b].said.expect("a sound said");
            let (earliest, latest) = ((from + SAID_LEAST_S).min(to), (end - SAID_LEAST_S).max(begin));
            let held = |p: &Placed| if closes(p) { CLOSURE_S } else { 0.0 };
            let least = held(&out.sounds[b]) + held(&next);
            let longest = silences.iter().map(|&(x, y)| (x.max(earliest), y.min(latest))).filter(|(x, y)| y > x).max_by(|x, y| (x.1 - x.0).total_cmp(&(y.1 - y.0)));
            let heard = longest.filter(|(x, y)| out.sounds[b].sound.word != next.sound.word && y - x > least + PAUSE_LEAST_S).map(|(x, y)| (x + held(&out.sounds[b]), y - held(&next)));
            if punctuated {
                out.pauses.push(heard.map_or(0.0, |(x, y)| y - x));
            }
            let mut next = next;
            if let Some((x, y)) = heard {
                out.sounds[b].said = Some((from, x));
                if !punctuated {
                    out.sounds.last_mut().expect("a sound before").sound.closes = Some(End::GoesOn);
                }
                out.sounds.push(Placed { sound: Sound { phone: String::new(), stress: 0, word: None, closes: None }, said: Some((x, y)) });
                next.said = Some((y, end));
            }
            out.sounds.push(next);
        }
        out
    }

    /// Its first sound begun where it is first heard, at the end of the one of `silences` it was labelled to begin in, but for `SAID_LEAST_S` of it: not a plosive or an affricate, whose closure is silent.
    fn begun(mut self, silences: &[(f64, f64)]) -> Sentence {
        let first = self.sounds.iter_mut().find(|p| p.said.is_some()).filter(|p| !closes(p));
        if let Some((begin, end)) = first.and_then(|p| p.said.as_mut()) {
            let heard = silences.iter().find(|(from, until)| *from <= *begin && *until > *begin).map_or(*begin, |silence| silence.1);
            *begin = heard.min(*end - SAID_LEAST_S).max(*begin);
        }
        self
    }

    /**
        Each two of its sounds that touch parted where the one gives way to the other (`crossings`, one for each sound said)
        and not where their labels put it, which over the four Americans is some 10 to 17 ms before; but for `SAID_LEAST_S`
        of each. A plosive's and an affricate's end stays: it is where the voice after it begins, which `breaks` hears. */
    fn crossed(mut self, crossings: &[Option<f64>]) -> Sentence {
        let said: Vec<usize> = (0..self.sounds.len()).filter(|&k| self.sounds[k].said.is_some()).collect();
        for (two, crossing) in said.windows(PAIR).zip(crossings) {
            let (first, next) = (&self.sounds[two[0]], &self.sounds[two[1]]);
            let ((from, end), (begin, until)) = (first.said.expect("said"), next.said.expect("said"));
            let paused = first.sound.phone.is_empty() || next.sound.phone.is_empty();
            let Some(at) = crossing.filter(|at| !paused && !closes(first) && begin == end && (at - end).abs() <= CROSSED_WITHIN_S) else { continue };
            let at = at.min(until - SAID_LEAST_S).max(from + SAID_LEAST_S);
            if at < until {
                (self.sounds[two[0]].said, self.sounds[two[1]].said) = (Some((from, at)), Some((at, until)));
            }
        }
        self
    }

    /// Its sounds that were said, each as the reader has it and as it is measured.
    pub fn placed(&self) -> Vec<(Sound, Segment)> {
        self.sounds.iter().filter_map(|p| p.said.map(|(begin, end)| (p.sound.clone(), Segment::of(&p.sound.phone, p.sound.stress, begin, end)))).collect()
    }

    /// How each of its sounds breaks the voice, heard in its recording (measures.rs `breaks`): none for one unsaid, or that breaks none.
    pub fn breaks(&self, sound: &[f64], rate: f64) -> Result<Vec<Option<Break>>, String> {
        let mut found = measures::breaks(sound, rate, &self.segments())?.into_iter();
        Ok(self.sounds.iter().map(|p| p.said.and_then(|_| found.next().flatten())).collect())
    }

    /// Its sounds as they are measured (measures.rs): each when it was said.
    pub fn segments(&self) -> Vec<Segment> {
        self.sounds.iter().filter_map(|p| p.said.map(|(begin, end)| Segment::of(&p.sound.phone, p.sound.stress, begin, end))).collect()
    }

    /// The same, each sound named by where it stands in its word (environment.rs).
    pub fn by_place(&self) -> Vec<Segment> {
        let sounds: Vec<Sound> = self.sounds.iter().map(|p| p.sound.clone()).collect();
        let said = (0..sounds.len()).filter(|&k| self.sounds[k].said.is_some());
        self.segments().into_iter().zip(said).map(|(s, k)| Segment { phone: placed(&sounds, k).unwrap_or(s.phone.clone()), ..s }).collect()
    }

    /// Its sounds as a law of lengths is measured on them: each said, but a plosive after a pause, whose closure begins unheard.
    pub fn tokens(&self) -> Vec<Token> {
        let sounds: Vec<Sound> = self.sounds.iter().map(|p| p.sound.clone()).collect();
        let unheard = |k: usize| (k == 0 || sounds[k - 1].phone.is_empty()) && phone(&sounds[k].phone).is_some_and(|p| matches!(p.manner, Some(Manner::Plosive | Manner::Affricate)));
        self.sounds
            .iter()
            .enumerate()
            .filter(|(k, p)| !p.sound.phone.is_empty() && !unheard(*k))
            .filter_map(|(k, p)| p.said.map(|(begin, end)| Token::of(&sounds, k, end - begin)))
            .collect()
    }
}

/**
    `recorded` as our own voice says it in its speaker's place, `s` its settings: the reader's phones, each as long as the
    speaker made it and none they left out, their pauses among them; the pitch theirs in each third of each voiced sound,
    from their sentence's median; and as loud as they made each vowel beyond what that vowel is louder than others by the
    law of the one who accents it (accents.rs). What is then unlike them is no matter of rhythm nor of melody. Its `zero_s`
    is where the recording begins on its line. */
pub fn as_said(recorded: &Recorded, language: &str, s: &Settings) -> Result<Reading, String> {
    let out = for_recording(&document(&recorded.text, language), s)?;
    let (sound, rate, sentence) = Sentence::laid(recorded, out.sounds())?;
    timed_reading(&recorded.id, out, Some((&sound,rate)), sentence)
}

/** Read the marked text once. Pauses on this clock belong to the
recording or its cues. */
fn for_recording(doc: &str, s: &Settings) -> Result<Reading, String> {
    let mut out = ssml::read_as_marked(doc, s)?;
    out.run_on();
    Ok(out)
}

/** A listener supplying intervals can give explicit pauses. With centres alone
measure the pauses and leave the interpolated joins for independent assessment. */
#[derive(Clone, Copy)]
pub enum Landmarks<'a> {
    Intervals(&'a [f64], f64),
    Centres(&'a [f64], f64),
    Script(f64),
}

/** A recording with a time span in seconds for each spoken phone.
Respect any explicit intervals and apply the same contours as as_said. */
pub fn as_timed(
    doc: &str,
    s: &Settings,
    marks: Landmarks<'_>,
    times: impl FnOnce(&Reading) -> Result<Vec<(f64, f64)>, String>,
) -> Result<Reading, String> {
    let (seconds, recording) = match marks {
        Landmarks::Intervals(sound, rate) | Landmarks::Centres(sound, rate) => (sound.len() as f64 / rate, Some((sound, rate))),
        Landmarks::Script(seconds) => (seconds, None),
    };
    let out = for_recording(doc, s)?;
    if out.phones.is_empty() || !seconds.is_finite() || seconds <= 0.0 {
        return Err("a timed reading needs speech and a positive duration".into());
    }
    let spans = times(&out)?;
    if spans.len() != out.phones.len() || spans.is_empty() {
        return Err(format!("{} spoken phones, {} times", out.phones.len(), spans.len()));
    }
    let mut sentence = Sentence::default();
    let mut previous = None;
    for (sound_at, (from, until)) in out.sounds().into_iter().zip(spans) {
        if !(from >= previous.unwrap_or(0.0) && until > from && until <= seconds) {
            return Err(format!("invalid interval {from}..{until} for /{}/", sound_at.phone));
        }
        if let Some(end) = previous.filter(|end| from > *end) {
            sentence.sounds.push(Placed { sound: Sound { phone: String::new(), stress: 0, word: None, closes: None }, said: Some((end, from)) });
        }
        sentence.sounds.push(Placed { sound: sound_at, said: Some((from, until)) });
        previous = Some(until);
    }
    let sentence = match marks {
        Landmarks::Centres(sound, rate) => sentence.at_silences(sound, rate)?,
        _ => sentence,
    };
    timed_reading("timed speech", out, recording, sentence)
}

fn timed_reading(id: &str, mut out: Reading, recording: Option<(&[f64], f64)>, sentence: Sentence) -> Result<Reading, String> {
    for (k, _) in sentence.sounds.iter().enumerate().filter(|(_, p)| p.sound.phone.is_empty()) {
        let start_s = out.phones.get(k).map_or(0.0, |next| next.start_s);
        out.phones.insert(k, Phone { start_s, ..Phone::default() });
    }
    for (p, placed) in out.phones.iter_mut().zip(&sentence.sounds) {
        (p.natural_s, p.closes) = (Some(p.duration_s), placed.sound.closes);
    }
    out.relay(&sentence.sounds.iter().map(|p| p.said.map_or(0.0, |(begin, end)| end - begin)).collect::<Vec<f64>>());
    out.phones.retain(|p| p.duration_s > 0.0);
    ssml::said_together(&mut out.phones, ssml::none_passed);
    out.utterances = vec![(0, out.phones.len())];
    let begun = sentence.sounds.iter().find_map(|p| p.said).ok_or_else(|| format!("{id}: nothing said"))?.0;
    out.zero_s = out.phones[0].start_s - begun;
    let Some((sound, rate)) = recording else { return Ok(out) };
    let heard = measures::accents(sound, rate, &sentence.segments())?;
    let each = |of: &dyn Fn(&Phone, &Accented, usize) -> Option<f64>| -> Vec<(f64, f64)> {
        let thirds = out.phones.iter().zip(&heard).flat_map(|(p, heard)| (0..heard.st.len()).map(move |third| (p, heard, third)));
        thirds.filter_map(|(p, heard, third)| Some((MS_PER_SECOND * (p.start_s + middle(third) * p.duration_s), of(p, heard, third)?))).collect()
    };
    let own = |p: &Phone, third: usize| p.accented_by.map_or(0.0, |speaker| speaker.level.at(Some(&p.sampa), &[])[third]);
    let pitch = each(&|_, heard, third| heard.st[third]);
    let loud = each(&|p, heard, third| heard.db[third].filter(|_| is_nucleus(&p.sampa)).map(|db| db - own(p, third)));
    let middle_db = median(loud.iter().map(|x| x.1).collect());
    (out.intonation, out.loudness) = (pitch, loud.into_iter().map(|(ms, db)| (ms, db - middle_db)).collect());
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::corpora::Label;
    use crate::timing::Context;

    /**
        A sentence made up of its reader's own phones, its labels marking no pause: silent across its first comma it
        pauses there; silent as long at its second, after a [d], it holds the [d]'s closure. */
    #[test]
    fn a_sentence_is_laid_on_its_recording() {
        let text = "The sea, my friend, ran.";
        let read: Vec<Sound> = ssml::read_as_marked(&document(text, "en-us"), &phones_alone()).unwrap().sounds().into_iter().filter(|s| !s.phone.is_empty()).collect();
        assert_eq!(read.iter().filter_map(|s| s.closes).collect::<Vec<_>>(), [End::GoesOn, End::GoesOn, End::Over]);
        let labels: Vec<Label> = read.iter().enumerate().map(|(k, s)| Label { phone: s.phone.clone(), begin_s: 0.1 * k as f64, end_s: 0.1 * (k + 1) as f64 }).collect();
        let commas: Vec<f64> = read.iter().zip(&labels).filter(|(s, _)| s.closes == Some(End::GoesOn)).map(|(_, l)| l.end_s).collect();
        let silences = [(commas[0] - 0.02, commas[0] + 0.045), (commas[1] - 0.02, commas[1] + 0.045)];
        let recorded = Recorded { id: "made".into(), text: text.into(), sound: Default::default(), labels };
        let made = Sentence::labelled(&recorded, read.clone()).paused(&silences);
        assert!(made.pauses.len() == 2 && (made.pauses[0] - 0.065).abs() < 1e-9 && made.pauses[1] == 0.0, "{:?}", made.pauses);
        let k = made.sounds.iter().position(|p| p.sound.phone.is_empty()).unwrap();
        assert_eq!((made.sounds[k].said, made.sounds[k - 1].said.unwrap().1, made.sounds[k + 1].said.unwrap().0), (Some(silences[0]), silences[0].0, silences[0].1));
        let first = |silence: (f64, f64)| made.clone().begun(&[silence]).sounds[0].said.unwrap();
        assert_eq!((first((0.0, 0.06)), first((0.0, 0.5)), first((0.05, 0.08))), ((0.06, 0.1), (0.1 - SAID_LEAST_S, 0.1), (0.0, 0.1)));
        let last = |at: f64| made.clone().crossed(&vec![Some(at); made.segments().len()]).sounds.into_iter().rev().take(2).map(|p| p.said.unwrap()).collect::<Vec<_>>();
        let ends = made.sounds[made.sounds.len() - 1].said.unwrap();
        let (after, before) = (last(ends.0 + 0.012), last(ends.0 + 0.05));
        assert!((after[0].0 - ends.0 - 0.012).abs() < 1e-9 && after[1].1 == after[0].0 && before[0] == ends, "{after:?} {before:?} {ends:?}");
        let tokens = made.tokens();
        assert_eq!((tokens.len(), tokens.iter().filter(|t| t.contexts.contains(&Context::LastStressed)).count()), (read.len(), 3));
    }
}
