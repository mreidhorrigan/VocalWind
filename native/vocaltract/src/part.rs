/*!
    What VocalWind performs, spoken or sung (decided 23 December 2026: it takes its words by MIDI 2.0, a syllable a note,
    and speaks in any rhythm): a part of notes, each with a beginning, an end, a pitch and a syllable's lyric, in the form
    MIDI 2.0's core reads out of a clip (wasm/midi2-core src/notes/sung.rs), so that a host hands on what it heard. The
    engine reads no MIDI itself: its licence's line is the process (native/vocalwind-standalone).

    Its lyrics are read as M2-104-UM 7.5.10 writes them: a syllable a note, a space after the last of its word, nothing
    where the note goes on with the syllable before it. Its words are said by the reader (ssml.rs) and their phones laid
    on its notes: each syllable's nucleus begins where its note does, its onset before it, and the time between is
    shared among the sounds (rhythm.rs). Lyrics whose language says so (`en-fonipa`, IANA's variant for the IPA), or in
    the IPA's own brackets, are phones as they stand.

    `pitched` says how far a note's pitch is meant, from its syllable spoken, 0, to sung, 1, with half-sung speech
    between; sung where nothing is said. MIDI 2.0 leaves a Note On with no pitch attribute only roughly pitched (M2-104-UM
    7.4.14), and so do files that mean to be sung: so a spoken note is such a one, and says so. Its number is
    then no more than a height for what knows nothing of speech, and its pitch the voice's own inflection
    (accents.rs).

    A text's own rhythm is written as such a part too (`Part::of`): the voice's performer, whose part any other may
    change. */
use crate::espeak;
use crate::phones::has_vowel_letter;
use crate::rhythm::{self, Elastic};
use crate::segments::{is_nucleus, is_plosive};
use crate::ssml::{self, Held, Phone, Reading, Settings, Spoken};
use crate::timing::End;
use serde::{Deserialize, Serialize};
use musebots_registry::arithmetic::PAIR;
use musebots_registry::pitch::semitone_ratio;
use musebots_registry::units::{MS_PER_SECOND, SEMITONES_PER_OCTAVE};

/// The least rest at which a phrase ends (s): as eSpeak NG's own at an abbreviation's point ends none.
const LEAST_REST_S: f64 = ssml::LEAST_PAUSE_S;
/// The variant subtag of a language's lyrics written in the IPA (IANA's Language Subtag Registry), and the IPA's own brackets.
const IPA_TAG: &str = "fonipa";
const BRACKETS: [char; 3] = ['[', ']', '/'];
/// What eSpeak NG is given for a word written in the IPA, whose phones then take its own's place.
const SAID_FOR_IPA: &str = "ah";
/// The pitch of the A a note number of 69 is, a semitone a number.
const A4_HZ: f64 = 440.0;
const A4_NUMBER: f64 = 69.0;

/// A line of points: (s from its note's start, value), straight between them.
pub type Line = Vec<(f64, f64)>;

/**
    One note, in MIDI 2.0's core's own form: where it begins and ends (s; without an end it lasts to the next one's
    beginning), its pitch (note numbers, any part of one), its velocity, its lyric and that lyric's language; its bend
    (semitones), and how far it is `pitched`; and how much louder than its speaker's own it is said (dB), as the host hears
    its velocity; its closure, from its body's own, 0, to breathy, 1, and its register, from chest, 0, to falsetto and head voice, 1;
    and whether a phrase ends with it, where its lyric's marks and its rest do not say so: readers run on through a comma, and part a phrase where none is written. */
#[derive(Clone, Debug, Default, Deserialize, PartialEq, Serialize)]
#[serde(deny_unknown_fields)]
pub struct Note {
    pub at: f64,
    pub end: Option<f64>,
    pub pitch: f64,
    #[serde(default)]
    pub velocity: f64,
    #[serde(default)]
    pub text: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub language: Option<String>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub pitched: Line,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub bend: Line,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub breathy: Line,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub register: Line,
    #[serde(default, skip_serializing_if = "none")]
    pub level: f64,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub phrase: Option<bool>,
}

fn none(x: &f64) -> bool {
    *x == 0.0
}

/// A part: its notes in their order, and what else its host read and could not use.
#[derive(Clone, Debug, Default, Deserialize, PartialEq, Serialize)]
#[serde(deny_unknown_fields)]
pub struct Part {
    pub notes: Vec<Note>,
    #[serde(default, skip_serializing_if = "std::collections::BTreeMap::is_empty")]
    pub unread: std::collections::BTreeMap<String, f64>,
}

/// A syllable as its lyric writes it, and its notes, the first and the last that goes on with it.
#[derive(Clone, Debug, PartialEq)]
struct Syllable {
    text: String,
    notes: (usize, usize),
}

/// A word: its syllables and the language they are in.
#[derive(Clone, Debug, PartialEq)]
struct Word {
    syllables: Vec<Syllable>,
    language: String,
}

/// A syllable where the reader's phones and the part's notes meet: its notes, the phone its onset begins with and its nucleus's.
#[derive(Clone, Copy, Debug, PartialEq)]
struct Beat {
    notes: (usize, usize),
    opens: usize,
    nucleus: usize,
}

impl Word {
    /// Its IPA, where it is written in it: its syllables parted by the IPA's own mark where the next does not begin with a stress.
    fn ipa(&self) -> Option<String> {
        let written = self.syllables.iter().map(|s| s.text.as_str()).collect::<String>();
        let bracketed = written.starts_with(BRACKETS) && written.trim_end().ends_with(BRACKETS);
        let tagged = self.language.split(['-', '_']).any(|x| x.eq_ignore_ascii_case(IPA_TAG));
        (tagged || bracketed).then(|| {
            let bare = self.syllables.iter().map(|s| s.text.replace(BRACKETS, ""));
            bare.reduce(|word, s| if s.starts_with(['ˈ', 'ˌ']) { word + &s } else { format!("{word}.{s}") }).unwrap_or_default()
        })
    }

    /// The language its words are read in: its tag's own, without what says how they are written.
    fn spoken_in(&self) -> String {
        self.language.split(['-', '_']).filter(|x| !x.eq_ignore_ascii_case(IPA_TAG)).collect::<Vec<_>>().join("-")
    }

    /// As the reader is given it, in a document whose language is `of`.
    fn written(&self, of: &str) -> String {
        let text = match self.ipa() {
            Some(ipa) => format!("<phoneme alphabet=\"ipa\" ph=\"{}\">{SAID_FOR_IPA}</phoneme>", ssml::escape(&ipa).replace('"', "&quot;")),
            None => ssml::escape(&self.syllables.iter().map(|s| s.text.as_str()).collect::<String>()),
        };
        let language = self.spoken_in();
        if language == of { text } else { format!("<lang xml:lang=\"{language}\">{text}</lang>") }
    }
}

/// How many nuclei each of a word's `syllables` has, `nuclei` in all: one each where they are as many; else as many as each has said alone, the last taking what is over.
fn shared_nuclei(syllables: &[(&str, String)], nuclei: usize) -> Vec<usize> {
    let mut each = vec![1; syllables.len()];
    if nuclei > each.len() {
        let alone = |(text, language): &(&str, String)| {
            let said = espeak::events(&format!("<speak>{}</speak>", ssml::escape(text)), &language.to_lowercase()).unwrap_or_default();
            said.iter().filter(|e| matches!(e, espeak::Event::Phone { ipa, .. } if has_vowel_letter(ipa))).count().max(1)
        };
        let said: Vec<usize> = syllables.iter().map(alone).collect();
        if said.iter().sum::<usize>() == nuclei {
            return said;
        }
        if let Some(last) = each.last_mut() {
            *last += nuclei - syllables.len();
        }
    }
    each
}

/// The least that could be a nucleus of phones that have none ("shh", "hmm"): the first that sounds on, else the first.
fn stands_for_nucleus(phones: &[Phone]) -> usize {
    phones.iter().position(|p| !is_plosive(&p.sampa)).unwrap_or(0)
}

/// The phones of `phone` as its time is shared: a diphthong's first part, which is held, and its second, gone to in its own time, are two (resonances.rs).
fn elastic(p: &Phone) -> Vec<Elastic> {
    let [shortest_s, longest_s] = p.timed_by.map_or([0.0, f64::INFINITY], |s| s.lengths.within(&p.sampa));
    let whole = Elastic { natural_s: p.duration_s, shortest_s, longest_s };
    let held = |e: Elastic| Elastic { longest_s: f64::INFINITY, ..e };
    match p.moved_by.and_then(|m| m.parts.get(&p.sampa)) {
        Some(&share) => vec![held(whole.part(share)), whole.part(1.0 - share)],
        None if is_nucleus(&p.sampa) => vec![held(whole)],
        None => vec![whole],
    }
}

impl Part {
    /// A part from its host's JSON.
    pub fn from_json(text: &str) -> Result<Part, String> {
        let mut part: Part = serde_json::from_str(text).map_err(|e| format!("a part: {e}"))?;
        part.notes.sort_by(|a, b| a.at.total_cmp(&b.at));
        Ok(part)
    }

    pub fn json(&self) -> String {
        serde_json::to_string(self).unwrap_or_default()
    }

    /// Where the note `k` ends (s): no later than the next begins, one voice singing one note at a time.
    fn end(&self, k: usize) -> f64 {
        let note = &self.notes[k];
        let next = self.notes.get(k + 1).map_or(f64::INFINITY, |n| n.at);
        note.end.unwrap_or(next).min(next).max(note.at)
    }

    /// Its words, each lyric's language its own, else the last one's before it, else `language`; and how many of its first notes no syllable stands on.
    fn words(&self, language: Option<&str>) -> Result<(Vec<Word>, usize), String> {
        let (mut words, mut open, mut before): (Vec<Word>, bool, usize) = (Vec::new(), false, 0);
        let mut of = language;
        for (k, note) in self.notes.iter().enumerate() {
            of = note.language.as_deref().or(of);
            let text = note.text.trim();
            if text.is_empty() {
                match words.last_mut().and_then(|w| w.syllables.last_mut()) {
                    Some(syllable) => syllable.notes.1 = k,
                    None => before += 1,
                }
            } else {
                let syllable = Syllable { text: text.to_string(), notes: (k, k) };
                let of = of.ok_or("a part: its lyrics name no language, and none is asked for (language=)")?;
                match words.last_mut().filter(|_| open) {
                    Some(word) => word.syllables.push(syllable),
                    None => words.push(Word { syllables: vec![syllable], language: of.to_string() }),
                }
                open = true;
            }
            open = open && !note.text.ends_with(char::is_whitespace);
        }
        Ok((words, before))
    }

    /**
        Where the reader's phones meet its notes. eSpeak NG gives each phone the place of its word in the text (`marked`:
        where each of `words` begins there), and may say two words as one: so phones and syllables are paired from one word
        that has a place to the next that does. A syllable for which no nucleus is left goes on with the one before it. */
    fn beats(&self, words: &[Word], phones: &[Phone], marked: &[(String, i32)]) -> Vec<Beat> {
        let word_of = |p: &Phone| marked.partition_point(|m| m.1 <= p.text.unwrap_or(0)).max(1) - 1;
        let mut firsts: Vec<(usize, usize)> = Vec::new();
        for (k, p) in phones.iter().enumerate() {
            if firsts.last().is_none_or(|&(_, word)| word_of(p) > word) {
                firsts.push((k, if firsts.is_empty() { 0 } else { word_of(p) }));
            }
        }
        let mut beats: Vec<Beat> = Vec::new();
        let mut closed: Option<usize> = None;
        for (j, &(first, word)) in firsts.iter().enumerate() {
            let (until, next) = firsts.get(j + 1).copied().unwrap_or((phones.len(), words.len()));
            let syllables: Vec<(&Syllable, String)> = words[word..next].iter().flat_map(|w| w.syllables.iter().map(|s| (s, w.spoken_in()))).collect();
            let mut nuclei: Vec<usize> = (first..until).filter(|&k| is_nucleus(&phones[k].sampa)).collect();
            if nuclei.is_empty() {
                nuclei.push(first + stands_for_nucleus(&phones[first..until]));
            }
            let each = shared_nuclei(&syllables.iter().map(|(s, l)| (s.text.as_str(), l.clone())).collect::<Vec<_>>(), nuclei.len());
            let mut at = 0;
            for ((syllable, _), count) in syllables.iter().zip(each) {
                if at >= nuclei.len() {
                    if let Some(beat) = beats.last_mut() {
                        beat.notes.1 = syllable.notes.1;
                    }
                    continue;
                }
                let nucleus = nuclei[at];
                let between = closed.map_or(0, |last| last + 1)..nucleus;
                let begins_word = between.clone().chain([nucleus]).rev().find(|&k| k > 0 && phones[k].text != phones[k - 1].text);
                let opens = match (closed, begins_word) {
                    (None, _) => 0,
                    (_, Some(k)) => k,
                    _ => between.start + usize::from(between.len() > 1),
                };
                beats.push(Beat { notes: syllable.notes, opens, nucleus });
                at += count;
                closed = Some(nuclei[at.min(nuclei.len()) - 1]);
            }
        }
        beats
    }

    /**
        It performed: its words read by the reader as `s` has them, and laid on its notes. `language`: its lyrics', where
        they name none. */
    pub fn perform(&self, language: Option<&str>, s: &Settings) -> Result<Reading, String> {
        let (words, silent) = self.words(language)?;
        let of = words.first().ok_or("a part: it has no lyrics")?.spoken_in();
        let said: String = words.iter().enumerate().map(|(k, w)| format!("<mark name=\"{k}\"/>{} ", w.written(&of))).collect();
        let wholly_sung = self.notes.iter().skip(silent).flat_map(|n| &n.pitched).all(|&(_, share)| share == 1.);
        let Spoken { mut reading, marked } = ssml::spoken(&format!("<speak xml:lang=\"{of}\">{said}</speak>"), s, wholly_sung)?;
        reading.close_phrases();
        reading.run_on();
        let beats = self.beats(&words, &reading.phones, &marked);
        for pair in beats.windows(PAIR) {
            if self.notes[pair[1].notes.0].at - self.end(pair[0].notes.1) >= LEAST_REST_S {
                reading.phones[pair[1].opens - 1].closes.get_or_insert(End::GoesOn);
            }
            let last = &mut reading.phones[pair[1].opens - 1].closes;
            match (self.notes[pair[0].notes.1].phrase, *last) {
                (Some(true), None) => *last = Some(End::GoesOn),
                (Some(false), Some(End::GoesOn)) => *last = None,
                _ => {}
            }
        }
        reading.lay_lengths(&vec![false; reading.phones.len()]);
        reading.run_on();
        self.lay(&beats, &mut reading);
        if silent > 0 {
            reading.warnings.push(format!("{silent} notes before the first syllable: silent"));
        }
        reading.lay_accents();
        reading.lay_loudness();
        Ok(reading)
    }

    /// The reading's phones given the times its notes ask for, its rests its pauses, and its notes' pitches.
    fn lay(&self, beats: &[Beat], reading: &mut Reading) {
        let Some(first) = beats.first() else { return };
        let elastics: Vec<Vec<Elastic>> = reading.phones.iter().map(elastic).collect();
        let flat = |range: std::ops::Range<usize>| elastics[range].iter().flatten().copied().collect::<Vec<_>>();
        let mut parts: Vec<f64> = flat(0..first.nucleus).iter().map(|e| e.natural_s).collect();
        let lead_s: f64 = parts.iter().sum();
        let mut rests: Vec<(usize, f64)> = Vec::new();
        let mut at_s = self.notes[first.notes.0].at;
        let begins_s = at_s - lead_s;
        for (j, beat) in beats.iter().enumerate() {
            let next = beats.get(j + 1);
            let (opens, until) = next.map_or((elastics.len(), elastics.len()), |n| (n.opens, n.nucleus));
            let ends_s = self.end(beat.notes.1).max(at_s);
            let rest_s = next.map_or(0.0, |n| (self.notes[n.notes.0].at - ends_s).max(0.0));
            let laid = rhythm::lay(&flat(beat.nucleus..opens), &flat(opens..until), ends_s - at_s, rest_s);
            if laid.late_s > 0.0 {
                let said = reading.phones[beat.nucleus..until].iter().map(|p| p.sampa.as_str()).collect::<Vec<_>>().join(" ");
                reading.warnings.push(format!("at {at_s:.2} s [{said}] takes {:.0} ms more than its notes give: what follows is late", MS_PER_SECOND * laid.late_s));
            }
            let spoken_s: f64 = laid.syllable.iter().sum();
            for k in beat.notes.0..=beat.notes.1 {
                let from_s = if k == beat.notes.0 { at_s } else { self.notes[k].at };
                let until_s = if k == beat.notes.1 { at_s + spoken_s } else { self.notes[k + 1].at };
                reading.notes.push(self.held(k, from_s, until_s.max(from_s)));
            }
            rests.push((opens, laid.silence_s));
            at_s += spoken_s + laid.silence_s + laid.next.iter().sum::<f64>();
            parts.extend(laid.syllable.into_iter().chain(laid.next));
        }
        let mut parts = parts.into_iter();
        let (mut phones, mut lengths) = (Vec::new(), Vec::new());
        for (k, mut phone) in std::mem::take(&mut reading.phones).into_iter().enumerate() {
            for (_, silence_s) in rests.iter().filter(|(opens, silence_s)| *opens == k && *silence_s > 0.0) {
                phones.push(Phone { start_s: phone.start_s, ..Phone::default() });
                lengths.push(*silence_s);
            }
            let own: Vec<f64> = parts.by_ref().take(elastics[k].len()).collect();
            phone.natural_s = Some(phone.duration_s);
            phone.first_s = (own.len() > 1).then(|| own[0]);
            phones.push(phone);
            lengths.push(own.iter().sum());
        }
        reading.phones = phones;
        reading.relay(&lengths);
        reading.through();
        reading.zero_s = (-begins_s).max(0.0);
        reading.later(reading.zero_s + begins_s - reading.phones[0].start_s);
        let zero_ms = MS_PER_SECOND * reading.zero_s;
        for note in reading.notes.iter_mut() {
            (note.begin_ms, note.until_ms) = (note.begin_ms + zero_ms, note.until_ms + zero_ms);
            note.pitched.iter_mut().chain(&mut note.bend).chain(&mut note.breathy).chain(&mut note.register).for_each(|point| point.0 += zero_ms);
        }
        reading.utterances = vec![(0, reading.phones.len())];
    }

    /// The note `k` as the reading holds it, from and until these times (s).
    fn held(&self, k: usize, from_s: f64, until_s: f64) -> Held {
        let note = &self.notes[k];
        let on = |line: &Line| line.iter().map(|(s, x)| (MS_PER_SECOND * (from_s + s), *x)).collect();
        let hz = A4_HZ * semitone_ratio(note.pitch - A4_NUMBER);
        Held { begin_ms: MS_PER_SECOND * from_s, until_ms: MS_PER_SECOND * until_s, st: crate::gestural::f0_st(hz), pitched: on(&note.pitched), bend: on(&note.bend), breathy: on(&note.breathy), register: on(&note.register), level_db: note.level }
    }

    /**
        A text's own rhythm as a part, spoken: a note a nucleus, from where it begins to where the next does or, before a
        pause, to its syllable's end, at the height of `s`'s voice; each with its share of its word's letters. */
    pub fn of(reading: &Reading, language: &str, s: &Settings) -> Part {
        let phones = &reading.phones;
        let nuclei: Vec<usize> = (0..phones.len()).filter(|&k| is_nucleus(&phones[k].sampa)).collect();
        let pitch = A4_NUMBER + SEMITONES_PER_OCTAVE * (s.base_hz / A4_HZ).log2();
        let mut notes: Vec<Note> = Vec::new();
        for (j, &k) in nuclei.iter().enumerate() {
            let next = nuclei.get(j + 1).copied().unwrap_or(phones.len());
            let pause = (k + 1..next).find(|&i| phones[i].ipa.is_empty());
            let end = pause.or((next < phones.len()).then_some(next)).map_or_else(|| phones.last().map_or(0.0, |p| p.start_s + p.duration_s), |i| phones[i].start_s);
            let of_word = |i: &&usize| phones[**i].text == phones[k].text;
            let (place, count) = (nuclei[..j].iter().rev().take_while(of_word).count(), nuclei.iter().filter(of_word).count());
            let lyric = |at: i32| lyrics(&reading.written_at(at, phones.iter().filter_map(|p| p.text).filter(|next| *next > at).min()), count).into_iter().nth(place);
            let text = phones[k].text.and_then(lyric).unwrap_or_default();
            let ends = phones[k..next].iter().any(|p| p.closes.is_some());
            let rests = pause.is_some_and(|i| phones[i].duration_s >= LEAST_REST_S);
            let marked = text.trim_end().ends_with(|c: char| !c.is_alphanumeric());
            let phrase = Some(ends).filter(|_| next < phones.len() && (ends != rests || marked && !ends));
            notes.push(Note { at: phones[k].start_s, end: Some(end), pitch, text, phrase, language: Some(language.to_string()).filter(|_| j == 0), pitched: vec![(0.0, 0.0)], ..Note::default() });
        }
        Part { notes, ..Part::default() }
    }
}

/// What the reader says as one, in so many lyrics: a word by its syllables, a space after its last where one is written; of several words a syllable each and what is left to the last, or, for fewer syllables, the first together.
fn lyrics(written: &str, count: usize) -> Vec<String> {
    let mut words: Vec<&str> = written.split_whitespace().collect();
    let Some(last) = words.pop() else { return vec![String::new(); count] };
    let ends = written.ends_with(char::is_whitespace) || !written.ends_with('-');
    let own = count.saturating_sub(words.len()).max(1);
    let together = words.len() + own - count.max(1);
    let mut out: Vec<String> = words[together.min(words.len())..].iter().map(|word| format!("{word} ")).collect();
    out.extend(syllables(last, own, ends));
    if together > 0 {
        out[0] = format!("{} {}", words[..together].join(" "), out[0]);
    }
    out
}

/**
    A word's letters in so many syllables, each about one group of vowel letters, a space after its last where the word
    `ends` with it: a consonant between two groups goes with the next, of several the first stays; vowels over (a silent
    e) stay with the last; and where there are too few, or none -- a script whose letters are syllables --, its last letters
    are its last syllables. They are what a lyric is read from; how the word sounds is the reader's. */
fn syllables(word: &str, count: usize, ends: bool) -> Vec<String> {
    let letters: Vec<char> = word.chars().collect();
    let vowels: Vec<usize> = (0..letters.len()).filter(|&k| has_vowel_letter(&letters[k].to_lowercase().to_string())).collect();
    let mut cuts: Vec<usize> = vowels.windows(PAIR).filter(|v| v[1] - v[0] > 1).map(|v| v[0] + 1 + usize::from(v[1] - v[0] > PAIR)).take(count.saturating_sub(1)).collect();
    let spoken = letters.iter().rposition(|c| c.is_alphabetic()).map_or(0, |k| k + 1);
    let from = cuts.last().map_or(1, |k| k + 1);
    cuts.extend((1..count.saturating_sub(cuts.len())).rev().map(|j| spoken.saturating_sub(j)).filter(|&k| k >= from));
    let bounds: Vec<usize> = std::iter::once(0).chain(cuts).chain([letters.len()]).collect();
    let mut out: Vec<String> = bounds.windows(PAIR).map(|w| letters[w[0]..w[1]].iter().collect()).collect();
    out.resize(count.max(1), String::new());
    if let Some(end) = out.last_mut().filter(|_| ends) {
        end.push(' ');
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::corpora::Performer;
    use crate::ssml::{read, Intonation, Timing};

    const TEXT: &str = "Kate kept the cup, and Bill lingered in my ears. Wonderful fires! The rhythm of the voice, a well-known one, goes on.";

    fn settings() -> Settings {
        Settings { base_hz: 110.0, pitch_levels_st: [0.0; 5], volume_levels_db: [0.0; 5], f0_tau_s: 0.03, intonation: Intonation::Speakers, timing: Timing::Speakers, manner: None, performer: Performer::default(), returns: None, leans: None, threshold_kpa: None }
    }

    fn told() -> (Reading, Part) {
        let reading = read(&format!("<speak xml:lang=\"en-us\">{TEXT}</speak>"), &settings()).unwrap();
        let part = Part::of(&reading, "en-us", &settings());
        (reading, part)
    }

    fn spoken(reading: &Reading) -> Vec<&Phone> {
        reading.phones.iter().filter(|p| !p.ipa.is_empty()).collect()
    }

    /** Notes that leave no rest, or one their times' rounding alone leaves, leave no pause where the reader breaks a phrase between them: its breath would end there. */
    #[test]
    fn notes_with_no_rest_are_sung_in_one_breath() {
        let words = ["de", "light ", "sits ", "and ", "smiles "];
        let notes: Vec<String> = words.iter().enumerate().map(|(k, w)| format!(r#"{{"at": {}, "end": {}, "pitch": 45, "velocity": 0.8, "text": "{w}", "language": "en-us"}}"#, 0.5 + 0.4 * k as f64, 0.9 + 0.4 * k as f64 - 1e-9)).collect();
        let sung = Part::from_json(&format!(r#"{{"notes": [{}]}}"#, notes.join(","))).unwrap().perform(None, &settings()).unwrap();
        assert!(sung.phones.iter().all(|p| !p.ipa.is_empty()), "{:?}", sung.phones);
    }

    /** An [h] is said with a voice where the notes run on through its comma, and without where they rest, with a comma or none. */
    #[test]
    fn a_sound_goes_by_those_its_notes_leave_beside_it() {
        for (words, rest_s, said) in [(["ah, ", "he "], 0.0, "h\\"), (["ah, ", "he "], 0.3, "h"), (["ah ", "he "], 0.0, "h\\"), (["ah ", "he "], 0.3, "h")] {
            let note = |k: usize, at: f64| Note { at, end: Some(at + 0.4), pitch: 45.0, text: words[k].into(), language: Some("en-us".into()), ..Note::default() };
            let sung = Part { notes: vec![note(0, 0.0), note(1, 0.4 + rest_s)], ..Part::default() }.perform(None, &settings()).unwrap();
            assert!(sung.phones.iter().any(|p| p.sampa == said), "{words:?} {rest_s} s apart: {:?}", sung.phones.iter().map(|p| &p.sampa).collect::<Vec<_>>());
        }
    }

    /** A text's own rhythm written as a part, and that part through JSON, is said as the text is: the same sounds at the same times, their breaks and their pitch as they were. */
    #[test]
    fn a_texts_own_rhythm_is_said_as_the_text() {
        let (reading, part) = told();
        let words: String = part.notes.iter().map(|n| n.text.as_str()).collect();
        assert_eq!(words.trim(), TEXT, "{part:?}");
        let again = Part::from_json(&part.json()).unwrap();
        assert!(again.notes.len() == part.notes.len() && again.notes.iter().zip(&part.notes).all(|(a, b)| a.text == b.text && (a.at - b.at).abs() < 1e-12), "{again:?}");
        let said = again.perform(None, &settings()).unwrap();
        let (one, other) = (spoken(&reading), spoken(&said));
        assert_eq!(one.len(), other.len());
        let shift = other[0].start_s - one[0].start_s;
        for (a, b) in one.iter().zip(&other) {
            assert!(a.sampa == b.sampa && a.closes == b.closes, "{a:?} {b:?}");
            assert!((b.start_s - a.start_s - shift).abs() < 1e-6 && (b.duration_s - a.duration_s).abs() < 1e-6, "{a:?} {b:?}");
        }
        assert_eq!(reading.intonation.len(), said.intonation.len());
        assert!(reading.intonation.iter().zip(&said.intonation).all(|(a, b)| (b.0 - a.0 - 1000.0 * shift).abs() < 1e-3 && (a.1 - b.1).abs() < 1e-9));
        assert!(said.warnings.is_empty(), "{:?}", said.warnings);
    }

    /** In any rhythm each nucleus begins where its note does, no sound is under its shortest, every sound follows the last, and what is said late is said to be. */
    #[test]
    fn each_nucleus_begins_with_its_note_in_any_rhythm() {
        let (_, part) = told();
        for (k, steps) in [&[0.25][..], &[0.5, 0.25, 0.25], &[0.375, 0.25, 0.25, 0.375], &[1.4], &[0.04]].into_iter().enumerate() {
            let mut at = 1.0;
            let mut asked = part.clone();
            for (note, step) in asked.notes.iter_mut().zip(steps.iter().cycle()) {
                (note.at, note.end) = (at, Some(at + step));
                at += step;
            }
            let said = asked.perform(None, &settings()).unwrap();
            let nuclei: Vec<&Phone> = said.phones.iter().filter(|p| is_nucleus(&p.sampa)).collect();
            assert_eq!(nuclei.len(), asked.notes.len());
            let late = nuclei.iter().zip(&asked.notes).filter(|(p, n)| (p.start_s - said.zero_s - n.at).abs() > 1e-9).count();
            assert_eq!(late > 0, said.warnings.iter().any(|w| w.contains("late")), "{k}: {late} late, {:?}", said.warnings);
            assert!(k == 4 || late == 0, "{k}: {late} late, {:?}", said.warnings);
            assert!(said.phones.windows(2).all(|p| (p[0].start_s + p[0].duration_s - p[1].start_s).abs() < 1e-9));
            for p in spoken(&said) {
                let [shortest, _] = p.timed_by.unwrap().lengths.within(&p.sampa);
                assert!(p.duration_s >= shortest.min(p.natural_s.unwrap()) - 1e-12, "{p:?}");
            }
        }
    }

    /** A Part and a timed movement can ask the measured folds for
    pitches above the stock score and glottis. Test the commands
    alone. Neither gesture guarantees a corresponding oscillation. */
    #[test]
    fn high_sung_targets_reach_the_passive_folds() {
        use crate::{blend, gestural::{f0_hz, F0}, technique::Gestures};
        use crate::v24::{gestural::Curves, glottis::{FREQUENCY, NUM_CONTROL_PARAMS}, speaker::Speaker, synth::pitches};
        let voices = blend::Voices::read(&blend::voices_file()).unwrap();
        for (id, number) in [("W02", 88.), ("M01", 81.)] {
            let path = voices.file(&blend::synthesis_home(), id).unwrap();
            if !std::path::Path::new(&path).exists() { continue }
            let mut speaker = Speaker::read(&path).unwrap();
            let note = Note { pitch: number, end: Some(0.5), text: "ɑ".into(), language: Some("en-us-fonipa".into()), ..Note::default() };
            let mut read = Part { notes: vec![note], ..Part::default() }.perform(None, &settings()).unwrap();
            let target = read.notes[0].st;
            if id == "M01" {
                read.notes[0].st -= 2.;
                read.notes[0].bend.push((0., 2.));
            }
            let g = &speaker.glottis;
            for passive in [false, true] {
                let bounds = pitches(g, passive);
                let scores = read.scores_v24(&settings(), &mut speaker.tract, bounds).unwrap();
                let tier = &scores[0].1.seq[F0];
                let hi = tier.gestures.iter().map(|g| g.d_val).fold(0., f64::max);
                eprintln!("{id} passive {passive} requested {:.3} Hz, score {:.3}, top {:.3}", f0_hz(target), f0_hz(hi), f0_hz(tier.max_value));
                if passive {
                    assert!((target - hi).abs() < 1e-5);
                } else {
                    assert!(hi <= tier.max_value && hi < target);
                }
                let ask = Gestures::read(&[format!(r#"motion=[{{"control":"pitch_hz","from_s":0,"until_s":0.4,"to":{}}}]"#, f0_hz(target))]).unwrap();
                let mut pose = Curves { glottis: vec![vec![200.; 160]; NUM_CONTROL_PARAMS], tract: Vec::new() };
                let result = ask.motion.lay(&mut pose, 0., &speaker.tract, g, [bounds, (0., 1.)], (None, ask.inlets()));
                assert_eq!(result.is_ok(), passive);
                if passive { assert!((pose.glottis[FREQUENCY][120] - f0_hz(target)).abs() < 0.01); }
            }
            read.notes[0].pitched.push((0., 0.));
            let spoken = read.scores_v24(&settings(), &mut speaker.tract, pitches(g, true)).unwrap();
            assert!(spoken[0].1.seq[F0].max_value < target);
        }
    }

    /** A sung note is at its pitch and a spoken one at the voice's own, whatever its number; one between, between them; a syllable's further notes go on with it. */
    #[test]
    fn a_note_is_as_pitched_as_it_says() {
        let part = |pitched: &str| Part::from_json(&format!(r#"{{"notes": [{{"at": 0.5, "end": 1.0, "pitch": 57, "velocity": 0.7, "text": "Ah ", "language": "en-us"{pitched}}}, {{"at": 1.0, "end": 1.5, "pitch": 60.5, "velocity": 0.7, "text": "my"{pitched}}}, {{"at": 1.5, "end": 2.0, "pitch": 64, "velocity": 0.7, "text": ""{pitched}}}]}}"#)).unwrap().perform(None, &settings()).unwrap();
        let (sung, spoken, half) = (part(""), part(r#", "pitched": [[0, 0]]"#), part(r#", "pitched": [[0, 0.5]]"#));
        assert!(sung.phones.iter().filter(|p| is_nucleus(&p.sampa)).count() == 2);
        let last = sung.phones.last().unwrap();
        assert!((last.start_s + last.duration_s - sung.zero_s - 2.0).abs() < 1e-9, "{:?}", sung.phones.iter().map(|p| (&p.sampa, p.start_s, p.duration_s, p.first_s)).collect::<Vec<_>>());
        for (at, number) in [(0.7, 57.0), (1.2, 60.5), (1.7, 64.0)] {
            let share = |reading: &Reading| reading.held_at(1000.0 * (at + reading.zero_s)).unwrap().1;
            assert_eq!([share(&spoken), share(&half), share(&sung)], [0., 0.5, 1.]);
            let st = |reading: &Reading| reading.pitch_at(1000.0 * (at + reading.zero_s), &settings()).unwrap();
            let asked = crate::gestural::f0_st(440.0) + number - 69.0;
            assert!((st(&sung) - asked).abs() < 1e-9 && (st(&spoken) - asked).abs() > 0.5 && (st(&half) - 0.5 * (asked + st(&spoken))).abs() < 1e-9, "{at}");
        }
    }

    /** Lyrics in the IPA are phones as they stand, tagged or in its brackets, in any of its syllables. */
    #[test]
    fn a_lyric_in_the_ipa_is_its_own_phones() {
        for (language, texts) in [("en-fonipa", ["ˈɑ", "tʃɑ "]), ("en-us", ["[ˈɑ", "tʃɑ] "])] {
            let notes = texts.iter().enumerate().map(|(k, text)| Note { at: 0.4 * k as f64, end: Some(0.4 * (k + 1) as f64), pitch: 50.0, text: text.to_string(), language: Some(language.into()), ..Note::default() }).collect();
            let said = Part { notes, ..Part::default() }.perform(None, &settings()).unwrap();
            assert_eq!(spoken(&said).iter().map(|p| p.sampa.as_str()).collect::<Vec<_>>(), ["A", "tS", "A"], "{language}");
        }
        let nameless = Part { notes: vec![Note { text: "ah ".into(), ..Note::default() }], ..Part::default() };
        assert!(nameless.perform(None, &settings()).is_err() && nameless.perform(Some("en-us"), &settings()).is_ok());
    }

    #[test]
    fn a_words_letters_are_parted_by_its_vowels() {
        for (word, count, parts) in [("wonderful,", 3, vec!["won", "der", "ful, "]), ("came", 1, vec!["came "]), ("rhythm", 2, vec!["rhyth", "m "]), ("바다", 2, vec!["바", "다 "]), ("ear", 1, vec!["ear "])] {
            assert_eq!(syllables(word, count, true), parts, "{word}");
        }
        assert_eq!((lyrics("well-", 1), lyrics("of the ", 2), lyrics("I am ", 1)), (vec!["well-".into()], vec!["of ".into(), "the ".into()], vec!["I am ".to_string()]));
    }
}
