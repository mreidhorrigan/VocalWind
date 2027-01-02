/*!
    Recorded speakers, as the reader is measured against them (languages/corpora.json): each corpus's sentences with who
    said them, where their sound is and when each sound was said, its labels written as the reader's own phones
    (languages/phones.json). The corpora themselves stay on the Mac they were fetched to (data/Test-Corpora, each with
    its PROVENANCE.md): what is measured of them alone is kept.

    A reader's phones and a corpus's labels are two transcriptions of one sentence, by a dictionary's rules and by a
    recognizer's, and differ -- a tap for a [t], a reduced vowel for a full one, a sound left out. `beside` lays one beside
    the other by the least that has to be changed (languages/corpora.json `beside`: what each change costs). */
use crate::ahead::Ahead;
use crate::fitting::read_wav;
use crate::inventory::{language_file, phone, Kind};
use crate::measures::{decibels, power};
use crate::varieties;
use crate::segments::is_nucleus;
use musebots_registry::arithmetic::{HALF, PAIR};
use serde::de::DeserializeOwned;
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;
use std::path::{Path, PathBuf};
use std::sync::{Mutex, OnceLock};

/** A recorded speaker, as the corpus describes them; or, where `of` names several of its own, those of one sex measured
together, whose habits go and what they share is left. `coils_ahead_s`: how far an articulograph's record of them runs ahead of their sound (ahead.rs). */
#[derive(Clone, Debug, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Speaker {
    pub sex: String,
    #[serde(default)]
    pub of: Vec<String>,
    #[serde(default)]
    coils_ahead_s: Option<f64>,
}

/// How a corpus's files are laid out in its folder: `arctic` and `aligned` read them.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Deserialize)]
#[serde(rename_all = "kebab-case")]
pub enum Files {
    Arctic,
    Aligned,
}

/**
    A corpus: `folder` where it is among the corpora, and `files` how it is laid out; `language` the reader's tag its
    sentences are read in, and `measures` the variety its speakers are measured as (languages/varieties.json); `source` its citation and `terms` what
    may be done with it; `speakers` its speakers by its own names; `labels` the table its labels are read by. */
#[derive(Clone, Debug, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Corpus {
    pub folder: String,
    pub files: Files,
    pub language: String,
    pub measures: String,
    pub source: String,
    pub terms: String,
    pub speakers: BTreeMap<String, Speaker>,
    pub labels: String,
}

impl Corpus {
    /// The reader's phone each of its labels is, a pause as "".
    fn read(&self, label: &str) -> Option<&'static String> {
        file().labels.get(&self.labels)?.get(label)
    }

    /// How far a speaker's coils run ahead of the sound recorded with them (s): refused where nobody has looked (`vtl-speech ahead`).
    pub fn coils_ahead_s(&self, speaker: &str) -> Result<f64, String> {
        self.speakers.get(speaker).and_then(|s| s.coils_ahead_s).ok_or_else(|| format!("{speaker}: how far their coils run ahead of their sound is not said (languages/corpora.json `coils_ahead_s`; vtl-speech ahead)"))
    }
}

/**
    What each difference between two transcriptions costs: `like` a sound changed for one of its articulator and manner,
    or a vowel for a vowel; `near` for one of its articulator alone, or its manner; `far` for another consonant; `crossed`
    a vowel for a consonant; `left_out` a sound the other has not, and `pause_left_out` a pause. */
#[derive(Clone, Copy, Debug, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Costs {
    pub like: f64,
    pub near: f64,
    pub far: f64,
    pub crossed: f64,
    pub left_out: f64,
    pub pause_left_out: f64,
}

/** How a speaker's labels are known to lie on their sound: in how many of their sentences, evenly among all, the middles of the
vowels and of the voiceless consonants are read, over what time (s), and by how much (dB) the vowels' median level is to be over the consonants'. */
#[derive(Clone, Copy, Debug, Deserialize)]
#[serde(deny_unknown_fields)]
struct Heard {
    sentences: usize,
    window_s: f64,
    louder_db: f64,
}

#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
struct File {
    #[allow(dead_code)]
    about: String,
    beside: Costs,
    heard: Heard,
    ahead: Ahead,
    labels: BTreeMap<String, BTreeMap<String, String>>,
    corpora: BTreeMap<String, Corpus>,
}

fn file() -> &'static File {
    static FILE: OnceLock<File> = OnceLock::new();
    FILE.get_or_init(|| serde_json::from_str(&language_file("corpora.json", include_str!("../languages/corpora.json"))).unwrap_or_else(|e| panic!("languages/corpora.json: {e}")))
}

/// How a record's lead over its sound is looked for.
pub fn ahead() -> &'static Ahead {
    &file().ahead
}

/// A corpus by its name; the names there are where there is none of it.
pub fn corpus(name: &str) -> Result<&'static Corpus, String> {
    let all = &file().corpora;
    all.get(name).ok_or_else(|| format!("corpus {name}: {}", all.keys().cloned().collect::<Vec<_>>().join(", ")))
}

/// What was measured of a language's speakers in one corpus (`corpus` above), each by its name there: a data file's entry for the language.
#[derive(Clone, Debug, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct Measured<S> {
    pub corpus: String,
    pub speakers: BTreeMap<String, S>,
}

#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
struct MeasuredFile<S> {
    #[allow(dead_code)]
    about: String,
    languages: BTreeMap<String, Measured<S>>,
}

/// The languages measured in one of languages/'s data files, `text` what it holds.
pub fn measured<S: DeserializeOwned>(text: &str, file: &str) -> BTreeMap<String, Measured<S>> {
    let read: MeasuredFile<S> = serde_json::from_str(text).unwrap_or_else(|e| panic!("languages/{file}: {e}"));
    read.languages
}

/**
    Who a language is said as: some of its recorded speakers, by name, and how much of each, as "bdl" or "bdl:1,rms:3" ask.
    Where nothing is asked it is all of them alike, in their time, their pitch, their loudness and their diphthongs: what
    one alone does that the others do not is a habit, and said so more of the sounds are heard for what they are
    (research/VOCALWIND_LANGUAGES.md, "English"). A body's own sounds are one's, the one nearest its size
    (resonances.rs `on`). */
#[derive(Clone, Debug, Default, PartialEq, serde::Serialize, serde::Deserialize)]
pub struct Performer(Vec<(String, f64)>);

impl Performer {
    /// As asked; each a speaker of some corpus.
    pub fn read(asked: &str) -> Result<Performer, String> {
        let known: Vec<&String> = file().corpora.values().flat_map(|c| c.speakers.keys()).collect();
        let one = |said: &str| -> Result<(String, f64), String> {
            let (name, share) = said.split_once(':').unwrap_or((said, "1"));
            let share: f64 = share.parse().ok().filter(|x| *x > 0.0).ok_or_else(|| format!("performer={asked}: {share} is no share"))?;
            known.iter().any(|k| *k == name).then(|| (name.to_string(), share)).ok_or_else(|| format!("performer={asked}: the recorded speakers are {known:?}"))
        };
        asked.split(',').map(one).collect::<Result<_, _>>().map(Performer)
    }

    /// One speaker alone.
    pub fn one(name: &str) -> Performer {
        Performer(vec![(name.to_string(), 1.0)])
    }

    /// With another, and how much of them.
    pub fn and(mut self, name: &str, share: f64) -> Performer {
        self.0.push((name.to_string(), share));
        self
    }

    /// All who speak a language, alike.
    pub fn all<S>(measured: &Measured<S>) -> Performer {
        Performer(measured.speakers.keys().map(|name| (name.clone(), 1.0)).collect())
    }

    /// As asked; where nobody is, whoever the character a language's tag names is (varieties.rs `speakers`).
    pub fn or_character(&self, tag: &str) -> Performer {
        match varieties::speakers(tag).filter(|_| self.0.is_empty()) {
            Some(speakers) => Performer(speakers.iter().map(|(name, share)| (name.clone(), *share)).collect()),
            None => self.clone(),
        }
    }

    /// Those of them who speak a language, by name; `else_by` where none does.
    pub fn of<S>(&self, measured: &Measured<S>, else_by: Performer) -> Performer {
        let here: Vec<(String, f64)> = self.0.iter().filter(|(name, _)| measured.speakers.contains_key(name)).cloned().collect();
        if here.is_empty() { else_by } else { Performer(here) }
    }

    /// Each of them who speaks a language, with their share.
    pub fn among<'a, S>(&self, measured: &'a Measured<S>) -> Vec<(f64, &'a S)> {
        self.0.iter().filter_map(|(name, share)| Some((*share, measured.speakers.get(name)?))).collect()
    }
}

/// As `read` reads it.
impl std::fmt::Display for Performer {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let said: Vec<String> = self.0.iter().map(|(name, share)| if *share == 1.0 { name.clone() } else { format!("{name}:{share}") }).collect();
        f.write_str(&said.join(","))
    }
}

/// What was made of a file's speakers for each language and performer, once.
pub type Made<S> = Mutex<BTreeMap<String, &'static S>>;

/// The speaker of the language `tag` as `performer` has it, made of those measured by `between` where it has not been.
pub fn performed<S, M>(all: &'static BTreeMap<String, Measured<S>>, made: &'static Made<M>, tag: &str, performer: &Performer, between: impl FnOnce(&[(f64, &S)]) -> M) -> Option<&'static M> {
    let measured = varieties::found(all, tag)?;
    let speakers = performer.or_character(tag).of(measured, Performer::all(measured)).among(measured);
    let mut made = made.lock().unwrap_or_else(|e| e.into_inner());
    (!speakers.is_empty()).then(|| *made.entry(format!("{tag} {performer:?}")).or_insert_with(|| Box::leak(Box::new(between(&speakers)))))
}

/// A label: the reader's phone it is ("" a pause), and when it was said (s).
#[derive(Clone, Debug, PartialEq)]
pub struct Label {
    pub phone: String,
    pub begin_s: f64,
    pub end_s: f64,
}

/// A recorded sentence: its name in the corpus, what was said, where its sound is, its labels.
#[derive(Clone, Debug)]
pub struct Recorded {
    pub id: String,
    pub text: String,
    pub sound: PathBuf,
    pub labels: Vec<Label>,
}

fn text_of(path: &Path) -> Result<String, String> {
    std::fs::read(path).map(|bytes| String::from_utf8_lossy(&bytes).into_owned()).map_err(|e| format!("{}: {e}", path.display()))
}

/** Read one speaker's sentences for the speech and tuning tools, reporting skipped files; an error where their labels do not lie on
their sound (`louder_db`), of which nothing can be measured. */
pub fn recorded(folder: &Path, name: &str, corpus: &Corpus, speaker: &str) -> Result<Vec<Recorded>, String> {
    let one = corpus.speakers.get(speaker).ok_or_else(|| format!("{name}: no speaker {speaker}"))?;
    let own = [speaker.to_string()];
    let (read, folder) = (match corpus.files { Files::Arctic => arctic, Files::Aligned => aligned }, folder.join(&corpus.folder));
    let mut said = Vec::new();
    for of in if one.of.is_empty() { &own[..] } else { &one.of } {
        let (these, left) = read(&folder, corpus, of)?;
        left.iter().for_each(|why| eprintln!("left out: {why}"));
        said.extend(these);
    }
    let asked = file().heard.louder_db;
    match louder_db(&said)? {
        Some(db) if db < asked => Err(format!("{name} {speaker}: its labels do not lie on its sound: the vowels they mark are {db:.1} dB over the voiceless consonants, where {asked} are asked for")),
        _ => Ok(said),
    }
}

/// How far (dB) some sentences' vowels are over their voiceless consonants; none without both.
fn louder_db(said: &[Recorded]) -> Result<Option<f64>, String> {
    let (mut vowels, mut voiceless) = (Vec::new(), Vec::new());
    for sentence in said.iter().step_by(said.len().div_ceil(file().heard.sentences).max(1)) {
        let (sound, rate) = read_wav(&sentence.sound.to_string_lossy())?;
        sentence.levels(&sound, rate, &mut vowels, &mut voiceless);
    }
    Ok(median(vowels).zip(median(voiceless)).map(|(vowel, consonant)| vowel - consonant))
}

fn median(mut levels: Vec<f64>) -> Option<f64> {
    levels.sort_by(f64::total_cmp);
    levels.get(levels.len() / PAIR).copied()
}

impl Recorded {
    /// The levels (dB) of its vowels and of its voiceless consonants in its sound, each at the middle its label gives it.
    fn levels(&self, sound: &[f64], rate: f64, vowels: &mut Vec<f64>, voiceless: &mut Vec<f64>) {
        let at = |s: f64| ((s * rate).max(0.0) as usize).min(sound.len());
        let half_s = file().heard.window_s * HALF;
        for label in &self.labels {
            let consonant = phone(&label.phone).is_some_and(|p| p.kind == Kind::Consonant && p.voiced == Some(false));
            let into = if is_nucleus(&label.phone) { &mut *vowels } else if consonant { &mut *voiceless } else { continue };
            let middle_s = (label.begin_s + label.end_s) * HALF;
            into.push(decibels(power(&sound[at(middle_s - half_s)..at(middle_s + half_s)])));
        }
    }
}

/**
    A speaker's sentences as the Montreal Forced Aligner wrote when each sound was said (`folder` the corpus's: its
    PROVENANCE.md): `aligned/SPEAKER/ID.csv`, a header, then a line for each word and each sound (its beginning and end in
    s, its label, `words` or `phones`), beside `sixteen-khz/SPEAKER/ID.wav` and its words in `ID.lab`. A sentence with a
    word the aligner did not know, or a label the table has not, is left out and said. */
pub fn aligned(folder: &Path, corpus: &Corpus, speaker: &str) -> Result<(Vec<Recorded>, Vec<String>), String> {
    let (sounds, times) = (folder.join("sixteen-khz").join(speaker), folder.join("aligned").join(speaker));
    let listed = std::fs::read_dir(&sounds).map_err(|e| format!("{}: {e}", sounds.display()))?;
    let mut ids: Vec<String> = listed.filter_map(|at| Some(at.ok()?.file_name().to_str()?.strip_suffix(".wav")?.to_string())).collect();
    ids.sort();
    let (mut out, mut left) = (Vec::new(), Vec::new());
    for id in ids {
        let Ok(said) = text_of(&times.join(format!("{id}.csv"))) else {
            left.push(format!("{speaker} {id}: not aligned"));
            continue;
        };
        match timed(&said, corpus) {
            Ok(labels) => out.push(Recorded { text: text_of(&sounds.join(format!("{id}.lab")))?.trim().to_string(), sound: sounds.join(format!("{id}.wav")), id, labels }),
            Err(why) => left.push(format!("{speaker} {id}: {why}")),
        }
    }
    Ok((out, left))
}

/// The sounds of what the aligner wrote of a sentence.
fn timed(said: &str, corpus: &Corpus) -> Result<Vec<Label>, String> {
    let sound = |line: &str| -> Option<Result<Label, String>> {
        let fields: Vec<&str> = line.split(',').collect();
        let [begin, end, label, "phones", ..] = fields[..] else { return None };
        let at = |s: &str| s.parse::<f64>().map_err(|e| format!("{s}: {e}"));
        let read = || Ok(Label { phone: corpus.read(label).ok_or_else(|| format!("no phone for its label {label}"))?.clone(), begin_s: at(begin)?, end_s: at(end)? });
        Some(read())
    };
    said.lines().filter_map(sound).collect()
}

/**
    A speaker's sentences in CMU ARCTIC (`folder` the corpus's: its PROVENANCE.md): the texts and sounds of its packed
    form, the labels of its 0.95 release, each line one sound's end (s) after a `#`; a sentence without its labels, or
    with a label the corpus's table has not, is left out and said. */
pub fn arctic(folder: &Path, corpus: &Corpus, speaker: &str) -> Result<(Vec<Recorded>, Vec<String>), String> {
    let (packed, release) = (folder.join(format!("unpacked/cmu_us_{speaker}_arctic")), folder.join(format!("release-0.95/cmu_us_{speaker}_arctic")));
    let (mut out, mut left) = (Vec::new(), Vec::new());
    for line in text_of(&packed.join("etc/txt.done.data"))?.lines() {
        let Some((id, rest)) = line.trim().trim_start_matches('(').trim().split_once(' ') else { continue };
        let text = rest.trim().trim_end_matches(')').trim().trim_matches('"').replace("\\\"", "\"");
        let Ok(labels) = text_of(&release.join(format!("lab/{id}.lab"))) else {
            left.push(format!("{speaker} {id}: no labels"));
            continue;
        };
        let mut begin_s = 0.0;
        let read: Result<Vec<Label>, String> = labels
            .lines()
            .skip_while(|l| l.trim() != "#")
            .skip(1)
            .filter_map(|l| {
                let mut fields = l.split_whitespace();
                Some((fields.next()?.parse::<f64>().ok()?, fields.nth(1)?))
            })
            .map(|(end_s, label)| {
                let phone = corpus.read(label).ok_or_else(|| format!("{speaker} {id}: no phone for its label {label}"))?.clone();
                let at = Label { phone, begin_s, end_s };
                begin_s = end_s;
                Ok(at)
            })
            .collect();
        match read {
            Ok(labels) => out.push(Recorded { id: id.to_string(), text, sound: packed.join(format!("wav/{id}.wav")), labels }),
            Err(why) => left.push(why),
        }
    }
    Ok((out, left))
}

fn changed(a: &str, b: &str, costs: &Costs) -> f64 {
    if a == b {
        return 0.0;
    }
    match (phone(a), phone(b)) {
        (Some(_), Some(_)) if is_nucleus(a) && is_nucleus(b) => costs.like,
        (Some(p), Some(q)) if !is_nucleus(a) && !is_nucleus(b) => match (p.articulator == q.articulator, p.manner == q.manner) {
            (true, true) => costs.like,
            (true, false) | (false, true) => costs.near,
            _ => costs.far,
        },
        _ => costs.crossed,
    }
}

/**
    The label each of the reader's `phones` is, by the fewest and least changes between the two sequences (`Costs`); none
    for a phone the speaker did not say. */
pub fn beside(phones: &[&str], labels: &[&str]) -> Vec<Option<usize>> {
    let costs = &file().beside;
    let gone = |name: &str| if name.is_empty() { costs.pause_left_out } else { costs.left_out };
    let (n, m) = (phones.len(), labels.len());
    let mut cost = vec![vec![0.0; m + 1]; n + 1];
    for i in 1..=n {
        cost[i][0] = cost[i - 1][0] + gone(phones[i - 1]);
    }
    for j in 1..=m {
        cost[0][j] = cost[0][j - 1] + gone(labels[j - 1]);
    }
    for i in 1..=n {
        for j in 1..=m {
            let (a, b) = (phones[i - 1], labels[j - 1]);
            cost[i][j] = (cost[i - 1][j - 1] + changed(a, b, costs)).min(cost[i - 1][j] + gone(a)).min(cost[i][j - 1] + gone(b));
        }
    }
    let mut out = vec![None; n];
    let (mut i, mut j) = (n, m);
    while i > 0 && j > 0 {
        let (a, b) = (phones[i - 1], labels[j - 1]);
        if cost[i][j] == cost[i - 1][j - 1] + changed(a, b, costs) {
            out[i - 1] = Some(j - 1);
            i -= 1;
            j -= 1;
        } else if cost[i][j] == cost[i - 1][j] + gone(a) {
            i -= 1;
        } else {
            j -= 1;
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    /** Every label of every corpus is a phone the reader has, or a pause. */
    #[test]
    fn every_label_is_the_reader_s() {
        for (name, labels) in &file().labels {
            for (label, to) in labels {
                assert!(to.is_empty() || phone(to).is_some(), "{name}: {label} as /{to}/");
            }
        }
        for (name, corpus) in &file().corpora {
            assert!(file().labels.contains_key(&corpus.labels), "{name}");
        }
    }

    /// Labels that lie on a sound have its vowels over its voiceless consonants by what is asked for, and the same a sound late have not.
    #[test]
    fn labels_off_their_sound_are_told() {
        const RATE: usize = 16000;
        let sound: Vec<f64> = (0..RATE).map(|n| (n as f64 * 0.1).sin() * if (n * 10 / RATE).is_multiple_of(2) { 0.5 } else { 0.005 }).collect();
        let over = |off_s: f64| {
            let label = |k: usize| Label { phone: if k.is_multiple_of(2) { "A" } else { "s" }.into(), begin_s: k as f64 * 0.1 + off_s, end_s: k as f64 * 0.1 + 0.1 + off_s };
            let said = Recorded { id: String::new(), text: String::new(), sound: PathBuf::new(), labels: (0..8).map(label).collect() };
            let (mut vowels, mut voiceless) = (Vec::new(), Vec::new());
            said.levels(&sound, RATE as f64, &mut vowels, &mut voiceless);
            median(vowels).unwrap() - median(voiceless).unwrap()
        };
        assert!(over(0.0) > file().heard.louder_db && over(0.1) < file().heard.louder_db);
    }

    /// What an aligner wrote of a sentence is read, its words passed; a word it did not know leaves the sentence out.
    #[test]
    fn an_aligned_sentence_is_read() {
        let corpus = file().corpora.values().find(|c| c.files == Files::Aligned).unwrap();
        let written = "Begin,End,Label,Type,Speaker\n0.5,0.9,car,words,a\n0.5,0.6,kʰ,phones,a\n0.6,0.8,ɑ,phones,a\n0.8,0.9,ɹ,phones,a\n";
        let read = timed(written, corpus).unwrap();
        assert_eq!(read.iter().map(|l| (l.phone.as_str(), l.begin_s, l.end_s)).collect::<Vec<_>>(), [("k", 0.5, 0.6), ("A", 0.6, 0.8), ("r\\", 0.8, 0.9)]);
        assert!(timed(&format!("{written}0.9,1.4,spn,phones,a\n"), corpus).is_err());
    }

    /** "in the button": a flapped [t] is the [t] said, a vowel left out is none, a pause the reader has not is passed. */
    #[test]
    fn two_transcriptions_are_laid_side_by_side() {
        let said = ["I", "n", "D", "@", "b", "V", "4", "@", "n"];
        let heard = ["", "I", "n", "", "D", "@", "b", "V", "t", "n", ""];
        assert_eq!(beside(&said, &heard), vec![Some(1), Some(2), Some(4), Some(5), Some(6), Some(7), Some(8), None, Some(9)]);
        assert_eq!(beside(&[], &heard), Vec::<Option<usize>>::new());
        assert_eq!(beside(&["a"], &[]), vec![None]);
    }

    /** A language is said as all of its speakers alike where none is asked for, or none of those asked for speaks it, and else as those asked for, by their shares. */
    #[test]
    fn a_language_is_said_as_all_of_its_speakers_where_none_is_asked_for() {
        let language = Measured { corpus: String::new(), speakers: BTreeMap::from([("bdl".to_string(), 1), ("slt".to_string(), 2)]) };
        let as_said = |asked: Performer| -> Vec<(f64, i32)> { asked.of(&language, Performer::all(&language)).among(&language).into_iter().map(|(share, s)| (share, *s)).collect() };
        assert_eq!(as_said(Performer::default()), vec![(1.0, 1), (1.0, 2)]);
        assert_eq!(as_said(Performer::one("rms")), vec![(1.0, 1), (1.0, 2)]);
        assert_eq!(as_said(Performer::read("slt:3,rms").unwrap()), vec![(3.0, 2)]);
        assert_eq!(as_said(Performer::default().or_character("en-us-x-slt")), vec![(1.0, 2)]);
        assert_eq!(as_said(Performer::one("bdl").or_character("en-us-x-slt")), vec![(1.0, 1)]);
        assert_eq!(as_said(Performer::default().or_character("en-us")), vec![(1.0, 1), (1.0, 2)]);
    }
}
