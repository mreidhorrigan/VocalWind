/*!
    The readers a law of phrasing is found on: the Helsinki Prosody Corpus (A. Talman, A. Suni, H. Celikkanat, S. Kakouros,
    J. Tiedemann & M. Vainio 2019, "Predicting prosodic prominence from text with pre-trained contextualized word
    representations", NoDaLiDa, 281-290), each word of LibriTTS's with how strongly its reader parted it from the next, and
    when the same words were said (L. Lugosch, M. Ravanelli, P. Ignoto, V. S. Tomar & Y. Bengio 2019, "Speech model pre-training
    for end-to-end spoken language understanding", Interspeech, 814-818: LibriSpeech's words, aligned by the Montreal Forced Aligner). */
use super::{Heard, Told, Word};
use musebots_registry::arithmetic::{PAIR, TRIPLE};
use std::collections::BTreeMap;
use std::io::{BufRead, BufReader};
use std::path::Path;
use std::process::{Command, Stdio};

/// The label of a word its reader parted strongly from the next.
const STRONG: &str = "2";
/// What a token that is a mark has where a word has its labels.
const NO_WORD: &str = "NA";

/// A sentence read: whose and of which chapter, and its words.
pub struct Read {
    pub chapter: (String, String),
    pub words: Heard,
}

/// The sentences of a file of the corpus, in its order.
pub fn sentences(file: &Path, told: &Told) -> Result<Vec<Read>, String> {
    let text = std::fs::read_to_string(file).map_err(|e| format!("{}: {e}", file.display()))?;
    let mut out: Vec<Read> = Vec::new();
    let mut between = String::new();
    for line in text.lines() {
        let fields: Vec<&str> = line.split('\t').collect();
        match (fields.as_slice(), out.last_mut()) {
            (["<file>", id, ..], _) => {
                let mut of = id.split('_');
                let chapter = (of.next().unwrap_or_default().to_string(), of.next().unwrap_or_default().to_string());
                out.push(Read { chapter, words: Vec::new() });
                between.clear();
            }
            ([mark, _, NO_WORD, ..], Some(read)) => {
                between.push_str(mark);
                if let Some((word, _)) = read.words.last_mut() {
                    word.mark = told.mark(&between);
                }
            }
            ([word, _, strong, _, _], Some(read)) => {
                between.clear();
                read.words.push((Word { written: written(word), mark: None }, *strong == STRONG));
            }
            _ => {}
        }
    }
    out.retain(|read| !read.words.is_empty());
    Ok(out)
}

/// A word as the law knows it: in small letters, without the quotation marks about it.
pub fn written(word: &str) -> String {
    word.trim_matches(['\'', '’', '"']).to_lowercase().replace('’', "'")
}

/// When a word was said, and in which recording.
struct Timed {
    written: String,
    begin_s: f64,
    end_s: f64,
    recording: usize,
}

/// Every word of each chapter of the recordings, in order, as the archive `zip` has it, the folder `of` of it alone.
fn timed(zip: &Path, of: &str) -> Result<BTreeMap<(String, String), Vec<Timed>>, String> {
    let unzip = |how: &str| {
        let asked = Command::new("unzip").arg(how).arg(zip).arg(format!("{of}/*.TextGrid")).stdout(Stdio::piped()).spawn();
        asked.map_err(|e| format!("unzip {}: {e}", zip.display())).map(|mut child| BufReader::new(child.stdout.take().expect("its output")))
    };
    let names: Vec<String> = unzip("-Z1")?.lines().collect::<Result<_, _>>().map_err(|e| e.to_string())?;
    let mut recordings: Vec<Vec<Timed>> = Vec::new();
    let (mut words, mut at) = (false, [0.0; PAIR]);
    for line in unzip("-p")?.lines() {
        let line = line.map_err(|e| e.to_string())?;
        let Some((name, value)) = line.trim().split_once(" = ") else { continue };
        let value = value.trim_matches(['"', ' ']);
        match name {
            "File type" => recordings.push(Vec::new()),
            "name" => words = value == "words",
            "xmin" => at[0] = value.parse().unwrap_or_default(),
            "xmax" => at[1] = value.parse().unwrap_or_default(),
            "text" if words && !value.is_empty() => {
                let recording = recordings.len() - 1;
                recordings[recording].push(Timed { written: written(value), begin_s: at[0], end_s: at[1], recording });
            }
            _ => {}
        }
    }
    if names.len() != recordings.len() {
        return Err(format!("{}: {} recordings named, {} read", zip.display(), names.len(), recordings.len()));
    }
    let mut by_name: Vec<(Vec<String>, Vec<Timed>)> = names.iter().map(|name| name.trim_end_matches(".TextGrid").split(['/', '-']).rev().take(TRIPLE).map(str::to_string).collect()).zip(recordings).collect();
    by_name.sort_by(|a, b| a.0.cmp(&b.0));
    let mut out: BTreeMap<(String, String), Vec<Timed>> = BTreeMap::new();
    for (name, words) in by_name {
        let [_, chapter, reader] = name.try_into().map_err(|n| format!("no recording's name: {n:?}"))?;
        out.entry((reader, chapter)).or_default().extend(words);
    }
    Ok(out)
}

/// The sentences whose every word was timed, each with the silence after each word (s), and the silences between two of them said in one recording.
pub type Silences = (Vec<(Heard, Vec<Option<f64>>)>, Vec<f64>);

/**
    The silences of `read`, each sentence laid on the words of its chapter where all of its own follow one another, the
    first such place after the last sentence's; one with a word written otherwise there is left out. */
pub fn silences(read: &[Read], zip: &Path, of: &str) -> Result<Silences, String> {
    let chapters = timed(zip, of)?;
    let (mut out, mut ends) = (Vec::new(), Vec::new());
    let (mut chapter, mut from) = (None, 0);
    for read in read {
        if chapter != Some(&read.chapter) {
            (chapter, from) = (Some(&read.chapter), 0);
        }
        let Some(words) = chapters.get(&read.chapter) else { continue };
        let here = |at: usize| words[at..].iter().zip(&read.words).all(|(timed, (word, _))| timed.written == word.written);
        let Some(at) = (from..(words.len() + 1).saturating_sub(read.words.len())).find(|at| here(*at)) else { continue };
        let silence = |k: usize| words.get(k).zip(words.get(k + 1)).filter(|(a, b)| a.recording == b.recording).map(|(a, b)| b.begin_s - a.end_s);
        if at == from && at > 0 {
            ends.extend(silence(at - 1));
        }
        from = at + read.words.len();
        out.push((read.words.clone(), (at..from).map(silence).collect()));
    }
    Ok((out, ends))
}
