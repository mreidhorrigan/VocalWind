/*!
    Where a sentence read aloud is parted into phrases, and for how long its voice rests there (languages/phrasing.json,
    measured by `vtl-speech phrasing` on readers whose every word's boundary was heard). The logarithm of the odds that it
    is parted after a word is a sum: of the mark there, the words on either side, how many were said since it was last
    parted, and how many are still to come before the next mark and the end. A sentence is parted as often as those
    readers are to be expected to part it, and in the likeliest places for so many together: the likeliest way of all parts
    it a third less often than they do, for each of their breaks alone is less likely than not. Nothing is drawn by chance.
    The constituents of a sentence tell its phrases (J. Bachenko & E. Fitzpatrick 1990, "A computational grammar of
    discourse-neutral prosodic phrasing in English", Computational Linguistics 16(3), 155-170; D. Watson & E. Gibson 2004,
    "The relationship between intonational phrasing and syntactic structure in language production", Language and Cognitive
    Processes 19(6), 713-755); here the words that begin and end them stand for them. */
use crate::inventory::language_file;
use crate::laws::{likeliest_odds, median, Terms};
use crate::varieties;
use musebots_registry::arithmetic::{PAIR, TRIPLE};
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, BTreeSet};
use std::sync::OnceLock;

pub mod readers;

/// A word of a sentence in small letters, and the mark that follows it, as one of those the law tells apart.
#[derive(Clone, Debug, Default, Eq, PartialEq)]
pub struct Word {
    pub written: String,
    pub mark: Option<char>,
}

/// Whether a sentence may be parted after a word: as the law has it, or whatever it says.
#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
pub enum May {
    #[default]
    Free,
    Never,
    Always,
}

/**
    How a sentence is told to the law. `marks`: each mark the readers' texts have, and those of other texts that stand for
    it. `endings`: what tells a word that is none of the commonest. `commonest`: how many words are told each by itself.
    `since`, `until`, `left`: to how many words each distance is counted. `rests`: the weight, in words read, that holds
    each part of the sum at none. `found_on`: how many sentences, a corpus's first, a law is found on, the others judging
    it. `silent_s`: the longest silence that is none (s), as short as the aligner that timed them makes one. */
#[derive(Clone, Debug, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct Told {
    pub marks: BTreeMap<char, String>,
    pub endings: Vec<String>,
    pub commonest: usize,
    pub since: usize,
    pub until: usize,
    pub left: usize,
    pub rests: f64,
    pub found_on: usize,
    pub silent_s: f64,
}

/**
    How the voice rests where a sentence is parted at a mark, or at none: at which `share` of the readers' breaks there it was
    silent, and the median length of those silences (s). Where it is likelier to be parted it is likelier silent, so that it
    rests where the logarithm of the odds is `from` or more, which that share of their breaks' is. */
#[derive(Clone, Debug, Default, Deserialize, PartialEq, Serialize)]
#[serde(deny_unknown_fields)]
pub struct Rest {
    pub share: f64,
    pub from: f64,
    pub lasts_s: f64,
}

/// A place where a sentence is parted: after which of its words, and how long the voice rests there (s), 0 where its last syllable's length and its pitch alone part it.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Break {
    pub after: usize,
    pub rests_s: f64,
}

/// What was found of a variety's readers: in which corpus, its commonest words, the parts of the sum, the rests by the mark (a space for none), and how long the voice rests between two sentences (s).
#[derive(Clone, Debug, Default, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct Law {
    pub corpus: String,
    pub words: BTreeSet<String>,
    pub sum: BTreeMap<String, f64>,
    #[serde(default)]
    pub rests: BTreeMap<char, Rest>,
    #[serde(default)]
    pub ends_s: f64,
}

#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
struct File {
    #[allow(dead_code)]
    about: String,
    #[allow(dead_code)]
    replicate: serde_json::Value,
    told: Told,
    languages: BTreeMap<String, Law>,
}

fn file() -> &'static File {
    static FILE: OnceLock<File> = OnceLock::new();
    FILE.get_or_init(|| serde_json::from_str(&language_file("phrasing.json", include_str!("../languages/phrasing.json"))).unwrap_or_else(|e| panic!("languages/phrasing.json: {e}")))
}

pub fn told() -> &'static Told {
    &file().told
}

/// How the readers of the variety a tag asks for, or of the nearest it takes from, part their sentences.
pub fn of(tag: &str) -> Option<&'static Law> {
    varieties::found(&file().languages, tag)
}

/// A sentence as the law was told it: each word, and whether its reader parted it there.
pub type Heard = Vec<(Word, bool)>;

impl Told {
    /// The mark of the law's that what stands between two words holds, the one told last in the file where it holds several.
    pub fn mark(&self, between: &str) -> Option<char> {
        self.marks.iter().rev().find(|(mark, alike)| between.contains(**mark) || between.chars().any(|c| alike.contains(c))).map(|(mark, _)| *mark)
    }

    fn class(&self, words: &BTreeSet<String>, word: &str) -> String {
        if words.contains(word) {
            return word.to_string();
        }
        format!("-{}", self.endings.iter().find(|end| word.ends_with(end.as_str())).map_or("", String::as_str))
    }

    /// What stands after the word `k` of a sentence, whenever it was parted before.
    fn beside(&self, common: &BTreeSet<String>, words: &[Word], k: usize) -> Vec<String> {
        let kind = |k: usize| if common.contains(&words[k].written) { 'f' } else { 'c' };
        let next_mark = (k + 1..words.len()).find(|&j| words[j].mark.is_some()).unwrap_or(words.len() - 1);
        vec![
            "any".to_string(),
            format!("mark:{}", words[k].mark.unwrap_or(' ')),
            format!("this:{}", self.class(common, &words[k].written)),
            format!("next:{}", self.class(common, &words[k + 1].written)),
            format!("kinds:{}{}", kind(k), kind(k + 1)),
            format!("until:{}", (next_mark - k).min(self.until)),
            format!("left:{}", (words.len() - 1 - k).min(self.left)),
        ]
    }

    /// What tells how long ago it was parted: `since` words, a place with a mark and one without each by itself.
    fn since(&self, word: &Word, since: usize) -> [String; PAIR] {
        let since = since.min(self.since);
        [format!("since:{since}"), format!("{}:{since}", if word.mark.is_some() { "marked" } else { "unmarked" })]
    }

    /// The law of `sentences`, as `corpus` has them: its sums the likeliest, each part held at none by `rests` words.
    pub fn law(&self, corpus: &str, sentences: &[Heard]) -> Option<Law> {
        let mut often: BTreeMap<&str, usize> = BTreeMap::new();
        sentences.iter().flatten().for_each(|(w, _)| *often.entry(&w.written).or_default() += 1);
        let mut by_count: Vec<(&str, usize)> = often.into_iter().collect();
        by_count.sort_by(|a, b| b.1.cmp(&a.1).then(a.0.cmp(b.0)));
        let words: BTreeSet<String> = by_count.iter().take(self.commonest).map(|(w, _)| w.to_string()).collect();
        let mut names: BTreeMap<String, usize> = BTreeMap::new();
        let (mut terms, mut parted): (Vec<Terms>, Vec<bool>) = Default::default();
        for sentence in sentences {
            let said: Vec<Word> = sentence.iter().map(|(w, _)| w.clone()).collect();
            let mut since = 0;
            for (k, (word, strong)) in sentence.iter().enumerate().take(said.len().saturating_sub(1)) {
                since += 1;
                let stands = self.beside(&words, &said, k).into_iter().chain(self.since(word, since));
                terms.push(stands.map(|name| { let next = names.len(); (*names.entry(name).or_insert(next), 1.0) }).collect());
                parted.push(*strong);
                since = if *strong { 0 } else { since };
            }
        }
        let sum = likeliest_odds(&terms, &parted, &vec![self.rests; names.len()])?;
        Some(Law { corpus: corpus.into(), words, sum: names.into_iter().map(|(name, at)| (name, sum[at])).collect(), ..Law::default() })
    }
}

/// The logarithms of a chance and of its contrary, from the logarithm of its odds.
fn chances(odds: f64) -> [f64; PAIR] {
    [-(-odds).exp().ln_1p(), -odds.exp().ln_1p()]
}

impl Law {
    fn sum<'a>(&self, stands: impl IntoIterator<Item = &'a String>) -> f64 {
        stands.into_iter().filter_map(|name| self.sum.get(name)).sum()
    }

    /// The logarithm of the odds that a sentence is parted after each of its words but the last, by how many (from 1 to the most told) were said since it last was.
    fn odds(&self, told: &Told, words: &[Word]) -> Vec<Vec<f64>> {
        let here = |k: usize| {
            let beside = self.sum(&told.beside(&self.words, words, k));
            (1..=told.since).map(|since| beside + self.sum(&told.since(&words[k], since))).collect()
        };
        (0..words.len().saturating_sub(1)).map(here).collect()
    }

    /// The same as the logarithms of its chance and of its contrary's, where it may be parted as the law has it.
    fn chances(odds: &[Vec<f64>], may: &[May]) -> Vec<Vec<[f64; PAIR]>> {
        let here = |(k, odds): (usize, &Vec<f64>)| odds.iter().map(|odds| match may.get(k).copied().unwrap_or_default() {
            May::Free => chances(*odds),
            May::Never => [f64::NEG_INFINITY, 0.0],
            May::Always => [0.0, f64::NEG_INFINITY],
        }).collect();
        odds.iter().enumerate().map(here).collect()
    }

    /// How many times a sentence is to be expected to be parted: the chances of every way to part it, each by its number.
    fn expected(told: &Told, chances: &[Vec<[f64; PAIR]>]) -> f64 {
        let (mut by_since, mut number) = (vec![0.0; told.since], 0.0);
        by_since[0] = 1.0;
        for here in chances {
            let parted: f64 = by_since.iter().zip(here).map(|(chance, [yes, _])| chance * yes.exp()).sum();
            let mut next = vec![0.0; told.since];
            for (since, (chance, [_, no])) in by_since.iter().zip(here).enumerate() {
                next[(since + 1).min(told.since - 1)] += chance * no.exp();
            }
            next[0] = parted;
            number += parted;
            by_since = next;
        }
        number
    }

    /**
        Where a sentence is parted: as many as are to be expected, whole, and of all the ways to part it
        so many times the likeliest, found step by step from its beginning, over how long ago and how often it was parted. */
    pub fn parted(&self, told: &Told, words: &[Word], may: &[May]) -> Vec<Break> {
        let odds = self.odds(told, words);
        let chances = Law::chances(&odds, may);
        let most = chances.len();
        let asked = (Law::expected(told, &chances).round() as usize).min(most);
        let at = |since: usize, number: usize| since * (most + 1) + number;
        let mut best = vec![f64::NEG_INFINITY; told.since * (most + 1)];
        best[at(0, 0)] = 0.0;
        let mut came = Vec::with_capacity(most);
        for here in &chances {
            let (mut next, mut from) = (vec![f64::NEG_INFINITY; best.len()], vec![0; best.len()]);
            for since in 0..told.since {
                for number in 0..=most {
                    let so_far = best[at(since, number)];
                    if so_far == f64::NEG_INFINITY {
                        continue;
                    }
                    let [yes, no] = here[since];
                    let ways = [(number < most).then(|| (at(0, number + 1), so_far + yes)), Some((at((since + 1).min(told.since - 1), number), so_far + no))];
                    for (to, likely) in ways.into_iter().flatten() {
                        if likely > next[to] {
                            (next[to], from[to]) = (likely, since);
                        }
                    }
                }
            }
            came.push(from);
            best = next;
        }
        let ends = |number: usize| (0..told.since).map(|since| (since, best[at(since, number)])).filter(|(_, likely)| likely.is_finite()).max_by(|a, b| a.1.total_cmp(&b.1)).map(|(since, _)| since);
        let Some((mut number, mut since)) = (0..=most).filter_map(|n| ends(n).map(|since| (n, since))).min_by_key(|(n, _)| n.abs_diff(asked)) else { return Vec::new() };
        let mut out = Vec::new();
        for k in (0..most).rev() {
            let before = came[k][at(since, number)];
            if since == 0 {
                out.push(Break { after: k, rests_s: self.rests_s(words[k].mark, odds[k][before]) });
                number -= 1;
            }
            since = before;
        }
        out.reverse();
        out
    }

    /// How long the voice rests where a sentence is parted at a mark, or at none, and that was so likely (s).
    fn rests_s(&self, mark: Option<char>, odds: f64) -> f64 {
        let rest = self.rests.get(&mark.unwrap_or(' ')).or(self.rests.get(&' '));
        rest.filter(|rest| odds >= rest.from).map_or(0.0, |rest| rest.lasts_s)
    }

    /**
        The rests of readers who parted their sentences, `silent_s` for each of their words the silence after it, none where
        it was not timed; and that between two sentences, `ends_s` all of those. */
    pub fn rested(&mut self, told: &Told, sentences: &[(Heard, Vec<Option<f64>>)], ends_s: Vec<f64>) {
        let mut by_mark: BTreeMap<char, Vec<(f64, f64)>> = BTreeMap::new();
        for (sentence, silent_s) in sentences {
            let words: Vec<Word> = sentence.iter().map(|(w, _)| w.clone()).collect();
            let mut since = 0;
            for (k, odds) in self.odds(told, &words).iter().enumerate() {
                let here = (sentence[k].1, silent_s.get(k).copied().flatten());
                if let (true, Some(silent)) = here {
                    by_mark.entry(words[k].mark.unwrap_or(' ')).or_default().push((odds[since.min(told.since - 1)], silent));
                }
                since = if sentence[k].1 { 0 } else { since + 1 };
            }
        }
        let rest = |mut breaks: Vec<(f64, f64)>| {
            breaks.sort_by(|a, b| b.0.total_cmp(&a.0));
            let silent: Vec<f64> = breaks.iter().map(|b| b.1).filter(|s| *s > told.silent_s).collect();
            (!silent.is_empty()).then(|| Rest { share: silent.len() as f64 / breaks.len() as f64, from: breaks[silent.len() - 1].0, lasts_s: median(silent) })
        };
        self.rests = by_mark.into_iter().filter_map(|(mark, breaks)| rest(breaks).map(|rest| (mark, rest))).collect();
        self.ends_s = median(ends_s);
    }

    /**
        How the law stands to sentences it was not found on: the share it tells of what is uncertain in where they were parted,
        each time given when they last were; and how many of their breaks there are, of its own, and of both. */
    pub fn stands(&self, told: &Told, sentences: &[Heard]) -> (f64, [usize; TRIPLE]) {
        let (mut told_bits, mut parted, mut all, mut numbers) = (0.0, 0.0, 0.0, [0; TRIPLE]);
        for sentence in sentences {
            let words: Vec<Word> = sentence.iter().map(|(w, _)| w.clone()).collect();
            let theirs: BTreeSet<usize> = (0..words.len().saturating_sub(1)).filter(|&k| sentence[k].1).collect();
            let mut since = 0;
            for (k, here) in Law::chances(&self.odds(told, &words), &[]).iter().enumerate() {
                let [yes, no] = here[since.min(told.since - 1)];
                told_bits -= if theirs.contains(&k) { yes } else { no };
                since = if theirs.contains(&k) { 0 } else { since + 1 };
                all += 1.0;
            }
            parted += theirs.len() as f64;
            let ours = self.parted(told, &words, &[]);
            let both = ours.iter().filter(|b| theirs.contains(&b.after)).count();
            [theirs.len(), ours.len(), both].iter().zip(&mut numbers).for_each(|(n, sum)| *sum += n);
        }
        let share: f64 = parted / all;
        let uncertain = -all * (share * share.ln() + (1.0 - share) * (1.0 - share).ln());
        (1.0 - told_bits / uncertain, numbers)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A sentence's words and marks, and where the law of a variety parts it, a bar there.
    fn said(text: &str, may: &[May]) -> String {
        let words: Vec<Word> = text.split_whitespace().map(|w| Word { written: w.trim_matches(|c: char| !c.is_alphanumeric()).to_lowercase(), mark: told().mark(w) }).collect();
        let parted = of("en-us").expect("American readers").parted(told(), &words, may);
        text.split_whitespace().enumerate().map(|(k, w)| format!("{w}{}", if parted.iter().any(|b| b.after == k) { " |" } else { "" })).collect::<Vec<_>>().join(" ")
    }

    /// A break falls at the marks that part clauses and before the words that begin them, and never between an article or a preposition and its noun.
    #[test]
    fn a_sentence_is_parted_by_its_sense() {
        let text = "The boy who lived by the river went home when the rain began, but his brother stayed in the field until it was dark.";
        let parted = said(text, &[]);
        assert!(parted.contains("began, | but"), "{parted}");
        assert!(parted.matches('|').count() >= 3, "{parted}");
        for bound in ["the", "his", "by", "in", "was", "who"] {
            assert!(!parted.contains(&format!(" {bound} |")), "{parted}");
        }
    }

    /// A short sentence is said whole, one is never parted where it may not be, and always where it must.
    #[test]
    fn what_a_text_settles_is_kept() {
        assert_eq!(said("The boy goes home.", &[]), "The boy goes home.");
        assert_eq!(said("The boy goes home.", &[May::Free, May::Always]), "The boy | goes home.");
        let text = "When the rain began, they went home.";
        assert_eq!(said(text, &[]), "When the rain began, | they went home.");
        assert!(!said(text, &[May::Free, May::Free, May::Free, May::Never]).contains("began, |"));
    }

    /// The likeliest way with so many breaks, held against every way there is.
    #[test]
    fn the_likeliest_way_is_the_likeliest_of_all() {
        let (told, law) = (told(), of("en-us").expect("American readers"));
        let words: Vec<Word> = ["and", "the", "men", "of", "the", "house", "who", "knew", "nothing", "said", "so"].iter().map(|w| Word { written: w.to_string(), mark: (*w == "house").then_some(',') }).collect();
        let chances = Law::chances(&law.odds(told, &words), &[]);
        let likely = |way: usize| {
            let mut since = 0;
            (0..chances.len()).map(|k| {
                let parted = way >> k & 1 == 1;
                let chance = chances[k][since][usize::from(!parted)];
                since = if parted { 0 } else { (since + 1).min(told.since - 1) };
                chance
            }).sum::<f64>()
        };
        let all = 1usize << chances.len();
        let expected: f64 = (0..all).map(|way| f64::from(way.count_ones()) * likely(way).exp()).sum();
        assert!((expected - Law::expected(told, &chances)).abs() < 1e-9);
        let best = (0..all).filter(|way| way.count_ones() as usize == expected.round() as usize).max_by(|a, b| likely(*a).total_cmp(&likely(*b))).expect("a way");
        assert_eq!(law.parted(told, &words, &[]).iter().map(|b| b.after).collect::<Vec<_>>(), (0..chances.len()).filter(|k| best >> k & 1 == 1).collect::<Vec<_>>());
    }
}
