/*!
    A reading's sentences parted into phrases by the law of its language's readers (phrasing.rs), in the place of eSpeak
    NG's pause at every comma and at none elsewhere. What the text itself settles stays: a <break>, and a sentence's end. */
use super::*;
use crate::phrasing::{self, May, Word};

/// A word as it stands in a text: one past its last character, as the law knows it, and what stands between it and the next, a <break> there told apart.
#[derive(Debug, Default)]
struct Standing {
    to: usize,
    written: String,
    between: String,
    broken: bool,
}

/// The words of a text, its tags apart: letters and digits, and what joins two of them without a space -- an apostrophe, a hyphen, a point or a comma between digits.
fn standing(text: &[char]) -> Vec<Standing> {
    let mut out: Vec<Standing> = Vec::new();
    let (mut at, mut within) = (0, false);
    while at < text.len() {
        let next = text.get(at + 1);
        let joins = |c: char| matches!(c, '\'' | '’' | '-') && next.is_some_and(|n| n.is_alphanumeric()) || matches!(c, '.' | ',') && at > 0 && text[at - 1].is_ascii_digit() && next.is_some_and(char::is_ascii_digit);
        let until = |end: char| text[at..].iter().position(|c| *c == end).map_or(text.len(), |n| at + n + 1);
        match text[at] {
            '<' => {
                let to = until('>');
                let broken = text[at..to].iter().collect::<String>().starts_with("<break");
                if let Some(word) = out.last_mut() {
                    word.broken |= broken;
                }
                (at, within) = (to, false);
                continue;
            }
            '&' if until(';') - at <= ENTITY => {
                let to = until(';');
                let named = unescape(&text[at..to].iter().collect::<String>());
                if let Some(word) = out.last_mut() {
                    word.between.push_str(&named);
                }
                (at, within) = (to, false);
                continue;
            }
            c if c.is_alphanumeric() && !within => {
                out.push(Standing { to: at + 1, written: c.to_lowercase().collect(), ..Standing::default() });
                within = true;
            }
            c if within && (c.is_alphanumeric() || joins(c)) => {
                let word = out.last_mut().expect("a word begun");
                word.written.extend(c.to_lowercase());
                word.to = at + 1;
            }
            c => {
                within = false;
                if let Some(word) = out.last_mut() {
                    word.between.push(c);
                }
            }
        }
        at += 1;
    }
    out.iter_mut().for_each(|word| word.written = phrasing::readers::written(&word.written));
    out
}

/// The most characters of an XML entity (`&quot;`).
const ENTITY: usize = 6;

impl Reading {
    /**
        Its sentences parted as the readers of their language would part them: a phrase ended with a word's last phone
        (`Phone::closes`), and a pause of the length of theirs after it or none. `kept`, by its phones, is brought along
        with them (`close_phrases`): each of these pauses stays. A sentence no speaker times, or whose language's readers were not heard, is left. */
    pub(super) fn part_sentences(&mut self, kept: &mut Vec<bool>) {
        let told = phrasing::told();
        let words = standing(&self.written);
        let spoken: Vec<(usize, usize)> = (0..self.phones.len()).filter(|&k| !self.phones[k].ipa.is_empty()).filter_map(|k| {
            let at = self.phones[k].text?.max(1) as usize - 1;
            Some((k, words.iter().position(|word| word.to > at)?))
        }).collect();
        let ends = |k: usize| matches!(self.phones[k].closes, Some(End::Over | End::Asked));
        let mut parts: Vec<(usize, usize, Option<End>, f64)> = Vec::new();
        for sentence in spoken.split_inclusive(|(k, _)| ends(*k)) {
            let (Some(first), Some(last)) = (sentence.first(), sentence.last()) else { continue };
            let law = self.phones[first.0].written.as_ref().filter(|_| self.phones[first.0].timed_by.is_some()).and_then(|(_, language)| phrasing::of(language));
            let Some(law) = law else { continue };
            let here = &words[first.1..=last.1];
            let after = |word: usize| sentence.windows(PAIR).find(|two| two[0].1 <= word && two[1].1 > word).map(|two| (two[0].0, two[1].0, two[1].1));
            let settled: Vec<(May, Option<(usize, usize)>)> = (first.1..last.1).map(|word| match after(word) {
                Some((a, b, next)) if next == word + 1 => (if kept[a + 1..b].contains(&true) || words[word].broken { May::Always } else { May::Free }, Some((a, b))),
                _ => (May::Never, None),
            }).collect();
            let marked = |(word, gap): (&Standing, Option<(usize, usize)>)| Word { written: word.written.clone(), mark: gap.filter(|(a, _)| self.phones[*a].closes.is_some()).and_then(|_| told.mark(&word.between)) };
            let said: Vec<Word> = here.iter().zip(settled.iter().map(|s| s.1).chain([None])).map(marked).collect();
            let may: Vec<May> = settled.iter().map(|s| s.0).collect();
            let breaks = law.parted(told, &said, &may);
            for (k, (may, gap)) in settled.iter().enumerate() {
                let Some((a, b)) = gap.filter(|_| *may == May::Free) else { continue };
                let parted = breaks.iter().find(|parted| parted.after == k);
                parts.push((a, b, parted.map(|_| End::GoesOn), parted.map_or(0.0, |parted| parted.rests_s)));
            }
            let next = spoken.iter().find(|(k, _)| *k > last.0);
            if let Some(next) = next.filter(|_| !words[last.1].broken) {
                parts.push((last.0, next.0, self.phones[last.0].closes, law.ends_s));
            }
        }
        let mut lengths: Vec<f64> = self.phones.iter().map(|p| p.duration_s).collect();
        for (a, b, closes, rests_s) in parts.into_iter().rev().filter(|(a, b, closes, _)| closes.is_some() || *b > a + 1) {
            self.phones[a].closes = closes;
            let start_s = self.phones[a].start_s + self.phones[a].duration_s;
            let pause = Phone { start_s, duration_s: (self.phones[b].start_s - start_s).max(0.0), ..Phone::default() };
            self.phones.splice(a + 1..b, [pause]);
            lengths.splice(a + 1..b, [rests_s]);
            kept.splice(a + 1..b, [rests_s > 0.0]);
        }
        self.relay(&lengths);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A text's words are its own, whatever tags, entities, quotation marks and numbers stand in it, each with the marks after it.
    #[test]
    fn a_texts_words_and_marks() {
        let text: Vec<char> = "“Don't,” said <emphasis>twenty-one</emphasis> men &amp; 1,000.5 dogs <break/>then".chars().collect();
        let words = standing(&text);
        assert_eq!(words.iter().map(|w| w.written.as_str()).collect::<Vec<_>>(), ["don't", "said", "twenty-one", "men", "1,000.5", "dogs", "then"]);
        assert!(words[0].between.contains(',') && words[3].between.contains('&') && !words[3].between.contains(';'), "{words:?}");
        assert_eq!(words.iter().filter(|w| w.broken).map(|w| w.written.as_str()).collect::<Vec<_>>(), ["dogs"]);
    }
}
