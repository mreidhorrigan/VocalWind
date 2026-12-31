/*! The open Mandarin pass. Compare the letters of the initial and
the whole untoned syllable. Leave sentence meaning to the listener.
Keep a supplied tone even when the syllable is missing. Unknown
spellings stay on the sheet for review. */
use super::responses::fields;
use std::{collections::BTreeMap, fmt::Write, fs};

#[derive(Default, Debug, PartialEq)]
struct Guess {
    syllable: String,
    tone: Option<char>,
    uncertain: bool,
}

impl Guess {
    fn initial(&self) -> &str {
        if self.syllable.is_empty() {
            return "";
        }
        for c in ["zh", "ch", "sh"] {
            if self.syllable.starts_with(c) {
                return c;
            }
        }
        if self.syllable.starts_with(|c| "bpmfdtnlgkhjqxrzcswy".contains(c)) {
            &self.syllable[..1]
        } else {
            "∅"
        }
    }

    fn final_part(&self) -> &str {
        self.syllable.strip_prefix(self.initial()).unwrap_or(&self.syllable)
    }

    fn mark(&mut self, t: char) -> Option<()> {
        if self.tone.is_some_and(|other| t != other) {
            return None;
        }
        self.tone = Some(t);
        Some(())
    }

    fn read(input: &str) -> Option<Self> {
        let text = input.trim().to_lowercase().replace("u:", "ü").replace('v', "ü").replace('？', "?");
        let mut guess = Guess::default();
        let mut letters = text.trim_end_matches('?').chars().peekable();
        guess.uncertain = text.ends_with('?') && text != "?";
        if letters.peek() == Some(&'?') {
            letters.next();
        }
        let mut marked = false;
        while let Some(c) = letters.next() {
            let mut vowel = None;
            for (key, row) in [('a', "āáǎà"), ('e', "ēéěè"), ('i', "īíǐì"), ('o', "ōóǒò"), ('u', "ūúǔù"), ('ü', "ǖǘǚǜ")] {
                if let Some((t, _)) = "1234".chars().zip(row.chars()).find(|&(_, v)| c == v) {
                    if marked {
                        return None;
                    }
                    guess.mark(t)?;
                    marked = true;
                    vowel = Some(key);
                }
            }
            if let Some(v) = vowel {
                guess.syllable.push(v);
                continue;
            }
            match c {
                '0'..='4' if letters.peek().is_none() => guess.mark(c)?,
                'a'..='z' | 'ü' => guess.syllable.push(c),
                '\u{308}' if guess.syllable.ends_with('u') => {
                    guess.syllable.pop();
                    guess.syllable.push('ü');
                }
                '\u{304}' | '\u{301}' | '\u{30c}' | '\u{300}' if !marked && guess.syllable.ends_with(|x| "aeiouü".contains(x)) => {
                    guess.mark(match c {
                        '\u{304}' => '1',
                        '\u{301}' => '2',
                        '\u{30c}' => '3',
                        _ => '4',
                    })?;
                    marked = true;
                }
                _ => return None,
            }
        }
        if guess.syllable.starts_with(|c| "jqxy".contains(c)) {
            guess.syllable = guess.syllable.replace('ü', "u");
        }
        match guess.final_part() {
            "" if guess.syllable.is_empty() || (guess.tone.is_none() && guess.uncertain) => Some(guess),
            "a" | "o" | "e" | "i" | "u" | "ü" | "ai" | "ei" | "ao" | "ou" | "an" | "en" | "ang" | "eng" | "ong" | "er" | "ia" | "ie" | "iao" | "iu"
            | "ian" | "in" | "iang" | "ing" | "iong" | "io" | "ua" | "uo" | "uai" | "ui" | "uan" | "un" | "uang" | "ueng" | "üe" | "ue" | "üan" | "ün" => {
                Some(guess)
            }
            _ => None,
        }
    }
}

#[derive(Default)]
struct Heard {
    items: usize,
    initial: [usize; 2],
    syllable: [usize; 2],
    tone: [usize; 2],
    blank: usize,
    review: usize,
    tentative: usize,
}

fn first_pass(key: &str, input: &str) -> Result<String, String> {
    let keys = fields(key, "track\titem\tspeaker\tcondition\tlanguage\texpected")?;
    let answers = fields(input, "track\titem\tstart_s\tend_s\tfirst_pass\tuncertain")?;
    if let Some(id) = answers.keys().find(|id| !keys.contains_key(*id)) {
        return Err(format!("unknown item {id:?}"));
    }
    let mut totals = BTreeMap::<_, Heard>::new();
    let mut changes = BTreeMap::<_, usize>::new();
    let mut review = Vec::new();
    for (id, row) in keys {
        let [actor, set, _, expected, ..] = row.as_slice() else {
            return Err(format!("incomplete key {id:?}"));
        };
        if !matches!(*set, "initial" | "place" | "coda" | "tone") {
            continue;
        }
        let prompt = Guess::read(expected)
            .filter(|q| !q.final_part().is_empty() && q.tone.is_some())
            .ok_or_else(|| format!("bad prompt {id:?}"))?;
        let group = (*set, *actor);
        let count = totals.entry(group).or_default();
        count.items += 1;
        let (text, tentative) = match answers.get(&id).map(Vec::as_slice) {
            Some([_, _, first, other @ ..]) => (*first, other.first().is_some_and(|s| !s.is_empty())),
            None | Some([_, _]) => ("", false),
            _ => return Err(format!("incomplete response row {id:?}")),
        };
        let Some(answer) = Guess::read(text) else {
            count.review += 1;
            review.push(id);
            continue;
        };
        count.tentative += usize::from(tentative || answer.uncertain);
        if answer.syllable.is_empty() && answer.tone.is_none() {
            count.blank += 1;
            continue;
        }
        let mut compare = |kind, a: &str, b: &str, seen: &mut [usize; 2]| {
            seen[1] += 1;
            if a == b {
                seen[0] += 1;
            } else {
                *changes.entry((group, kind, a.to_string(), b.to_string())).or_default() += 1;
            }
        };
        if !answer.syllable.is_empty() {
            compare("initial", prompt.initial(), answer.initial(), &mut count.initial);
            if !answer.final_part().is_empty() {
                compare("syllable", &prompt.syllable, &answer.syllable, &mut count.syllable);
            }
        }
        if let Some(number) = answer.tone {
            compare("tone", &prompt.tone.unwrap().to_string(), &number.to_string(), &mut count.tone);
        }
    }
    if totals.is_empty() {
        return Err("no open prompts in this key".into());
    }
    let mut out =
        "set\tspeaker\titems\tinitial_correct\tinitial_given\tsyllable_correct\tsyllable_given\ttone_correct\ttone_given\tblank\treview\tflagged\n"
            .to_string();
    for ((set, actor), c) in totals {
        writeln!(
            out,
            "{set}\t{actor}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            c.items, c.initial[0], c.initial[1], c.syllable[0], c.syllable[1], c.tone[0], c.tone[1], c.blank, c.review, c.tentative
        )
        .unwrap();
    }
    writeln!(out, "\nset\tspeaker\tchoice\tprompt\theard\tcount").unwrap();
    for (((set, actor), kind, a, b), n) in changes {
        writeln!(out, "{set}\t{actor}\t{kind}\t{a}\t{b}\t{n}").unwrap();
    }
    writeln!(out, "\nreview_track\titem").unwrap();
    for (track, item) in review {
        writeln!(out, "{track}\t{item}").unwrap()
    }
    Ok(out)
}

pub fn report(keys: &str, answers: &str) -> Result<(), String> {
    let read = |file| fs::read_to_string(file).map_err(|e| format!("{file}: {e}"));
    print!("{}", first_pass(&read(keys)?, &read(answers)?)?);
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn marked_and_numbered_pinyin_agree() {
        for (a, b) in [
            ("ZHĪ", "zhi1"),
            ("zǐ", "zi3"),
            ("bà", "ba4"),
            ("xū", "xü1"),
            ("yáng", "yang2"),
            ("bā", "ba\u{304}"),
            ("lǜ", "lu:\u{300}"),
            ("lü4", "lv4"),
        ] {
            assert_eq!(Guess::read(a).unwrap(), Guess::read(b).unwrap());
        }
        assert_eq!(Guess::read("ma0").unwrap().tone, Some('0'));
        assert_eq!(Guess::read("ch？").unwrap().initial(), "ch");
        assert_eq!(Guess::read("?2").unwrap().tone, Some('2'));
        assert_eq!(Guess::read("zhī").unwrap().initial(), "zh");
        assert_eq!(Guess::read("ā").unwrap().initial(), "∅");
        for s in ["ā4", "2+3", "我", "to hear", "k7", "3 1", "bānɡ", "a1b", "ch", "biāǒ", "cannot"] {
            assert_eq!(Guess::read(s), None, "{s}");
        }
    }

    #[test]
    fn separate_place_vowel_and_tone_on_the_first_pass_only() {
        let key = "track\titem\tspeaker\tcondition\tlanguage\texpected\ttext
11\t1\tA\tinitial\tcmn\tshi1\tx
11\t2\tA\tinitial\tcmn\tsi1\tx
11\t3\tA\tinitial\tcmn\tchu1\tx
11\t4\tA\tinitial\tcmn\tqi1\tx
11\t5\tA\tinitial\tcmn\tgai1\tx
11\t6\tA\tinitial\tcmn\tshu1\tx
11\t7\tA\tinitial\tcmn\txu1\tx
16\t1\tA\tspeech\tcmn\tsentence\tphrase";
        let answers = "track\titem\tstart_s\tend_s\tfirst_pass\tuncertain\tsecond_pass\tnotes
11\t1\t0\t1\tsī\tmaybe\tshi1
11\t2\t1\t2\tsu3
11\t3\t2\t3\tch?
11\t4\t3\t4\t?1
11\t6\t5\t6\t书
11\t7\t6\t7\txu
16\t1\t7\t8\t这个句子";
        let tally = first_pass(key, answers).unwrap();
        assert!(tally.contains("initial\tA\t7\t3\t4\t1\t3\t2\t3\t1\t1\t2\n"), "{tally}");
        assert!(tally.contains("initial\tA\tinitial\tsh\ts\t1\n"));
        assert!(tally.contains("initial\tA\ttone\t1\t3\t1\n"));
        assert!(tally.ends_with("review_track\titem\n11\t6\n"));
        assert!(first_pass(key, &format!("{answers}\n11\t6\t0\t1\tshu")).is_err());
        assert!(first_pass(key, &answers.replace("11\t6", "11\t8")).is_err());
        assert!(first_pass(key, &answers.replace("first_pass", "after")).is_err());
    }
}
