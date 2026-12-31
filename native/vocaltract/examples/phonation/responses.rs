/*! Tabulate the two four-way answers on the same recording. Missing
answers stay explicit. Verdicts on connected speech, emotion and voice
identity belong to the listener alone. */
use std::{
    collections::{BTreeMap, BTreeSet},
    fmt::Write,
    fs,
};

type Item<'a> = (&'a str, &'a str);
type Choice<'a> = (&'a str, &'a str);

fn choice(text: &str) -> Option<Choice<'_>> {
    if matches!(text, "" | "?") {
        return Some(("?", "?"));
    }
    let (phone, tone) = text.split_at_checked(text.len().checked_sub(1)?)?;
    (!phone.is_empty() && (tone == "?" || tone.starts_with(|c: char| c.is_ascii_digit()))).then_some((phone, tone))
}

pub(super) fn fields<'a>(table: &'a str, start: &str) -> Result<BTreeMap<Item<'a>, Vec<&'a str>>, String> {
    let mut lines = table.trim_start_matches('\u{feff}').lines();
    if !lines.next().is_some_and(|s| s.starts_with(start)) {
        return Err(format!("expected headings beginning with {start}"));
    }
    let mut items = BTreeMap::new();
    for row in lines.filter(|s| !s.trim().is_empty()) {
        let mut columns = row.split('\t').map(str::trim);
        let (Some(track), Some(item)) = (columns.next(), columns.next()) else {
            return Err(format!("missing item in {row}"));
        };
        if track.is_empty() || item.is_empty() || items.insert((track, item), columns.collect()).is_some() {
            return Err(format!("empty or duplicate item {track} {item}"));
        }
    }
    Ok(items)
}

#[derive(Default)]
struct Count {
    all: usize,
    marked: usize,
    syllable_given: usize,
    tone_given: usize,
    syllable: usize,
    tone: usize,
    together: usize,
    only_syllable: usize,
    only_tone: usize,
    neither: usize,
    incomplete: usize,
    tentative: usize,
}

impl Count {
    fn hear(&mut self, expected: Choice, heard: Choice, tentative: bool) {
        self.all += 1;
        self.marked += usize::from(heard != ("?", "?"));
        self.syllable_given += usize::from(heard.0 != "?");
        self.tone_given += usize::from(heard.1 != "?");
        self.tentative += usize::from(tentative);
        let same = (expected.0 == heard.0, expected.1 == heard.1);
        self.syllable += usize::from(same.0);
        self.tone += usize::from(same.1);
        if heard.0 == "?" || heard.1 == "?" {
            self.incomplete += 1;
            return;
        }
        match same {
            (true, true) => self.together += 1,
            (true, false) => self.only_syllable += 1,
            (false, true) => self.only_tone += 1,
            (false, false) => self.neither += 1,
        }
    }
}

fn compare(keys: &str, answers: &str) -> Result<String, String> {
    let keys = fields(keys, "track\titem\tspeaker\tcondition\tlanguage\texpected")?;
    let answers = fields(answers, "track\titem\tstart_s\tend_s\tfirst_pass\tuncertain")?;
    for (track, item) in answers.keys() {
        if !keys.contains_key(&(*track, *item)) {
            return Err(format!("unknown item {track} {item}"));
        }
    }
    let mut options = BTreeMap::<_, BTreeSet<Choice>>::new();
    let mut trials = Vec::new();
    for (id, row) in keys {
        let [actor, set, _, expected, ..] = row.as_slice() else {
            return Err(format!("incomplete key {id:?}"));
        };
        if !matches!(*set, "front" | "rounded") {
            continue;
        }
        let group = (*set, *actor);
        let pair = choice(expected)
            .filter(|&(a, b)| a != "?" && b != "?")
            .ok_or_else(|| format!("check item {id:?}"))?;
        if !options.entry(group).or_default().insert(pair) {
            return Err(format!("duplicate stimulus {group:?} {expected}"));
        }
        trials.push((id, group, pair));
    }
    if trials.is_empty() {
        return Err("no matched items in this key".to_owned());
    }
    for (group, pairs) in &options {
        let syllables = pairs.iter().map(|&(s, _)| s).collect::<BTreeSet<_>>();
        let tones = pairs.iter().map(|&(_, t)| t).collect::<BTreeSet<_>>();
        if syllables.len() != tones.len() || syllables.len() * tones.len() != pairs.len() {
            return Err(format!("incomplete syllable and tone comparison for {group:?}"));
        }
    }
    let mut counts = BTreeMap::<_, Count>::new();
    let mut confusions = BTreeMap::<_, usize>::new();
    for (id, group, wanted) in trials {
        let (first, marked) = match answers.get(&id).map(Vec::as_slice) {
            Some([_, _, answer, remarks @ ..]) => (answer.to_lowercase(), remarks.first().is_some_and(|s| !s.is_empty())),
            None | Some([_, _]) => (String::new(), false),
            _ => return Err(format!("incomplete response row {id:?}")),
        };
        let choices = &options[&group];
        let heard = choice(&first)
            .filter(|&(a, b)| choices.iter().any(|&(s, t)| (a == "?" || a == s) && (b == "?" || b == t)))
            .ok_or_else(|| format!("check first-pass response {first:?} at {id:?}"))?;
        counts.entry(group).or_default().hear(wanted, heard, marked);
        for (label, a, b) in [("syllable", wanted.0, heard.0), ("tone", wanted.1, heard.1)] {
            if b != "?" && b != a {
                *confusions.entry((group, label, a, b.to_string())).or_default() += 1;
            }
        }
    }
    let mut out="set\tspeaker\titems\tanswered_any\tsyllable_correct\ttone_correct\tboth\tonly_syllable\tonly_tone\tneither\tincomplete\tflagged\tsyllable_given\ttone_given\tboth_given\n".to_owned();
    for ((set, actor), c) in counts {
        writeln!(
            out,
            "{set}\t{actor}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            c.all, c.marked, c.syllable, c.tone, c.together, c.only_syllable, c.only_tone, c.neither, c.incomplete, c.tentative,
            c.syllable_given, c.tone_given, c.all - c.incomplete
        )
        .unwrap();
    }
    writeln!(out, "\nset\tspeaker\tchoice\tprompt\theard\tcount").unwrap();
    for (((set, actor), label, a, b), n) in confusions {
        writeln!(out, "{set}\t{actor}\t{label}\t{a}\t{b}\t{n}").unwrap();
    }
    Ok(out)
}

pub fn report(keys: &str, answers: &str) -> Result<(), String> {
    let read = |file| fs::read_to_string(file).map_err(|e| format!("{file}: {e}"));
    print!("{}", compare(&read(keys)?, &read(answers)?)?);
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    const ITEMS: &str = "track\titem\tspeaker\tcondition\tlanguage\texpected\ttext
01\t1\tA\temotion\ten\twords\tspoken
31\t1\tA\tfront\tcmn\tji1\tx
31\t2\tA\tfront\tcmn\tqi1\tx
31\t3\tA\tfront\tcmn\tji2\tx
31\t4\tA\tfront\tcmn\tqi2\tx";
    const REPLIES: &str = "track\titem\tstart_s\tend_s\tfirst_pass\tuncertain\tsecond_pass\tnotes
31\t4\t3\t4\tji1\tmaybe\tqi2
31\t3\t2\t3\tji1
31\t1\t0\t1\tji1
31\t2\t1\t2\tJI1
01\t1\t0\t1\twhat happened";

    #[test]
    fn first_pass_pairs_are_keyed_by_item_and_keep_the_two_choices_separate() {
        let tally = compare(ITEMS, REPLIES).unwrap();
        assert!(tally.contains("front\tA\t4\t4\t2\t2\t1\t1\t1\t1\t0\t1\t4\t4\t4\n"), "{tally}");
        assert!(tally.contains("syllable\tqi\tji\t2"));
        assert!(tally.contains("tone\t2\t1\t2"));
    }

    #[test]
    fn an_unanswered_choice_is_neither_a_guess_nor_a_confusion() {
        let heard = REPLIES
            .lines()
            .take(3)
            .collect::<Vec<_>>()
            .join("\n")
            .replace("\tji1\tmaybe", "\tqi?\tmaybe")
            .replace("\tji1", "\t?2");
        let tally = compare(ITEMS, &heard).unwrap();
        assert!(tally.contains("front\tA\t4\t2\t1\t1\t0\t0\t0\t0\t4\t1\t1\t1\t0\n"), "{tally}");
        assert!(tally.ends_with("count\n"));
    }

    #[test]
    fn foreign_rows_choices_and_duplicate_items_fail() {
        for s in ["xi1", "ji3", "ji", "x", "词3"] {
            assert!(compare(ITEMS, &REPLIES.replace("ji1", s)).is_err());
        }
        for msg in ["31\t1", "32\t1"] {
            assert!(compare(ITEMS, &format!("{REPLIES}\n{msg}\t0\t1\tji1")).is_err());
        }
        assert!(compare(&ITEMS.replace("ji1", "qi1"), REPLIES).is_err());
        assert!(compare(&ITEMS.replace("ji1", "xi1"), REPLIES).is_err());
        assert!(compare(ITEMS.rsplit_once('\n').unwrap().0, REPLIES.lines().next().unwrap()).is_err());
        assert!(compare(ITEMS, &REPLIES.replace("first_pass", "other")).is_err());
    }
}
