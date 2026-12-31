/*! Compare the text of a local recognizer with the input to two voices.
This is a check on the reader and the synthesis chain. Chinese listeners
can understand different wording and homophones. Keep their free responses
out of these counts. */
use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write;

fn letters(text: &str) -> Vec<char> {
    text.chars().filter(|c| c.is_alphanumeric()).collect()
}

/** Unit cost for a deletion, insertion or substitution. The previous
row is overwritten from left to right. */
fn distance<T: Eq>(text: &[T], heard: &[T]) -> usize {
    let mut cost: Vec<_> = (0..=heard.len()).collect();
    for c in text {
        let mut prev = cost[0];
        cost[0] += 1;
        for (k, h) in heard.iter().enumerate() {
            let old = cost[k + 1];
            cost[k + 1] = (prev + usize::from(c != h)).min(old.min(cost[k]) + 1);
            prev = old;
        }
    }
    cost[heard.len()]
}

fn words(text: &str) -> Vec<String> {
    text.to_lowercase()
        .replace('’', "'")
        .split(|c: char| !c.is_alphanumeric() && c != '\'')
        .map(|w| w.trim_matches('\''))
        .filter(|w| !w.is_empty())
        .map(str::to_owned)
        .collect()
}

fn count(table: &str) -> Result<String, String> {
    compare(table, "characters", letters)
}

/** Require every reader and voice to answer the same set of texts.
Keep empty replies. They cost one deletion per character or word. */
fn compare<T: Eq>(table: &str, unit: &str, split: impl Fn(&str) -> Vec<T>) -> Result<String, String> {
    let mut rows = table.lines();
    if rows.next() != Some("id\tbody\treader\ttext\ttranscription") {
        return Err("expected the five columns from recognize.sh".into());
    }
    let mut out = format!("id\tbody\treader\t{unit}\theard\tedits\n");
    let mut totals = BTreeMap::new();
    let mut offered = BTreeMap::new();
    for row in rows {
        let fields: Vec<_> = row.split('\t').collect();
        let [id, body, reader, text, got] = fields[..] else {
            return Err(format!("short or long transcript row {row}"));
        };
        let (target, got) = (split(text), split(got));
        if target.is_empty() || [id, body, reader].iter().any(|v| v.trim().is_empty()) {
            return Err(format!("missing identifier or text in {row}"));
        }
        if offered.insert(id, text).is_some_and(|old| old != text) {
            return Err(format!("different texts for item {id}"));
        }
        let (asked, returned, edits, seen) = totals.entry((body, reader)).or_insert((0usize, 0usize, 0usize, BTreeSet::new()));
        if !seen.insert(id) {
            return Err(format!("duplicate {id} for {body} and {reader}"));
        }
        let n = distance(&target, &got);
        *asked += target.len();
        *returned += got.len();
        *edits += n;
        writeln!(out, "{id}\t{body}\t{reader}\t{}\t{}\t{n}", target.len(), got.len()).unwrap();
    }
    if totals.is_empty() {
        return Err("no transcripts".into());
    }
    for ((body, reader), (asked, returned, edits, ids)) in totals {
        if ids.len() != offered.len() {
            return Err(format!("missing items for {body} and {reader}"));
        }
        writeln!(out, "all\t{body}\t{reader}\t{asked}\t{returned}\t{edits}").unwrap();
    }
    Ok(out)
}

pub(super) fn report(path: &str, unit: &str) -> Result<(), String> {
    let table = std::fs::read_to_string(path).map_err(|e| format!("{path}: {e}"))?;
    let rows = match unit {
        "characters" => count(&table)?,
        "words" => compare(&table, unit, words)?,
        _ => return Err(format!("unknown unit {unit}")),
    };
    print!("{rows}");
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::{compare, count, words};

    const HEADER: &str = "id\tbody\treader\ttext\ttranscription\n";

    #[test]
    fn count_script_changes_gaps_and_homophones_but_not_the_comma() {
        let t = "一\tA\tR\t外面，下雨了。\t外 面 下 语 了\n二\tA\tR\t我来了\t我来\n三\tA\tR\t啊！\t啊啊\n四\tA\tR\t走吧\t\n";
        let out = count(&format!("{HEADER}{t}")).unwrap();
        assert!(out.contains("一\tA\tR\t5\t5\t1\n"));
        assert!(out.ends_with("all\tA\tR\t11\t9\t5\n"));
    }

    #[test]
    fn a_whole_word_is_one_edit_in_english() {
        let t = "A\tW02\tR\tI’ll go, too.\tI'll go TWO\nB\tW02\tR\tNo!\t\n";
        let out = compare(&format!("{HEADER}{t}"), "words", words).unwrap();
        assert!(out.ends_with("all\tW02\tR\t4\t3\t2\n"));
    }

    #[test]
    fn compare_only_whole_responses_to_identical_prompts() {
        let first = format!("{HEADER}a\tA\tR\t我来了\t我来了\n");
        assert!(count(&(first.clone() + "a\tA\tR\t我来了\t\n")).is_err());
        assert!(count(&(first.clone() + "a\tB\tR\t你来了\t你来了\n")).is_err());
        assert!(count(&(first.clone() + "b\tB\tR\t你来了\t你来了\n")).is_err());
        assert!(count(&(first.clone() + "a\tB\tR\t我来了\t我来了\n")).is_ok());
        assert!(count(&(first + "b\tA\tR\t我来了\n")).is_err());
        assert!(count(HEADER).is_err());
    }
}
