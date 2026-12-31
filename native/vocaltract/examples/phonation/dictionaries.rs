/*! Read a page of prompts through one eSpeak dictionary and our
SSML reader. Only counts and pronunciations leave the reader.
A digraph which expands into two phones contributes two rows. */
use musebots_vocaltract::{espeak, phones::phones_in, recorded, ssml};
use std::{
    collections::BTreeMap,
    io::{self, BufRead},
};

pub fn inspect(language: &str) -> Result<(), String> {
    if language.is_empty() || !language.chars().all(|c| c.is_ascii_alphanumeric() || matches!(c, '-' | '_')) {
        return Err("give an installed eSpeak dictionary name".into());
    }
    espeak::events(&recorded::document("", language), language)?;
    let settings = recorded::phones_alone();
    let mut lines = 0;
    let mut affected = 0;
    let mut count = 0;
    let mut missing = 0;
    let mut table = BTreeMap::new();
    for line in io::stdin().lock().lines() {
        let line = line.map_err(|e| e.to_string())?;
        if line.trim().is_empty() {
            continue;
        }
        lines += 1;
        let read = ssml::read(&recorded::document(&line, language), &settings).map_err(|e| format!("{language} prompt {lines}: {e}"))?;
        let mut absent = false;
        for p in read.phones.iter().filter(|p| !p.ipa.is_empty()) {
            let name = p.ipa.trim_start_matches(['ˈ', 'ˌ']);
            let method = if p.sampa.is_empty() {
                absent = true;
                missing += 1;
                "absent"
            } else {
                match phones_in(&p.ipa, language) {
                    Some((_, true)) => "nearest",
                    Some(_) => "mapped",
                    None => "prefix",
                }
            };
            count += 1;
            let key = (method, name.to_owned(), p.sampa.clone());
            *table.entry(key).or_insert(0usize) += 1;
        }
        affected += usize::from(absent);
    }
    if lines == 0 || count == 0 {
        return Err("no spoken prompts".into());
    }
    println!("counts\t{language}\t{lines}\t{affected}\t{count}\t{missing}");
    for ((method, name, phone), n) in table {
        println!("{method}\t{language}\t{name}\t{phone}\t{n}");
    }
    Ok(())
}
