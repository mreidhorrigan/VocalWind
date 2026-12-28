/*
    The International Phonetic Alphabet's chart asked of a voice, and what became of each of its letters (src/chart.rs,
    languages/ipa-chart.json; research/VOCALWIND_LANGUAGES.md, "The IPA's chart").
      vtl-chart asked                       what the reader makes of each letter and mark: its phones, or the nearest, or none
      vtl-chart say <body's .speaker> <language> kept=<folder> [threads=<so many>] [minutes=<at most>] [only=<letters, a comma between>]
                [the settings vtl-say reads a document by, key=value]
                                            each saying's sound and what the mouth did, kept in the folder and gone on from there by
                                            the same command where its minutes came first
      vtl-chart map <name>=<folder> ...     the voices whose sayings those folders keep laid out in the chart's rows and columns, each
                                            letter signed for each voice as said, partly, or not, and why, in Markdown
                                            (src/chart/map.rs) */
use musebots_vocaltract::chart::map::{map, Charted};
use musebots_vocaltract::chart::{chart, read_as, said, Asked};
use musebots_vocaltract::pieces::{Work, GOES_ON, MORE_TO_DO};
use musebots_vocaltract::v24::voice::{asked, number, Voice};

fn fail(e: impl std::fmt::Display) -> ! {
    eprintln!("vtl-chart: {e}");
    std::process::exit(GOES_ON + 1)
}

/// What the reader makes of each letter and each marked one, a line each.
fn read() {
    let line = |ipa: &str, what: &str| {
        let read = match read_as(ipa) {
            Some((phones, false)) => phones.join(" "),
            Some((phones, true)) => format!("(nearest: {})", phones.join(" ")),
            None => "not read".into(),
        };
        println!("{ipa}\t{what}\t{read}");
    };
    let chart = chart();
    chart.letters.iter().for_each(|l| line(&l.ipa, l.manner.as_deref().unwrap_or("vowel")));
    chart.marks.iter().flat_map(|m| m.on.iter().map(move |on| (m, on))).for_each(|(m, on)| line(&on.ipa, &m.means));
}

fn say(body: &str, language: &str, args: &[String]) -> Result<(), String> {
    let (voice, settings) = Voice::reader(body, args)?;
    let only: Option<Vec<&str>> = asked(args, "only").map(|letters| letters.split(',').collect());
    let among = |a: &Asked| only.as_ref().is_none_or(|some| some.contains(&a.ipa.as_str()));
    let all = said(&voice, &settings, number(args, "tail")?, language, &Work::asked(args)?, &among)?;
    for s in &all {
        match (&s.refused, &s.did) {
            (Some(why), _) => println!("{}\t{}\trefused: {why}", s.ipa, s.written),
            (_, Some(did)) => println!("{}\t{}\t{}{}\t{}", s.ipa, s.written, s.phones.join(" "), if s.nearest { " (nearest)" } else { "" }, serde_json::to_string(did).map_err(|e| e.to_string())?),
            _ => {}
        }
    }
    Ok(())
}

fn lay_out(voices: &[&str]) -> Result<(), String> {
    let one = |asked: &&str| asked.split_once('=').ok_or_else(|| format!("{asked}: not <name>=<folder>")).and_then(|(name, folder)| Charted::read(name, folder.as_ref()));
    println!("{}", map(&voices.iter().map(one).collect::<Result<Vec<_>, _>>()?));
    Ok(())
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let done = match args.iter().map(String::as_str).collect::<Vec<_>>()[..] {
        ["asked"] => {
            read();
            Ok(())
        }
        ["say", body, language, ..] => say(body, language, &args),
        ["map", ref voices @ ..] if !voices.is_empty() => lay_out(voices),
        _ => fail("vtl-chart asked | say <body> <language> kept=<folder> [key=value ...] | map <name>=<folder> ..."),
    };
    match done {
        Err(e) if e == MORE_TO_DO => std::process::exit(GOES_ON),
        Err(e) => fail(e),
        Ok(()) => {}
    }
}
