/*
    The International Phonetic Alphabet's chart asked of a voice, and what became of each of its letters (src/chart.rs,
    languages/ipa-chart.json; research/VOCALWIND_LANGUAGES.md, "The IPA's chart").
      vtl-chart asked                       what the reader makes of each letter and mark: its phones, or the nearest, or none
      vtl-chart say <body's .speaker> <language> kept=<folder> [threads=<so many>] [minutes=<at most>] [only=<letters, a comma between>]
                [the settings vtl-say reads a document by, key=value]
                                            each saying's sound and what the mouth did, kept in the folder and gone on from there by
                                            the same command where its minutes came first
      vtl-chart line <body's .speaker> <document> [the settings, key=value]
                                            every consonant of a document as that voice says it, a line each: when, what its noise was made
                                            by, how strongly and how near the teeth, how long it was shut, how wide the mouth came to stand between it and a
                                            consonant after it, and what went otherwise than its letter asks
      vtl-chart mechanisms                  how each consonant's sound is made, in words, by its place and manner
      vtl-chart held <body's .speaker> [the settings, key=value]
                                            every shape that voice has of a hiss, held still and blown: what makes its noise, how strongly, how
                                            near the teeth, and whether that is its own way of making it
      vtl-chart map <name>=<folder> ...     the voices whose sayings those folders keep laid out in the chart's rows and columns, each
                                            letter signed for each voice as said, partly, or not, and why, in Markdown
                                            (src/chart/map.rs) */
use musebots_vocaltract::chart::map::{map, Charted};
use musebots_vocaltract::chart::{chart, consonants, hisses_held, read_as, said, Asked, Class};
use musebots_vocaltract::hisses::lay_passages;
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

/// Every consonant of a document as a voice says it, and what of it is not as its letter asks.
fn line(body: &str, document: &str, args: &[String]) -> Result<(), String> {
    let (voice, settings) = Voice::reader(body, args)?;
    println!("phone\tbegins_s\tends_s\tby\tdpa\tnext_dpa\ton_teeth\tbehind_teeth_cm\tshut_s\topens_cm2_s\tparts_cm2\tastray");
    for told in consonants(&voice, &settings, number(args, "tail")?, document)? {
        let hiss = told.did.hiss.map_or_else(|| "-\t-\t-\t-\t-".into(), |h| format!("{:?}\t{:.1}\t{:.1}\t{:.2}\t{}", h.by, h.dpa, h.next_dpa, h.on_teeth, h.behind_teeth_cm.map_or_else(|| "-".into(), |cm| format!("{cm:.2}"))));
        let shut: f64 = told.did.shut_s.iter().sum();
        let [opens, parts] = [told.did.opens_cm2_s, told.did.parts_cm2].map(|read| read.map_or_else(|| "-".into(), |x| format!("{x:.3}")));
        println!("{}\t{:.3}\t{:.3}\t{hiss}\t{shut:.3}\t{opens}\t{parts}\t{}", told.sound.phone, told.sound.begin_s, told.sound.end_s, told.astray.iter().map(|a| a.told()).collect::<Vec<_>>().join("; "));
    }
    Ok(())
}

/// How each consonant's sound is made, a line each.
fn mechanisms() {
    let chart = chart();
    chart.letters.iter().filter(|l| l.class == Class::Consonant).filter_map(|l| Some((l, chart.mechanism(l)?))).for_each(|(l, how)| println!("{}\t{how}", l.ipa));
}

fn lay_out(voices: &[&str]) -> Result<(), String> {
    let one = |asked: &&str| asked.split_once('=').ok_or_else(|| format!("{asked}: not <name>=<folder>")).and_then(|(name, folder)| Charted::read(name, folder.as_ref()));
    println!("{}", map(&voices.iter().map(one).collect::<Result<Vec<_>, _>>()?));
    Ok(())
}

/// Whether each of a voice's hisses keeps its own way of making its noise, held still, a line a shape; its mouth as VocalWind has it, whatever folds the settings ask for.
fn held(body: &str, args: &[String]) -> Result<(), String> {
    let mut tract = Voice::asked(body, args)?.speaker.tract;
    lay_passages(&mut tract)?;
    for h in hisses_held(&tract) {
        let made = h.hiss.map_or("no noise".to_string(), |did| format!("{:?}\t{:.0} dPa\t{:.0} dB over any other\t{:.2} on the teeth\t{}\t{:.2} of the breath left", did.by, did.dpa, h.over_others_db, did.on_teeth, did.behind_teeth_cm.map_or("-".into(), |cm| format!("{cm:+.2} cm behind them")), h.left));
        println!("{}\t{}\t{}\t{made}", if h.its_own { "its own" } else { "LOST" }, h.letter, h.shape);
    }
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
        ["line", body, document, ..] => line(body, document, &args),
        ["held", body, ..] => held(body, &args),
        ["mechanisms"] => {
            mechanisms();
            Ok(())
        }
        ["map", ref voices @ ..] if !voices.is_empty() => lay_out(voices),
        _ => fail("vtl-chart asked | say <body> <language> kept=<folder> [key=value ...] | line <body> <document> [key=value ...] | mechanisms | held <body> [key=value ...] | map <name>=<folder> ..."),
    };
    match done {
        Err(e) if e == MORE_TO_DO => std::process::exit(GOES_ON),
        Err(e) => fail(e),
        Ok(()) => {}
    }
}
