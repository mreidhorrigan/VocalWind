/*
    Children as speakers (src/children.rs; voices/speakers.json: an entry with a `child`), each answer one JSON line:
      vtl-child list                 the children there are: each its id, sex, years and what it is made from
      vtl-child fit <id> [VOWELS]    its vowels tuned on the engine (minutes): what voices/children/<id>.json keeps,
                                     written to standard output, its progress to standard error; with vowels named
                                     (a,i,...), those alone -- a trial, not to keep
      vtl-child write <id> <out>     its speaker file made from its kept vowels (seconds)
      vtl-child ensure               every child's file in the synthesis folder, made where it is missing or was made
                                     from other than what stands now; each one's state said (made, stands, or why not)
      vtl-child folds <years> <male|female> <speaker>   that speaker's folds at an age, as vtl-stream's anatomy=age lays them
    The synthesis home is MUSEBOTS_SYNTHESIS_HOME's, else the user's (blend::synthesis_home). */
use musebots_vocaltract::blend::{self, Voices};
use musebots_vocaltract::children;
use musebots_vocaltract::v24::speaker::Speaker;
use serde_json::json;

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let fail = |e: String| -> ! {
        println!("{}", json!({ "error": e }));
        std::process::exit(1)
    };
    let voices = Voices::read(&blend::voices_file()).unwrap_or_else(|e| fail(e));
    let home = blend::synthesis_home();
    match args.iter().map(String::as_str).collect::<Vec<_>>()[..] {
        ["list"] => {
            let made: Vec<_> = voices.speakers.iter().filter_map(|(id, s)| s.child.as_ref().map(|c| json!({ "id": id, "sex": c.sex, "years": c.years, "from": c.from, "described": s.described }))).collect();
            println!("{}", json!({ "children": made }));
        }
        ["fit", id, ref only @ ..] => {
            let only: Vec<String> = only.iter().flat_map(|names| names.split(',')).map(str::to_string).collect();
            let fitted = children::fit(&voices, &home, id, &only).unwrap_or_else(|e| fail(e));
            println!("{}", serde_json::to_string_pretty(&fitted).unwrap_or_else(|e| fail(e.to_string())));
        }
        ["write", id, out] => {
            let (text, fitted) = children::fitted(&voices, id).unwrap_or_else(|e| fail(e));
            let stamp = children::stamp(&voices, &home, id, &text).unwrap_or_else(|e| fail(e));
            let made = children::write(&voices, &home, id, &fitted, &stamp).unwrap_or_else(|e| fail(e));
            Speaker::parse(&made).unwrap_or_else(|e| fail(format!("{id} does not read back: {e}")));
            std::fs::write(out, made).unwrap_or_else(|e| fail(format!("{out}: {e}")));
            println!("{}", json!({ "file": out, "id": id, "made": stamp }));
        }
        ["ensure"] => {
            let said: Vec<_> = children::ensure(&voices, &home).iter().map(|(id, state)| json!({ "id": id, "file": state })).collect();
            println!("{}", json!({ "children": said }));
        }
        ["folds", years, sex, speaker] if sex == "male" || sex == "female" => {
            let years: f64 = years.parse().unwrap_or_else(|_| fail(format!("{years}: years?")));
            let own = Speaker::read(&voices.file(&home, speaker).unwrap_or_else(|e| fail(e))).unwrap_or_else(|e| fail(e));
            let own = children::folds_of(&own.glottis);
            println!("{}", json!({ "own": own, "at": children::folds_at(years, sex == "male", &own) }));
        }
        _ => fail("usage: vtl-child list | fit <id> | write <id> <out.speaker> | ensure | folds <years> <male|female> <speaker>".into()),
    }
}
