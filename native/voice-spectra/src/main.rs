/*
    The command line of the voice's tract in frequency (src/lib.rs says what it answers):
      voice-spectra speaker=JD2 [vowels=a,i,u] [variant=LABEL:CHANGE;CHANGE...]... [from=50] [to=24000] [step=10]
                    [losses=fitted] [stepping=continuous|stepped]
    A speaker is a file in the synthesis folder's vocaltractlab-2.4/ by its name, or a path. The answer is JSON on
    standard output. */
use musebots_vocaltract::blend::synthesis_home;
use musebots_voice_spectra::answer;

/// The exit status of a command asked wrongly.
const USAGE_STATUS: i32 = 2;

fn speaker_path(name: &str) -> String {
    if name.contains('/') || name.ends_with(".speaker") {
        name.to_string()
    } else {
        format!("{}/vocaltractlab-2.4/{name}.speaker", synthesis_home())
    }
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let name = args.iter().find_map(|a| a.strip_prefix("speaker=")).unwrap_or_default().to_string();
    if name.is_empty() {
        eprintln!("usage: voice-spectra speaker=JD2 [vowels=a,i,u] [variant=LABEL:CHANGE;...]... [from=50] [to=24000] [step=10]");
        std::process::exit(USAGE_STATUS);
    }
    let path = speaker_path(&name);
    let text = std::fs::read_to_string(&path).unwrap_or_else(|e| panic!("{path}: {e}"));
    match answer(&name, &text, &args) {
        Ok(json) => println!("{json}"),
        Err(e) => panic!("{e}"),
    }
}
