/*
    A singer's body's level at each vowel, pitch and lung pressure it is asked, sung on the engine as vtl-stream sings
    a phrase (D2 of .claude/handoffs/trunk-voice-mechanical-tasks.md, approved by the owner on 16 November 2026: "a note's
    lung pressure from its loudness" -- computed on the engine itself, as it sings). Each tone asked is one phrase: its
    vowel held at its pitch, no flutter and no time constant on its pitch, its lung pressure stepped through the
    pressures asked, `tone` seconds each, a step two points at one time; each pressure's level the mean square of the
    last `measured` seconds of its step, in dB of full scale. Its body and its singer as vtl-stream takes them: the
    speaker file, anatomy=, the glottis's statics (s.NAME=VALUE), the engine's switches (acoustics=vocalwind, ...), the
    phones' language (lang=).
      vtl-level BODY.speaker ASKED.json version=2.4 oversampling=1 solver=envelope acoustics=vocalwind workers=1 \
                lookahead=4 mended=1 [anatomy=...] [s.rest_length=...] [lang=la]
    ASKED.json: {"tone": S, "measured": S, "tones": [{"vowel": IPA, "pitch": MIDI, "pressures": [DPA, ...]}, ...]}
    Answers on its standard output: {"levels": [[dB, ...], ...] (each tone's, by its pressures), "late": [s, ...],
    "near": [...], "refused": [...], "sung_s": S, "elapsed_s": S}. */
use musebots_vocaltract::stream::LiveVoice;
use musebots_vocaltract::v24;
use musebots_vocaltract::v24::speaker::Speaker as Speaker24;
use musebots_vocaltract::v24::tds::Solver;
use musebots_vocaltract::xml::Node;
use serde::Deserialize;
use std::time::Instant;

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Asked {
    tone: f64,
    measured: f64,
    tones: Vec<Tone>,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Tone {
    vowel: String,
    pitch: f64,
    pressures: Vec<f64>,
}

// (A parameter's key as the speaker file gives it: vtl-stream's.)
fn key(n: &Node) -> &str {
    n.attr("abbr").filter(|a| !a.is_empty()).or(n.attr("name")).unwrap_or("")
}

/*
    (Its body: as vtl-stream makes it -- the speaker, VocalTractLab's bugs mended or not, the anatomy laid.)

    (The glottis's statics by their keys in the speaker file's selected glottis, as vtl-stream takes them.)

    (Begun half a second on, each phrase's rules' pause before it within the lead.) */
fn main() {
    let t0 = Instant::now();
    let args: Vec<String> = std::env::args().skip(1).collect();
    if args.len() < 2 {
        eprintln!("vtl-level BODY.speaker ASKED.json version=2.4 oversampling=1 solver=envelope acoustics=vocalwind workers=1 lookahead=4 mended=1 [anatomy=...] [s.NAME=...] [lang=...]");
        std::process::exit(2)
    }
    let get = |k: &str| -> String {
        args.iter().find_map(|a| a.strip_prefix(&format!("{k}=")).map(str::to_string)).unwrap_or_else(|| {
            eprintln!("vtl-level: {k}= is asked for (none is assumed)");
            std::process::exit(2)
        })
    };
    let num = |k: &str| -> f64 { get(k).parse().unwrap_or_else(|_| panic!("{k}: not a number")) };
    if get("version") != "2.4" {
        eprintln!("vtl-level: version=2.4 (a 2.4 voice sings a phrase)");
        std::process::exit(2)
    }
    let asked: Asked = serde_json::from_str(&std::fs::read_to_string(&args[1]).expect("ASKED.json")).unwrap_or_else(|e| panic!("ASKED.json: {e}"));
    let (tone, measured) = (asked.tone, asked.measured);
    assert!(tone > 0.0 && measured > 0.0 && measured <= tone, "vtl-level: 0 < measured <= tone");
    let lang = args.iter().find_map(|a| a.strip_prefix("lang=")).unwrap_or("").to_string();
    let mended = num("mended") != 0.0;
    let mut speaker = Speaker24::read(&args[0]).unwrap_or_else(|e| panic!("{e}"));
    speaker.tract.mended = mended;
    speaker.glottis.mended = mended;
    let anatomy = args.iter().find_map(|a| a.strip_prefix("anatomy=")).unwrap_or("none");
    if let Some(x) = v24::anatomy::asked(anatomy).unwrap_or_else(|e| panic!("vtl-level: {e}")) {
        x.lay_on(&mut speaker);
    }
    let models = speaker.root.child("glottis_models").expect("glottis models");
    let selected = models.children.iter().find(|m| m.attr("selected").map(|s| s.trim() == "1").unwrap_or(false)).or_else(|| models.children.first()).expect("a glottis");
    let static_names: Vec<String> = selected.child("static_params").map(|p| p.children_named("param").map(|n| key(n).to_string()).collect()).unwrap_or_default();
    let solver = match get("solver").as_str() {
        "envelope" => Solver::Envelope,
        "tree" => Solver::Tree,
        other => panic!("vtl-level: solver={other}: envelope or tree"),
    };
    let (oversampling, workers, lookahead) = (num("oversampling") as usize, num("workers") as usize, num("lookahead") as usize);
    let mut voice = match v24::passive::PassiveModel::acoustics(&args) {
        Some(switches) => LiveVoice::new_vocalwind(speaker.tract, speaker.glottis, &switches, oversampling, solver, workers, lookahead),
        None => LiveVoice::new24(speaker.tract, speaker.glottis, oversampling, solver, workers, lookahead),
    };
    for a in &args {
        if let Some((name, v)) = a.strip_prefix("s.").and_then(|x| x.split_once('=')) {
            let j = static_names.iter().position(|x| x == name).unwrap_or_else(|| panic!("vtl-level: no static {name} ({})", static_names.join(", ")));
            assert!(voice.set_static(j, Some(v.parse().unwrap_or_else(|_| panic!("s.{name}: not a number")))), "vtl-level: s.{name} refused");
        }
    }
    let rate = 48000.0;
    let (mut sound, mut clock) = (Vec::<f32>::new(), 0.0f64);
    let (mut levels, mut late, mut near, mut refused) = (Vec::new(), Vec::new(), Vec::<String>::new(), Vec::<String>::new());
    for t in &asked.tones {
        let (vowel, pitch, pressures) = (t.vowel.as_str(), t.pitch, &t.pressures);
        let names = match musebots_vocaltract::phones::phones_in(vowel, &lang) {
            Some((s, nearest)) => {
                if nearest && !near.iter().any(|x| x == vowel) {
                    near.push(vowel.to_string());
                }
                s
            }
            None => {
                refused.push(vowel.to_string());
                levels.push(vec![f64::NAN; pressures.len()]);
                late.push(0.0);
                continue;
            }
        };
        let length = tone * pressures.len() as f64;
        let phones: Vec<(String, f64, u8)> = names.iter().map(|n| (n.to_string(), length / names.len() as f64, 1)).collect();
        let line: Vec<(f64, f64)> = pressures.iter().enumerate().flat_map(|(k, &p)| [(k as f64 * tone, p), ((k + 1) as f64 * tone, p)]).collect();
        let hz = 440.0 * 2f64.powf((pitch - 69.0) / 12.0);
        let at = clock + 0.5;
        let (_, _, was) = voice.sing(at, &phones, &[(0.0, hz)], &line, 0.0, Some(0.0)).unwrap_or_else(|e| panic!("vtl-level: {e}"));
        late.push(was);
        let until = at + length + 0.25;
        while clock < until {
            let n = 2400;
            sound.extend(voice.pull(n));
            clock += n as f64 / rate;
        }
        levels.push(
            (0..pressures.len())
                .map(|k| {
                    let (a, b) = (((at + (k + 1) as f64 * tone - measured) * rate) as usize, ((at + (k + 1) as f64 * tone) * rate) as usize);
                    let ms = sound[a..b].iter().map(|x| (*x as f64).powi(2)).sum::<f64>() / (b - a) as f64;
                    10.0 * ms.max(1e-30).log10()
                })
                .collect(),
        );
    }
    let list = |v: &[String]| format!("[{}]", v.iter().map(|s| format!("\"{}\"", s.replace('"', "\\\""))).collect::<Vec<_>>().join(","));
    let numbers = |v: &[f64]| format!("[{}]", v.iter().map(|x| if x.is_finite() { format!("{x:.4}") } else { "null".into() }).collect::<Vec<_>>().join(","));
    println!(
        "{{\"levels\":[{}],\"late\":{},\"near\":{},\"refused\":{},\"sung_s\":{:.3},\"elapsed_s\":{:.3}}}",
        levels.iter().map(|l| numbers(l)).collect::<Vec<_>>().join(","),
        numbers(&late),
        list(&near),
        list(&refused),
        clock,
        t0.elapsed().as_secs_f64()
    );
}
