/*
    A singer's body weighed from speakers (src/blend.rs, voices/speakers.json), for the tools that start a voice from a
    speaker file -- the Studio page's voice (live.mjs), vtl-stream, vtl-sing, vtl-say -- each answer one JSON line:
      vtl-blend list                              the speakers there are: each its id, what it is, its source and licence
      vtl-blend write <out.speaker> JD2=0.3,W02=0.7 [language=en] [clarity=0] [performer=bdl]
                                                  the speakers weighed as asked (in proportion), as a speaker file; with a
                                                  language, its measured vowels made where measured speakers of it put them
                                                  (languages/vowel-places.json), spread apart by the clarity (0, as measured;
                                                  src/blend.rs Sung), and the shapes made from the speakers' spaces said;
                                                  of a language with recorded speakers, the performer's sounds, else each
                                                  speaker's nearest its size (src/resonances.rs), said too
      vtl-blend write ... language=la chart=phrase|all
                                                  prepare missing consonants in vtl-stream (the page) or put the
                                                  whole chart in the file (the native default)
      vtl-blend write ... singer=bass:0.31,0.77,0.4
                                                  with a chorister of a voice type drawn on the body (src/singers.rs, its
                                                  tract's, its folds' and its height's quantiles -- the height's, where
                                                  left out, its middle --, within the narrowest reach of the speakers
                                                  weighed): its thirteen measures, as vtl-stream's anatomy=singer,...
                                                  takes them, and its glottis's rest length and F0; its folds moved by
                                                  the air given its size (masses: its file's triangular glottis, as
                                                  vtl-stream masses= reads them); its height, tract and folds said
      vtl-blend write ... singer=bass:0.31,0.77,0.4:height=190,folds=22
                                                  any of its height (cm), its tract's length and its folds' (mm) given
                                                  in place of its draw, the rest drawn given them (singers::Given), each
                                                  held within its type's measured span and said
    The synthesis home is MUSEBOTS_SYNTHESIS_HOME's, else the user's (blend::synthesis_home). */
use musebots_vocaltract::blend::{self, mouths, Sung, Voices};
use musebots_vocaltract::corpora::Performer;
use musebots_vocaltract::resonances;
use musebots_vocaltract::singers;
use musebots_vocaltract::v24::masses::NAMES;
use musebots_vocaltract::v24::speaker::Speaker;
use serde_json::json;
use std::collections::BTreeMap;

/*
    (A chorister drawn on the body: `singer=TYPE:Q1,Q2[,Q3][:height=CM,tract=MM,folds=MM]`.)

    (Within the narrowest reach of the speakers it is weighed from, in the language it sings.)

    (Its folds moved by the air, where the body has them: the file's masses given its size, written into
    its file, src/singers.rs masses_statics.) */
fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let fail = |e: String| -> ! {
        println!("{}", json!({ "error": e }));
        std::process::exit(1)
    };
    let voices = Voices::read(&blend::voices_file()).unwrap_or_else(|e| fail(e));
    match args.iter().map(String::as_str).collect::<Vec<_>>()[..] {
        ["list"] => {
            let speakers: Vec<_> = voices.speakers.iter().map(|(id, s)| json!({ "id": id, "described": s.described, "source": s.source, "licence": s.licence })).collect();
            println!("{}", json!({ "speakers": speakers }));
        }
        ["write", out, asked, ref options @ ..] => {
            let (text, description) = prepare(&voices, out, asked, options).unwrap_or_else(|e| fail(e));
            std::fs::write(out, text).unwrap_or_else(|e| fail(format!("{out}: {e}")));
            println!("{description}");
        }
        ["found", id, language] => {
            let found = keep(&voices, id, language).unwrap_or_else(|e| fail(e));
            println!("{found}");
        }
        _ => fail("usage: vtl-blend list | found <id> <tag> | write <out.speaker> <id=weight,...> [language=<tag>] [chart=all|phrase] [clarity=<0..>] [performer=<name[:share],...>] [singer=<type>:<q1>,<q2>[,<q3>][:height=<cm>,tract=<mm>,folds=<mm>]]".into()),
    }
}

/** A speaker's shapes for a measured language's sounds sought where it has none, begun from those it has (blend/mouths.rs), and
kept in its file under the variety's name. */
fn keep(voices: &Voices, id: &str, language: &str) -> Result<serde_json::Value, String> {
    let variety = resonances::variety(language).ok_or_else(|| format!("{language}: no variety whose sounds are measured"))?;
    let sung = Sung { language: variety.to_string(), ..Sung::default() };
    let (_, made) = voices.prepare(&blend::synthesis_home(), &format!("{id}=1"), Some(&sung), false)?;
    let mouths = made.mouths.get(id).filter(|m| !m.is_empty()).ok_or_else(|| format!("{variety}: no measured sounds"))?;
    let mut kept = mouths::read(id)?;
    kept.varieties.insert(variety.to_string(), mouths.clone());
    let file = mouths::file(id);
    std::fs::write(&file, mouths::written(&kept)).map_err(|e| format!("{file}: {e}"))?;
    let cents: BTreeMap<_, _> = mouths.iter().map(|(name, m)| (name, m.cents.iter().map(|c| c.round()).collect::<Vec<_>>())).collect();
    Ok(json!({ "file": file, "variety": variety, "performer": made.performers.get(id).map(|p| p.to_string()), "cents": cents }))
}

/** Prepare the exact bytes and report used by the command. */
fn prepare(voices: &Voices, out: &str, asked: &str, options: &[&str]) -> Result<(String, serde_json::Value), String> {
    let weights = blend::weights(asked)?;
    let option = |key: &str| options.iter().find_map(|a| a.strip_prefix(&format!("{key}=")));
    if let Some(o) = options.iter().find(|a| !["language=", "clarity=", "performer=", "singer=", "chart="].iter().any(|k| a.starts_with(k))) {
        return Err(format!("{o}: not language=, clarity=, performer=, singer= or chart="));
    }
    let streaming = match option("chart") {
        None => cfg!(target_family = "wasm"),
        Some("all") => false,
        Some("phrase") if option("language").is_some() => true,
        _ => return Err("chart=all or chart=phrase with language=".into()),
    };
    let sung = option("language").map(|language| Ok::<_, String>(Sung {
        language: language.to_string(),
        clarity: option("clarity").map(|c| c.parse().map_err(|_| format!("clarity={c}: not a number"))).transpose()?.unwrap_or(0.0),
        performer: option("performer").map(Performer::read).transpose()?.unwrap_or_default(),
    })).transpose()?;
    let home = blend::synthesis_home();
    #[cfg(not(target_arch = "wasm32"))]
    let prepared = blend::prepared::body(voices, &home, asked, sung.as_ref(), streaming);
    #[cfg(target_arch = "wasm32")]
    let prepared = voices.prepare(&home, asked, sung.as_ref(), streaming);
    let (mut text, made) = prepared?;
    let body = Speaker::parse(&text).map_err(|e| format!("the blend does not read back: {e}"))?;
    let singer = option("singer").map(|asked| {
        let mut parts = asked.splitn(3, ':');
        let (voice_type, q) = match (parts.next(), parts.next()) {
            (Some(t), Some(q)) => (t, q),
            _ => return Err(format!("singer={asked}: TYPE:Q1,Q2[,Q3][:height=CM,tract=MM,folds=MM]")),
        };
        let given = parts.next().map(|g| singers::Given::parse(g).map_err(|e| format!("singer={asked}: {e}"))).transpose()?.unwrap_or_default();
        let q: Vec<f64> = q.split(',').map(|x| x.trim().parse().map_err(|_| format!("singer={asked}: {x} is not a number"))).collect::<Result<_, _>>()?;
        let quantiles = match q[..] {
            [a, b] => [a, b, singers::MIDDLE],
            [a, b, c] => [a, b, c],
            _ => return Err(format!("singer={asked}: two or three quantiles, its tract's, its folds' and its height's")),
        };
        let reach = singers::bodies().reach_of(option("language").unwrap_or(""), weights.iter().filter(|(_, w)| *w > 0.0).map(|(id, _)| id.as_str()));
        let (root, c, statics) = singers::bodies().laid_on(&body, voice_type, quantiles, &given, reach)?;
        let masses = statics.map(|statics| json!({ "size": c.masses, "statics": NAMES.iter().zip(statics).map(|(n, v)| (n.to_string(), json!(v))).collect::<serde_json::Map<_, _>>() }));
        text = blend::write(&root);
        let given = json!({ "height_cm": given.height_cm, "tract_mm": given.tract_mm, "folds_mm": given.folds_mm });
        Ok::<_, String>(json!({ "type": voice_type, "quantiles": quantiles, "given": given, "reach": [reach.0, reach.1], "pharynx_measured": c.pharynx_measured, "pharynx": c.pharynx, "tract": c.tract, "folds": c.folds, "height_cm": c.height_cm, "tract_mm": c.tract_mm, "folds_mm": c.folds_mm, "held": c.held, "anatomy": c.measured(), "statics": { "rest_length": c.rest_length, "rest_f0": c.rest_f0 }, "masses": masses }))
    }).transpose()?;
    let total: f64 = weights.iter().map(|(_, w)| w).sum();
    let weights: serde_json::Map<String, serde_json::Value> = weights.into_iter().map(|(id, w)| (id, json!(w / total))).collect();
    let sung = sung.map(|g| json!({ "language": g.language, "clarity": g.clarity, "shapes": made.sung, "by_nearest": made.by_nearest, "performers": made.performers.iter().map(|(id, p)| (id.clone(), json!(p.to_string()))).collect::<serde_json::Map<_, _>>(), "not_said": made.not_said }));
    Ok((text, json!({ "file": out, "weights": weights, "sung": sung, "made": made.lacking, "missed": made.missed, "singer": singer })))
}
