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
use musebots_vocaltract::blend::{self, Sung, Voices};
use musebots_vocaltract::corpora::Performer;
use musebots_vocaltract::singers;
use musebots_vocaltract::v24::anatomy;
use musebots_vocaltract::v24::glottis::{REST_F0, REST_LENGTH};
use musebots_vocaltract::v24::masses::NAMES;
use musebots_vocaltract::v24::speaker::{set_triangular_statics, Speaker};
use serde_json::json;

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
            let weights = blend::weights(asked).unwrap_or_else(|e| fail(e));
            let option = |key: &str| options.iter().find_map(|a| a.strip_prefix(&format!("{key}=")));
            if let Some(o) = options.iter().find(|a| !["language=", "clarity=", "performer=", "singer=", "chart="].iter().any(|k| a.starts_with(k))) {
                fail(format!("{o}: not language=, clarity=, performer=, singer= or chart="));
            }
            let streaming = match option("chart") {
                None => cfg!(target_family = "wasm"),
                Some("all") => false,
                Some("phrase") if option("language").is_some() => true,
                _ => fail("chart=all or chart=phrase with language=".into()),
            };
            let sung = option("language").map(|language| Sung {
                language: language.to_string(),
                clarity: option("clarity").map(|c| c.parse().unwrap_or_else(|_| fail(format!("clarity={c}: not a number")))).unwrap_or(0.0),
                performer: option("performer").map(|p| Performer::read(p).unwrap_or_else(|e| fail(e))).unwrap_or_default(),
            });
            let home = blend::synthesis_home();
            #[cfg(not(target_arch = "wasm32"))]
            let prepared = blend::prepared::body(&voices, &home, asked, sung.as_ref(), streaming);
            #[cfg(target_arch = "wasm32")]
            let prepared = voices.prepare(&home, asked, sung.as_ref(), streaming);
            let (mut text, made) = prepared.unwrap_or_else(|e| fail(e));
            let body = Speaker::parse(&text).unwrap_or_else(|e| fail(format!("the blend does not read back: {e}")));
            let singer = option("singer").map(|asked| {
                let mut parts = asked.splitn(3, ':');
                let (voice_type, q) = match (parts.next(), parts.next()) {
                    (Some(t), Some(q)) => (t, q),
                    _ => fail(format!("singer={asked}: TYPE:Q1,Q2[,Q3][:height=CM,tract=MM,folds=MM]")),
                };
                let given = parts.next().map(|g| singers::Given::parse(g).unwrap_or_else(|e| fail(format!("singer={asked}: {e}")))).unwrap_or_default();
                let q: Vec<f64> = q.split(',').map(|x| x.trim().parse().unwrap_or_else(|_| fail(format!("singer={asked}: {x} is not a number")))).collect();
                let quantiles = match q[..] {
                    [a, b] => [a, b, singers::MIDDLE],
                    [a, b, c] => [a, b, c],
                    _ => fail(format!("singer={asked}: two or three quantiles, its tract's, its folds' and its height's")),
                };
                let s = |k: usize| body.glottis.statics[k].x;
                let reach = singers::bodies().reach_of(option("language").unwrap_or(""), weights.iter().filter(|(_, w)| *w > 0.0).map(|(id, _)| id.as_str()));
                let c = singers::bodies().cast(voice_type, quantiles, &given, &anatomy::of(&body.tract), s(REST_LENGTH), s(REST_F0), reach).unwrap_or_else(|e| fail(e));
                let measures: Vec<String> = c.measures.iter().map(|x| x.to_string()).collect();
                let masses = body.triangular.as_ref().map(|t| {
                    let statics = singers::bodies().masses_statics(&t.masses.statics, c.masses);
                    let mut root = body.root.clone();
                    set_triangular_statics(&mut root, &statics).unwrap_or_else(|e| fail(format!("its masses: {e}")));
                    text = blend::write(&root);
                    json!({ "size": c.masses, "statics": NAMES.iter().zip(statics).map(|(n, v)| (n.to_string(), json!(v))).collect::<serde_json::Map<_, _>>() })
                });
                let given = json!({ "height_cm": given.height_cm, "tract_mm": given.tract_mm, "folds_mm": given.folds_mm });
                json!({ "type": voice_type, "quantiles": quantiles, "given": given, "reach": [reach.0, reach.1], "pharynx_measured": c.pharynx_measured, "pharynx": c.pharynx, "tract": c.tract, "folds": c.folds, "height_cm": c.height_cm, "tract_mm": c.tract_mm, "folds_mm": c.folds_mm, "held": c.held, "anatomy": measures.join(","), "statics": { "rest_length": c.rest_length, "rest_f0": c.rest_f0 }, "masses": masses })
            });
            std::fs::write(out, text).unwrap_or_else(|e| fail(format!("{out}: {e}")));
            let total: f64 = weights.iter().map(|(_, w)| w).sum();
            let weights: serde_json::Map<String, serde_json::Value> = weights.into_iter().map(|(id, w)| (id, json!(w / total))).collect();
            let sung = sung.map(|g| json!({ "language": g.language, "clarity": g.clarity, "shapes": made.sung, "by_nearest": made.by_nearest, "performers": made.performers.iter().map(|(id, p)| (id.clone(), json!(p.to_string()))).collect::<serde_json::Map<_, _>>(), "not_said": made.not_said }));
            println!("{}", json!({ "file": out, "weights": weights, "sung": sung, "made": made.lacking, "missed": made.missed, "singer": singer }));
        }
        _ => fail("usage: vtl-blend list | write <out.speaker> <id=weight,...> [language=<tag>] [chart=all|phrase] [clarity=<0..>] [performer=<name[:share],...>] [singer=<type>:<q1>,<q2>[,<q3>][:height=<cm>,tract=<mm>,folds=<mm>]]".into()),
    }
}
