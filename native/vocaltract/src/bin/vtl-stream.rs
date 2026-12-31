/*
    The voice played live (src/stream.rs), driven over its standard input a line at a time, each answered with one JSON
    line on its standard output: `set key=value ...` (vowel, vowel2, blend, pitch, pressure, glottis, tau, ramp,
    vibrato_hz, vibrato_cents, sounding 0|1, pitch_ratio and pressure_ratio (multipliers of glottal drive
    for both set and sing, one by default); t.NAME and g.NAME, a tract or glottis parameter by its speaker-file name, a
    number or none; s.NAME, a static parameter of the glottis; jitter_share, the folds' jitter as a share of the pitch
    they sound, percent a hertz, or none) answered with the controls and the targets they give -- a shape chosen (vowel, vowel2, blend; glottis)
    lets go of the parameters set by themselves; vowel and vowel2 also take a vowel by its IPA, `[æ]`, said in `language`
    (a BCP 47 tag, or none) at `clarity` (0 to the most measured), and place and place2 a place on the IPA chart,
    `row,column,rounding[,rhotic]` (src/vowel_space.rs): the speaker's own shape where the reader says the vowel with one,
    else the shape its vowel space has there -- 2.4's, sounded once at start on its own thread so the sound never waits
    (the answer's `vowels`: where the space stands, what each was said with, why one was refused; the chart, its letters
    and the language's, first and as the language or clarity changes); `pull N` answered with what is heard now (the pharynx's and mouth's
    sections, 40 or 50, F0, pressure; the pace it was made at by the clock on the wall, and its capacity -- the times real
    time its acoustics' thread could make, counted on that thread, src/counters.rs; its steps a sample; what it last read
    of itself, src/stream.rs Reading, and the steps it asks for where they are its own; how many times its model has gone
    unstable and been started again from rest, and the last time, in s of its sound; the share of its steps since the last
    pull in which its folds stood apart, `open`) and then N samples, 32-bit floats,
    at its rate. It first says its rate, the speaker's shapes, glottal shapes and parameters (as its file describes them)
    and the controls it begins with. VocalTractLab 2.4 (48 kHz, stepped `oversampling` times a sample
    -- held, or, `adapt=1`, beginning there and then as many as its reading of itself allows -- each step's system solved
    in 2.4's order or the tube's own, `solver`: research/VOCAL_TRACT_REALTIME_PLAN.md, 1, 3 and 4), as asked; 2.4's with
    acoustics=vocalwind, the passive core with its fitted wall-loss law (VocalWind 4.0, step 1 of 4), or acoustics=vocalfork,
    the same core with 2.4's loss laws (VocalFork 3.0: PassiveModel::acoustics), its switches as vtl-sing and vtl-say take
    them -- losses=, trachea=, cores=, ... -- stepped as its physics asks, or `oversampling` if more, held: adapt=0). A 2.4 voice sings a phrase:
    `sing at=S pressure=S:DPA,... f0tau=S phones=IPA:S:STRESS[:TOWARD:SHARE],... f0=S:HZ,... [flutter=PERCENT]
    [gap=S:CM,...] [chink=S:CM2,...] [register=S:SHARE,...] [lead=S]` (its breath begun `lead` s before each run of its
    phones where asked, as long as its voice takes to arrive, its score the rules' least pause before that, else the
    rules' leads: LiveVoice::sing_with; its folds opened along the phrase where asked -- what is
    added to the gap at the vocal processes and to the chink behind them, each a line as the pressure's or one value held,
    less than nothing pressing them together: LiveVoice::sing_with, stream::Folds, from a closing glottis to a breathy one
    and between; its register along it, a share from chest, 0, to falsetto and head voice, 1: v24::glottis::REGISTER; a vowel
    phone opened toward a more open vowel TOWARD by SHARE of the way where asked: LiveVoice::sing_opened; its glottis's flutter
    over the phrase where asked, else its speaker's shapes' own: LiveVoice::sing; its phones in IPA, each its length and
    stress, laid end to end from `at`, s on its clock, `_` a pause; its lung pressure's line and its F0's, s from `at`, a
    step two points at one time; `pressure=DPA` a pressure held), answered with its score's start
    and length on its clock, how much of its score had passed when it came (`late`, s), the phones taken at the nearest of
    the speaker's and those refused (sung as a pause): each
    phone made VocalTractLab's German SAMPA as the reader makes it (src/phones.rs). Its clock is the seconds of sound it
    has given, said with each pull (`seconds`, as of the pull's last sample).
    `resonance lang=L phone=IPA[:TOWARD:SHARE] [near=HZ]`: that vowel's first resonance on its own acoustics, or the vowel
    opened toward TOWARD by SHARE, answered as {"resonance":{"hz","bandwidth"}} (VocalWind's: LiveVoice::first_resonance);
    with `below=N`, the subglottal system's lowest N resonances on the vowel's acoustics, its glottis shut, answered as
    {"below":[{"hz","bandwidth","impedance"},...]}, the impedance the glottis sees below it at each, dPa s/cm^3
    (LiveVoice::resonances_below).
    `response lang=L phone=IPA[:TOWARD:SHARE] at=HZ,HZ,...`: that vowel's transfer at each frequency on the same network
    -- the size of the lips' flow for a tone of unit flow put in above the glottis -- answered as
    {"response":{"hz":[...],"size":[...]}} (LiveVoice::response_at).
    `prepare lang=L phones=IPA,IPA,...` or `prepare all`: build the requested shapes for singing without advancing
    the stream, reporting how many were added. Language selects the IPA mapping, the speaker retains its accent.
    `counted`: what each of its threads has cost the processor since it began, by kind of core, and -- built with the
    feature `tally` -- where its steps' work has gone since last asked (src/tally.rs), answered as {"seconds",
    "oversampling","cores","threads":[{"name","id","instructions":[P,E],"cycles":[P,E],"ns":[P,E]}],"tally"}.
    native/vocaltract/live.mjs runs it behind the Studio page.
      vtl-stream JD2.speaker version=2.4 oversampling=4 adapt=1 solver=envelope workers=2 lookahead=4 mended=0
      vtl-stream JD2.speaker version=2.4 oversampling=1 adapt=0 solver=envelope acoustics=vocalwind cores=3 workers=2 lookahead=4 mended=1
      vtl-stream JD2.speaker ... jitter=0.0196            (the folds' jitter that percent a hertz of the pitch they
                                                           sound, as recorded singers': voices/singing.json `jitter`)
      vtl-stream JD2.speaker ... anatomy=age,96,female    (2.4's anatomy: none, an age and sex, or thirteen measures;
                                                           or singer,<thirteen>: a chorister's, src/singers.rs)
      vtl-stream JD2.speaker ... subglottal=19.5          (the subglottal system's length, cm, in place of the
                                                           speaker file's; fossa= and ventricle= likewise its parts)
      vtl-stream JD2.speaker ... acoustics=vocalwind airways=men
                                                          (the airways as measured below the glottis, men's or
                                                           women's, in place of 2.4's duct: tract.json `airways`)
      vtl-stream JD2.speaker ... epilarynx=2              (an experiment: the epilarynx's sections, from the folds to
                                                           the piriform fossae's opening, twice their area)
      vtl-stream JD2.speaker ... lower-tract=tenor        (the lower tract as singers': the larynx tube widened to its
                                                           exit, each vowel's larynx height, tongue root and tongue body
                                                           moved as the type's fit found -- src/lower_tract.rs,
                                                           voices/lower-tract.json)
      vtl-stream JD2.speaker ... masses=1                (the folds moved by the air, the speaker's triangular
                                                           glottis, its shapes and its rest: research/VOCALWIND_DEEPER_MODELS.md 1.4)
      vtl-stream JD2.speaker ... masses=centred           (the same, stepped centred: second order in the step, 1.5)
      vtl-stream JD2.speaker ... masses=exact             (the same, the folds and the air stepped as one body: what the
                                                           folds gain the air loses, to rounding -- 1.10, "The exchange
                                                           made exact"; on the passive core, its thermal half and the
                                                           airways as measured too; the last film between the folds
                                                           laid by the wave law: each
                                                           section's displaced air a plug only as far as it leaves their
                                                           opening no faster than their contact travels -- 1.10, *The
                                                           wave law*)
      vtl-stream JD2.speaker ... masses=exact film=area   (the same, the film laid by its designed area instead: the
                                                           inferior law, kept to measure against)
      vtl-stream JD2.speaker ... masses=exact inertia=escape
                                                          (the wave law with the squeezed air's own inertia laid by its
                                                           share, laid again each step passively: what leaves the plug
                                                           takes its energy out, what joins it joins from rest -- the
                                                           inferior today, a man's 120 Hz unsteady with it)
      vtl-stream JD2.speaker ... masses=exact medial=steps
                                                          (the glottis's air in two even sections, to measure against
                                                           the paper's plate it is laid on by default: one straight
                                                           medial surface through the two masses, each at the middle
                                                           of its region, the column's energy and its losses laid along
                                                           its depth, the flow separating past its narrowest -- 1.6,
                                                           *Its design*; the better, *Measured behind medial=plate*)
      vtl-stream JD2.speaker ... masses=classical         (VocalTractLab's classical two-mass model in its place, its
                                                           edges parallel: the triangular glottis's witness, 5)
      vtl-stream JD2.speaker ... masses=centred pitchhold=1
                                                          (their pitch held, their own cycles moving the pitch their
                                                           tension law is told: 1.6)
      vtl-stream JD2.speaker ... masses=centred pitchmap=HZ:DPA:CENTS:...,HZ/a:DPA:CENTS:...,HZ:...[;SHARE@...]
                                                          (the pitch they are told, measured for the body: the cents
                                                           at each pitch asked and lung pressure, 1.6 (a), the vowels'
                                                           mean and each vowel corner's own after it, read where the
                                                           tract stands among them; in chest and in each other register
                                                           measured after its share, read at the register sung; with
                                                           the hold or without)
      vtl-stream JD2.speaker ... masses=centred tension=measured
                                                         (the tension law from measured larynges in 2.4's place: Titze &
                                                          Story 2002's rules, v24::masses::MeasuredLaw; 1.6, "The tension
                                                          law" -- the paper's three masses, the cover on its body,
                                                          stepped centred, the paper's model whole: its cover's tissue
                                                          as human covers measure, its own contact (no contact spring
                                                          nor damping where the folds meet, the closed part pressed by
                                                          the mean of the pressures below and above) and its own
                                                          damping -- 1.6, *The cover as measured*; a note's register
                                                          lays its thyroarytenoid's activity; tension=cover, its cover
                                                          alone on a body held still, the witness of what the body adds)
      vtl-stream JD2.speaker ... masses=exact tension=measured
                                                         (the same three masses stepped as one body with the air: the
                                                          body's energy in the account with the folds' and the air's,
                                                          its contact the spring's -- closure=paper refused, a pressure
                                                          no air's energy pays for; 1.6, *Stepped as one body with the
                                                          air*)
      vtl-stream JD2.speaker ... masses=centred tension=measured covertissue=table
                                                         (the same with the paper's Table I's row for its mucosa, the
                                                          tissue's measured damping and 2.4's contact, as built until 24
                                                          November 2026; closure=paper the paper's contact with it,
                                                          closure=spring 2.4's with the cover as measured;
                                                          covertissue=measured the measured cover with tension=cover)
      vtl-stream JD2.speaker ... masses=centred tension=measured fibres=cartilages
                                                         (an experiment: the cover's fibres strung between the
                                                          cartilages, each of its masses' string term a spring of its
                                                          own to the wall and the tissue's measured damping, where the
                                                          paper's lumping hangs the cover on its body -- 1.6, *The
                                                          cover's fibres strung between the cartilages*; fibres=body
                                                          the paper's, the law's own)
      vtl-stream JD2.speaker ... masses=centred tension=measured muscles=HZ:REGISTER:TA:LC:...,HZ:...
                                                         (each note's thyroarytenoid and lateral cricoarytenoid
                                                          activities by the pitch asked and the register, found for
                                                          the body on the engine -- fold-muscles.mjs, voices/
                                                          fold-muscles.json; the folds' rest then the law's own
                                                          posture, the paper's eqs. 62 and 63, in the place of the
                                                          speaker's modal shape's: 1.6, *Each note's muscles*)
      vtl-stream JD2.speaker ... masses=centred tension=measured margin=radiating
                                                         (an experiment: the upper margin's wave carried off into the
                                                          tissue it runs on into, where the paper's plate ends at the
                                                          margin -- 1.6, *The upper margin's wave carried off*;
                                                          margin=free the paper's)
      vtl-stream JD2.speaker ... masses=exact tension=measured modes=own
                                                         (an experiment: the folds stepped on every mode of their
                                                          section, where the default steps the two lumped ones --
                                                          1.6, *The folds stepped on their modes, and their
                                                          section's own carried*; modes=lumped the default)
      vtl-stream JD2.speaker ... masses=exact tension=measured posture=instant
                                                         (the folds' posture laid by the law at once, its flutter read
                                                          through it, as built until 28 November 2026; posture=paced,
                                                          the default with a law, moves it no faster than their
                                                          muscles and lays the flutter on their own frequency --
                                                          research/VOCALWIND_SPEAKING.md 17, *The model's clicks*) */
use musebots_vocaltract::blend::{voices_file, Voices};
use musebots_vocaltract::parting::Returns;
use musebots_vocaltract::counters::Counts;
use musebots_vocaltract::stream::LiveVoice;
use musebots_vocaltract::v24;
use musebots_vocaltract::v24::speaker::Speaker;
use musebots_vocaltract::v24::tds::Solver;
use musebots_vocaltract::vowel_space::{places, said_with, space, Place, Said, Sounded};
use musebots_vocaltract::xml::Node;
use std::io::{BufRead, Write};
use std::time::Instant;

/// The environment's name for a file the folds' control is traced to (LiveVoice::trace_to): research's.
const TRACE_FILE: &str = "VOCALWIND_TRACE";

use musebots_vocaltract::quoted as json;

fn list(v: &[String]) -> String {
    format!("[{}]", v.iter().map(|s| json(s)).collect::<Vec<_>>().join(","))
}

fn numbers(v: &[f64]) -> String {
    format!("[{}]", v.iter().map(|x| format!("{x}")).collect::<Vec<_>>().join(","))
}

fn held(v: &[Option<f64>]) -> String {
    format!("[{}]", v.iter().map(|x| x.map(|x| x.to_string()).unwrap_or("null".into())).collect::<Vec<_>>().join(","))
}

/*
    (A parameter's key, as `set` takes it: its abbreviation where the speaker file gives one -- 2.4's glottis names its
    parameters in words, "Lower displacement", abbreviated x_bottom -- else its name.) */
fn key(n: &Node) -> &str {
    n.attr("abbr").filter(|a| !a.is_empty()).or(n.attr("name")).unwrap_or("")
}

/*
    (Each parameter as the speaker file describes it: its key, and its description -- its name in words where it has no
    other; its neutral value, or, `own`, the speaker's own value where the file gives one -- a static parameter's; one
    that no `set` sets said so, `"set":false` -- the folds moved by the air's own, which are their file's.) */
fn described(n: &Node) -> &str {
    n.attr("description").filter(|d| !d.is_empty()).or_else(|| n.attr("abbr").and(n.attr("name"))).unwrap_or("")
}

fn params(nodes: &[&Node], own: bool, set: bool) -> String {
    let one = |n: &Node| format!("{{\"name\":{},\"description\":{},\"unit\":{},\"min\":{},\"max\":{},\"neutral\":{}{}}}",
        json(key(n)), json(described(n)), json(n.attr("unit").unwrap_or("")),
        n.num("min").unwrap_or(0.0), n.num("max").unwrap_or(0.0), if own { n.num("value").or(n.num("neutral")) } else { n.num("neutral").or(n.num("default")) }.unwrap_or(0.0),
        if set { "" } else { ",\"set\":false" });
    format!("[{}]", nodes.iter().map(|n| one(n)).collect::<Vec<_>>().join(","))
}

// (One parameter more, described after a list's own: the list's text with it appended.)
fn and_one(list: &str, one: &str) -> String {
    let inner = list.trim_start_matches('[').trim_end_matches(']');
    if inner.is_empty() { format!("[{one}]") } else { format!("[{inner},{one}]") }
}

// (The register as the page and a reader name it, in words.)
const REGISTER_SAID: &str = "The register, from chest (0) to falsetto and head voice (1)";

/*
    (Or as the model now has them: each its range and its neutral value, (min, max, neutral), in the file's order; a
    bound it does not have, none.) */
fn params_now(nodes: &[&Node], ranges: &[(f64, f64, f64)]) -> String {
    let x = |v: f64| if v.is_finite() { v.to_string() } else { "null".into() };
    let one = |n: &Node, (min, max, neutral): (f64, f64, f64)| format!("{{\"name\":{},\"description\":{},\"unit\":{},\"min\":{},\"max\":{},\"neutral\":{}}}", json(key(n)), json(described(n)), json(n.attr("unit").unwrap_or("")), x(min), x(max), x(neutral));
    format!("[{}]", nodes.iter().zip(ranges).map(|(n, r)| one(n, *r)).collect::<Vec<_>>().join(","))
}

/*
    (The speaker's anatomy as its file gives it, a line for each part: its measures, and its parts' -- the palate's and
    jaw's outlines and the velum's and larynx's shapes left out, being lists of points.) */
fn anatomy(model: &Node) -> Vec<String> {
    let short = |v: &str| if v.contains('.') { v.trim_end_matches('0').trim_end_matches('.').to_string() } else { v.to_string() };
    let measures = |n: &Node| n.attributes.iter().filter(|(_, v)| v.trim().parse::<f64>().is_ok()).map(|(k, v)| format!("{} {}", k.replace('_', " "), short(v.trim()))).collect::<Vec<_>>();
    let Some(a) = model.child("anatomy") else { return Vec::new() };
    a.children
        .iter()
        .filter(|n| n.name != "param")
        .filter_map(|n| {
            let mut said = measures(n);
            for c in n.children.iter().filter(|c| !c.name.starts_with('p') || c.name.len() > 2) {
                let m = measures(c);
                if !m.is_empty() {
                    said.push(format!("{}: {}", c.name, m.join(", ")));
                }
            }
            (!said.is_empty()).then(|| format!("{}: {}", n.name.replace('_', " "), said.join("; ")))
        })
        .collect()
}

/// The speaker's vowel space (2.4's), sounded once on its own thread so the sound never waits for it.
struct VowelSpace {
    sounding: Option<std::thread::JoinHandle<Result<Sounded, String>>>,
    sounded: Option<Result<Sounded, String>>,
}

impl VowelSpace {
    fn start(tract: &v24::tract::VocalTract) -> Self {
        let mut tract = tract.clone();
        let worker = std::thread::spawn(move || {
            musebots_vocaltract::counters::leave_the_performance_cores();
            space().of_speaker(&mut tract)
        });
        Self { sounding: Some(worker), sounded: None }
    }

    /// Its space, once sounded.
    fn get(&mut self) -> Option<&Sounded> {
        if self.sounding.as_ref().is_some_and(|h| h.is_finished()) {
            self.sounded = self.sounding.take().map(|h| h.join().unwrap_or_else(|_| Err("the vowel space: its thread failed".into())));
        }
        self.sounded.as_ref().and_then(|s| s.as_ref().ok())
    }

    /// Where it stands: sounding, ready, its error, or none.
    fn state(&mut self) -> String {
        self.get();
        match (&self.sounding, &self.sounded) {
            (_, Some(Ok(_))) => "ready".into(),
            (_, Some(Err(e))) => e.clone(),
            (Some(_), None) => "sounding".into(),
            (None, None) => "none".into(),
        }
    }
}

/*
    (The chart, said where it is asked for -- first, and as the language or clarity changes: its corners as drawn (close
    front, close back, open back, open front), its open row; the IPA's vowel letters at their places, and the language's
    measured ones where it puts them at the clarity; the languages measured and the most clarity.) */
fn chart(language: &str, clarity: f64) -> String {
    let (s, p) = (space(), places());
    let at = |ipa: &str, place: Place| {
        let (x, y) = s.chart(place);
        format!("{{\"ipa\":{},\"place\":{},\"xy\":{}}}", json(ipa), numbers(&[place.row, place.column, place.rounding, place.rhotic]), numbers(&[x, y]))
    };
    let corners = [(0.0, 0.0), (0.0, 2.0), (s.open_row(), 2.0), (s.open_row(), 0.0)].map(|(r, c)| {
        let (x, y) = s.chart(Place::new(r, c, 0.0));
        numbers(&[x, y])
    });
    let ipa: Vec<String> = s.letters().map(|(c, place)| at(&c.to_string(), place)).collect();
    let measured: Vec<String> = p.language(language).map_or(Vec::new(), |l| l.letters().filter_map(|c| s.place_in(&c.to_string(), language, clarity).ok().map(|place| at(&c.to_string(), place))).collect());
    let languages: Vec<String> = p.languages().map(str::to_string).collect();
    format!("{{\"corners\":[{}],\"open_row\":{},\"ipa\":[{}],\"measured\":[{}],\"languages\":{},\"most_clarity\":{}}}", corners.join(","), s.open_row(), ipa.join(","), measured.join(","), list(&languages), p.most_clarity())
}

fn vowels(space: &mut VowelSpace, language: &str, clarity: f64, said: &[String], why: &[String], charted: bool) -> String {
    let chart = if charted { format!(",\"chart\":{}", chart(language, clarity)) } else { String::new() };
    format!("{{\"language\":{},\"clarity\":{clarity},\"space\":{},\"said\":[{}],\"why\":{}{chart}}}", json(language), json(&space.state()), said.join(","), list(why))
}

fn targets(v: &LiveVoice) -> String {
    let (t, g) = v.targets();
    format!("{{\"tract\":{},\"glottis\":{},\"statics\":{}}}", numbers(&t), numbers(&g), numbers(&v.statics()))
}

fn controls(v: &LiveVoice) -> String {
    let c = &v.controls;
    format!(
        "{{\"vowel\":{},\"vowel2\":{},\"blend\":{},\"tract\":{},\"glottis_values\":{},\"statics\":{},\"pitch\":{},\"pressure\":{},\"pitch_ratio\":{},\"pressure_ratio\":{},\"glottis\":{},\"tau\":{},\"ramp\":{},\"vibrato_hz\":{},\"vibrato_cents\":{},\"sounding\":{}}}",
        json(&c.vowel),
        json(&c.vowel2),
        c.blend,
        held(&c.tract),
        held(&c.glottis_values),
        held(&c.statics),
        c.pitch,
        c.pressure_dpa,
        c.pitch_ratio,
        c.pressure_ratio,
        json(&c.glottis),
        c.tau_s,
        c.ramp_s,
        c.vibrato_hz,
        c.vibrato_cents,
        c.sounding
    )
}

/*
    (A live instrument: its acoustics on this thread, its geometry and frames on the threads it starts, all asked for on
    the performance cores.)

    (A setting given again holds over the one before it, as the acoustics' switches do: a trial's over a tool's own.)

    (The parameters' names, as the tract and the glottis take them, and as the speaker file describes them; with
    2.4's anatomy, `anatomy=` (laid by v24::setup::lay_body), the tract's ranges as it then has them, and the
    measures and the speaker's own, to describe.)

    (The glottis's, where the masses are laid on: the triangular glottis's ranges and neutral values, as it declares
    them -- as the laid glottis's are its file's -- before VocalWind opens the pitch's and the pressure's.)

    (The register's, the model's own control after the file's -- v24::glottis::REGISTER -- its range and neutral value
    as the model declares them, whatever glottis is laid: described where the sung folds sing, which run without the
    masses.)

    (A refusal, said in its name.)

    (The folds moved by the air, where asked -- masses=1, centred, exact or classical, their pitch held or mapped and
    their tension law as asked: v24::setup::Masses, research/VOCALWIND_DEEPER_MODELS.md 1.4 to 1.10 -- each setting
    checked against the others, as every program checks them. 2.4's alone.)

    (2.4's own network 1 to 4 times a sample; the passive core as its physics asks, or more where a check
    asks it -- as many as the decimator's buffer holds.)

    (Its body laid as asked, as every program lays it -- its piriform fossa, laryngeal ventricle, epilarynx,
    subglottal system and airways, its anatomy, the folds moved by the air and its lower tract:
    v24::setup::lay_body.)

    (With the masses, the triangular glottis's ranges and neutral values, as it declares them.)

    (Each step's system solved in 2.4's order, or the tube's own: research/VOCAL_TRACT_REALTIME_PLAN.md, 1.)

    (adapt=1: its steps its own, from its reading of itself; 0: held as its player chose. VocalWind's its
    physics', or more as chosen, held.)

    (Its folds' control traced frame by frame to the file VOCALWIND_TRACE names, where one is named: research's, read
    by a probe beside the sound -- what they are told and where they stand -- and never a setting of the voice.)

    (With masses, the static parameters described are theirs, the triangular glottis's as the file gives them, and
    none is set by `set s.`, each said so: the geometric glottis's are not read by them, and theirs are the file's,
    a singer's given its size by vtl-blend (research/VOCALWIND_DEEPER_MODELS.md 1.9). Their values in force are
    theirs too: LiveVoice::statics.)

    (Its sung consonants, and said: laid as they are spoken where the folds are moved by the air and every speaker the
    body is weighed from has had its returns read -- voices/voice-returns.json, LiveVoice::answers -- else by
    VocalTractLab's rules, with why.)

    (The tract's parameters as its file describes them, their ranges and neutral values as its anatomy now has them.)

    (The glottis's as its file describes them: 2.4's, the model's first in their order, ours after them -- the
    register, v24::glottis::REGISTER -- described below where it acts.)

    (Its larynx, where asked, as every program takes it: the sung folds' law -- sungfolds=SPEAKER:WEIGHT,...,
    voices/sung-folds.json: the fold law's table with the chink, the folds' rest gap, their contact softness and
    the open quotient's law on the glottis -- or the fold law, foldlaw=SPEAKER:WEIGHT,... (design C,
    src/fold_law.rs; none by default), and said; how softly the folds meet, contact=CM (Glottis2025::contact_cm;
    2.4's hard contact by default); their jitter a share of the pitch they sound, jitter=PERCENT_PER_HZ (2.4's
    percent a hertz, voices/singing.json `jitter`; the speaker's static, one size at every pitch, by default; `set
    jitter_share=` changes it as it plays); M2's soft end on the sung folds, m2zone=RATIO (SungFolds::m2_zone: each
    speaker's own at each pitch, voices/sung-folds.json `m2.zone`, by default; asked, one ratio at every pitch, 0
    none, inf no contact at any level):
    v24::setup::larynx_asked, LiveVoice::take_larynx. The masses move as their own physics has them, and the five are
    refused with them (research/VOCALWIND_DEEPER_MODELS.md 1.4).

    (The register, where it acts -- v24::glottis::REGISTER, a share from chest, 0, to falsetto and head voice, 1: on
    the sung folds, and on the folds moved by the air where the law from measured larynges lays them, whose
    thyroarytenoid it lays and, with `muscles=`, whose rows it reads (v24::masses::MeasuredLaw::at_register,
    Muscles::at; 2.4's own law reads none of it) -- described after the file's parameters by the model's name, its
    range the model's, as `set g.Register=` takes it: falsetto played live, on the Studio page as anywhere (22
    November 2026, prioritize falsetto support).)

    (Each parameter set by its key, as described: the glottis's the file describes, the model's first, each by its
    key, and ours after them by the model's name. Found 22 November 2026: the register made the model's ten to the
    file's nine, and each was refused by its key -- the Studio page's, held by hand, among them.)

    (The cores its acoustics step on are said with each pull: its crew is made at its first step.)

    (A parameter by itself: a number held, or none to follow the shapes -- or the speaker -- again.)

    (The glottis's static parameters, the speaker's larynx.)

    (The folds' jitter as a share of their pitch, percent a hertz, or none: the static's own again. Not
    the masses'.)

    (A vowel by its IPA or its place: the speaker's own shape, or one made from its vowel space.)

    (What its acoustics' thread could make, counted on it: its cycles at the clock it ran at, over the
    sound's length -- what the Mac's load does not move.)

    (The share of its steps since the last pull in which its folds stood apart -- its open quotient, as
    its glottis counts it, Glottis2025::open_steps, read and cleared; null where none was counted.)

    (The masses' own cycles since the last pull -- how many, their mean pitch, their mean error from the
    pitch asked in cents -- read and cleared (Masses::take_cycles); and the pitch their law is told over
    the pitch asked now, cents, the map's and the hold's together, and the hold's alone; null without
    masses.)

    (the classical model's cycles read the same way; its law is told the pitch asked)

    (and the most the folds' contact pressed each closed part with, dPa: Masses::met)

    (What its threads have cost the processor since each began -- the one that makes its samples named
    "acoustics" -- each kind of core's instructions, cycles and time on core: src/counters.rs; and, built to
    count (the feature `tally`), where its steps' work has gone since it was last asked, read and cleared:
    src/tally.rs. On 23 November 2026 we chose instruction and operation counts as the primary speed measures.)

    (A phrase sung: its phones made VocalTractLab's SAMPA as the reader makes them, in its language (lang=, a
    BCP 47 tag; without one, the shared table), a sound the speaker lacks at the nearest of its, said, and a
    phone it makes as several sharing its length equally; one it has none for refused and sung as a pause of
    its length.)

    (an IPA vowel as the reader names it: its first vowel phone)

    (A vowel's transfer at given frequencies, on the network `resonance` reads: LiveVoice::response_at.)

    (the folds opened along the phrase: a line as the pressure's, or one value held)

    (the register along the phrase, a share from chest to falsetto and head voice: a line, or
    one value held)

    (its breath's lead: how long before each run of its phones its lung pressure begins, s)

    (a vowel opened toward a more open one, where asked: its phone as the reader names it, and the share) */
fn main() {
    musebots_vocaltract::counters::prefer_performance_cores();
    let args: Vec<String> = std::env::args().skip(1).collect();
    let trace = std::env::var(TRACE_FILE).ok();
    if let Err(e) = serve(&args, Speaker::read, VowelSpace::start, std::io::stdin().lock(), std::io::stdout().lock(), trace.as_deref()) {
        eprintln!("vtl-stream: {e}");
        std::process::exit(2)
    }
}

/** Serve the same protocol on files or in memory. A caller may reuse
    the speaker and its vowel chart. Every voice owns its moving state. */
fn serve(
    args: &[String], load: impl FnOnce(&str) -> Result<Speaker, String>,
    prepare_space: impl FnOnce(&v24::tract::VocalTract) -> VowelSpace,
    input: impl BufRead, mut out: impl Write, trace: Option<&str>,
) -> Result<(), String> {
    let get = |k: &str| {
        args.iter().rev().find_map(|a| a.strip_prefix(&format!("{k}="))).ok_or_else(|| format!("{k}= is asked for (none is assumed)"))
    };
    let num = |k: &str| get(k)?.parse::<f64>().map_err(|_| format!("{k}: not a number"));
    let mended = num("mended")? != 0.0;
    let (workers, lookahead) = (num("workers")? as usize, num("lookahead")? as usize);
    let oversampling = num("oversampling")? as usize;
    let folds = v24::setup::masses_asked(args)?;
    let (masses, centred, exact, classical, wave, escape, held) = (folds.on, folds.centred, folds.exact, folds.classical, folds.wave, folds.escape, folds.held);
    let version = get("version")?;
    if version != "2.4" {
        return Err(format!("version {version}: expected 2.4"));
    }
    let most = if v24::passive::PassiveModel::acoustics(&args).is_some() { v24::synth::MOST_OVERSAMPLING } else { 4 };
    if !(1..=most).contains(&oversampling) {
        return Err(format!("2.4 steps 1 to 4 times a sample, VocalWind and VocalFork to {} where asked", v24::synth::MOST_OVERSAMPLING));
    }
    let mut speaker = load(&args[0])?;
    speaker.tract.mended = mended;
    speaker.glottis.mended = mended;
    let chart = musebots_vocaltract::blend::Chart::streamed(&speaker, &args, &folds);
    let v24::setup::Laid { own, now } = v24::setup::lay_body(&mut speaker, args, &folds, &args[0])?;
    let glottis_ranges = masses.then(|| speaker.glottis.control.iter().map(|p| (p.min, p.max, p.neutral)).collect::<Vec<_>>());
    let ranges = speaker.tract.param.iter().map(|p| (p.min, p.max, p.neutral)).collect::<Vec<_>>();
    let mut space_of = prepare_space(&speaker.tract);
    let anatomy_described = format!(
        "[{}]",
        v24::anatomy::ANATOMY_PARAMS
            .iter()
            .enumerate()
            .map(|(i, p)| format!("{{\"name\":{},\"description\":{},\"abbr\":{},\"unit\":{},\"min\":{},\"max\":{},\"value\":{},\"own\":{}}}", json(p.key), json(p.name), json(p.abbr), json(p.unit), p.min, p.max, now[i], own[i]))
            .collect::<Vec<_>>()
            .join(",")
    );
    let mut tract_names: Vec<String> = speaker.tract.param.iter().map(|p| p.name.clone()).collect();
    let mut glottis_names: Vec<String> = speaker.glottis.control.iter().map(|p| p.name.clone()).collect();
    let register_range = speaker.glottis.control.get(v24::glottis::REGISTER).map(|p| (p.min, p.max, p.neutral));
    let solver = match get("solver")? {
        "envelope" => Solver::Envelope,
        "tree" => Solver::Tree,
        other => return Err(format!("solver={other}: envelope (2.4's order) or tree (the tube's own)")),
    };
    let passive = v24::passive::PassiveModel::acoustics(&args);
    if passive.is_some() && num("adapt")? != 0.0 {
        return Err("acoustics=vocalwind or vocalfork steps as its physics asks, held (adapt=0)".into());
    }
    let mut voice = if let Some(switches) = &passive {
        LiveVoice::new_vocalwind(speaker.tract, speaker.glottis, switches, oversampling, solver, workers, lookahead)
    } else if num("adapt")? != 0.0 {
        LiveVoice::new24_adapting(speaker.tract, speaker.glottis, oversampling, solver, workers, lookahead)
    } else {
        LiveVoice::new24(speaker.tract, speaker.glottis, oversampling, solver, workers, lookahead)
    };
    voice.set_chart(chart);
    let root = speaker.root;
    if let Some(path) = trace {
        voice.trace_to(path).expect("the trace's file, VOCALWIND_TRACE");
    }
    let model = root.child("vocal_tract_model").expect("a vocal tract");
    let tract_nodes: Vec<&Node> = model.child("anatomy").map(|p| p.children_named("param").collect()).unwrap_or_default();
    let models = root.child("glottis_models").expect("glottis models");
    let selected = models.children.iter().find(|m| m.attr("selected").map(|s| s.trim() == "1").unwrap_or(false)).or_else(|| models.children.first()).expect("a glottis");
    let glottis_nodes: Vec<&Node> = selected.child("control_params").map(|p| p.children_named("param").collect()).unwrap_or_default();
    let statics_of = if masses { models.children.iter().find(|m| m.attr("type") == Some("Triangular glottis")).expect("a triangular glottis") } else { selected };
    let static_nodes: Vec<&Node> = statics_of.child("static_params").map(|p| p.children_named("param").collect()).unwrap_or_default();
    let static_names: Vec<String> = if masses { Vec::new() } else { static_nodes.iter().map(|n| key(n).to_string()).collect() };
    let tract_described = if ranges.len() == tract_nodes.len() { params_now(&tract_nodes, &ranges) } else { params(&tract_nodes, false, true) };
    let glottis_described = match &glottis_ranges {
        Some(r) if r.len() >= glottis_nodes.len() => params_now(&glottis_nodes, r),
        _ => params(&glottis_nodes, false, true),
    };
    let larynx = v24::setup::larynx_asked(args, masses)?;
    let glottis_described = match (larynx.sung.is_some() || folds.law.is_some(), register_range, glottis_names.get(v24::glottis::REGISTER)) {
        (true, Some((min, max, neutral)), Some(name)) => {
            let register = format!("{{\"name\":{},\"description\":{},\"unit\":\"\",\"min\":{min},\"max\":{max},\"neutral\":{neutral}}}", json(name), json(REGISTER_SAID));
            and_one(&glottis_described, &register)
        }
        _ => glottis_described,
    };
    let fold_law_described = larynx.fold_law.as_ref().map_or("null".to_string(), |l| format!("{{{}}}", l.weights().iter().map(|(id, w)| format!("{}:{w}", json(id))).collect::<Vec<_>>().join(",")));
    voice.take_larynx(larynx)?;
    let answered = if masses { Voices::read(&voices_file()).and_then(|v| v.body(&args[0], &root)).and_then(|body| Returns::of(&body, voice.rest_hz())) } else { Err("its folds swing by formula".into()) };
    let consonants_described = match answered {
        Ok(returns) => {
            voice.answers(returns);
            json("as spoken")
        }
        Err(why) => json(&format!("by VocalTractLab's rules: {why}")),
    };
    let jitter_described = voice.jitter_share().map_or("null".to_string(), |x| x.to_string());
    let described = format!("\"consonants\":{consonants_described},\"masses\":{masses},\"masses_classical\":{classical},\"masses_centred\":{centred},\"masses_exact\":{exact},\"film_wave\":{wave},\"inertia_escape\":{escape},\"pitch_held\":{held},\"pitch_map\":{},\"muscles\":{},\"jitter_share\":{jitter_described},\"fold_law\":{fold_law_described},\"tract_params\":{},\"glottis_params\":{},\"glottis_statics\":{},\"anatomy\":{},\"anatomy_params\":{anatomy_described}", folds.pitch_map.as_ref().map_or("null".into(), |m| m.rows().to_string()), folds.muscles.as_ref().map_or("null".into(), |m| m.rows().to_string()), tract_described, glottis_described, params(&static_nodes, true, !masses), list(&anatomy(model)));
    if tract_nodes.len() == tract_names.len() {
        tract_names = tract_nodes.iter().map(|n| key(n).to_string()).collect();
    }
    if glottis_nodes.len() <= glottis_names.len() {
        for (name, n) in glottis_names.iter_mut().zip(&glottis_nodes) {
            *name = key(n).to_string();
        }
    }
    let own_shapes = voice.shapes();
    let (mut language, mut clarity) = (String::new(), 0.0);
    writeln!(out, "{{\"rate\":{},\"frame\":{},\"oversampling\":{},\"adapting\":{},\"sings\":{},\"rules_reach_s\":{},\"shapes\":{},\"glottis\":{},{described},\"controls\":{},\"targets\":{},\"vowels\":{}}}", voice.rate, voice.frame, voice.oversampling(), voice.wanted().is_some(), voice.sings(), musebots_vocaltract::phones::RULES_REACH_24_S, list(&voice.shapes()), list(&voice.glottis_shapes()), controls(&voice), targets(&voice), vowels(&mut space_of, &language, clarity, &[], &[], true)).unwrap();
    out.flush().unwrap();
    for line in input.lines() {
        let Ok(line) = line else { break };
        let mut words = line.split_whitespace();
        match words.next() {
            Some("set") => {
                let (mut refused, mut said, mut why, mut charted) = (Vec::new(), Vec::new(), Vec::new(), false);
                for w in words {
                    let Some((k, v)) = w.split_once('=') else {
                        refused.push(w.to_string());
                        continue;
                    };
                    let n = v.parse::<f64>();
                    let value = if v == "none" { Some(None) } else { n.as_ref().ok().map(|x| Some(*x)) };
                    if let (Some(name), Some(value)) = (k.strip_prefix("s."), value) {
                        let set = static_names.iter().position(|x| x == name).map_or(false, |j| voice.set_static(j, value));
                        if !set {
                            refused.push(w.to_string());
                        }
                        continue;
                    }
                    if let ("jitter_share", Some(value)) = (k, value) {
                        if masses || value.is_some_and(|x| !(x >= 0.0)) || !voice.set_jitter_share(value) {
                            refused.push(w.to_string());
                        }
                        continue;
                    }
                    if k == "language" {
                        language = if v == "none" { String::new() } else { v.to_string() };
                        charted = true;
                        continue;
                    }
                    if let ("clarity", Ok(x)) = (k, &n) {
                        clarity = x.clamp(0.0, places().most_clarity());
                        charted = true;
                        continue;
                    }
                    let ipa = v.strip_prefix('[').and_then(|v| v.strip_suffix(']')).filter(|_| k == "vowel" || k == "vowel2");
                    let asked = if let Some(ipa) = ipa {
                        Some(said_with(ipa, &language, clarity, |s| own_shapes.iter().any(|x| x == s)))
                    } else if k == "place" || k == "place2" {
                        let x: Vec<f64> = v.split(',').map(str::parse).collect::<Result<_, _>>().unwrap_or_default();
                        Some(match x[..] {
                            [row, column, rounding] | [row, column, rounding, _] => Ok(Said::At(space().bounded(Place { rhotic: x.get(3).copied().unwrap_or(0.0), ..Place::new(row, column, rounding) }))),
                            _ => Err(format!("{v}: row,column,rounding[,rhotic]")),
                        })
                    } else {
                        None
                    };
                    if let Some(asked) = asked {
                        let name = match asked {
                            Ok(Said::Own(shape)) => {
                                said.push(format!("{{\"asked\":{},\"shape\":{}}}", json(w), json(&shape)));
                                Ok(shape)
                            }
                            Ok(Said::At(p)) => match space_of.get() {
                                Some(sounded) => {
                                    let made = sounded.space.at(p);
                                    let made = std::array::from_fn(|j| made[j].clamp(ranges[j].0, ranges[j].1));
                                    let name = if ipa.is_some() { v.to_string() } else { format!("@{},{},{},{}", p.row, p.column, p.rounding, p.rhotic) };
                                    voice.make_shape(&name, made);
                                    said.push(format!("{{\"asked\":{},\"place\":{}}}", json(w), numbers(&[p.row, p.column, p.rounding, p.rhotic])));
                                    Ok(name)
                                }
                                None => Err(format!("{w}: the vowel space is {}", space_of.state())),
                            },
                            Err(e) => Err(e),
                        };
                        match name {
                            Ok(name) => {
                                let c = &mut voice.controls;
                                *(if k.ends_with('2') { &mut c.vowel2 } else { &mut c.vowel }) = name;
                                c.tract = Default::default();
                            }
                            Err(e) => {
                                refused.push(w.to_string());
                                why.push(e);
                            }
                        }
                        continue;
                    }
                    let c = &mut voice.controls;
                    if let (Some(name), Some(value)) = (k.strip_prefix("t."), value) {
                        match tract_names.iter().position(|x| x == name) {
                            Some(j) => c.tract[j] = value,
                            None => refused.push(w.to_string()),
                        }
                        continue;
                    }
                    if let (Some(name), Some(value)) = (k.strip_prefix("g."), value) {
                        match glottis_names.iter().position(|x| x == name) {
                            Some(j) if j > 1 => c.glottis_values[j] = value,
                            _ => refused.push(w.to_string()),
                        }
                        continue;
                    }
                    match (k, n) {
                        ("vowel", _) => {
                            c.vowel = v.to_string();
                            c.tract = Default::default();
                        }
                        ("vowel2", _) => {
                            c.vowel2 = v.to_string();
                            c.tract = Default::default();
                        }
                        ("glottis", _) => {
                            c.glottis = v.to_string();
                            c.glottis_values.iter_mut().for_each(|x| *x = None);
                        }
                        ("blend", Ok(x)) => {
                            c.blend = x.clamp(0.0, 1.0);
                            c.tract = Default::default();
                        }
                        ("pitch", Ok(x)) => c.pitch = x,
                        ("pressure", Ok(x)) => c.pressure_dpa = x.max(0.0),
                        ("pitch_ratio", Ok(x)) if x.is_finite() && x > 0.0 => c.pitch_ratio = x,
                        ("pressure_ratio", Ok(x)) if x.is_finite() && x >= 0.0 => c.pressure_ratio = x,
                        ("tau", Ok(x)) => c.tau_s = x.max(0.0),
                        ("ramp", Ok(x)) => c.ramp_s = x.max(0.0),
                        ("vibrato_hz", Ok(x)) => c.vibrato_hz = x.max(0.0),
                        ("vibrato_cents", Ok(x)) => c.vibrato_cents = x.max(0.0),
                        ("sounding", Ok(x)) => c.sounding = x != 0.0,
                        _ => refused.push(w.to_string()),
                    }
                }
                writeln!(out, "{{\"controls\":{},\"targets\":{},\"refused\":{},\"vowels\":{}}}", controls(&voice), targets(&voice), list(&refused), vowels(&mut space_of, &language, clarity, &said, &why, charted)).unwrap();
            }
            Some("pull") => {
                let n: usize = words.next().and_then(|x| x.parse().ok()).unwrap_or(0).min(1 << 16);
                let (t0, c0) = (Instant::now(), Counts::now());
                let samples = voice.pull(n);
                let wall = t0.elapsed().as_secs_f64();
                let pace = if wall > 0.0 { n as f64 / voice.rate / wall } else { 0.0 };
                let capacity = c0.and_then(|c0| {
                    let c = Counts::now()?.since(&c0);
                    Some(n as f64 / voice.rate / (c.performance_cycles()? / c.clock_hz(0)?))
                });
                let (areas, lengths, f0, pressure) = match &voice.heard {
                    Some(h) => (h.areas.iter().map(|a| format!("{a:.4}")).collect::<Vec<_>>().join(","), h.lengths.iter().map(|a| format!("{a:.4}")).collect::<Vec<_>>().join(","), h.f0, h.pressure),
                    None => (String::new(), String::new(), 0.0, 0.0),
                };
                let capacity = capacity.map(|x| format!("{x:.3}")).unwrap_or("null".into());
                let reading = voice.reading.as_ref().map_or("null".into(), |r| {
                    let threads: Vec<String> = r.threads.iter().map(|t| format!("{{\"name\":{},\"core\":{:.3},\"performance\":{:.3}}}", json(&t.name), t.core, t.performance)).collect();
                    format!("{{\"pace\":{:.3},\"steps\":{},\"threads\":[{}]}}", r.pace, r.steps, threads.join(","))
                });
                let wanted = voice.wanted().map_or("null".into(), |m| m.to_string());
                let open = voice.glottis24().and_then(|g| {
                    let (steps, apart) = std::mem::take(&mut g.open_steps);
                    (steps > 0).then(|| format!("{:.4}", apart as f64 / steps as f64))
                });
                let open = open.unwrap_or("null".into());
                let cycles = voice.glottis24().map_or("null".into(), |g| {
                    let asked = g.control[v24::glottis::FREQUENCY].x;
                    let or_null = |x: Option<f64>, digits: usize| x.map_or("null".into(), |x| format!("{x:.digits$}"));
                    if let Some(m) = g.classical.as_mut() {
                        let c = m.take_cycles();
                        return format!("{{\"n\":{},\"hz\":{},\"cents\":{},\"told_cents\":{:.3},\"hold_cents\":{:.3}}}", c.n, or_null(c.hz, 4), or_null(c.cents, 3), 0.0, 0.0);
                    }
                    g.masses.as_mut().map_or("null".into(), |m| {
                        let c = m.take_cycles();
                        let told = if asked > 0.0 { v24::masses::OCTAVE_CENTS * (m.told(asked) / asked).log2() } else { 0.0 };
                        let met = m.take_met();
                        format!("{{\"n\":{},\"hz\":{},\"cents\":{},\"told_cents\":{told:.3},\"hold_cents\":{:.3},\"met\":[{:.1},{:.1}]}}", c.n, or_null(c.hz, 4), or_null(c.cents, 3), m.hold.as_ref().map_or(0.0, |h| h.cents), met[0], met[1])
                    })
                });
                writeln!(out, "{{\"n\":{n},\"seconds\":{},\"pace\":{pace:.3},\"capacity\":{capacity},\"oversampling\":{},\"cores\":{},\"reading\":{reading},\"wanted\":{wanted},\"unstable\":{},\"unstable_at\":{:.2},\"f0\":{f0:.3},\"pressure\":{pressure:.1},\"open\":{open},\"cycles\":{cycles},\"areas\":[{areas}],\"lengths\":[{lengths}]}}", voice.clock_s, voice.oversampling(), voice.cores(), voice.unstable.0, voice.unstable.1).unwrap();
                let bytes: Vec<u8> = samples.iter().flat_map(|x| x.to_le_bytes()).collect();
                out.write_all(&bytes).unwrap();
            }
            Some("counted") => {
                let me = musebots_vocaltract::counters::thread_id();
                let threads: Vec<String> = musebots_vocaltract::counters::threads()
                    .iter()
                    .map(|t| {
                        let name = if t.id == me { "acoustics".to_string() } else { t.name.clone() };
                        let [p, e] = t.counts.levels;
                        format!(
                            "{{\"name\":{},\"id\":{},\"instructions\":[{},{}],\"cycles\":[{},{}],\"ns\":[{},{}]}}",
                            json(&name),
                            t.id,
                            p.instructions,
                            e.instructions,
                            p.cycles,
                            e.cycles,
                            p.time_ns,
                            e.time_ns
                        )
                    })
                    .collect();
                writeln!(out, "{{\"seconds\":{},\"oversampling\":{},\"cores\":{},\"threads\":[{}],\"tally\":{}}}", voice.clock_s, voice.oversampling(), voice.cores(), threads.join(","), musebots_vocaltract::tally::json()).unwrap();
            }
            Some("resonance") => {
                let (mut asked, mut near, mut below, mut bad) = (None, None, None, Vec::new());
                let lang = words.clone().find_map(|w| w.strip_prefix("lang=")).unwrap_or("").to_string();
                for w in words {
                    match w.split_once('=') {
                        Some(("phone", v)) => asked = Some(v.to_string()),
                        Some(("near", v)) => near = v.parse::<f64>().ok(),
                        Some(("below", v)) => match v.parse::<usize>() {
                            Ok(n) if n > 0 => below = Some(n),
                            _ => bad.push(w.to_string()),
                        },
                        Some(("lang", _)) => {}
                        _ => bad.push(w.to_string()),
                    }
                }
                let vowel = |ipa: &str| musebots_vocaltract::phones::phones_in(ipa, &lang).and_then(|(names, _)| names.into_iter().find(|n| musebots_vocaltract::segments::is_vowel(n)).map(|n| n.to_string()));
                if let (Some(a), Some(n), true) = (&asked, below, bad.is_empty()) {
                    match vowel(a).ok_or_else(|| format!("resonance: phone= is a vowel: {a}")).and_then(|own| voice.resonances_below(&own, n)) {
                        Ok(found) => writeln!(out, "{{\"below\":[{}]}}", found.iter().map(|(hz, bandwidth, impedance)| format!("{{\"hz\":{hz},\"bandwidth\":{bandwidth},\"impedance\":{impedance}}}")).collect::<Vec<_>>().join(",")).unwrap(),
                        Err(e) => writeln!(out, "{{\"error\":{}}}", json(&e)).unwrap(),
                    }
                    continue;
                }
                let answered = match (asked, bad.is_empty()) {
                    (Some(a), true) => {
                        let mut parts = a.split(':');
                        let own = parts.next().and_then(vowel);
                        let toward = parts.next().and_then(vowel);
                        let share = parts.next().and_then(|x| x.parse::<f64>().ok()).filter(|x| (0.0..=1.0).contains(x));
                        match (own, toward, share) {
                            (Some(own), None, None) => voice.first_resonance(&own, None, near),
                            (Some(own), Some(toward), Some(share)) => voice.first_resonance(&own, Some((&toward, share)), near),
                            _ => Err(format!("resonance: phone=IPA or IPA:TOWARD:SHARE (a share 0 to 1), each a vowel: {a}")),
                        }
                    }
                    _ => Err(format!("resonance: phone= is asked for{}", if bad.is_empty() { String::new() } else { format!("; not read: {}", bad.join(" ")) })),
                };
                match answered {
                    Ok((hz, bandwidth)) => writeln!(out, "{{\"resonance\":{{\"hz\":{hz},\"bandwidth\":{bandwidth}}}}}").unwrap(),
                    Err(e) => writeln!(out, "{{\"error\":{}}}", json(&e)).unwrap(),
                }
            }
            Some("response") => {
                let (mut asked, mut at, mut bad) = (None, Vec::new(), Vec::new());
                let lang = words.clone().find_map(|w| w.strip_prefix("lang=")).unwrap_or("").to_string();
                for w in words {
                    match w.split_once('=') {
                        Some(("phone", v)) => asked = Some(v.to_string()),
                        Some(("at", v)) => match v.split(',').map(|x| x.parse::<f64>().ok().filter(|hz| *hz > 0.0)).collect::<Option<Vec<f64>>>() {
                            Some(list) => at = list,
                            None => bad.push(w.to_string()),
                        },
                        Some(("lang", _)) => {}
                        _ => bad.push(w.to_string()),
                    }
                }
                let vowel = |ipa: &str| musebots_vocaltract::phones::phones_in(ipa, &lang).and_then(|(names, _)| names.into_iter().find(|n| musebots_vocaltract::segments::is_vowel(n)).map(|n| n.to_string()));
                let answered = match (asked, bad.is_empty() && !at.is_empty()) {
                    (Some(a), true) => {
                        let mut parts = a.split(':');
                        let own = parts.next().and_then(vowel);
                        let toward = parts.next().and_then(vowel);
                        let share = parts.next().and_then(|x| x.parse::<f64>().ok()).filter(|x| (0.0..=1.0).contains(x));
                        match (own, toward, share) {
                            (Some(own), None, None) => voice.response_at(&own, None, &at),
                            (Some(own), Some(toward), Some(share)) => voice.response_at(&own, Some((&toward, share)), &at),
                            _ => Err(format!("response: phone=IPA or IPA:TOWARD:SHARE (a share 0 to 1), each a vowel: {a}")),
                        }
                    }
                    _ => Err(format!("response: phone= and at=HZ,HZ,... are asked for{}", if bad.is_empty() { String::new() } else { format!("; not read: {}", bad.join(" ")) })),
                };
                match answered {
                    Ok(sizes) => writeln!(out, "{{\"response\":{{\"hz\":[{}],\"size\":[{}]}}}}", at.iter().map(|x| x.to_string()).collect::<Vec<_>>().join(","), sizes.iter().map(|x| x.to_string()).collect::<Vec<_>>().join(",")).unwrap(),
                    Err(e) => writeln!(out, "{{\"error\":{}}}", json(&e)).unwrap(),
                }
            }
            Some("prepare") => {
                let mut near = Vec::new();
                match prepare(words, &mut near).and_then(|phones| voice.prepare(phones.into_iter())) {
                    Ok(added) => writeln!(out, "{{\"added\":{added},\"near\":{}}}", list(&near)).unwrap(),
                    Err(e) => writeln!(out, "{{\"error\":{}}}", json(&e)).unwrap(),
                }
            }
            Some("sing") => {
                let (mut at, mut tau, mut phones, mut f0, mut pressure) = (None, None, Vec::new(), Vec::new(), Vec::new());
                let mut openings: Vec<Option<(String, f64)>> = Vec::new();
                let mut flutter: Option<f64> = None;
                let mut lead: Option<f64> = None;
                let mut folds = musebots_vocaltract::stream::Folds::default();
                let (mut near, mut refused) = (Vec::new(), Vec::new());
                let mut bad = Vec::new();
                let lang = words.clone().find_map(|w| w.strip_prefix("lang=")).unwrap_or("").to_string();
                for w in words {
                    match w.split_once('=') {
                        Some(("at", v)) => at = v.parse::<f64>().ok(),
                        Some(("pressure", v)) => {
                            for p in v.split(',') {
                                match p.split_once(':').map(|(t, dpa)| (t.parse::<f64>(), dpa.parse::<f64>())) {
                                    Some((Ok(t), Ok(dpa))) => pressure.push((t, dpa.max(0.0))),
                                    None => match p.parse::<f64>() {
                                        Ok(dpa) => pressure.push((0.0, dpa.max(0.0))),
                                        Err(_) => bad.push(p.to_string()),
                                    },
                                    _ => bad.push(p.to_string()),
                                }
                            }
                        }
                        Some(("f0tau", v)) => tau = v.parse::<f64>().ok(),
                        Some((key @ ("gap" | "chink"), v)) => {
                            let line = if key == "gap" { &mut folds.gap_cm } else { &mut folds.chink_cm2 };
                            for p in v.split(',') {
                                match p.split_once(':').map(|(t, x)| (t.parse::<f64>(), x.parse::<f64>())) {
                                    Some((Ok(t), Ok(x))) => line.push((t, x)),
                                    None => match p.parse::<f64>() {
                                        Ok(x) => line.push((0.0, x)),
                                        Err(_) => bad.push(p.to_string()),
                                    },
                                    _ => bad.push(p.to_string()),
                                }
                            }
                            line.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap());
                        }
                        Some(("register", v)) => {
                            for p in v.split(',') {
                                let share = |x: &str| x.parse::<f64>().ok().filter(|x| (0.0..=1.0).contains(x));
                                match p.split_once(':').map(|(t, x)| (t.parse::<f64>(), share(x))) {
                                    Some((Ok(t), Some(x))) => folds.register.push((t, x)),
                                    None => match share(p) {
                                        Some(x) => folds.register.push((0.0, x)),
                                        None => bad.push(p.to_string()),
                                    },
                                    _ => bad.push(p.to_string()),
                                }
                            }
                            folds.register.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap());
                        }
                        Some(("flutter", v)) => match v.parse::<f64>() {
                            Ok(percent) if (0.0..=100.0).contains(&percent) => flutter = Some(percent),
                            _ => bad.push(w.to_string()),
                        },
                        Some(("lead", v)) => match v.parse::<f64>() {
                            Ok(s) if s.is_finite() && s >= 0.0 => lead = Some(s),
                            _ => bad.push(w.to_string()),
                        },
                        Some(("lang", _)) => {}
                        Some(("phones", v)) => {
                            for p in v.split(',') {
                                let mut parts = p.split(':');
                                let (ipa, length, stress) = (parts.next().unwrap_or(""), parts.next().and_then(|x| x.parse::<f64>().ok()), parts.next().and_then(|x| x.parse::<u8>().ok()).unwrap_or(0));
                                let opened = match (parts.next(), parts.next()) {
                                    (Some(toward), Some(share)) => {
                                        let to = musebots_vocaltract::phones::phones_in(toward, &lang).and_then(|(names, _)| names.into_iter().find(|n| musebots_vocaltract::segments::is_vowel(n)).map(|n| n.to_string()));
                                        match (to, share.parse::<f64>().ok().filter(|x| (0.0..=1.0).contains(x))) {
                                            (Some(to), Some(share)) => Some((to, share)),
                                            _ => {
                                                bad.push(p.to_string());
                                                None
                                            }
                                        }
                                    }
                                    _ => None,
                                };
                                let Some(length) = length.filter(|x| *x > 0.0) else {
                                    bad.push(p.to_string());
                                    continue;
                                };
                                let names = if ipa == "_" {
                                    vec![""]
                                } else {
                                    match musebots_vocaltract::phones::phones_in(ipa, &lang) {
                                        Some((s, nearest)) => {
                                            if nearest && !near.iter().any(|x: &String| x == ipa) {
                                                near.push(ipa.to_string());
                                            }
                                            s
                                        }
                                        None => {
                                            refused.push(ipa.to_string());
                                            vec![""]
                                        }
                                    }
                                };
                                let share = length / names.len() as f64;
                                for (j, name) in names.iter().enumerate() {
                                    phones.push((name.to_string(), share, if j == 0 { stress } else { 0 }));
                                    openings.push(opened.clone().filter(|_| musebots_vocaltract::segments::is_vowel(name)));
                                }
                            }
                        }
                        Some(("f0", v)) => {
                            for p in v.split(',') {
                                match p.split_once(':').map(|(t, hz)| (t.parse::<f64>(), hz.parse::<f64>())) {
                                    Some((Ok(t), Ok(hz))) if hz > 0.0 => f0.push((t, hz)),
                                    _ => bad.push(p.to_string()),
                                }
                            }
                        }
                        _ => bad.push(w.to_string()),
                    }
                }
                f0.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap());
                pressure.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap());
                let sung = match (at, tau, pressure.is_empty(), bad.is_empty()) {
                    (Some(at), Some(tau), false, true) => voice.sing_with(at, &phones, &openings, &f0, &pressure, tau.max(0.0), flutter, &folds, lead),
                    _ => Err(format!("sing: at=, pressure=, f0tau=, phones= and f0= are asked for (none is assumed){}", if bad.is_empty() { String::new() } else { format!("; not read: {}", bad.join(" ")) })),
                };
                match sung {
                    Ok((start, length, late)) => writeln!(out, "{{\"sung\":{{\"start\":{start},\"length\":{length}}},\"late\":{late},\"near\":{},\"refused\":{}}}", list(&near), list(&refused)).unwrap(),
                    Err(e) => writeln!(out, "{{\"error\":{}}}", json(&e)).unwrap(),
                }
            }
            Some(other) => writeln!(out, "{{\"error\":{}}}", json(&format!("no command {other}"))).unwrap(),
            None => continue,
        }
        out.flush().unwrap();
    }
    Ok(())
}

fn prepare<'a>(words: impl Iterator<Item = &'a str>, near: &mut Vec<String>) -> Result<Vec<&'static str>, String> {
    let mut lang = None;
    let mut phones = None;
    let mut all = false;
    let usage = "prepare all or prepare lang=TAG phones=IPA,IPA,...";
    for word in words {
        match word.split_once('=') {
            Some(("lang", tag)) if lang.is_none() && !tag.is_empty() => lang = Some(tag),
            Some(("phones", ipa)) if phones.is_none() => phones = Some(ipa),
            None if word == "all" && !all => all = true,
            _ => return Err(usage.into()),
        }
    }
    match (all, lang, phones) {
        (true, None, None) => Ok(musebots_vocaltract::inventory::inventory().phones.keys().map(String::as_str).collect()),
        (false, Some(tag), Some(ipa)) => {
            let mut names = Vec::new();
            for sound in ipa.split(',') {
                if sound.is_empty() {
                    return Err(usage.into());
                }
                let (mapped, nearest) = musebots_vocaltract::phones::phones_in(sound, tag).ok_or_else(|| format!("{tag}: unknown phone {sound}"))?;
                if nearest {
                    near.push(sound.to_string());
                }
                names.extend(mapped);
            }
            Ok(names)
        }
        _ => Err(usage.into()),
    }
}

#[test]
fn preloads_use_the_phrases_language_mapping() {
    let read = |line: &str| prepare(line.split_whitespace(), &mut Vec::new());
    for tag in ["en-us", "la"] {
        let wanted: Vec<_> = ["k", "i", "r"].into_iter().flat_map(|ipa| musebots_vocaltract::phones::phones_in(ipa, tag).unwrap().0).collect();
        assert_eq!(read(&format!("lang={tag} phones=k,i,r")).unwrap(), wanted);
    }
    assert_eq!(read("all").unwrap().len(), musebots_vocaltract::inventory::inventory().phones.len());
    for bad in ["", "all lang=la", "lang=la phones=i,", "lang=en phones=unknown"] {
        assert!(read(bad).is_err(), "{bad}");
    }
}
