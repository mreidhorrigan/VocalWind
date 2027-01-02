/*!
    The chart's sayings judged by what their letters ask, and laid out in the chart's own rows and columns, so that where a voice
    is dark is seen at once and why is told by its causes (src/chart.rs; vtl-chart map; research/VOCALWIND_IPA_MAP.md). */
use super::{chart, Air, Asked, Class, Did, Hissed, Hissing, Letter, Passage, Said, Teeth, PIECE};
use crate::pieces;
use musebots_registry::arithmetic::{HALF, PAIR, TRIPLE};
use serde::Deserialize;
use std::collections::BTreeMap;
use std::fmt::Write;
use std::path::Path;

/// The place whose closures are its folds' own.
const GLOTTAL: &str = "glottal";
/// What another program heard of a folder's sounds is kept in, by which saying.
const HEARD: &str = "heard.json";

/// What went otherwise than a letter asks: in the order it is looked for.
#[derive(Clone, Copy, Debug, Eq, Ord, PartialEq, PartialOrd)]
pub enum Astray {
    Unread,
    Nearest,
    Open,
    Shut,
    Nose,
    Mute,
    Voiced,
    Air,
    Hiss,
}

impl Astray {
    const ALL: [Astray; 9] = [Astray::Unread, Astray::Nearest, Astray::Open, Astray::Shut, Astray::Nose, Astray::Mute, Astray::Voiced, Astray::Air, Astray::Hiss];

    pub fn told(self) -> &'static str {
        match self {
            Astray::Unread => "not read, or refused",
            Astray::Nearest => "read as the nearest sound the voice has",
            Astray::Open => "its passage shut fewer times than it asks",
            Astray::Shut => "its passage shut more times than it asks",
            Astray::Nose => "its nose open where it is to be shut, or shut where it is to be open",
            Astray::Mute => "no voice where it is voiced",
            Astray::Voiced => "a voice where it is voiceless",
            Astray::Air => "its air not driven as it asks",
            Astray::Hiss => "its noise not made where and how its place makes it",
        }
    }
}

/// What a listener put a saying beside: how many of people's letters stood nearer to it than its own, and the nearest of all, the first first.
#[derive(Clone, Debug, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Heard {
    pub before: usize,
    pub nearest: Vec<String>,
}

/// How far a listener may have put a letter from itself: heard as itself where fewer than `itself` of people's letters stand nearer, near it where fewer than `near` do.
#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
pub(super) struct Told {
    itself: usize,
    near: usize,
}

/// A letter in one voice: said and heard as it asks everywhere, somewhere, nowhere; or not said yet.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
enum Light {
    Lit,
    Dim,
    Dark,
    Unsaid,
}

impl Light {
    fn sign(self) -> char {
        match self {
            Light::Lit => '●',
            Light::Dim => '◐',
            Light::Dark => '○',
            Light::Unsaid => '·',
        }
    }
}

/// Whether a voice is there in the middle of a saying, and whether one is heard where none should be: its folds swing as loud as a voice, or fainter at a pitch that is heard; and what leaves the body as they swing is as loud, which a hiss's own noise can be where they stand.
fn voice_in(did: &Did) -> (bool, bool) {
    let middle = |thirds: [f64; TRIPLE]| thirds[TRIPLE / PAIR] >= HALF;
    let [through, heard] = did.swing.map(middle);
    (through || middle(did.voiced), through && heard)
}

/// Whether a noise was made as a place's hiss is: in its passage; and either at the teeth, its passage no further from their edge than `at_teeth_cm`, and most of a tongue's force spent in it, or with most of it striking them. The folds' own is told by how they stand (`Astray::Voiced`): a narrow vowel beside an [h] hisses too, and louder.
pub(super) fn hissed(asked: &Hissing, at_teeth_cm: f64, did: &Hissed) -> bool {
    let at_their_edge = did.behind_teeth_cm.map(|cm| cm.abs() <= at_teeth_cm);
    asked.by == Passage::Folds
        || did.by == asked.by
            && match (asked.by, asked.teeth) {
                (Passage::Tongue, Some(Teeth::At)) => did.on_teeth < HALF && at_their_edge == Some(true),
                (_, Some(Teeth::At)) => at_their_edge != Some(false),
                (_, Some(Teeth::Struck)) => did.on_teeth >= HALF,
                (_, None) => true,
            }
}

/// What a saying's mouth and air did that a consonant's letter does not ask: a closing shorter than half a cycle of the voice being its walls' flutter, and a glottal sound's closings its folds', where they miss a beat. Nothing of a letter whose manner asks nothing.
pub(super) fn astray_from(letter: &Letter, did: &Did) -> Vec<Astray> {
    let Some(asks) = chart().asks(letter) else { return Vec::new() };
    let glottal = letter.place.as_deref() == Some(GLOTTAL);
    let closings = if glottal { usize::from(did.folds_shut_s > did.cycle_s) } else { did.shut_s.iter().filter(|s| **s > HALF * did.cycle_s).count() };
    let (voiced, heard) = voice_in(did);
    let stops_the_voice = glottal && asks.shuts.0 > 0;
    let driven = match asks.air {
        None => true,
        Some(Air::Out) => did.over_cm_h2o > did.under_cm_h2o,
        Some(Air::In) => did.over_cm_h2o < 0.0,
        Some(Air::Pocket) => did.thinnest_cm_h2o < -did.under_cm_h2o,
    };
    [
        (closings < asks.shuts.0, Astray::Open),
        (asks.shuts.1.is_some_and(|most| closings > most), Astray::Shut),
        (asks.nose != (did.port_cm2 > crate::v24::tube::MIN_AREA_CM2), Astray::Nose),
        (letter.voiced == Some(true) && !voiced, Astray::Mute),
        (letter.voiced == Some(false) && heard && !stops_the_voice, Astray::Voiced),
        (!driven, Astray::Air),
        (chart().hissing(letter).is_some_and(|asked| !did.hiss.is_some_and(|did| hissed(&asked, chart().at_teeth_cm, &did))), Astray::Hiss),
    ]
    .into_iter()
    .filter_map(|(is, what)| is.then_some(what))
    .collect()
}

/// Everything a saying of a letter did otherwise, none where it did as asked.
pub fn astray(said: &Said, letter: Option<&Letter>) -> Vec<Astray> {
    let Some(did) = &said.did else { return vec![Astray::Unread] };
    let mouth = letter.map_or_else(Vec::new, |l| match chart().asks(l) {
        Some(_) => astray_from(l, did),
        None => (!voice_in(did).0).then_some(Astray::Mute).into_iter().collect(),
    });
    said.nearest.then_some(Astray::Nearest).into_iter().chain(mouth).collect()
}

/// One voice's chart: what it is called, each of the chart's sayings as it said it, and what a listener put some of them beside.
pub struct Charted {
    pub name: String,
    said: Vec<Option<Said>>,
    heard: BTreeMap<usize, Heard>,
}

impl Charted {
    /// A voice's chart from the folder its sayings were kept in (`said`), and what was heard of them there.
    pub fn read(name: &str, folder: &Path) -> Result<Charted, String> {
        let said: Vec<Option<Said>> = (0..chart().asked().len()).map(|at| pieces::read(&pieces::kept(folder, PIECE, at))).collect();
        if said.iter().all(Option::is_none) {
            return Err(format!("{}: nothing of the chart is kept there", folder.display()));
        }
        let file = folder.join(HEARD);
        let heard = if file.exists() { pieces::read(&file).ok_or_else(|| format!("{}: not what was heard, by which saying", file.display()))? } else { BTreeMap::new() };
        Ok(Charted { name: name.into(), said, heard })
    }

    fn light(&self, asked: &[(usize, Asked)], letter: Option<&Letter>) -> Light {
        let told = &chart().told;
        let frames: Vec<bool> = asked.iter().filter_map(|(at, _)| self.said[*at].as_ref()).map(|s| astray(s, letter).is_empty()).collect();
        let before = asked.iter().filter_map(|(at, _)| self.heard.get(at)).map(|h| h.before).min();
        if frames.is_empty() {
            Light::Unsaid
        } else if frames.iter().all(|as_asked| !as_asked) || before.is_some_and(|n| n >= told.near) {
            Light::Dark
        } else if frames.iter().all(|as_asked| *as_asked) && before.is_none_or(|n| n < told.itself) {
            Light::Lit
        } else {
            Light::Dim
        }
    }
}

/// The chart's sayings of one letter, or of one letter with a mark on it, each with its place among them all.
fn sayings(ipa: &str) -> Vec<(usize, Asked)> {
    chart().asked().into_iter().enumerate().filter(|(_, a)| a.ipa == ipa).collect()
}

/// A letter and its sign in each voice.
fn cell(letter: &Letter, voices: &[Charted]) -> String {
    let signs: String = voices.iter().map(|v| v.light(&sayings(&letter.ipa), Some(letter)).sign()).collect();
    format!("{} {signs}", letter.ipa)
}

/// The letters that `row` and `column` name, a table of them: the rows and the columns in the order asked, those with no letter left out.
fn table(voices: &[Charted], class: Class, rows: &[&str], columns: &[&str], of: impl Fn(&Letter) -> (Option<&str>, Option<&str>)) -> String {
    let letters: Vec<&Letter> = chart().letters.iter().filter(|l| l.class == class).collect();
    let at = |row: &str, column: &str| -> Vec<String> { letters.iter().filter(|l| of(l) == (Some(row), Some(column))).map(|l| cell(l, voices)).collect() };
    let mut out = format!("| | {} |\n|{}\n", columns.join(" | "), "---|".repeat(columns.len() + 1));
    for row in rows {
        let cells: Vec<String> = columns.iter().map(|column| at(row, column).join("<br>")).collect();
        writeln!(out, "| {row} | {} |", cells.join(" | ")).unwrap_or_default();
    }
    out
}

/// What went astray in some voice, a line a cause: each letter with the frames it did so in, where not in all of them.
fn causes(voices: &[Charted]) -> String {
    let mut out = String::new();
    for what in Astray::ALL {
        for voice in voices {
            let told: Vec<String> = chart()
                .each()
                .filter_map(|(ipa, letter)| {
                    let asked: Vec<(usize, Asked)> = sayings(ipa).into_iter().filter(|(at, _)| voice.said[*at].is_some()).collect();
                    let so: Vec<&Asked> = asked.iter().filter(|(at, _)| voice.said[*at].as_ref().is_some_and(|s| astray(s, letter).contains(&what))).map(|(_, a)| a).collect();
                    let where_ = if so.len() == asked.len() { String::new() } else { format!(" ({})", so.iter().map(|a| a.written()).collect::<Vec<_>>().join(" ")) };
                    (!so.is_empty()).then(|| format!("{ipa}{where_}"))
                })
                .collect();
            if !told.is_empty() {
                writeln!(out, "- *{}*, {}: {}", what.told(), voice.name, told.join(", ")).unwrap_or_default();
            }
        }
    }
    out
}

/// What each voice's letters were heard as where people's of themselves were not among the nearest.
fn mistaken(voices: &[Charted]) -> String {
    let mut out = String::new();
    for voice in voices {
        let asked = chart().asked();
        let far = |(at, h): (&usize, &Heard)| (h.before >= chart().told.itself).then(|| format!("{} ({}: {})", asked[*at].ipa, h.before + 1, h.nearest.join(" ")));
        let told: Vec<String> = voice.heard.iter().filter_map(far).collect();
        if !told.is_empty() {
            writeln!(out, "- {}: {}", voice.name, told.join(", ")).unwrap_or_default();
        }
    }
    out
}

/// The whole map of some voices, in Markdown: the chart's consonants and its vowels, each letter signed for each voice in the order given; what went astray, by its cause; and what was heard as another letter.
pub fn map(voices: &[Charted]) -> String {
    let of = |some: &'static [String]| some.iter().map(String::as_str).collect::<Vec<_>>();
    let chart = chart();
    let consonants = table(voices, Class::Consonant, &chart.manners_in_order(), &of(&chart.places), |l| (l.manner.as_deref(), l.place.as_deref()));
    let vowels = table(voices, Class::Vowel, &of(&chart.heights), &of(&chart.backnesses), |l| (l.height.as_deref(), l.backness.as_deref()));
    let names: Vec<&str> = voices.iter().map(|v| v.name.as_str()).collect();
    format!("Signs in the order {}.\n\n{consonants}\n{vowels}\n{}\nHeard as others (how many stood as near, and the nearest):\n\n{}", names.join(", "), causes(voices), mistaken(voices))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// What a mouth does that does just what a consonant's letter asks.
    fn as_asked(letter: &Letter) -> Did {
        let (asks, glottal) = (chart().asks(letter).unwrap(), letter.place.as_deref() == Some(GLOTTAL));
        let made = |hissing: Hissing| Hissed { by: hissing.by, dpa: 20.0, next_dpa: 1.0, on_teeth: if hissing.teeth == Some(Teeth::Struck) { 1.0 } else { 0.0 }, behind_teeth_cm: Some(0.0) };
        Did {
            middle_cm2: 1.0,
            narrowed: None,
            shut_s: vec![0.05; if glottal { 0 } else { asks.shuts.0 }],
            cycle_s: 0.01,
            port_cm2: if asks.nose { 0.5 } else { 0.0 },
            folds_cm2: 0.0,
            folds_shut_s: if glottal && asks.shuts.0 > 0 { 0.05 } else { 0.0 },
            over_cm_h2o: match asks.air {
                Some(Air::Out) => 20.0,
                Some(Air::In) => -3.0,
                _ => 5.0,
            },
            under_cm_h2o: 8.0,
            thinnest_cm_h2o: if asks.air == Some(Air::Pocket) { -100.0 } else { 0.0 },
            swing: [[f64::from(letter.voiced == Some(true)); 3]; 2],
            voiced: [0.0; 3],
            swings_s: 0.0,
            stands_s: 0.0,
            levels_db: None,
            release_s: None,
            hiss: chart().hissing(letter).map(made),
            parts_cm2: None,
            opens_cm2_s: None,
            resonances_hz: None,
        }
    }

    fn letter(ipa: &str) -> &'static Letter {
        chart().letters.iter().find(|l| l.ipa == ipa).unwrap()
    }

    /** A mouth that does what a letter asks is not astray, whatever the letter; and one that does otherwise in one thing is told by that thing and nothing else. */
    #[test]
    fn a_letter_goes_astray_by_what_its_mouth_did_otherwise() {
        for l in chart().letters.iter().filter(|l| chart().asks(l).is_some()) {
            assert_eq!(astray_from(l, &as_asked(l)), [], "{}", l.ipa);
        }
        let told = |ipa: &str, but: &dyn Fn(&mut Did)| {
            let mut did = as_asked(letter(ipa));
            but(&mut did);
            astray_from(letter(ipa), &did)
        };
        assert_eq!(told("n", &|did| did.port_cm2 = 0.0), [Astray::Nose]);
        assert_eq!(told("r", &|did| did.shut_s = vec![0.02]), [Astray::Open]);
        assert_eq!(told("r", &|did| did.shut_s = vec![0.02, 0.004]), [Astray::Open]);
        assert_eq!(told("s", &|did| did.shut_s = vec![0.05]), [Astray::Shut]);
        assert_eq!(told("d", &|did| did.swing[0] = [1.0, 0.0, 1.0]), [Astray::Mute]);
        assert_eq!(told("d", &|did| did.swing[1] = [0.0; 3]), []);
        assert_eq!(told("z", &|did| (did.swing, did.voiced) = ([[0.0; 3]; 2], [1.0; 3])), []);
        assert_eq!(told("t", &|did| did.swing = [[0.0, 1.0, 0.0]; 2]), [Astray::Voiced]);
        assert_eq!(told("t", &|did| did.swing[0] = [1.0; 3]), []);
        assert_eq!(told("s", &|did| did.swing[1] = [1.0; 3]), []);
        assert_eq!(told("ʔ", &|did| did.folds_shut_s = 0.0), [Astray::Open]);
        for (ipa, over, thinnest) in [("tʼ", 7.0, 0.0), ("ɓ", 1.0, 0.0), ("ǃ", 5.0, -7.0)] {
            assert_eq!(told(ipa, &|did| (did.over_cm_h2o, did.thinnest_cm_h2o) = (over, thinnest)), [Astray::Air], "{ipa}");
        }
    }

    /** A "th" whose jet crosses a gap to the teeth, or whose passage is far behind them, is none, nor an [s] whose air is forced through between the
        teeth; a hiss made in another passage than its place's is astray whatever it strikes, and one that blows nowhere. An [h] is not, whose
        breath may hiss louder in a narrow vowel beside it than in the folds that let it through. */
    #[test]
    fn a_hiss_goes_astray_where_it_is_made_as_another_is() {
        let told = |ipa: &str, but: &dyn Fn(&mut Hissed)| {
            let mut did = as_asked(letter(ipa));
            but(did.hiss.as_mut().unwrap());
            astray_from(letter(ipa), &did)
        };
        for th in ["θ", "ð"] {
            assert_eq!(told(th, &|hiss| hiss.on_teeth = 0.9), [Astray::Hiss], "{th}");
            assert_eq!(told(th, &|hiss| hiss.behind_teeth_cm = Some(5.0)), [Astray::Hiss], "{th}");
        }
        for sibilant in ["s", "z", "ʃ", "ʒ", "tʃ", "dʒ"] {
            assert_eq!(told(sibilant, &|hiss| hiss.on_teeth = 0.1), [Astray::Hiss], "{sibilant}");
        }
        for (ipa, by) in [("f", Passage::Tongue), ("s", Passage::Folds), ("x", Passage::Lips)] {
            assert_eq!(told(ipa, &|hiss| hiss.by = by), [Astray::Hiss], "{ipa}");
        }
        assert_eq!(told("h", &|hiss| hiss.by = Passage::Tongue), []);
        assert_eq!(told("ɬ", &|hiss| hiss.on_teeth = 0.0), []);
        let silent = Did { hiss: None, ..as_asked(letter("f")) };
        assert_eq!(astray_from(letter("f"), &silent), [Astray::Hiss]);
        assert!(["t", "n", "l", "ɹ", "ɧ"].iter().all(|ipa| chart().hissing(letter(ipa)).is_none()));
    }

    /** A voice's letter is lit where it is said as asked in every frame and heard as itself, dim where it is not in one or where some others stand nearer, dark where it is said so in none or taken for others altogether, and unsaid where nothing was said of it. */
    #[test]
    fn a_letters_light_is_what_it_did_and_what_it_was_heard_as() {
        let asked = chart().asked();
        let said = |a: &Asked| {
            Said { ipa: a.ipa.clone(), written: a.written(), phones: Vec::new(), nearest: false, span_s: [0.0, 0.1], warnings: Vec::new(), refused: None, did: Some(as_asked(letter(&a.ipa))) }
        };
        let voice = |but: &dyn Fn(usize, &mut Said), heard: &[(usize, usize)]| {
            let each = |(at, a): (usize, &Asked)| (a.ipa == "d").then(|| said(a)).map(|mut s| {
                but(at, &mut s);
                s
            });
            let heard = heard.iter().map(|(at, before)| (*at, Heard { before: *before, nearest: vec!["t".into(), "ɖ".into(), "n".into()] })).collect();
            Charted { name: "one".into(), said: asked.iter().enumerate().map(each).collect(), heard }
        };
        let first = sayings("d")[0].0;
        let mute = |s: &mut Said| s.did.as_mut().unwrap().swing = [[0.0; 3]; 2];
        let light = |v: &Charted, ipa: &str| v.light(&sayings(ipa), Some(letter(ipa)));
        assert_eq!(light(&voice(&|_, _| {}, &[]), "d"), Light::Lit);
        assert_eq!(light(&voice(&|_, _| {}, &[(first, 1)]), "d"), Light::Lit);
        assert_eq!(light(&voice(&|_, _| {}, &[(first, 5)]), "d"), Light::Dim);
        assert_eq!(light(&voice(&|_, _| {}, &[(first, 30)]), "d"), Light::Dark);
        assert_eq!(light(&voice(&|at, s| if at == first { mute(s) }, &[]), "d"), Light::Dim);
        assert_eq!(light(&voice(&|_, s| mute(s), &[]), "d"), Light::Dark);
        assert_eq!(light(&voice(&|_, _| {}, &[]), "t"), Light::Unsaid);
        let map = map(&[voice(&|_, _| {}, &[]), voice(&|at, s| if at == first { mute(s) }, &[(first, 5)])]);
        assert!(map.contains("d ●◐") && map.contains("t ··"), "{map}");
        assert!(map.contains(&format!("- *{}*, one: d ({})", Astray::Mute.told(), asked[first].written())) && map.contains("- one: d (6: t ɖ n)"), "{map}");
    }
}
