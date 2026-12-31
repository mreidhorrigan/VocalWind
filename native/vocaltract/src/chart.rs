/*!
    The International Phonetic Alphabet's chart asked of a voice, so that it is known where among the world's sounds the voice
    does not go (languages/ipa-chart.json; vtl-chart; the maps it made, research/VOCALWIND_IPA_MAP.md).

    Each letter is said in the chart's frames, a consonant between two of one vowel and a vowel alone and between two [b]s,
    and each mark on the chart's own examples; and it is the voice's own, whatever language its body has shapes of. What became of it is told by the first of these that went otherwise than the
    letter says: what the reader made of it, a phone of its own or only the nearest there is (phones.rs); what the mouth did, as
    the engine's own record of its breath has it (`v24::passive::Breath`), its passage shut or not, once or beating, its nose's
    port open or not; whether the voice was heard; what the mouth's air was driven by, as an ejective's is by a rising larynx
    and a click's by the tongue; and what a listener takes it for, which another program says of the sounds kept here. What a
    letter asks of each is in the chart's `manners`, by what the manner's name means, and holds nothing of how a voice is made. */
use crate::inventory::language_file;
use crate::laws::median;
use crate::manner::Manner;
use crate::measures::{self, Course, Segment};
use crate::phones::phones_in;
use crate::pieces::Work;
use crate::ssml::{self, Settings};
use crate::v24::constants::{AMBIENT_DENSITY_CGS, AUDIO_SAMPLING_RATE_HZ};
use crate::v24::gestural::{CURVE_SAMPLING_RATE, NUM_CHUNK_SAMPLES};
use crate::v24::glottis::FREQUENCY;
use crate::v24::passive::{Breath, Trace};
use crate::v24::performed::Performed;
use crate::v24::swings;
use crate::v24::tract::VocalTract;
use crate::v24::tube::MIN_AREA_CM2;
use crate::v24::voice::Voice;
use musebots_registry::arithmetic::{HALF, PAIR, QUARTER, TRIPLE};
use musebots_registry::units::DPA_PER_CM_H2O;
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;
use std::ops::Range;
use std::path::Path;
use std::sync::OnceLock;

pub mod map;

/// Where a frame has the letter asked, and the mark of stress before a syllable.
const HERE: char = '·';
const STRESS: char = 'ˈ';
/// What the chart's sayings are kept by.
const PIECE: &str = "said";

#[derive(Clone, Copy, Debug, Deserialize, Eq, PartialEq, Serialize)]
#[serde(rename_all = "lowercase")]
pub enum Class {
    Consonant,
    Vowel,
}

/// A letter of the chart: a consonant by its voice, its place and its manner, a vowel by how high and how far forward the tongue is and whether the lips are rounded.
#[derive(Clone, Debug, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Letter {
    pub ipa: String,
    pub class: Class,
    pub voiced: Option<bool>,
    pub place: Option<String>,
    pub manner: Option<String>,
    pub height: Option<String>,
    pub backness: Option<String>,
    pub rounded: Option<bool>,
}

/// A mark of the chart: what it means, and the letters it is asked on.
#[derive(Clone, Debug, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Mark {
    pub means: String,
    pub on: Vec<Marked>,
}

#[derive(Clone, Debug, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Marked {
    pub ipa: String,
    pub class: Class,
}

/// The frames each letter is said in, the letter where `HERE` stands; a marked one is said in the first of them that has sounds beside it.
#[derive(Clone, Debug, Deserialize)]
#[serde(deny_unknown_fields)]
struct Frames {
    consonant: Vec<String>,
    vowel: Vec<String>,
}

/**
    What a manner's name asks of the mouth: how many times its passage is shut, at least and, where that is asked, at most;
    whether the nose's port is open; and what its air is driven by where that is not the lungs alone. */
#[derive(Clone, Debug, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Asks {
    pub shuts: (usize, Option<usize>),
    pub nose: bool,
    #[serde(default)]
    pub air: Option<Air>,
}

#[derive(Clone, Copy, Debug, Deserialize, Eq, PartialEq)]
#[serde(rename_all = "lowercase")]
/// Held over the folds above the breath under them, thinned there, or thinned between two closures.
pub enum Air {
    Out,
    In,
    Pocket,
}

#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Chart {
    #[allow(dead_code)]
    about: String,
    pub source: String,
    frames: Frames,
    places: Vec<String>,
    heights: Vec<String>,
    backnesses: Vec<String>,
    manners: BTreeMap<String, Asks>,
    told: map::Told,
    pub letters: Vec<Letter>,
    pub marks: Vec<Mark>,
}

/// One saying asked of a voice: a letter, or a letter with a mark on it (`means`), in a frame.
#[derive(Clone, Debug)]
pub struct Asked {
    pub ipa: String,
    pub class: Class,
    pub means: Option<String>,
    pub frame: String,
}

impl Asked {
    /// The frame with the letter in it, as it is written.
    pub fn written(&self) -> String {
        self.frame.replace(HERE, &self.ipa)
    }

    /// Whether the frame has sounds beside the letter.
    fn framed(&self) -> bool {
        self.frame.chars().any(|c| c != HERE && c != STRESS)
    }
}

pub fn chart() -> &'static Chart {
    static CHART: OnceLock<Chart> = OnceLock::new();
    CHART.get_or_init(|| serde_json::from_str(&language_file("ipa-chart.json", include_str!("../languages/ipa-chart.json"))).unwrap_or_else(|e| panic!("languages/ipa-chart.json: {e}")))
}

impl Chart {
    /// Every saying of the chart in its order: each letter in each of its frames, then each mark on each of its letters.
    pub fn asked(&self) -> Vec<Asked> {
        let frames = |class: Class| if class == Class::Vowel { &self.frames.vowel } else { &self.frames.consonant };
        let letter = |l: &Letter| -> Vec<Asked> { frames(l.class).iter().map(|f| Asked { ipa: l.ipa.clone(), class: l.class, means: None, frame: f.clone() }).collect() };
        let marked = |m: &Mark| -> Vec<Asked> {
            let one = |on: &Marked| frames(on.class).iter().map(|f| Asked { ipa: on.ipa.clone(), class: on.class, means: Some(m.means.clone()), frame: f.clone() }).find(Asked::framed);
            m.on.iter().filter_map(one).collect()
        };
        self.letters.iter().flat_map(letter).chain(self.marks.iter().flat_map(marked)).collect()
    }

    /// Its consonants' manners, in the order its letters come in.
    fn manners_in_order(&self) -> Vec<&str> {
        let mut out: Vec<&str> = Vec::new();
        self.letters.iter().filter_map(|l| l.manner.as_deref()).for_each(|m| if !out.contains(&m) { out.push(m) });
        out
    }

    /// Every letter, then every marked one, which has no features of its own.
    fn each(&self) -> impl Iterator<Item = (&str, Option<&Letter>)> {
        self.letters.iter().map(|l| (l.ipa.as_str(), Some(l))).chain(self.marks.iter().flat_map(|m| &m.on).map(|on| (on.ipa.as_str(), None)))
    }

    /// What a letter's manner asks of the mouth; none of a vowel.
    pub fn asks(&self, letter: &Letter) -> Option<&Asks> {
        self.manners.get(letter.manner.as_deref()?)
    }
}

/**
    What a mouth and its air did over a sound.

    `middle_cm2`: How wide the passage from the folds to the lips stood where it was narrowest, about the sound's middle.

    `narrowed`: Where the mouth was narrowed for it, none of a sound with nothing beside it.

    `shut_s`: How long the passage was shut each time (s), from the middle of the sound before to the middle of the one after,
    and `cycle_s` how long a cycle of the voice is there: what is shut for less than half of one, the voice's own swing shuts
    and opens in walls that all but touch, and nobody closed it.

    `port_cm2`: How wide the nose's port stood about its middle, and `folds_cm2` how far apart the folds; `folds_shut_s`, how
    long at the longest they stood shut meanwhile, letting no more through than a passage does that is shut: a voice's own
    swing shuts them for less than its cycle.

    `over_cm_h2o`: What the air over the folds was held at against the air outside, and `under_cm_h2o` under them: over the last
    half of its longest closure, where it is shut, else about its middle; and `thinnest_cm_h2o` where it stood lowest anywhere
    between the folds and the lips, a click's pocket between its two closures.

    `swing`: How much of each third of it its folds swing in as loud as a voice, by the breath through them and by what of it
    leaves the body (`v24::swings` `in_thirds`); `swings_s` and `stands_s`, how long they swung where they were laid to stand
    and stood where they were laid to swing; `voiced`: how much of each third a pitch is heard in, which a trill's strikes
    break though its folds go on, and folds that hardly swing still have.

    `levels_db`: How loud it is in each of `measures::BANDS_HZ` over each third, against the vowels beside it.

    `release_s`: When a closure is heard let go, from its beginning; none where no burst is heard.

    `resonances_hz`: Its first three resonances about its middle, as heard. */
#[derive(Clone, Debug, Deserialize, PartialEq, Serialize)]
pub struct Did {
    pub middle_cm2: f64,
    pub narrowed: Option<Narrowed>,
    pub shut_s: Vec<f64>,
    pub cycle_s: f64,
    pub port_cm2: f64,
    pub folds_cm2: f64,
    pub folds_shut_s: f64,
    pub over_cm_h2o: f64,
    pub under_cm_h2o: f64,
    pub thinnest_cm_h2o: f64,
    pub swing: [[f64; TRIPLE]; PAIR],
    pub voiced: [f64; TRIPLE],
    pub swings_s: f64,
    pub stands_s: f64,
    pub levels_db: Option<Course>,
    pub release_s: Option<f64>,
    pub resonances_hz: Option<[f64; TRIPLE]>,
}

/**
    Where a mouth is narrowed for a sound, against the vowels beside it: how far from the lips the slice of its tract is that
    is narrowed the most, out of how long the tract is (cm), how wide that slice stands (cm2), and what share of its width in
    those vowels that is. */
#[derive(Clone, Copy, Debug, Deserialize, PartialEq, Serialize)]
pub struct Narrowed {
    pub from_lips_cm: f64,
    pub of_cm: f64,
    pub area_cm2: f64,
    pub share: f64,
}

impl Narrowed {
    /// By the tract as it stands about the middle of the sound `k` of a performed saying's `sounds` and of those beside it.
    fn over(tract: &mut VocalTract, frames: &[(Vec<f64>, Vec<f64>)], sounds: &[Segment], k: usize) -> Option<Narrowed> {
        let mut at = |s: &Segment| -> Vec<(f64, f64)> {
            let frame = (HALF * (s.begin_s + s.end_s) * f64::from(AUDIO_SAMPLING_RATE_HZ) / NUM_CHUNK_SAMPLES as f64) as usize;
            tract.calculate(&frames[frame.min(frames.len() - 1)].0);
            tract.tube_section.iter().map(|t| (t.area.max(MIN_AREA_CM2), t.length)).collect()
        };
        let beside = |j: Option<usize>| j.and_then(|j| sounds.get(j)).filter(|s| !s.phone.is_empty());
        let (before, after) = (at(beside(k.checked_sub(1))?), at(beside(Some(k + 1))?));
        let own = at(&sounds[k]);
        let share = |i: usize| own[i].0 / (before[i].0 * after[i].0).sqrt();
        let most = (0..own.len()).min_by(|a, b| share(*a).total_cmp(&share(*b)))?;
        let length = |some: &[(f64, f64)]| some.iter().map(|(_, length)| length).sum::<f64>();
        Some(Narrowed { from_lips_cm: length(&own[most + 1..]) + HALF * own[most].1, of_cm: length(&own), area_cm2: own[most].0, share: share(most) })
    }
}

/// What a letter came to: the phones it was read as, `nearest` where they are none of its own; when it was said on its sound's own line (s); what was warned of; and what the mouth did. Or why it was not said.
#[derive(Clone, Debug, Deserialize, Serialize)]
pub struct Said {
    pub ipa: String,
    pub written: String,
    pub phones: Vec<String>,
    pub nearest: bool,
    pub span_s: [f64; PAIR],
    pub warnings: Vec<String>,
    pub refused: Option<String>,
    pub did: Option<Did>,
}

/// Which phones of the voice a letter is, and whether they are only the nearest it has; none where it is not read at all.
pub fn read_as(ipa: &str) -> Option<(Vec<&'static str>, bool)> {
    phones_in(ipa, "")
}

/// The runs of `shut` steps, each from its first to past its last.
fn spells(shut: impl Iterator<Item = bool>) -> Vec<Range<usize>> {
    let mut out: Vec<Range<usize>> = Vec::new();
    for (at, _) in shut.enumerate().filter(|(_, is)| *is) {
        match out.last_mut() {
            Some(last) if last.end == at => last.end = at + 1,
            _ => out.push(at..at + 1),
        }
    }
    out
}

impl Did {
    /// What was done over the sound `k` of `sounds`, on their own time, by the record of the breath, `rate` of it a second, by the sound itself, at the engine's rate, and by its folds' swings beside what was laid for them.
    fn over(sounds: &[Segment], k: usize, (breath, rate): (&[Breath], f64), sound: &[f64], folds: (f64, f64), narrowed: Option<Narrowed>, hz: f64) -> Result<Did, String> {
        let middle = |s: &Segment| HALF * (s.begin_s + s.end_s);
        let at = |s: f64| ((s * rate).max(0.0) as usize).min(breath.len());
        let own = &sounds[k];
        let quarter = QUARTER * (own.end_s - own.begin_s);
        let about = &breath[at(own.begin_s + quarter)..at(own.end_s - quarter)];
        let wide = &breath[at(k.checked_sub(1).map_or(own.begin_s, |j| middle(&sounds[j])))..at(sounds.get(k + 1).map_or(own.end_s, middle))];
        let shut = spells(wide.iter().map(|b| b.least <= MIN_AREA_CM2));
        let held = shut.iter().max_by_key(|run| run.len()).map_or(about, |run| &wide[run.start + run.len() / PAIR..run.end]);
        let of = |of: fn(&Breath) -> f64| median(about.iter().map(of).collect());
        let mean = |of: fn(&Breath) -> f64| held.iter().map(of).sum::<f64>() / held.len().max(1) as f64 / DPA_PER_CM_H2O;
        let read_hz = f64::from(AUDIO_SAMPLING_RATE_HZ);
        let resonances = measures::formants(sound, read_hz, sounds)?[k][1];
        let through_shut = |b: &Breath| MIN_AREA_CM2 * (PAIR as f64 * (b.under - b.over).abs() / AMBIENT_DENSITY_CGS).sqrt();
        let folds_shut = spells(wide.iter().map(|b| b.flow <= through_shut(b)));
        Ok(Did {
            middle_cm2: of(|b| b.least),
            narrowed,
            shut_s: shut.iter().map(|run| run.len() as f64 / rate).collect(),
            cycle_s: 1.0 / hz,
            port_cm2: of(|b| b.port),
            folds_cm2: of(|b| b.gap),
            folds_shut_s: folds_shut.iter().map(Range::len).max().unwrap_or_default() as f64 / rate,
            over_cm_h2o: mean(|b| b.over),
            under_cm_h2o: mean(|b| b.under),
            thinnest_cm_h2o: mean(|b| b.thinnest),
            swing: swings::in_thirds(&swings::swings(breath, rate, |_| hz), sounds, k),
            voiced: measures::voicing(sound, read_hz, sounds)?[k],
            swings_s: folds.0,
            stands_s: folds.1,
            levels_db: measures::courses(sound, read_hz, sounds)?[k],
            release_s: measures::breaks(sound, read_hz, sounds)?[k].and_then(|b| b.release_s),
            resonances_hz: resonances.map(|peaks| peaks.map(|p| p.hz)),
        })
    }
}

/// Which of a saying's sounds are the letter asked: all between the first and the last where its frame has sounds beside it, else all; none where the letter was read together with one of those.
fn asked_among(sounds: &[Segment], framed: bool) -> Option<Range<usize>> {
    let said: Vec<usize> = (0..sounds.len()).filter(|&k| !sounds[k].phone.is_empty()).collect();
    match (framed, said.as_slice()) {
        (true, [_, first, .., last]) => Some(*first..*last),
        (false, [first, .., last]) => Some(*first..last + 1),
        (false, [only]) => Some(*only..only + 1),
        _ => None,
    }
}

/// A saying asked of `voice` in a language, sounded, and written to `file` (32-bit floats from its score's start): what it came to.
fn say(voice: &Voice, settings: &Settings, tail_s: f64, language: &str, asked: &Asked, file: &Path) -> Result<Said, String> {
    let (phones, nearest) = read_as(&asked.ipa).map_or((Vec::new(), true), |(p, nearest)| (p.iter().map(|p| p.to_string()).collect(), nearest));
    let written = asked.written();
    let refused = |why: String| Said { ipa: asked.ipa.clone(), written: written.clone(), phones: phones.clone(), nearest, span_s: [0.0; PAIR], warnings: Vec::new(), refused: Some(why), did: None };
    let document = format!("<speak xml:lang=\"{language}\"><phoneme alphabet=\"ipa\" ph=\"{written}\">ah</phoneme></speak>");
    let mut reading = match ssml::read(&document, settings) {
        Ok(reading) => reading,
        Err(why) => return Ok(refused(why)),
    };
    if let Some(manner) = &settings.manner {
        reading.retime(manner);
    }
    let mut tract = voice.speaker.tract.clone();
    let performed = voice.perform(&mut reading, settings, &mut tract, tail_s)?;
    let [one]: [Performed; 1] = performed.try_into().map_err(|all: Vec<Performed>| format!("{written}: {} utterances", all.len()))?;
    let Some(range) = asked_among(&one.sounds, asked.framed()) else {
        return Ok(refused(format!("read together with what is beside it: {}", one.sounds.iter().map(|s| s.phone.as_str()).collect::<Vec<_>>().join(" "))));
    };
    let (sound, mut synth) = voice.sound_performed(&tract, &reading, &one, Trace::breath(), None);
    let breath = synth.passive.as_mut().map(|passive| passive.trace.take_breath()).unwrap_or_default();
    if breath.is_empty() {
        return Err("the chart is read off the passive core's record of the breath: acoustics=vocalwind is asked for".into());
    }
    let rate = f64::from(AUDIO_SAMPLING_RATE_HZ) * voice.steps() as f64;
    let swung = &one.swung(&breath, rate)?[range.clone()];
    let folds = swung.iter().fold((0.0, 0.0), |(swings, stands), x| (swings + x.swings_s, stands + x.stands_s));
    let own = Segment { end_s: one.sounds[range.end - 1].end_s, ..one.sounds[range.start].clone() };
    let span_s = [own.begin_s, own.end_s];
    let sounds: Vec<Segment> = one.sounds[..range.start].iter().cloned().chain([own]).chain(one.sounds[range.end..].iter().cloned()).collect();
    let narrowed = Narrowed::over(&mut tract, &one.score.frames_of(&one.curves), &sounds, range.start);
    let hz = &one.curves.glottis[FREQUENCY];
    let hz = hz[((HALF * (span_s[0] + span_s[1]) * CURVE_SAMPLING_RATE as f64) as usize).min(hz.len() - 1)];
    let did = Did::over(&sounds, range.start, (&breath, rate), &sound, folds, narrowed, hz)?;
    std::fs::write(file, sound.iter().flat_map(|x| (*x as f32).to_le_bytes()).collect::<Vec<u8>>()).map_err(|e| format!("{}: {e}", file.display()))?;
    Ok(Said { ipa: asked.ipa.clone(), written, phones, nearest, span_s, warnings: reading.warnings.clone(), refused: None, did: Some(did) })
}

/// The sound kept of the chart's saying `at` in `folder`.
fn sound_of(folder: &Path, at: usize) -> std::path::PathBuf {
    folder.join(format!("{PIECE}-{at}.f32"))
}

/// The whole chart, or those of its sayings `only` names, said by a voice with its own mouth's shapes and in a language's times, each kept with its sound in the work's folder; a letter the chart has voiced is voiced throughout, however much of it the language's speakers let go.
pub fn said(voice: &Voice, settings: &Settings, tail_s: f64, language: &str, work: &Work, only: &dyn Fn(&Asked) -> bool) -> Result<Vec<Said>, String> {
    let folder = work.kept.as_ref().ok_or("kept= names the folder its sounds are kept in")?;
    let asked: Vec<(usize, (usize, Asked))> = chart().asked().into_iter().enumerate().filter(|(_, a)| only(a)).map(|(at, a)| (at, (at, a))).collect();
    let voiced = Settings { manner: Some(Manner { voicing: 1.0, ..settings.manner.clone().unwrap_or_default() }), ..settings.clone() };
    let own = voice.of_no_language();
    work.some(PIECE, &asked, |(at, a)| say(&own, &voiced, tail_s, language, a, &sound_of(folder, *at)))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_chart_is_whole_and_every_manner_says_what_it_asks() {
        let chart = chart();
        let consonants: Vec<&Letter> = chart.letters.iter().filter(|l| l.class == Class::Consonant).collect();
        assert!(consonants.iter().all(|l| chart.asks(l).is_some() && l.voiced.is_some() && l.place.is_some()), "{:?}", consonants.iter().filter(|l| chart.asks(l).is_none()).map(|l| (&l.ipa, &l.manner)).collect::<Vec<_>>());
        assert!(chart.letters.iter().filter(|l| l.class == Class::Vowel).all(|l| l.height.is_some() && l.backness.is_some() && l.rounded.is_some()));
        let mut letters: Vec<&str> = chart.letters.iter().map(|l| l.ipa.as_str()).collect();
        letters.sort_unstable();
        letters.dedup();
        assert_eq!(letters.len(), chart.letters.len(), "a letter twice");
        assert!(chart.asked().iter().all(|a| a.written().contains(&a.ipa) && !a.written().contains(HERE)));
        assert!(chart.asked().iter().filter(|a| a.means.is_some()).all(Asked::framed));
    }

    #[test]
    fn a_passages_shuttings_are_told_one_by_one() {
        let shut = [false, true, true, false, true, false, false, true, true, true];
        assert_eq!(spells(shut.into_iter()), [1..3, 4..5, 7..10]);
        assert!(spells([false, false].into_iter()).is_empty());
    }

    #[test]
    fn a_letter_read_with_its_neighbour_is_not_taken_for_itself() {
        let sounds = |names: &[&str]| -> Vec<Segment> { names.iter().enumerate().map(|(k, n)| Segment::of(n, 0, k as f64, k as f64 + 1.0)).collect() };
        assert_eq!(asked_among(&sounds(&["a", "t", "h", "a", ""]), true), Some(1..3));
        assert_eq!(asked_among(&sounds(&["a:6", "a"]), true), None);
        assert_eq!(asked_among(&sounds(&["", "a"]), false), Some(1..2));
    }
}
