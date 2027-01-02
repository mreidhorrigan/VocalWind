/*!
    How a language's own speakers time each sound (languages/timing.json; research/VOCALWIND_LANGUAGES.md, "English"): how
    long it is, and how a consonant breaks the voice. A length is the sound's own times what its place does to it -- its
    stress, whether a pause or its word's end follows, the consonant that closes its syllable, the consonants beside it.
    The products form of Klatt's rules (D. H. Klatt 1976, "Linguistic uses of segmental duration in English: Acoustic and
    perceptual evidence", J. Acoust. Soc. Am. 59, 1208-1221, doi:10.1121/1.380986) and of J. P. H. van Santen's laws of
    measured lengths (1992, "Contextual effects on vowel duration", Speech Communication 11, 513-546,
    doi:10.1016/0167-6393(92)90027-5): the logarithm of a length is a sum, and one speaker's law the sums nearest their
    lengths (laws.rs).

    A plosive's voice onset time is a law of the same form, the voiceless ones' apart from the voiced ones', whose place
    does not aspirate them; and so is how long its closure, or an affricate's, is held. When the voice stops in a
    voiceless consonant and in an [h], when it is back after one, and when it stops at a phrase's end are the speaker's
    medians. How much of a voiced fricative is voiced is a law of its thirds: beside a pause or a voiceless sound an
    American's [z] is an [s] but for its beginning, and hisses as one. It is each sound's own, and what a pause or a
    voiceless sound beside it takes is told only of the sounds it was heard beside often: a sentence's first voiced
    fricative is a [\u{f0}] all but always, its voice late, and says nothing of a [z] or a [v].

    Each is one recorded speaker's, measured on the reader's own phones: the corpus's sentences are read by the reader
    (ssml.rs), its phones laid beside the corpus's labels (corpora.rs `beside`), and each takes the time the speaker gave
    it (measures.rs `breaks`, the voice's). So what the reader lays is what was measured of the same phone under the same
    stress. A speaker between several is theirs weighed (`between`); the reader's own is one of its language's, or some of
    them where that is asked (corpora.rs `Performer`). A manner's factors (manner.rs) move it from there, and a language
    not measured keeps eSpeak NG's lengths and VocalTractLab's onsets. */
use crate::corpora::{self, Made, Measured, Performer};
use crate::inventory::{language_file, phone, Kind, Manner};
use crate::laws::{distances, nearest_sums, Said, Terms, ThirdsLaw, LEAST_SAID, RESTS_TOKENS};
use crate::segments::{is_nucleus, is_voiced};
use crate::v24::segments::Breaks;
use crate::varieties;
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;
use std::sync::OnceLock;
use musebots_registry::arithmetic::{PAIR, THREE, TRIPLE};

/**
    What moves a sound's length beyond its own.

    Of a nucleus: `Stressed` and `HalfStressed` its stress, primary or secondary; `LastStressed` and `LastUnstressed` a
    phrase's last, with a stress or none -- a phrase ends where the text's punctuation ends it, or a speaker paused;
    `WordLast` its word's last and `MoreInWord` one of several in its word; `BeforeVoiceless`, `BeforeVoiced` and
    `BeforeSonorant` the consonant after it in its word, a voiceless one, a voiced plosive or fricative, or a nasal,
    lateral or glide; `LastBeforeVoiceless`, `LastBeforeVoiced` and `LastBeforeSonorant` the same of a phrase's last, beside
    those, and `StressedBeforeVoiceless`, `StressedBeforeVoiced` and `StressedBeforeSonorant` of one with a stress: it is there
    that a vowel's length tells a voiceless consonant from a voiced one, "cup" from "cub".

    Of a consonant: `BeforeStressed` the next nucleus of its word is stressed; `Closing` no nucleus follows in its word;
    `ClosingLast` nor before its phrase's end; `WordFirst` its word's first sound and `PhraseFirst` its phrase's;
    `AfterConsonant` and `BeforeConsonant` its neighbours in its word, `AfterHiss` a voiceless fricative before it there,
    with a nucleus still to come, and `BeforeGlide` a glide or a lateral after it. */
#[derive(Clone, Copy, Debug, Deserialize, Eq, Ord, PartialEq, PartialOrd, Serialize)]
#[serde(rename_all = "kebab-case")]
pub enum Context {
    Stressed,
    HalfStressed,
    LastStressed,
    LastUnstressed,
    WordLast,
    MoreInWord,
    BeforeVoiceless,
    BeforeVoiced,
    BeforeSonorant,
    LastBeforeVoiceless,
    LastBeforeVoiced,
    LastBeforeSonorant,
    StressedBeforeVoiceless,
    StressedBeforeVoiced,
    StressedBeforeSonorant,
    BeforeStressed,
    Closing,
    ClosingLast,
    WordFirst,
    PhraseFirst,
    AfterConsonant,
    BeforeConsonant,
    AfterHiss,
    BeforeGlide,
}

/// How a phrase ends: its sentence going on, over, or asked.
#[derive(Clone, Copy, Debug, Deserialize, Eq, PartialEq, Serialize)]
#[serde(rename_all = "kebab-case")]
pub enum End {
    GoesOn,
    Over,
    Asked,
}

/// A sound as a law sees it: its phone ("" a pause), its stress (0 none, 1 primary, 2 secondary), its word's own number, and how its phrase ends with it, where one does.
#[derive(Clone, Debug, PartialEq)]
pub struct Sound {
    pub phone: String,
    pub stress: u8,
    pub word: Option<i32>,
    pub closes: Option<End>,
}

/// The phrase the sound `k` is in, its first sound's place and one past its last's: between two that end one (`Sound::closes`).
pub fn phrase(sounds: &[Sound], k: usize) -> std::ops::Range<usize> {
    let ends = |j: &usize| sounds[*j].closes.is_some();
    let first = (0..k).rev().find(ends).map_or(0, |j| j + 1);
    first..(k..sounds.len()).find(ends).map_or(sounds.len(), |j| j + 1)
}

/// The sentence the sound `k` is in, its first sound's place and one past its last's.
pub fn sentence(sounds: &[Sound], k: usize) -> std::ops::Range<usize> {
    let ends = |j: &usize| matches!(sounds[*j].closes, Some(End::Over | End::Asked));
    let first = (0..k).rev().find(ends).map_or(0, |j| j + 1);
    first..(k..sounds.len()).find(ends).map_or(sounds.len(), |j| j + 1)
}

/// One measured sound: which, where it stood, the sounds before it and after it (`neighbour`), how long it lasted (s).
#[derive(Clone, Debug)]
pub struct Token {
    pub phone: String,
    pub contexts: Vec<Context>,
    pub beside: [String; PAIR],
    pub seconds: f64,
}

impl Token {
    /// The sound `k` of `sounds`, a time of `seconds`.
    pub fn of(sounds: &[Sound], k: usize, seconds: f64) -> Token {
        Token { phone: sounds[k].phone.clone(), contexts: contexts(sounds, k), beside: beside_it(sounds, k), seconds }
    }
}

/// What parts two words in a neighbour's name; alone, a pause or the end of what is said.
const EDGE: &str = "#";

/// The sounds before and after the sound `k` of `sounds`, by name: one of another word after an `EDGE`.
fn beside_it(sounds: &[Sound], k: usize) -> [String; PAIR] {
    let name = |at: Option<usize>| match at.and_then(|j| sounds.get(j)).filter(|s| !s.phone.is_empty()) {
        None => EDGE.to_string(),
        Some(s) if s.word == sounds[k].word => s.phone.clone(),
        Some(s) => format!("{EDGE}{}", s.phone),
    };
    [name(k.checked_sub(1)), name(Some(k + 1))]
}

/// By how much a sound's time is multiplied beside another: the sound's name, then its neighbour's (`beside_it`).
type Pairs = BTreeMap<String, BTreeMap<String, f64>>;

/**
    A speaker's law of a time: `sounds` each phone's where no context moves it (s), `contexts` the factor of each,
    `after` and `before` a phone's as the sound it comes after and the one it comes before move it, of the pairs heard
    `LEAST_PAIRED` times -- the four Americans' lengths lie a seventh nearer a law that has them, on sentences it was not
    found on; `own` by how much more a context moves one phone than it moves them all, of those met in it as often: a [t]
    is the shortest of the voiceless plosives where nothing is stressed, a tap all but, and as long as the others before a
    stressed vowel, and their lengths, onsets and closures all lie nearer a law that has it; `classes` a phone's by its kind for one the speaker was not heard to say; `within` the shortest and the
    longest each was said in (s; `BEYOND`); `tokens` what it was measured on, and `spread` how far the measured times lie
    from it (the mean distance of their logarithm). */
#[derive(Clone, Debug, Default, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct Law {
    pub tokens: usize,
    pub spread: f64,
    pub contexts: BTreeMap<Context, f64>,
    #[serde(default)]
    pub after: Pairs,
    #[serde(default)]
    pub before: Pairs,
    #[serde(default)]
    pub own: BTreeMap<String, BTreeMap<Context, f64>>,
    pub classes: BTreeMap<String, f64>,
    pub sounds: BTreeMap<String, f64>,
    #[serde(default)]
    pub within: BTreeMap<String, [f64; PAIR]>,
}

/// What beside a voiced fricative takes its voice: a pause or a voiceless sound, before it or after.
#[derive(Clone, Copy, Debug, Deserialize, Eq, Ord, PartialEq, PartialOrd, Serialize)]
#[serde(rename_all = "kebab-case")]
pub enum Beside {
    PauseBefore,
    VoicelessBefore,
    PauseAfter,
    VoicelessAfter,
}

/// A voiced fricative as it was heard: which, what stood beside it, and how much of each third of it was voiced.
pub type Voiced = (String, Vec<(Beside, f64)>, [Option<f64>; TRIPLE]);

/// The least of a third of a sound told apart in how much of it is voiced.
const LEAST_SHARE: f64 = 0.01;

/// Each voiced fricative's own law of its voicing, of those heard `LEAST_SAID` times; and in it only what the sound itself was heard beside so often.
pub fn voicing(heard: &[Voiced]) -> Result<BTreeMap<String, ThirdsLaw<Beside>>, String> {
    let mut each: BTreeMap<&str, Vec<Said<Beside>>> = BTreeMap::new();
    heard.iter().for_each(|(sound, places, thirds)| each.entry(sound).or_default().push(Said { sound, places, thirds: *thirds }));
    let law = |said: &[Said<Beside>]| {
        let mut law = ThirdsLaw::fitted(said, LEAST_SHARE)?;
        law.places.retain(|place, _| said.iter().filter(|s| s.places.iter().any(|p| p.0 == *place)).count() >= LEAST_SAID);
        Ok(law)
    };
    each.into_iter().filter(|(_, said)| said.len() >= LEAST_SAID).map(|(sound, said)| law(&said).map(|law| (sound.to_string(), law))).collect()
}

/// What stands beside the voiced fricative `k` of `sounds` (`Beside`), each counted once; none for another sound.
pub fn beside(sounds: &[Sound], k: usize) -> Option<Vec<(Beside, f64)>> {
    phone(&sounds[k].phone).filter(|p| p.manner == Some(Manner::Fricative) && p.voiced == Some(true))?;
    let takes = |at: Option<usize>, pause: Beside, voiceless: Beside| match at.and_then(|k| sounds.get(k)).map(|s| s.phone.as_str()) {
        None | Some("") => Some(pause),
        Some(name) => (!is_voiced(name)).then_some(voiceless),
    };
    let each = [takes(k.checked_sub(1), Beside::PauseBefore, Beside::VoicelessBefore), takes(Some(k + 1), Beside::PauseAfter, Beside::VoicelessAfter)];
    Some(each.into_iter().flatten().map(|b| (b, 1.0)).collect())
}

/// What a closure is let go into: a pause, a vowel, a glide, a lateral, a nasal, a hiss, or another closure.
#[derive(Clone, Copy, Debug, Deserialize, Eq, Ord, PartialEq, PartialOrd, Serialize)]
#[serde(rename_all = "kebab-case")]
pub enum Next {
    Pause,
    Vowel,
    Glide,
    Lateral,
    Nasal,
    Hiss,
    Closure,
}

/// What comes after a closure: what it is, whether the articulator that is shut makes it too (`same`), and whether it is in the next word (`across`).
#[derive(Clone, Copy, Debug, Eq, Ord, PartialEq, PartialOrd)]
pub struct Follows {
    pub next: Next,
    pub same: bool,
    pub across: bool,
}

impl Next {
    /// What a sound is to the closure before it, by its phone; a pause where it is none.
    pub fn of(name: &str) -> Next {
        match phone(name) {
            None => Next::Pause,
            Some(_) if is_nucleus(name) => Next::Vowel,
            Some(p) if p.kind == Kind::Glide => Next::Glide,
            Some(p) => match p.manner {
                Some(Manner::Nasal) => Next::Nasal,
                Some(Manner::Lateral) => Next::Lateral,
                Some(Manner::Plosive | Manner::Affricate) => Next::Closure,
                Some(Manner::Fricative | Manner::GlottalFricative) => Next::Hiss,
                _ => Next::Glide,
            },
        }
    }
}

/// What the plosive `k` of `sounds` is let go into; none for another sound.
pub fn follows(sounds: &[Sound], k: usize) -> Option<Follows> {
    let here = phone(&sounds[k].phone).filter(|p| p.manner == Some(Manner::Plosive))?;
    let Some((after, p)) = sounds.get(k + 1).and_then(|s| Some((s, phone(&s.phone)?))) else {
        return Some(Follows { next: Next::Pause, same: false, across: false });
    };
    Some(Follows { next: Next::of(&after.phone), same: p.articulator.is_some() && p.articulator == here.articulator, across: after.word != sounds[k].word })
}

/**
    A speaker's timing: `lengths`, `onsets` and `voiced_onsets` (a voiceless plosive's voice onset time, and a voiced
    one's) and `closures` (how long a plosive's or an affricate's is held) their laws; `voiced` each voiced fricative's law
    of how much of each third of it is voiced (0 to 1; `voicing`); and their medians (s) -- `pause_s`
    how long they pause where the text's punctuation ends a phrase inside a sentence, of the pauses made, `pause_share`
    how often; `stops_s` how long after a voiceless consonant's beginning their voice stops, and `last_voiced_s` after the
    beginning of a phrase's last voiced plosive, behind whose shut mouth it dies away; `back_in_vowel_s` and
    `back_in_consonant_s` how long after its end it is back, in a vowel and in a voiced consonant; `h_stops_s` and
    `h_back_s` the two of an [h]; `fades_s` how long after the end of a phrase's last vowel or sonorant it stops (under 0,
    before it), and `fades_share` the share of that sound it goes through, which one too short for the first keeps; `breath_s` how long after a phrase's last voiceless sound's end the breath behind it has fallen
    by half; and after its last voiced plosive's or hiss's, since four speakers let a last [d] go nearly as loud as a last [t] and
    hiss a last [z] as loud as a last [s] nearly to its end. A pause or an [h] that nowhere came in what they read is none of theirs, and is
    the wider language's speakers' (`filled`). */
#[derive(Clone, Debug, Default, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct Speaker {
    pub lengths: Law,
    pub onsets: Law,
    pub voiced_onsets: Law,
    pub closures: Law,
    pub voiced: BTreeMap<String, ThirdsLaw<Beside>>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub pause_s: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub pause_share: Option<f64>,
    pub stops_s: f64,
    pub last_voiced_s: f64,
    pub back_in_vowel_s: f64,
    pub back_in_consonant_s: f64,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub h_stops_s: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub h_back_s: Option<f64>,
    pub fades_s: f64,
    pub fades_share: f64,
    pub breath_s: f64,
}

/// The fewest tokens a phone's own length is taken from; a rarer one's is its kind's.
const LEAST_TOKENS: usize = 5;
/// The fewest times two sounds are heard together for what the one makes of the other's length (`Law::after`, `before`), or a sound in a context for what that makes of it alone (`Law::own`).
const LEAST_PAIRED: usize = 12;
/**
    How many tokens' weight holds a pair's part at none, so that what every such pair does is told as its context's, and one
    word often said ("up") moves its pair little. Found on half of the words the four Americans said and held against the
    other half, a law lies nearest to them with 20, of 1, 10, 20, 30 and 50: 0.2784 off in the mean, 0.2817 with 1. */
const RESTS_PAIRED: f64 = 20.0;
/// The share of a phone's times that lie under the shortest it is taken to be said in, and over the longest: so many may be labels set wrong.
const BEYOND: f64 = 0.05;
/// The least distance of a time from its law told apart: of its logarithm, a hundredth of it.
const LEAST_APART: f64 = 0.01;

/// The languages measured, each with its speakers.
fn all() -> &'static BTreeMap<String, Measured<Speaker>> {
    static ALL: OnceLock<BTreeMap<String, Measured<Speaker>>> = OnceLock::new();
    ALL.get_or_init(|| widened(corpora::measured(&language_file("timing.json", include_str!("../languages/timing.json")), "timing.json")))
}

/// `languages`, what was nowhere heard of a variety's speakers taken from its nearest relative's.
fn widened(mut languages: BTreeMap<String, Measured<Speaker>>) -> BTreeMap<String, Measured<Speaker>> {
    let mean = |tag: &str| varieties::wider(&languages, tag).map(|of| Speaker::between(&of.speakers.values().map(|s| (1.0, s)).collect::<Vec<_>>()));
    let wider: Vec<(String, Speaker)> = languages.keys().filter_map(|tag| Some((tag.clone(), mean(tag)?))).collect();
    for (tag, wider) in wider {
        languages.entry(tag).and_modify(|of| of.speakers.values_mut().for_each(|s| s.filled(&wider)));
    }
    languages
}

/// A language's speakers as measured; none where none is.
pub fn language(tag: &str) -> Option<&'static Measured<Speaker>> {
    varieties::found(all(), tag)
}

/// The variety whose speakers `language` gives for a tag.
pub fn variety(tag: &str) -> Option<&'static str> {
    varieties::whose(all(), tag)
}

/// Whose time the reader says a language in.
pub fn speaker(tag: &str, performer: &Performer) -> Option<&'static Speaker> {
    static MADE: Made<Speaker> = Made::new(BTreeMap::new());
    corpora::performed(all(), &MADE, tag, performer, Speaker::between)
}

/// What kind of sound a phone is, for the time of one not heard: its manner, else its kind.
fn class(name: &str) -> String {
    let Some(p) = phone(name) else { return String::new() };
    let voiced = if p.voiced == Some(false) { "voiceless " } else { "" };
    match (p.kind, p.manner) {
        (Kind::Consonant, Some(manner)) => format!("{voiced}{}", serde_json::to_string(&manner).unwrap_or_default().trim_matches('"')),
        (kind, _) => format!("{kind:?}").to_lowercase(),
    }
}

/// A voiceless fricative, whose hiss parts the folds.
pub fn hisses(name: &str) -> bool {
    phone(name).is_some_and(|p| p.manner == Some(Manner::Fricative) && p.voiced == Some(false))
}

/// Where the sound `k` of `sounds` stands: its contexts, in order; none for a pause.
pub fn contexts(sounds: &[Sound], k: usize) -> Vec<Context> {
    let nucleus = |s: &Sound| is_nucleus(&s.phone);
    let here = &sounds[k];
    if here.phone.is_empty() {
        return Vec::new();
    }
    let inside = |s: &&Sound| !s.phone.is_empty() && s.word == here.word;
    let after: Vec<&Sound> = sounds[k + 1..].iter().take_while(inside).collect();
    let before: Vec<&Sound> = sounds[..k].iter().rev().take_while(inside).collect();
    let phrase = phrase(sounds, k);
    let last = !sounds[k + 1..phrase.end].iter().any(nucleus);
    let mut out = Vec::new();
    let mut add = |yes: bool, context: Context| {
        if yes {
            out.push(context);
        }
    };
    if nucleus(here) {
        add(here.stress == 1, Context::Stressed);
        add(here.stress > 1, Context::HalfStressed);
        add(last && here.stress > 0, Context::LastStressed);
        add(last && here.stress == 0, Context::LastUnstressed);
        add(!after.iter().any(|s| nucleus(s)), Context::WordLast);
        add(after.iter().chain(&before).any(|s| nucleus(s)), Context::MoreInWord);
        if let Some(p) = after.first().filter(|s| !nucleus(s)).and_then(|s| phone(&s.phone)) {
            let [always, at_last, stressed] = match p.manner {
                _ if p.kind == Kind::Glide || matches!(p.manner, Some(Manner::Nasal | Manner::Lateral)) => [Context::BeforeSonorant, Context::LastBeforeSonorant, Context::StressedBeforeSonorant],
                _ if p.voiced == Some(true) => [Context::BeforeVoiced, Context::LastBeforeVoiced, Context::StressedBeforeVoiced],
                _ => [Context::BeforeVoiceless, Context::LastBeforeVoiceless, Context::StressedBeforeVoiceless],
            };
            add(true, always);
            add(last, at_last);
            add(here.stress > 0, stressed);
        }
    } else {
        let next = after.iter().find(|s| nucleus(s));
        add(next.is_some_and(|s| s.stress == 1), Context::BeforeStressed);
        add(next.is_none(), Context::Closing);
        add(next.is_none() && last, Context::ClosingLast);
        add(before.is_empty(), Context::WordFirst);
        add(sounds[phrase.start..k].iter().all(|s| s.phone.is_empty()), Context::PhraseFirst);
        add(before.first().is_some_and(|s| !nucleus(s)), Context::AfterConsonant);
        add(after.first().is_some_and(|s| !nucleus(s)), Context::BeforeConsonant);
        add(next.is_some() && before.first().is_some_and(|s| hisses(&s.phone)), Context::AfterHiss);
        add(after.first().and_then(|s| phone(&s.phone)).is_some_and(|p| p.kind == Kind::Glide || p.manner == Some(Manner::Lateral)), Context::BeforeGlide);
    }
    out
}

fn mean(values: impl Iterator<Item = f64>) -> Option<f64> {
    let (sum, n) = values.fold((0.0, 0usize), |(sum, n), x| (sum + x, n + 1));
    (n > 0).then(|| sum / n as f64)
}

impl Law {
    /**
        The law of these tokens: each time's logarithm the sum of its phone's, its contexts' -- as they move every phone, and
        beside that as they move it alone -- and its neighbours' (laws.rs). A phone said under `LEAST_TOKENS` times has none
        of its own, a pair of them, or one in a context, under `LEAST_PAIRED` none. What its
        neighbours do is told from its own length as it is said among them all: their logarithms' mean over its tokens is
        none, a pair seldom heard doing nothing, so that beside such a one it has the length it mostly has. */
    pub fn fitted(tokens: &[Token]) -> Result<Law, String> {
        let mut counts: BTreeMap<&str, usize> = BTreeMap::new();
        for t in tokens {
            *counts.entry(&t.phone).or_default() += 1;
        }
        counts.remove("");
        let sounds: BTreeMap<&str, usize> = counts.iter().filter(|(_, n)| **n >= LEAST_TOKENS).enumerate().map(|(k, (name, _))| (*name, k)).collect();
        let used: Vec<&Token> = tokens.iter().filter(|t| t.seconds > 0.0 && sounds.contains_key(t.phone.as_str())).collect();
        let met: std::collections::BTreeSet<Context> = used.iter().flat_map(|t| t.contexts.iter().copied()).collect();
        let places: BTreeMap<Context, usize> = met.into_iter().enumerate().map(|(k, c)| (c, sounds.len() + k)).collect();
        let pair = |t: &'_ Token, side: usize| (side, t.phone.clone(), t.beside[side].clone());
        let mut heard: BTreeMap<(usize, String, String), usize> = BTreeMap::new();
        used.iter().for_each(|t| [0, 1].iter().for_each(|&side| *heard.entry(pair(t, side)).or_default() += 1));
        let said_times = counts;
        heard.retain(|_, n| *n >= LEAST_PAIRED);
        let first = sounds.len() + places.len();
        let pairs: BTreeMap<(usize, String, String), usize> = heard.keys().cloned().enumerate().map(|(k, pair)| (pair, first + k)).collect();
        let mut stood: BTreeMap<(&str, Context), usize> = BTreeMap::new();
        used.iter().for_each(|t| t.contexts.iter().for_each(|c| *stood.entry((t.phone.as_str(), *c)).or_default() += 1));
        stood.retain(|_, n| *n >= LEAST_PAIRED);
        let first = first + pairs.len();
        let own: BTreeMap<(&str, Context), usize> = stood.into_keys().enumerate().map(|(k, stands)| (stands, first + k)).collect();
        let at = |t: &Token| {
            let beside = [0, 1].into_iter().filter_map(|side| pairs.get(&pair(t, side)).copied()).collect::<Vec<_>>();
            let of_its_own = t.contexts.iter().filter_map(|c| own.get(&(t.phone.as_str(), *c)).copied());
            std::iter::once(sounds[t.phone.as_str()]).chain(t.contexts.iter().map(|c| places[c])).chain(beside).chain(of_its_own).map(|k| (k, 1.0)).collect()
        };
        let terms: Vec<Terms> = used.iter().map(|t| at(t)).collect();
        let said: Vec<f64> = used.iter().map(|t| t.seconds.ln()).collect();
        let rests = [vec![0.0; sounds.len()], vec![RESTS_TOKENS; places.len()], vec![RESTS_PAIRED; pairs.len()], vec![RESTS_PAIRED; own.len()]].concat();
        let (mut x, _) = nearest_sums(&terms, &said, &rests, LEAST_APART).ok_or("no law: too few sounds measured")?;
        for (phone, &own) in &sounds {
            for side in [0, 1] {
                let beside: Vec<(usize, usize)> = pairs.iter().filter(|((at, name, _), _)| *at == side && name == phone).map(|(pair, &k)| (k, heard[pair])).collect();
                let middle = beside.iter().map(|&(k, times)| times as f64 * x[k]).sum::<f64>() / said_times[phone] as f64;
                beside.iter().for_each(|&(k, _)| x[k] -= middle);
                x[own] += middle;
            }
        }
        let spread = mean(distances(&terms, &said, &x).into_iter()).unwrap_or(0.0);
        let mut beside: [Pairs; PAIR] = Default::default();
        for ((side, phone, neighbour), k) in &pairs {
            beside[*side].entry(phone.clone()).or_default().insert(neighbour.clone(), x[*k].exp());
        }
        let [after, before] = beside;
        let mut stands: BTreeMap<String, BTreeMap<Context, f64>> = BTreeMap::new();
        for ((phone, context), k) in &own {
            stands.entry(phone.to_string()).or_default().insert(*context, x[*k].exp());
        }
        let mut times: BTreeMap<&str, Vec<f64>> = BTreeMap::new();
        used.iter().for_each(|t| times.entry(&t.phone).or_default().push(t.seconds));
        let within = |mut said: Vec<f64>| {
            said.sort_by(f64::total_cmp);
            let beyond = (BEYOND * said.len() as f64) as usize;
            [said[beyond], said[said.len() - 1 - beyond]]
        };
        let mut classes: BTreeMap<String, Vec<f64>> = BTreeMap::new();
        for (name, &k) in &sounds {
            classes.entry(class(name)).or_default().push(x[k]);
        }
        Ok(Law {
            tokens: used.len(),
            spread,
            contexts: places.iter().map(|(c, &k)| (*c, x[k].exp())).collect(),
            after,
            before,
            own: stands,
            classes: classes.into_iter().filter_map(|(name, v)| mean(v.into_iter()).map(|m| (name, m.exp()))).collect(),
            sounds: sounds.iter().map(|(name, &k)| (name.to_string(), x[k].exp())).collect(),
            within: times.into_iter().map(|(name, said)| (name.to_string(), within(said))).collect(),
        })
    }

    /// The law between several, weighed: each number the weighted mean of its logarithms over those that have it.
    pub fn between(laws: &[(f64, &Law)]) -> Law {
        fn mixed<K: Clone + Ord>(each: &[(f64, &BTreeMap<K, f64>)]) -> BTreeMap<K, f64> {
            let keys: std::collections::BTreeSet<K> = each.iter().flat_map(|(_, of)| of.keys().cloned()).collect();
            keys.into_iter()
                .map(|key| {
                    let (sum, weight) = each.iter().filter_map(|(w, of)| of.get(&key).map(|x| (w * x.ln(), *w))).fold((0.0, 0.0), |s, x| (s.0 + x.0, s.1 + x.1));
                    (key, (sum / weight).exp())
                })
                .collect()
        }
        fn paired<K: Clone + Ord>(each: &[(f64, &BTreeMap<String, BTreeMap<K, f64>>)]) -> BTreeMap<String, BTreeMap<K, f64>> {
            let sounds: std::collections::BTreeSet<&String> = each.iter().flat_map(|(_, of)| of.keys()).collect();
            sounds.into_iter().map(|sound| (sound.clone(), mixed(&each.iter().filter_map(|(w, of)| Some((*w, of.get(sound)?))).collect::<Vec<_>>()))).collect()
        }
        let total: f64 = laws.iter().map(|(w, _)| w).sum();
        fn of<'a, T>(laws: &[(f64, &'a Law)], what: impl Fn(&'a Law) -> &'a T) -> Vec<(f64, &'a T)> {
            laws.iter().map(|(w, law)| (*w, what(law))).collect()
        }
        let [shortest, longest] = [0, 1].map(|end| {
            let ends: Vec<(f64, BTreeMap<String, f64>)> = laws.iter().map(|(w, law)| (*w, law.within.iter().map(|(name, s)| (name.clone(), s[end])).collect())).collect();
            mixed(&ends.iter().map(|(w, of)| (*w, of)).collect::<Vec<_>>())
        });
        Law {
            tokens: laws.iter().map(|(_, law)| law.tokens).sum(),
            spread: laws.iter().map(|(w, law)| w * law.spread).sum::<f64>() / total,
            contexts: mixed(&of(laws, |law| &law.contexts)),
            after: paired(&of(laws, |law| &law.after)),
            before: paired(&of(laws, |law| &law.before)),
            own: paired(&of(laws, |law| &law.own)),
            classes: mixed(&of(laws, |law| &law.classes)),
            sounds: mixed(&of(laws, |law| &law.sounds)),
            within: shortest.into_iter().zip(longest.into_values()).map(|((name, least), most)| (name, [least, most])).collect(),
        }
    }

    /// The shortest and the longest a sound is said in (s): as measured, else the mean of its kind's; from nothing on without end for a kind never heard.
    pub fn within(&self, phone: &str) -> [f64; PAIR] {
        let kind = |end: usize| mean(self.within.iter().filter(|(name, _)| class(name) == class(phone)).map(|(_, s)| s[end]));
        self.within.get(phone).copied().or_else(|| Some([kind(0)?, kind(1)?])).unwrap_or([0.0, f64::INFINITY])
    }

    /// The time this law gives the sound `k` of `sounds` (s); none for a pause, or for a kind never heard.
    pub fn seconds(&self, sounds: &[Sound], k: usize) -> Option<f64> {
        self.at(&Token::of(sounds, k, 0.0))
    }

    /// The time this law gives a sound that stands as `token` did (s), whatever its own was.
    pub fn at(&self, token: &Token) -> Option<f64> {
        let own = self.sounds.get(&token.phone).or_else(|| self.classes.get(&class(&token.phone)))?;
        let paired = [&self.after, &self.before].into_iter().zip(&token.beside).filter_map(|(pairs, neighbour)| pairs.get(&token.phone)?.get(neighbour));
        let of_its_own = self.own.get(&token.phone).into_iter().flat_map(|own| token.contexts.iter().filter_map(|c| own.get(c)));
        Some(token.contexts.iter().filter_map(|c| self.contexts.get(c)).chain(paired).chain(of_its_own).fold(*own, |s, f| s * f))
    }
}

impl Speaker {
    /// The speaker between several, weighed: each law between theirs, each median their weighted mean.
    pub fn between(speakers: &[(f64, &Speaker)]) -> Speaker {
        let law = |of: fn(&Speaker) -> &Law| Law::between(&speakers.iter().map(|(w, s)| (*w, of(s))).collect::<Vec<_>>());
        let total: f64 = speakers.iter().map(|(w, _)| w).sum();
        let plain = |of: fn(&Speaker) -> f64| speakers.iter().map(|(w, s)| w * of(s)).sum::<f64>() / total;
        let heard = |of: fn(&Speaker) -> Option<f64>| {
            let theirs: Vec<(f64, f64)> = speakers.iter().filter_map(|(w, s)| Some((*w, of(s)?))).collect();
            (!theirs.is_empty()).then(|| theirs.iter().map(|(w, x)| w * x).sum::<f64>() / theirs.iter().map(|(w, _)| w).sum::<f64>())
        };
        Speaker {
            lengths: law(|s| &s.lengths),
            onsets: law(|s| &s.onsets),
            voiced_onsets: law(|s| &s.voiced_onsets),
            closures: law(|s| &s.closures),
            voiced: speakers.iter().flat_map(|(_, s)| s.voiced.keys()).map(|name| (name.clone(), ThirdsLaw::between(&speakers.iter().filter_map(|(w, s)| Some((*w, s.voiced.get(name)?))).collect::<Vec<_>>()))).collect(),
            pause_s: heard(|s| s.pause_s),
            pause_share: heard(|s| s.pause_share),
            stops_s: plain(|s| s.stops_s),
            last_voiced_s: plain(|s| s.last_voiced_s),
            back_in_vowel_s: plain(|s| s.back_in_vowel_s),
            back_in_consonant_s: plain(|s| s.back_in_consonant_s),
            h_stops_s: heard(|s| s.h_stops_s),
            h_back_s: heard(|s| s.h_back_s),
            fades_s: plain(|s| s.fades_s),
            fades_share: plain(|s| s.fades_share),
            breath_s: plain(|s| s.breath_s),
        }
    }

    /// What was nowhere heard of this speaker, as those of the wider language have it.
    fn filled(&mut self, wider: &Speaker) {
        self.pause_s = self.pause_s.or(wider.pause_s);
        self.pause_share = self.pause_share.or(wider.pause_share);
        self.h_stops_s = self.h_stops_s.or(wider.h_stops_s);
        self.h_back_s = self.h_back_s.or(wider.h_back_s);
    }

    /// How long after a sound that broke the voice has ended it is back in the one `after` it (s).
    fn back_in_s(&self, after: &Sound) -> f64 {
        if is_nucleus(&after.phone) { self.back_in_vowel_s } else { self.back_in_consonant_s }
    }

    /**
        A plosive let go into a voice as this speaker says it: how long it is, and its voice onset time (s); none for
        another sound, or one before no voice. It is shut, and then its voice is on its way: both together are as long as it
        is and what its voice is back after its end, in each of the four Americans' to within 9 ms in the median. The
        speaker has a law of each of the three, and each found by itself they do not add up -- the closure what the other
        two left, slt's [t]s before a stressed vowel were shut 21 to 25 ms where they are 40, and one the walls had no time
        to make. So each gives way to the others as the square of how far its own tokens lie from it: on sentences the laws
        were not found on, the closures then lie 1.1 to 1.4 times nearer than the rest did, the lengths no further, the onsets
        by .01 to .04 of their logarithm. */
    fn let_go(&self, sounds: &[Sound], k: usize) -> Option<(f64, f64)> {
        let p = phone(&sounds[k].phone).filter(|p| p.manner == Some(Manner::Plosive))?;
        let after = sounds.get(k + 1).filter(|s| is_voiced(&s.phone))?;
        let (onsets, back_s) = if p.voiced == Some(false) { (&self.onsets, self.back_in_s(after)) } else { (&self.voiced_onsets, 0.0) };
        let (lasts_s, shut_s, onset_s) = (self.lengths.seconds(sounds, k)?, self.closures.seconds(sounds, k)?, onsets.seconds(sounds, k)?);
        let unsure = |law: &Law, s: f64| (law.spread.max(LEAST_APART) * s).powi(2);
        let [lasts, shut, onset] = [unsure(&self.lengths, lasts_s), unsure(&self.closures, shut_s), unsure(onsets, onset_s)];
        let over_s = (shut_s + onset_s - back_s - lasts_s) / (lasts + shut + onset);
        Some((lasts_s + over_s * lasts, onset_s - over_s * onset))
    }

    /// How long this speaker holds the closure of the sound `k` of `sounds` (s); none for a sound without one.
    fn shut_s(&self, sounds: &[Sound], k: usize) -> Option<f64> {
        let Some((lasts_s, onset_s)) = self.let_go(sounds, k) else { return self.closures.seconds(sounds, k) };
        let back_s = if phone(&sounds[k].phone)?.voiced == Some(false) { self.back_in_s(sounds.get(k + 1)?) } else { 0.0 };
        Some(lasts_s + back_s - onset_s)
    }

    /**
        How long this speaker makes the sound `k` of `sounds`, said as `said` (s); none for a pause, or for a kind never heard. One
        whose closure has a time of its own (`own_shut_s`) lasts so much longer than theirs of its kind, or, where theirs shuts nothing, that. */
    pub fn lasts_s(&self, sounds: &[Sound], k: usize, said: &str) -> Option<f64> {
        let lasts_s = self.let_go(sounds, k).map(|(lasts_s, _)| lasts_s).or_else(|| self.lengths.seconds(sounds, k))?;
        let Some(own_s) = own_shut_s(sounds, k, said) else { return Some(lasts_s) };
        Some(self.shut_s(sounds, k).map_or(own_s, |theirs_s| lasts_s + own_s - theirs_s))
    }

    /**
        How this speaker breaks the voice for the sound `k` of `sounds`, said as `said` for `lasts_s`: none for a voiced one that is
        no plosive, affricate, fricative, [ɦ] or phrase's last sound. An [ɦ], which an [h] between two voices is said as, is
        voiced until their voice stops in one, and an [h] that no voice comes before has it back as theirs was; what is
        voiceless and nobody timed, an [h] between two voices or a nasal, breaks it as a hiss does. A voiced plosive's voice is
        back as it ends. A voiced fricative never measured is voiced throughout, and so is one that begins a phrase, whatever its law says
        of it there: heard by its level (measures.rs `voice_begins`), the voice of 247 first [D]s of four speakers is there
        27 ms after the sound is, in the median, as a first [m]'s or vowel's is after 15 to 22, where the pitch finder, whose
        window reaches back into the silence, calls a third to a half of it voiced. */
    pub fn breaks(&self, sounds: &[Sound], k: usize, said: &str, lasts_s: f64) -> Option<Breaks> {
        let name = &sounds[k].phone;
        let p = phone(said)?;
        let last = sounds.get(k + 1).is_none_or(|s| s.phone.is_empty());
        let breath_s = last.then_some(self.breath_s);
        let voice_before = k > 0 && is_voiced(&sounds[k - 1].phone);
        if p.manner == Some(Manner::GlottalFricative) && (is_voiced(said) || !voice_before) {
            let own = if is_voiced(said) { Breaks { voiced: Some((self.h_stops_s.unwrap_or_default() / lasts_s).min(1.0)), ..Breaks::default() } } else { Breaks { stops_s: self.stops_s, ..Breaks::default() } };
            return Some(Breaks { back_s: self.h_back_s.unwrap_or_default(), ..own });
        }
        if let Some(beside) = beside(sounds, k) {
            let begins = beside.iter().any(|(b, _)| *b == Beside::PauseBefore);
            let share = self.voiced.get(name).filter(|_| !begins).map_or(1.0, |law| law.at(Some(name), &beside).iter().map(|x| x.clamp(0.0, 1.0)).sum::<f64>() / THREE);
            return Some(Breaks { voiced: Some(share), back_s: sounds.get(k + 1).filter(|s| is_voiced(&s.phone)).map_or(0.0, |after| self.back_in_s(after)), breath_s, ..Breaks::default() });
        }
        let closes = matches!(p.manner, Some(Manner::Plosive | Manner::Affricate));
        let ends_s = || if closes { self.last_voiced_s.min(lasts_s) - lasts_s } else { self.fades_s.max((self.fades_share.min(1.0) - 1.0) * lasts_s) };
        let fades_s = (last && is_voiced(name)).then(ends_s);
        if !closes && !hisses(name) && p.voiced != Some(false) {
            return fades_s.map(|_| Breaks { fades_s, ..Breaks::default() });
        }
        let after = sounds.get(k + 1).filter(|s| is_voiced(&s.phone) && p.voiced == Some(false));
        let (back_s, onset_s) = (after.map_or(0.0, |after| self.back_in_s(after)), self.let_go(sounds, k).map(|(_, onset_s)| onset_s));
        let closed_s = if closes && onset_s.is_none() { own_shut_s(sounds, k, said).or(self.closures.seconds(sounds, k)) } else { None };
        Some(Breaks { stops_s: self.stops_s, back_s, onset_s, closed_s, fades_s, breath_s, ..Breaks::default() })
    }
}

/// How long the sound `k` of `sounds`, said as `said`, is shut whoever says it (languages/phones.json `shut_s`): a glottal stop before a vowel, the recorded speakers' being those of "button" alone, and a click.
fn own_shut_s(sounds: &[Sound], k: usize, said: &str) -> Option<f64> {
    let p = phone(said).filter(|p| p.manner != Some(Manner::GlottalStop) || sounds.get(k + 1).is_some_and(|after| is_nucleus(&after.phone)))?;
    p.shut_s
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Sounds by their phone, stress and word; one before a pause ends a phrase.
    fn said(text: &[(&str, u8, i32)]) -> Vec<Sound> {
        let closes = |k: usize| text.get(k + 1).filter(|next| next.0.is_empty()).map(|_| End::GoesOn);
        text.iter().enumerate().map(|(k, (p, stress, word))| Sound { phone: p.to_string(), stress: *stress, word: (!p.is_empty()).then_some(*word), closes: closes(k) }).collect()
    }

    /** Readings without a comma and a variety that drops its [h] say nothing of a pause or an [h]: the wider language's are taken, and what was heard stays. */
    #[test]
    fn what_a_variety_never_said_is_the_wider_languages() {
        let speaker = |stops_s: f64, heard: Option<f64>| Speaker { stops_s, pause_s: heard, pause_share: heard, h_stops_s: heard, h_back_s: heard, ..Speaker::default() };
        let of = |speakers: Vec<Speaker>| Measured { corpus: String::new(), speakers: speakers.into_iter().enumerate().map(|(k, s)| (k.to_string(), s)).collect() };
        let read = widened(BTreeMap::from([("en".into(), of(vec![speaker(0.01, Some(0.2)), speaker(0.03, Some(0.4))])), ("en-gb-x-a".into(), of(vec![speaker(0.05, None)])), ("en-gb-x-b".into(), of(vec![speaker(0.05, Some(0.1))]))]));
        let first = |tag: &str| read[tag].speakers["0"].clone();
        for (tag, theirs) in [("en-gb-x-a", 0.3), ("en-gb-x-b", 0.1)] {
            let s = first(tag);
            assert_eq!(s.stops_s, 0.05);
            assert!([s.pause_s, s.pause_share, s.h_stops_s, s.h_back_s].iter().all(|x| x.is_some_and(|x| (x - theirs).abs() < 1e-12)), "{tag}: {s:?}");
        }
    }

    /** A click is as much longer than the plosive its speaker's timing takes it for as its closure is, and let go as long after it; a glottal stop before a vowel has its own time, and before an [n] theirs. */
    #[test]
    fn a_closure_has_its_own_time_where_its_kind_was_measured() {
        let law = |names: &[&str], s: f64| Law { sounds: names.iter().map(|name| (name.to_string(), s)).collect(), ..Law::default() };
        let speaker = Speaker { lengths: law(&["k", "?"], 0.09), closures: law(&["k"], 0.045), onsets: law(&["k"], 0.05), back_in_vowel_s: 0.005, ..Speaker::default() };
        let shut_s = |lasts_s: f64, breaks: Breaks| lasts_s + breaks.back_s - breaks.onset_s.unwrap();
        let between = said(&[("a", 0, 1), ("k", 1, 1), ("a", 1, 1), ("", 0, 0)]);
        let of = |name: &str| {
            let lasts_s = speaker.lasts_s(&between, 1, name).unwrap();
            shut_s(lasts_s, speaker.breaks(&between, 1, name, lasts_s).unwrap())
        };
        let click = "!\\";
        assert!((of(click) - phone(click).unwrap().shut_s.unwrap()).abs() < 1e-9 && (of("k") - 0.045).abs() < 0.01, "{} {}", of(click), of("k"));
        let stop = |after: &str| speaker.lasts_s(&said(&[("a", 1, 1), ("?", 0, 1), (after, 0, 1), ("", 0, 0)]), 1, "?").unwrap();
        assert!(stop("a") == phone("?").unwrap().shut_s.unwrap() && (stop("n") - 0.09).abs() < 1e-9, "{} {}", stop("a"), stop("n"));
    }

    /** "the button," : an unstressed nucleus, a stressed one before a voiceless plosive, the phrase's last, a coda. */
    #[test]
    fn a_sound_s_contexts_are_its_place_s() {
        let s = said(&[("D", 0, 1), ("@", 0, 1), ("b", 0, 5), ("a", 1, 5), ("t", 0, 5), ("@", 0, 5), ("n", 0, 5), ("", 0, 0)]);
        assert_eq!(contexts(&s, 0), vec![Context::WordFirst, Context::PhraseFirst]);
        assert_eq!(contexts(&s, 1), vec![Context::WordLast]);
        assert_eq!(contexts(&s, 2), vec![Context::BeforeStressed, Context::WordFirst]);
        assert_eq!(contexts(&s, 3), vec![Context::Stressed, Context::MoreInWord, Context::BeforeVoiceless, Context::StressedBeforeVoiceless]);
        assert_eq!(contexts(&s, 4), Vec::<Context>::new());
        assert_eq!(contexts(&s, 5), vec![Context::LastUnstressed, Context::WordLast, Context::MoreInWord, Context::BeforeSonorant, Context::LastBeforeSonorant]);
        assert_eq!(contexts(&s, 6), vec![Context::Closing, Context::ClosingLast]);
        assert_eq!(contexts(&s, 7), Vec::<Context>::new());
        let mut s = said(&[("a", 1, 1), ("n", 0, 1), ("b", 0, 2), ("i", 1, 2)]);
        assert_eq!((contexts(&s, 2), phrase(&s, 1)), (vec![Context::BeforeStressed, Context::WordFirst], 0..4));
        s[1].closes = Some(End::GoesOn);
        assert_eq!(contexts(&s, 0)[1], Context::LastStressed);
        assert_eq!(contexts(&s, 2), vec![Context::BeforeStressed, Context::WordFirst, Context::PhraseFirst]);
        assert_eq!((phrase(&s, 0), phrase(&s, 1), phrase(&s, 2)), (0..2, 0..2, 2..4));
        let s = said(&[("s", 0, 1), ("t", 0, 1), ("r\\", 0, 1), ("i:", 1, 1)]);
        assert_eq!(contexts(&s, 1), vec![Context::BeforeStressed, Context::AfterConsonant, Context::BeforeConsonant, Context::AfterHiss, Context::BeforeGlide]);
    }

    /// How a speaker breaks the voice for one of these sounds, each said as it is counted.
    fn breaks(speaker: &Speaker, sounds: &[Sound], k: usize, lasts_s: f64) -> Option<Breaks> {
        speaker.breaks(sounds, k, &sounds[k].phone, lasts_s)
    }

    /** A plosive's voice is back in the vowel after it, one before a voiceless sound holds its closure, and a vowel breaks none. */
    #[test]
    fn a_consonant_breaks_the_voice_as_its_neighbours_ask() {
        let one = |phone: &str, seconds: f64| Law { sounds: BTreeMap::from([(phone.to_string(), seconds)]), contexts: BTreeMap::from([(Context::AfterHiss, 0.25)]), ..Law::default() };
        let speaker = Speaker { lengths: one("t", 0.126), onsets: one("t", 0.08), closures: one("t", 0.05), stops_s: 0.01, back_in_vowel_s: 0.004, back_in_consonant_s: 0.02, fades_s: -0.03, breath_s: 0.028, last_voiced_s: 0.02, fades_share: 0.7, ..Speaker::default() };
        let s = said(&[("s", 0, 1), ("t", 0, 1), ("a", 1, 1), ("t", 0, 1), ("s", 0, 1), ("a", 0, 1), ("", 0, 0), ("s", 0, 2)]);
        assert_eq!(breaks(&speaker, &s, 0, 0.1), Some(Breaks { stops_s: 0.01, ..Breaks::default() }));
        let let_go = breaks(&speaker, &s, 1, 0.1).unwrap();
        assert!((let_go.onset_s.unwrap() - 0.02).abs() < 3e-3, "{let_go:?}");
        assert_eq!(let_go, Breaks { stops_s: 0.01, back_s: 0.004, onset_s: let_go.onset_s, ..Breaks::default() });
        assert_eq!(breaks(&speaker, &s, 2, 0.1), None);
        assert_eq!(breaks(&speaker, &s, 3, 0.1), Some(Breaks { stops_s: 0.01, closed_s: Some(0.05), ..Breaks::default() }));
        assert_eq!(breaks(&speaker, &s, 5, 0.1), Some(Breaks { fades_s: Some(-0.03), ..Breaks::default() }));
        assert!((breaks(&speaker, &s, 5, 0.02).and_then(|b| b.fades_s).unwrap() + 0.006).abs() < 1e-9);
        assert_eq!(breaks(&speaker, &s, 7, 0.1), Some(Breaks { stops_s: 0.01, breath_s: Some(0.028), ..Breaks::default() }));
        for last in ["z", "d"] {
            let voiced = said(&[("a", 1, 1), (last, 0, 1), ("", 0, 0)]);
            assert_eq!(breaks(&speaker, &voiced, 1, 0.1).and_then(|b| b.breath_s), Some(0.028));
        }
        let fades = |sounds: &[(&str, u8, i32)], lasts_s: f64| breaks(&speaker, &said(sounds), 1, lasts_s).map(|b| (b.voiced, b.fades_s));
        let barred = &[("a", 1, 1), ("d", 0, 1), ("", 0, 0)];
        assert_eq!((fades(barred, 0.1), fades(barred, 0.015)), (Some((None, Some(0.02 - 0.1))), Some((None, Some(0.0)))));
        assert_eq!(fades(&[("a", 1, 1), ("d", 0, 1), ("a", 0, 1)], 0.1), Some((None, None)));
        let speaker = Speaker { h_stops_s: Some(0.03), h_back_s: Some(-0.01), ..speaker };
        let between = |name: &str, before: &str| breaks(&speaker, &said(&[(before, 1, 1), (name, 0, 1), ("a", 0, 1)]), 1, 0.1).unwrap();
        assert_eq!(between("h\\", "a"), Breaks { voiced: Some(0.3), back_s: -0.01, ..Breaks::default() });
        assert_eq!(between("h", "s"), Breaks { stops_s: 0.01, back_s: -0.01, ..Breaks::default() });
        assert!(["h", "n_0", "f"].iter().all(|name| between(name, "a") == Breaks { stops_s: 0.01, back_s: 0.004, ..Breaks::default() }));
        let counted = said(&[("a", 1, 1), (crate::hisses::counted("h\\"), 0, 1), ("a", 0, 1)]);
        assert_eq!(speaker.breaks(&counted, 1, "h\\", 0.1), Some(between("h\\", "a")), "an [h] between two voices, counted as an [h]");
    }

    /**
        A voiced fricative that begins a phrase is voiced throughout, however often it was read otherwise there; elsewhere it is
        as it was heard; and one never heard is voiced throughout. */
    #[test]
    fn a_voiced_fricative_begins_a_phrase_with_its_voice() {
        let heard = |name: &str, beside: Beside, thirds: [f64; 3], times: usize| vec![(name.to_string(), vec![(beside, 1.0)], thirds.map(Some)); times];
        let alone = |name: &str, thirds: [f64; 3]| vec![(name.to_string(), Vec::new(), thirds.map(Some)); 60];
        let all = [alone("D", [1.0, 1.0, 1.0]), heard("D", Beside::PauseBefore, [0.0, 0.0, 0.6], 40), alone("z", [1.0, 1.0, 0.4]), heard("z", Beside::PauseBefore, [0.0, 0.0, 0.0], 4), heard("z", Beside::PauseAfter, [0.6, 0.0, 0.0], 40), alone("v", [1.0; 3])[..4].to_vec()].concat();
        let speaker = Speaker { voiced: voicing(&all).unwrap(), ..Speaker::default() };
        assert_eq!(speaker.voiced.keys().collect::<Vec<_>>(), ["D", "z"]);
        let share = |name: &str, text: &[(&str, u8, i32)]| { let s = said(text); breaks(&speaker, &s, s.iter().position(|s| s.phone == name).unwrap(), 0.1).unwrap().voiced.unwrap() };
        for (name, text, expected) in [("D", vec![("D", 0, 1), ("a", 1, 1)], 1.0), ("z", vec![("z", 0, 1), ("a", 1, 1)], 1.0), ("z", vec![("a", 1, 1), ("z", 0, 1), ("a", 0, 1)], 0.8), ("z", vec![("a", 1, 1), ("z", 0, 1), ("", 0, 0)], 0.2), ("v", vec![("v", 0, 1), ("a", 1, 1)], 1.0)] {
            assert!((share(name, &text) - expected).abs() < 0.02, "[{name}] of {text:?}: {} for {expected}", share(name, &text));
        }
    }

    /** A law made is found again from what it says, and a speaker between two lies between them. */
    #[test]
    fn a_law_is_found_from_its_own_lengths() {
        let own = [("a", 0.1), ("i", 0.07), ("t", 0.06), ("n", 0.05)];
        let effects = [(Context::Stressed, 1.6), (Context::LastStressed, 2.0), (Context::Closing, 1.2)];
        let mut tokens = Vec::new();
        for (p, s) in own {
            for mask in 0..8usize {
                let at: Vec<(Context, f64)> = effects.iter().enumerate().filter(|(k, _)| mask >> k & 1 == 1).map(|(_, e)| *e).collect();
                for _ in 0..200 {
                    tokens.push(Token { phone: p.to_string(), contexts: at.iter().map(|e| e.0).collect(), beside: Default::default(), seconds: at.iter().fold(s, |x, e| x * e.1) });
                }
            }
        }
        let law = Law::fitted(&tokens).unwrap();
        for (p, s) in own {
            assert!((law.sounds[p] / s - 1.0).abs() < 1e-2, "{p}: {} for {s}", law.sounds[p]);
        }
        for (c, f) in effects {
            assert!((law.contexts[&c] / f - 1.0).abs() < 1e-2, "{c:?}: {} for {f}", law.contexts[&c]);
        }
        assert!(law.spread < 1e-2);
        let mut slow = law.clone();
        slow.sounds.values_mut().for_each(|s| *s *= 4.0);
        let mid = Law::between(&[(1.0, &law), (1.0, &slow)]);
        assert!((mid.sounds["a"] / law.sounds["a"] - 2.0).abs() < 1e-9 && (mid.contexts[&Context::Stressed] - law.contexts[&Context::Stressed]).abs() < 1e-9);
    }

    /**
        A plosive's closure, what its onset leaves of its length, is as long as the speaker shuts one, whatever the three laws say apart:
        each has given way, the surest the least. */
    #[test]
    fn a_plosive_is_shut_as_long_as_it_is_heard_to_be() {
        let law = |seconds: f64, spread: f64| Law { spread, sounds: BTreeMap::from([("t".to_string(), seconds)]), ..Law::default() };
        let (lasts_s, shut_s, onset_s, back_s) = (0.064, 0.040, 0.050, 0.002);
        let speaker = |spreads: [f64; 3]| Speaker { lengths: law(lasts_s, spreads[0]), closures: law(shut_s, spreads[1]), onsets: law(onset_s, spreads[2]), back_in_vowel_s: back_s, ..Speaker::default() };
        let s = said(&[("a", 0, 1), ("t", 0, 1), ("a", 1, 1)]);
        let laid = |speaker: &Speaker| {
            let (length_s, breaks) = (speaker.lasts_s(&s, 1, &s[1].phone).unwrap(), breaks(&speaker, &s, 1, lasts_s).unwrap());
            (length_s, length_s + breaks.back_s - breaks.onset_s.unwrap(), breaks.onset_s.unwrap())
        };
        let (length, closure, onset) = laid(&speaker([0.23, 0.37, 0.42]));
        assert!(length > lasts_s && closure < shut_s && closure > 0.033 && onset < onset_s, "{length} {closure} {onset}");
        let (length, closure, onset) = laid(&speaker([0.23, 0.0, 0.42]));
        assert!((closure - shut_s).abs() < 1e-4 && length > lasts_s && onset < onset_s, "{length} {closure} {onset}");
        assert!([0.0; 3].iter().chain(&[f64::MIN_POSITIVE]).all(|spread| laid(&speaker([*spread; 3])).1.is_finite()));
    }

    /** A sound a place lengthens more than it does the others is laid so there, and one heard there too seldom as the others are. */
    #[test]
    fn a_place_moves_a_sound_in_its_own_way() {
        let token = |phone: &str, stressed: bool, seconds: f64| Token { phone: phone.to_string(), contexts: if stressed { vec![Context::BeforeStressed] } else { vec![] }, beside: Default::default(), seconds };
        let many = |phone: &str, plain: f64, strong: f64, times: usize| [vec![token(phone, false, plain); 200], vec![token(phone, true, strong); times]].concat();
        let law = Law::fitted(&[many("t", 0.05, 0.1, 200), many("p", 0.08, 0.088, 200), many("k", 0.08, 0.088, 200), many("f", 0.09, 0.2, 5)].concat()).unwrap();
        let at = |phone: &str, stressed: bool| law.at(&token(phone, stressed, 0.0)).unwrap();
        for (phone, plain, strong) in [("t", 0.05, 0.1), ("p", 0.08, 0.088), ("k", 0.08, 0.088)] {
            assert!((at(phone, false) / plain - 1.0).abs() < 0.05 && (at(phone, true) / strong - 1.0).abs() < 0.05, "{phone}: {} {}, {law:?}", at(phone, false), at(phone, true));
        }
        assert!(law.own.keys().eq(["k", "p", "t"]) && (at("f", true) / at("f", false) / law.contexts[&Context::BeforeStressed] - 1.0).abs() < 1e-9, "{law:?}");
        assert!((Law::between(&[(1.0, &law), (3.0, &law)]).own["t"][&Context::BeforeStressed] / law.own["t"][&Context::BeforeStressed] - 1.0).abs() < 1e-9);
    }

    /** A [t] shorter after an [s] of its word, and no shorter after another word's, is laid so; a pair heard but a few times moves nothing. */
    #[test]
    fn a_neighbour_moves_a_length() {
        let texts: [(&[(&str, u8, i32)], f64, usize); 4] = [(&[("s", 0, 1), ("t", 0, 1), ("a", 0, 1)], 0.03, 40), (&[("s", 0, 1), ("t", 0, 2), ("a", 0, 2)], 0.06, 40), (&[("a", 0, 1), ("t", 0, 1), ("a", 0, 1)], 0.06, 40), (&[("n", 0, 1), ("t", 0, 1), ("a", 0, 1)], 0.01, 3)];
        let tokens: Vec<Token> = texts.iter().flat_map(|(text, seconds, times)| vec![Token { contexts: vec![], ..Token::of(&said(text), 1, *seconds) }; *times]).collect();
        let law = Law::fitted(&tokens).unwrap();
        let laid = |text: &[(&str, u8, i32)]| Law { contexts: BTreeMap::new(), ..law.clone() }.seconds(&said(text), 1).unwrap();
        assert!(texts[..3].iter().all(|(text, seconds, _)| (laid(text) / seconds - 1.0).abs() < 0.02), "{law:?}");
        assert!(law.after["t"].keys().eq(["#s", "a", "s"]) && laid(texts[3].0) > 0.04, "{law:?}");
        let shorter = law.after["t"]["s"] / law.after["t"]["#s"];
        assert!((Law::between(&[(1.0, &law), (3.0, &law)]).after["t"]["s"] / law.after["t"]["s"] - 1.0).abs() < 1e-9 && (shorter - 0.5).abs() < 0.02);
    }

    /** A sound never heard is as long as its kind; one of no kind heard is not laid. */
    #[test]
    fn a_sound_not_heard_is_its_kind_s() {
        let tokens: Vec<Token> = ["s", "f"].iter().flat_map(|p| (0..10).map(|_| Token { phone: p.to_string(), contexts: vec![], beside: Default::default(), seconds: 0.1 })).collect();
        let law = Law::fitted(&tokens).unwrap();
        assert!((law.seconds(&said(&[("a", 0, 1), ("S", 0, 1), ("a", 0, 1)]), 1).unwrap() - 0.1).abs() < 1e-9);
        assert_eq!(law.seconds(&said(&[("a", 0, 1)]), 0), None);
        assert_eq!(law.seconds(&said(&[("s", 0, 1), ("", 0, 0)]), 1), None);
    }
}
