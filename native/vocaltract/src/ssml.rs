/*
    SSML read aloud by the vocal tract (11 November 2026, support SSML where feasible). The document
    is given to eSpeak NG (src/espeak.rs) as it is, but for <sub> (its alias put in its place) and <mark>: eSpeak reads its
    words, its say-as, emphasis, breaks, rate and languages, and gives back each phone in IPA, the millisecond it begins
    and the character where its word begins. Each <prosody> and <phoneme> takes the phones whose words begin inside it, and
    a mark the time of the first word after it: eSpeak's own marks are lost beside a sentence's end or another mark, and
    its positions stop moving after a <sub>. Those phones become VocalTractLab's German SAMPA (the nearest of the speaker's own where
    a language has others, each substitution said), are cut into utterances at eSpeak's pauses, and each utterance made a
    gestural score by VocalTractLab's rules (src/segments.rs) and sung by the tract. What eSpeak does not give is taken
    from the SSML alone: F0 from <prosody pitch> and <prosody contour> (relative values on what encloses them) over the
    base pitch the caller gives, the contour given VocalTractLab as the targets whose approach passes nearest it
    (src/f0_targets.rs); loudness from <prosody volume>, the output's gain, as SSML defines it (in decibels of
    amplitude), moving over one frame; <phoneme> (ipa, or x-sampa in VocalTractLab's German SAMPA) in place of eSpeak's
    phones for its text. Where the caller asks, eSpeak NG's
    own intonation rides on the document's pitches: each vowel's F0 in eSpeak's own audio, in semitones from their mean,
    at the vowel's middle, and each phrase's at its voice's end, a line between them (docs/VOCAL_TRACT.md, "Intonation":
    of the models compared on natural speech, the nearest it), eSpeak then given no <prosody pitch> or <prosody contour>,
    which are the reader's. Otherwise no
    intonation is added that the document does not ask for. <prosody range> and <prosody duration> are not read (each
    said where met). */
use crate::accents;
use crate::coils::{self, Together};
use crate::corpora::Performer;
use crate::environment;
use crate::espeak::{self, Event};
use crate::gestural::{f0_hz, f0_st, Gesture, CURVE_SAMPLING_RATE, F0};
use crate::laws::median;
use crate::leans::{self, Leans, Lever};
use crate::crossings;
use crate::nasals;
use crate::postures::{self, Posture};
use crate::parting::Returns;
use crate::phones::said_between;
use crate::resonances::{self, Moves};
use crate::segments::{self, Segment};
use crate::timing::{self, End, Sound};
use crate::v24::segments::{Breaks, Laying};
use crate::v24::voice;
use crate::varieties;
use crate::yin::Yin;
use musebots_registry::arithmetic::PAIR;
use musebots_registry::pitch::semitone_ratio;
use musebots_registry::units::MS_PER_SECOND;

pub use crate::phones::{phones_begun, phones_in, RULES_REACH_24_S};

mod mandarin;
mod phrases;

/// The punctuation that ends a sentence, that asks, and that ends a phrase within one, in the scripts eSpeak NG reads; and a hyphen between spaces, which is a dash.
const OVER: [char; 6] = ['.', '!', '…', '。', '！', '।'];
const ASKED: [char; 4] = ['?', '？', '؟', '\u{37e}'];
const GOES_ON: [char; 14] = [',', ';', ':', '(', ')', '—', '–', '、', '，', '；', '：', '·', '،', '؛'];
const DASH: &str = " - ";
/// The least pause of eSpeak NG's at which a phrase may end (s): it leaves 7 ms after an abbreviation's point ("Dr. Evans"), 150 at a comma.
pub(crate) const LEAST_PAUSE_S: f64 = 0.02;

/**
    The pause that parts two phrases (s): shorter ones are a phrase's own -- the brief pauses, under 200 ms, of E.
    Campione & J. Véronis 2002, "A large-scale multilingual study of silent pause duration", Speech Prosody, 199-202. */
const PHRASE_PAUSE_S: f64 = 0.2;
/// The part of a sound in which it is as loud, and its folds as far apart, as it leans to (shares of its length); a line leads from one sound's to the next's.
const LEANT_WITHIN: [f64; 2] = [0.25, 0.75];
/// The most of the phone before it a plosive takes for the time it lacks: a share.
const PLOSIVE_TAKES_MOST: f64 = 0.5;
/**
    A phrase's end in eSpeak NG's intonation: the median of this many of its last voiced frames, the least whose median
    outvotes one frame misread as the voice stops. Ours. */
const F0_END_FRAMES: usize = 3;
/**
    The period of the frames that intonation is read on (ms): the F0 estimator's own step (src/yin.rs TIME_STEP_S,
    acoustics/tract.json "f0Estimator"). */
const F0_FRAME_MS: f64 = crate::yin::TIME_STEP_S * 1000.0;

/**
    What the caller decides: none is assumed.

    `base_hz`: The voice's pitch (Hz): SSML's "default" and "medium", and what relative values move from.

    `pitch_levels_st`: SSML's pitch levels x-low, low, medium, high, x-high, in semitones from the base.

    `volume_levels_db`: SSML's volume levels x-soft, soft, medium, loud, x-loud, in decibels ("silent" is no sound).

    `f0_tau_s`: The F0 targets' time constant (s), as an F0 gesture's (VocalTractLab's range 0.005 to 0.04).

    `intonation`: Whose pitch its vowels are given over the document's.

    `timing`: Whose timing its sounds are given.

    `performer`: Which of a language's recorded speakers that timing and that pitch are.

    `manner`: The manner it is spoken in, where one is asked (crate::manner: 2.4's scores'): its pitch here, its vowels'
    reach and its lung pressure on each score as it is made; its lengths by `Reading::retime`.

    `returns`: The body's voice's returns, where the air moves its folds (crate::parting): 2.4's scores are laid for such
    folds -- their breath led by the time the voice takes to arrive and let go by the time it takes to end, where a manner
    states neither, and their partings left to parting.rs.

    `threshold_kpa`: What breath starts people's folds at their own pitch, and how much more by the square of a pitch over it
    (fold_law::threshold_kpa), where a body's breath goes by its pitch (`raised`).

    `leans`: How the body's sounds lean by where they stand (leans.rs), where a table of it is asked for. */
#[derive(Clone, Debug)]
pub struct Settings {
    pub base_hz: f64,
    pub pitch_levels_st: [f64; LEVELS],
    pub volume_levels_db: [f64; LEVELS],
    pub f0_tau_s: f64,
    pub intonation: Intonation,
    pub timing: Timing,
    pub performer: Performer,
    pub manner: Option<crate::manner::Manner>,
    pub returns: Option<Returns>,
    pub leans: Option<leans::Table>,
    pub threshold_kpa: Option<[f64; PAIR]>,
}

/// The named levels of a document's pitch and of its volume, from the least (SSML 1.1, 3.2.4: x-low to x-high, x-soft to x-loud).
pub const LEVELS: usize = 5;
/// To what a report's numbers are said (`Reading::report`): a tenth of a millisecond, and as little of a semitone.
const REPORTED: f64 = 1e-4;

impl Settings {
    /**
        As `args` ask, each key=value: base_hz, pitch_levels, volume_levels, f0_tau and intonation asked for, none assumed;
        actors may supply base_hz and manner, timing and performer where named. What the body itself answers (`returns`) is the voice's (v24::voice). */
    pub fn asked(args: &[String]) -> Result<Settings, String> {
        let get = |key: &str| voice::asked(args, key).ok_or_else(|| format!("{key}= is asked for (none is assumed)"));
        let number = |key: &str, x: &str| x.trim().parse::<f64>().map_err(|_| format!("{key}: not a number ({x})"));
        let five = |key: &str| -> Result<[f64; LEVELS], String> {
            let each = get(key)?.split(',').map(|x| number(key, x)).collect::<Result<Vec<f64>, String>>()?;
            each.try_into().map_err(|_| format!("{key}: five values"))
        };
        let habits = crate::speaking::requested(args)?;
        let base_hz = match (&habits, voice::asked(args, "base_hz")) {
            (Some(reading), None) => reading.base_hz,
            _ => number("base_hz", get("base_hz")?)?,
        };
        Ok(Settings {
            base_hz,
            pitch_levels_st: five("pitch_levels")?,
            volume_levels_db: five("volume_levels")?,
            f0_tau_s: number("f0_tau", get("f0_tau")?)?,
            intonation: match get("intonation")? {
                "speakers" => Intonation::Speakers,
                "espeak" => Intonation::Espeak,
                "none" => Intonation::None,
                x => return Err(format!("intonation={x}: speakers, espeak or none")),
            },
            timing: match voice::asked(args, "timing") {
                None | Some("speakers") => Timing::Speakers,
                Some("espeak") => Timing::Espeak,
                Some(x) => return Err(format!("timing={x}: speakers or espeak")),
            },
            manner: match habits {
                Some(reading) => Some(reading.manner),
                None => crate::manner::Manner::asked(args)?,
            },
            performer: voice::asked(args, "performer").map_or(Ok(Performer::default()), Performer::read)?,
            returns: None,
            threshold_kpa: None,
            leans: voice::asked(args, "leans").map(leans::Table::open).transpose()?,
        })
    }

    /// How long before a run of sounds its breath begins (s): as a manner states it, else as the body's voice takes to arrive; none, the rules' own.
    pub fn breath_lead_s(&self) -> Option<f64> {
        self.manner.as_ref().and_then(|m| m.breath_lead_s).or(self.returns.as_ref().map(|r| r.arrives(self.pressure(), f0_st(self.base_hz)).0))
    }

    /// How the body answers a breath that rises as people's does: none, the breath not rising so, where its returns are not known or a manner states its lead.
    fn rising(&self) -> Option<&Returns> {
        self.returns.as_ref().filter(|_| self.manner.as_ref().is_none_or(|m| m.breath_lead_s.is_none()))
    }

    /// Preparation before the first phone, including the breath this speaker takes.
    pub fn reach_s(&self) -> f64 {
        RULES_REACH_24_S + self.breath_reach_s()
    }

    /// The longest before its first sound a run's breath begins (s): its lead, or as long as it rises before a first vowel or a voice.
    fn breath_reach_s(&self) -> f64 {
        let breath = &crate::inventory::inventory().breath;
        self.breath_lead_s().unwrap_or(0.0).max(self.rising().map_or(0.0, |returns| breath.takes_s(breath.vowel_at).max(returns.latest_s())))
    }

    /**
        How many times the breath of its body's own pitch a voice at `st` (semitones re 1 Hz) is given: as many times as its
        folds need to begin at all (Titze & Sundberg 1992, their eq. 37 about the speaker's own mean pitch). A baritone sings at a
        steady multiple of it at every pitch, soft, medium or loud (Sundberg 1992, Fig. 8: 2.3 to 2.8, 3.1 to 4.5 and 3.8 to 5.8
        times over an octave), and speech at its own pitch is breathed at some 4 times it: so one law is a talker's and a singer's. */
    pub fn raised(&self, st: f64) -> f64 {
        let (Some([still, rising]), Some(returns)) = (self.threshold_kpa, &self.returns) else { return 1.0 };
        let voiced = (still + rising * semitone_ratio(st - returns.rest_st).powi(2)) / (still + rising);
        match self.manner.as_ref().filter(|m| m.whisper_pose.is_some()) {
            Some(m) => voiced.powf(1.0 - m.whisper),
            None => voiced,
        }
    }

    /// How hard the lungs press, a factor on the rules': the manner's.
    pub fn pressure(&self) -> f64 {
        self.manner.as_ref().map_or(1.0, |m| m.pressure)
    }

    /**
        What is asked of 2.4's rules as they lay a score: its fricatives' and laterals' constrictions standing through
        their segments, and the folds as `returns` says. */
    fn laying(&self) -> Laying {
        let (moved, manner) = (self.returns.is_some(), self.manner.clone().unwrap_or_default());
        Laying { onset: manner.onset, breath_lead: self.breath_lead_s(), breath_hold: manner.breath_hold_s, breath_ends: self.returns.as_ref().map(|r| r.at(self.pressure()).ends_s), rising: self.rising().is_some(), standing: true, parted: moved }
    }
}

/**
    Whose timing a reading's sounds are given: its language's recorded speakers' (timing.rs), where measured -- how long
    each is, how each consonant breaks the voice -- or eSpeak NG's lengths and VocalTractLab's onsets. */
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub enum Timing {
    #[default]
    Speakers,
    Espeak,
}

/**
    Whose pitch a reading's vowels are given over the document's: its language's recorded speakers' (accents.rs), where
    measured, a question's and another language's eSpeak NG's; all eSpeak NG's own; or none, the document's pitches alone. */
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub enum Intonation {
    #[default]
    Speakers,
    Espeak,
    None,
}

/**
    A <prosody> or <phoneme>: its characters in the text eSpeak is given (one-based, end excluded), and the time its
    phones span (ms, eSpeak's time line). */
#[derive(Clone, Debug)]
struct Span {
    kind: &'static str,
    attrs: Vec<(String, String)>,
    chars: (i32, i32),
    begin_ms: Option<f64>,
    end_ms: Option<f64>,
}

impl Span {
    fn attr(&self, k: &str) -> Option<&str> {
        self.attrs.iter().find(|(a, _)| a == k).map(|(_, v)| v.as_str())
    }
    fn contains(&self, ms: f64) -> bool {
        match (self.begin_ms, self.end_ms) {
            (Some(b), Some(e)) => ms >= b && ms < e,
            _ => false,
        }
    }
    fn holds(&self, pos: i32) -> bool {
        pos >= self.chars.0 && pos < self.chars.1
    }
}

/**
    One phone as spoken: its SAMPA name ("" a pause), its start and duration (s, on eSpeak's time line), its stress
    (0 none, 1 primary, 2 secondary) and the IPA it came from.

    `text`: Where its word begins in the text eSpeak was given (none for a pause).

    `written`: The phone its text has there, and in which language: which it is said as goes by the sounds it then stands
    between (phones.rs `said_between`). None for one written by hand, which is said as it stands.

    `stand_in`: What a speaker with no shape of it says it as, in its language: a phone learned from a corpus (src/phones.rs
    stand_in), else none.

    `timed_by`: The speaker who times it (timing.rs), where one is asked for and measured in its language.

    `mandarin_timing` uses the Mandarin closure, frication and aspiration shares where there is no full speaker table.

    `closed_share` keeps the context-dependent closure as a fraction of the first phone through any further retiming.

    `moved_by`: How its language's speakers go from sound to sound (resonances.rs), alike.

    `crosses_by`: And from a vowel to it across consonants (crossings.rs).

    `nose_by`: When its language's speakers open the nose for it, a nasal (nasals.rs).

    `joined_by`: How its language's speakers join two consonants in a row (joined.rs).

    `pauses_by`: How its language's speakers hold their mouths between phrases (postures.rs).

    `accented_by`: The speaker who gives its vowel its pitch (accents.rs), alike.

    `closes`: How the phrase it ends ends, where it ends one: at the text's punctuation, a <break> or a long pause of eSpeak
    NG's, whose short ones -- before a word that begins on a vowel -- end none.

    `natural_s`: The length its speaker gives it where it stands, where a rhythm gives it another (part.rs).

    `first_s`: How long a diphthong's first part is held, alike.

    `leans`: What its place makes of it beyond all these (leans.rs). */
#[derive(Clone, Debug, Default)]
pub struct Phone {
    pub sampa: String,
    pub start_s: f64,
    pub duration_s: f64,
    pub stress: u8,
    pub ipa: String,
    pub text: Option<i32>,
    pub written: Option<(String, String)>,
    pub stand_in: Option<String>,
    pub timed_by: Option<&'static timing::Speaker>,
    pub mandarin_timing: bool,
    pub closed_share: Option<f64>,
    pub moved_by: Option<&'static Moves>,
    pub crosses_by: Option<&'static crossings::Measured>,
    pub nose_by: Option<&'static nasals::Opens>,
    pub joined_by: Option<&'static Together>,
    pub pauses_by: Option<&'static Posture>,
    pub accented_by: Option<&'static accents::Speaker>,
    pub closes: Option<End>,
    pub natural_s: Option<f64>,
    pub first_s: Option<f64>,
    pub leans: Leans,
}

/**
    A note as a reading holds it (part.rs): from when until when its pitch stands (ms), that pitch (semitones re 1 Hz), how
    far it is meant, from spoken, 0, to sung, 1, how it bends (semitones), how breathy it is, from its body's own closure,
    0, to its breathy one, 1, and its register, from chest, 0, to falsetto and head voice, 1, points joined by lines; and how
    much louder than its speaker's own it is said (dB). */
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Held {
    pub begin_ms: f64,
    pub until_ms: f64,
    pub st: f64,
    pub pitched: Vec<(f64, f64)>,
    pub bend: Vec<(f64, f64)>,
    pub breathy: Vec<(f64, f64)>,
    pub register: Vec<(f64, f64)>,
    pub level_db: f64,
}

impl Held {
    /// The whole measuring interval lies within this note and the pitch is entirely specified throughout.
    pub fn sung_through(&self, from_ms: f64, to_ms: f64) -> bool {
        self.begin_ms <= from_ms && from_ms < to_ms && to_ms <= self.until_ms
            && self.at(from_ms).1 == 1. && self.at(to_ms).1 == 1.
            && self.pitched.iter().all(|&(t, share)| t <= from_ms || t >= to_ms || share == 1.)
    }

    /// Its pitch (semitones re 1 Hz) at `ms`, and how far it is meant: wholly where nothing is said of it.
    fn at(&self, ms: f64) -> (f64, f64) {
        (self.st + Reading::along(&self.bend, ms), if self.pitched.is_empty() { 1.0 } else { Reading::along(&self.pitched, ms) })
    }
}

/**
    A document read: its phones, its utterances (index ranges into the phones), its marks (name, time on eSpeak's time
    line), and what was substituted or left unread; its scores made by scores_v24.

    `intonation`: The intonation where asked, points on eSpeak's time line (ms) and the F0 at each (semitones): the
    speakers' in each third of each vowel and at each phrase's voice's end, from their median; eSpeak NG's at each vowel's
    middle and at each phrase's voice's end, from the document's mean. In Mandarin keep the movement inside each vowel.

    `loudness`: How much louder than its sentence's middle one where a vowel stands makes it, by the same speakers (dB): points alike,
    in each third of each vowel. Which vowel it is does what it does on the body itself.

    `reach_s`: How long before its first phone each 2.4 score begins (s): the rules' least pause, RULES_REACH_24_S, and with a
    manner's breath's lead that pause before the breath begins (`retime`).

    `notes`: The notes it is said on, where it performs a part (part.rs), and `zero_s` where on its line that part's own
    time begins, its first onset standing before its first note. */
#[derive(Clone)]
pub struct Reading {
    pub phones: Vec<Phone>,
    pub utterances: Vec<(usize, usize)>,
    pub marks: Vec<(String, f64)>,
    pub warnings: Vec<String>,
    pub intonation: Vec<(f64, f64)>,
    pub loudness: Vec<(f64, f64)>,
    leant: [Vec<(f64, f64)>; PAIR],
    spans: Vec<Span>,
    volume_levels_db: [f64; LEVELS],
    pub reach_s: f64,
    pub notes: Vec<Held>,
    pub zero_s: f64,
    written: Vec<char>,
}

/// A document as eSpeak NG says it, its lengths and its intonation not laid yet, and where each of its marks stands in the text.
pub(crate) struct Spoken {
    pub reading: Reading,
    pub marked: Vec<(String, i32)>,
}

impl Phone {
    /// Explicit phonemes keep their own articulation in every language.
    pub(crate) fn gesture(&self) -> &str {
        self.written.as_ref().and_then(|(_, language)| crate::phones::gesture(&self.sampa, language)).unwrap_or(&self.sampa)
    }

    /**
        The phone a speaker says (`has`: whether it has a shape of that name, a consonant's in any vowel's context): its
        own, or its stand-in where the speaker has no shape of it. */
    fn on(&self, has: impl Fn(&str) -> bool) -> String {
        let name = self.gesture();
        let Some(p) = crate::inventory::phone(name) else { return self.sampa.clone() };
        let lacks = match p.vowel_shape() {
            Some(_) => segments::own_shape_on(name, &has).is_none(),
            None => !p.mouth_shapes().iter().all(|shape| has(&format!("{shape}(a)")) || has(shape)),
        };
        let near = self.stand_in.clone().or_else(|| crate::phones::nearest_phone(&self.sampa).map(str::to_string));
        near.filter(|_| lacks).unwrap_or_else(|| name.to_owned())
    }
}

fn unescape(s: &str) -> String {
    s.replace("&lt;", "<").replace("&gt;", ">").replace("&quot;", "\"").replace("&apos;", "'").replace("&amp;", "&")
}

pub(crate) fn escape(s: &str) -> String {
    s.replace('&', "&amp;").replace('<', "&lt;").replace('>', "&gt;")
}

/// A tag's name, its attributes, and whether it closes or is empty.
fn tag(raw: &str) -> (String, Vec<(String, String)>, bool, bool) {
    let inner = raw.trim_start_matches('<').trim_end_matches('>');
    let closing = inner.starts_with('/');
    let inner = inner.trim_start_matches('/');
    let empty = inner.trim_end().ends_with('/');
    let inner = inner.trim_end().trim_end_matches('/');
    let name_end = inner.find(|c: char| c.is_whitespace()).unwrap_or(inner.len());
    let name = inner[..name_end].to_string();
    let mut attrs = Vec::new();
    let mut rest = &inner[name_end..];
    while let Some(eq) = rest.find('=') {
        let key = rest[..eq].trim().to_string();
        let after = rest[eq + 1..].trim_start();
        let Some(q) = after.chars().next().filter(|c| *c == '"' || *c == '\'') else { break };
        let Some(close) = after[1..].find(q) else { break };
        attrs.push((key, unescape(&after[1..1 + close])));
        rest = &after[close + 2..];
    }
    (name, attrs, closing, empty)
}

/// The most characters one sound of a <phoneme ph> is written with.
const LONGEST_TOKEN: usize = 8;
/// The IPA's marks of a sound's length: long, half long and extra short.
const LENGTHS: [char; 3] = ['ː', 'ˑ', '\u{306}'];

/**
    A <phoneme ph> string as phones: IPA tokens by the longest that is a phone in the document's language (one token
    may be several phones), or x-sampa as VocalTractLab's SAMPA. A mark of stress stands before its syllable, and the
    syllable's vowel bears it, as in what eSpeak NG reads of a text. A mark of length on one the language has no longer of is
    read and changes nothing: its length is the reading's. */
fn phoneme_phones(ph: &str, alphabet: &str, language: &str) -> Result<Vec<(String, u8)>, String> {
    let chars: Vec<char> = ph.chars().filter(|c| !c.is_whitespace() && *c != '.').collect();
    let marked = |c: char| match c {
        'ˈ' => Some(1u8),
        'ˌ' => Some(2),
        '"' if alphabet == "x-sampa" => Some(1),
        '%' if alphabet == "x-sampa" => Some(2),
        _ => None,
    };
    let mut out = Vec::new();
    let mut i = 0;
    let mut stress = 0u8;
    while i < chars.len() {
        if let Some(mark) = marked(chars[i]) {
            stress = mark;
            i += 1;
            continue;
        }
        let most = chars[i..].iter().take(LONGEST_TOKEN).take_while(|c| marked(**c).is_none()).count();
        let mut found = None;
        for len in (1..=most).rev() {
            let tok: String = chars[i..i + len].iter().collect();
            let names: Option<Vec<String>> = if alphabet == "ipa" { phones_in(&tok, language).map(|(p, _)| p.iter().map(|s| s.to_string()).collect()) } else if segments::is_phoneme(&tok) { Some(vec![tok.clone()]) } else { None };
            if let Some(n) = names {
                found = Some((n, len));
                break;
            }
        }
        let Some((names, len)) = found else { return Err(format!("<phoneme ph=\"{ph}\">: no phone at \"{}\"", chars[i..].iter().collect::<String>())) };
        for name in names {
            let bears = if segments::is_nucleus(&name) { std::mem::take(&mut stress) } else { 0 };
            out.push((name, bears));
        }
        i += len;
        i += chars[i..].iter().take_while(|c| alphabet == "ipa" && LENGTHS.contains(c)).count();
    }
    Ok(out)
}

/// A pitch as SSML writes it, applied to `p` (semitones re 1 Hz).
fn pitch_value(v: &str, p: f64, s: &Settings) -> Result<f64, String> {
    let base = f0_st(s.base_hz);
    let level = |k: usize| base + s.pitch_levels_st[k];
    let v = v.trim();
    Ok(match v {
        "x-low" => level(0),
        "low" => level(1),
        "medium" => level(2),
        "high" => level(3),
        "x-high" => level(4),
        "default" => base,
        _ => {
            let relative = v.starts_with('+') || v.starts_with('-');
            let (num, unit) = v.split_at(v.find(|c: char| c.is_alphabetic() || c == '%').ok_or_else(|| format!("pitch \"{v}\": no unit"))?);
            let x: f64 = num.parse().map_err(|_| format!("pitch \"{v}\": not a number"))?;
            match (unit, relative) {
                ("Hz", false) => f0_st(x),
                ("Hz", true) => f0_st(f0_hz(p) + x),
                ("st", true) => p + x,
                ("%", true) => f0_st(f0_hz(p) * (1.0 + x / 100.0)),
                _ => return Err(format!("pitch \"{v}\": SSML has no such value")),
            }
        }
    })
}

/// A contour's points: (position 0..1, value).
fn contour_points(c: &str) -> Result<Vec<(f64, String)>, String> {
    let mut out = Vec::new();
    for part in c.split(')') {
        let part = part.trim().trim_start_matches('(');
        if part.is_empty() {
            continue;
        }
        let (pos, val) = part.split_once(',').ok_or_else(|| format!("contour \"{c}\": a point without a value"))?;
        let pos = pos.trim().trim_end_matches('%').parse::<f64>().map_err(|_| format!("contour \"{c}\": a position not a percentage"))? / 100.0;
        out.push((pos, val.trim().to_string()));
    }
    Ok(out)
}

/**
    What `of` says of `notes` at `ms`: nothing where there is none; of a note until its own sounds end, and from there on as
    there, until the next begins. A new note's is come to on a line, in the time a breath takes from its beginning to a
    vowel's voice (languages/phones.json `breath`), from whatever was reached of the one before it. */
fn noted(notes: &[Held], ms: f64, of: &dyn Fn(&Held, f64) -> f64) -> f64 {
    let begun = notes.partition_point(|n| n.begin_ms <= ms).max(1);
    let Some(note) = notes.get(begun - 1) else { return 0.0 };
    let own = of(note, ms.clamp(note.begin_ms, note.until_ms.max(note.begin_ms)));
    let breath = &crate::inventory::inventory().breath;
    let gone = (ms - note.begin_ms) / (MS_PER_SECOND * breath.takes_s(breath.vowel_at));
    if begun == 1 || gone >= 1.0 {
        return own;
    }
    let last = noted(&notes[..begun - 1], note.begin_ms, of);
    last + gone * (own - last)
}

impl Reading {
    /// The F0 (semitones re 1 Hz) at `ms` on eSpeak's time line: as it is spoken, and as far as its notes are pitched, theirs.
    pub fn pitch_at(&self, ms: f64, s: &Settings) -> Result<f64, String> {
        let spoken = self.spoken_pitch_at(ms, s)?;
        Ok(self.held_at(ms).map_or(spoken, |(st, share)| spoken + share * (st - spoken)))
    }

    /// Its notes' pitch at `ms` and how far it is meant: from where a syllable's own sounds end to the next note, on a line to that one's; before the first, the first's.
    pub(crate) fn held_at(&self, ms: f64) -> Option<(f64, f64)> {
        let begun = self.notes.partition_point(|n| n.begin_ms <= ms);
        let next = self.notes.get(begun).map(|n| (n.begin_ms, n.at(n.begin_ms)));
        let Some(last) = begun.checked_sub(1).map(|k| &self.notes[k]) else { return next.map(|n| n.1) };
        match next {
            Some((begin_ms, to)) if ms > last.until_ms => {
                let (from, gone) = (last.at(last.until_ms), (ms - last.until_ms) / (begin_ms - last.until_ms));
                Some((from.0 + gone * (to.0 - from.0), from.1 + gone * (to.1 - from.1)))
            }
            _ => Some(last.at(ms)),
        }
    }

    /// Its notes' register at `ms`, from chest, 0, to falsetto and head voice, 1.
    pub fn register(&self, ms: f64) -> f64 {
        noted(&self.notes, ms, &|n, ms| Reading::along(&n.register, ms)).clamp(0.0, 1.0)
    }

    /// How breathy its notes are at `ms`, from their body's own closure, 0, to its breathy one, 1.
    pub fn breathy(&self, ms: f64) -> f64 {
        noted(&self.notes, ms, &|n, ms| Reading::along(&n.breathy, ms)).clamp(0.0, 1.0)
    }

    /// The pitch a voice speaks about at `ms`, no intonation in it (semitones re 1 Hz): its own, as its markup moves it.
    fn middle_at(&self, ms: f64, s: &Settings) -> Result<f64, String> {
        let mut p = f0_st(s.base_hz);
        for span in self.spans.iter().filter(|x| x.kind == "prosody" && x.contains(ms)) {
            if let Some(c) = span.attr("contour") {
                let pts = contour_points(c)?;
                if pts.is_empty() {
                    continue;
                }
                let (b, e) = (span.begin_ms.unwrap() as f64, span.end_ms.unwrap() as f64);
                let x = if e > b { (ms - b) / (e - b) } else { 0.0 };
                let vals: Vec<f64> = pts.iter().map(|(_, v)| pitch_value(v, p, s)).collect::<Result<_, _>>()?;
                p = if x <= pts[0].0 {
                    vals[0]
                } else if x >= pts[pts.len() - 1].0 {
                    vals[vals.len() - 1]
                } else {
                    let k = pts.windows(2).position(|w| x >= w[0].0 && x < w[1].0).unwrap();
                    let r = (x - pts[k].0) / (pts[k + 1].0 - pts[k].0);
                    vals[k] + (vals[k + 1] - vals[k]) * r
                };
            } else if let Some(v) = span.attr("pitch") {
                p = pitch_value(v, p, s)?;
            }
        }
        Ok(p)
    }

    /** What a laugh stands on at `ms` (semitones re 1 Hz): the voice's own speaking pitch, of which the recorded ones were read, since a
    laugh's melody takes the place of the words' and their manner's; and as far as its notes are pitched, theirs. */
    pub(crate) fn level_at(&self, ms: f64, s: &Settings) -> Result<f64, String> {
        let spoken = self.middle_at(ms, s)?;
        Ok(self.held_at(ms).map_or(spoken, |(st, share)| spoken + share * (st - spoken)))
    }

    /**
        The F0 (semitones re 1 Hz) at `ms` on eSpeak's time line as it is spoken: the base, then each enclosing <prosody>'s
        pitch or contour from the outermost in. */
    /*
        (A manner's pitch: the intonation's departures by its span, then its level, its tilt over the utterance and
        its end's move over the last nucleus -- crate::manner.)

        (In a fry the pitch is the fry's own.) */
    fn spoken_pitch_at(&self, ms: f64, s: &Settings) -> Result<f64, String> {
        let p = self.middle_at(ms, s)?;
        match &s.manner {
            None => Ok(p + Reading::along(&self.intonation, ms)),
            Some(manner) => {
                let at = self.utterance_at(ms);
                if let Some(from) = at.and_then(|(spoken, _)| manner.fry_from(spoken)) {
                    if ms / 1000.0 >= from {
                        return Ok(f0_st(manner.fry_hz));
                    }
                }
                let added = at.map_or(manner.level_st, |(spoken, last)| manner.pitch_added(ms / 1000.0, spoken, last));
                Ok(p + manner.span * Reading::along(&self.intonation, ms) + added)
            }
        }
    }

    /**
        The phrase nearest `ms` on eSpeak's time line: where it is spoken (its first phone's start and its last's end,
        s) and where its last nucleus begins. A phrase is the utterances that no pause of `PHRASE_PAUSE_S` parts: a
        manner's pitch and its fry are a phrase's, where eSpeak cuts a sentence at pauses of a few hundredths of a second. */
    fn utterance_at(&self, ms: f64) -> Option<((f64, f64), f64)> {
        let t = ms / 1000.0;
        let phrases = self.phrases();
        let (first, end, begin, finish) = phrases.into_iter().min_by(|a, b| {
            let away = |x: &(usize, usize, f64, f64)| (x.2 - t).max(t - x.3).max(0.0);
            away(a).partial_cmp(&away(b)).unwrap()
        })?;
        let nucleus = self.phones[first..end].iter().rev().find(|p| segments::is_nucleus(&p.sampa));
        Some(((begin, finish), nucleus.map_or(finish, |p| p.start_s)))
    }

    /// Its phrases: each the phones no pause of `PHRASE_PAUSE_S` parts (first, one past its last, and where it is spoken, s).
    fn phrases(&self) -> Vec<(usize, usize, f64, f64)> {
        let mut phrases: Vec<(usize, usize, f64, f64)> = Vec::new();
        let mut parted = true;
        for (k, p) in self.phones.iter().enumerate() {
            if p.ipa.is_empty() {
                parted = parted || p.duration_s >= PHRASE_PAUSE_S;
                continue;
            }
            match phrases.last_mut() {
                Some(phrase) if !parted => {
                    phrase.1 = k + 1;
                    phrase.3 = p.start_s + p.duration_s;
                }
                _ => phrases.push((k, k + 1, p.start_s, p.start_s + p.duration_s)),
            }
            parted = false;
        }
        phrases
    }

    /**
        Where each phrase's fry begins and its speech ends, on the line of the score that begins at `origin_s` on
        eSpeak's (s): one a phrase, where a fry is asked. */
    pub fn fries(&self, origin_s: f64, manner: &crate::manner::Manner) -> Vec<(f64, f64)> {
        self.phrases().iter().filter_map(|&(_, _, begin, finish)| manner.fry_from((begin, finish)).map(|from| (from - origin_s, finish - origin_s))).collect()
    }

    /**
        Where the phrase holding the utterance whose score begins at `origin_s` on eSpeak's time line is spoken, on that
        score's own line (s): its first phone's start and its last's end, either perhaps beyond the score. */
    pub fn spoken_on(&self, origin_s: f64) -> Option<(f64, f64)> {
        self.utterance_at((origin_s + self.reach_s) * 1000.0).map(|(spoken, _)| (spoken.0 - origin_s, spoken.1 - origin_s))
    }

    /**
        Its phones' lengths given a manner's factors (crate::manner): a stressed vowel's, an unstressed one's, the last
        nucleus's before a pause, a consonant's and a pause's -- every phone moved so that they follow one another as
        they did, and with them all that is timed by them: the marks, each <prosody>'s and <phoneme>'s span and the
        intonation's points, each kept at its place within the phone it lay in. */
    /*
        (Spoken whole: pauses in a row made one; each within the speech and under a phrase's pause is no pause of the
        breath -- before a vowel a glottal stop, as a word begins on a vowel, elsewhere the phone before held through
        it -- and the reading is one utterance, from its first phone to its last.)

        (A plosive's least length, where no speaker times it: what it lacks taken from the phone before it, no more than half of that. After a
        pause -- a phrase's first sound -- it is taken from the pause, all of it if need be, and what the pause has
        not is added, everything after it that much later: its closure is formed before its breath has risen, and a
        plosive begun at its release, as the reader's phones begin one, has no pressure behind it to release.)

        (A glottal stop closes no tract: it keeps its own time.)

        (Every factor 1: nothing moves, and no time is made again from its parts.) */
    pub fn retime(&mut self, manner: &crate::manner::Manner) {
        let nucleus = |p: &Phone| segments::is_nucleus(&p.sampa);
        if manner.whole {
            let mut k = 0;
            while k + 1 < self.phones.len() {
                if self.phones[k].ipa.is_empty() && self.phones[k + 1].ipa.is_empty() {
                    self.phones[k].duration_s += self.phones[k + 1].duration_s;
                    self.phones.remove(k + 1);
                } else {
                    k += 1;
                }
            }
            let mut k = 1;
            while k + 1 < self.phones.len() {
                let (pause, length) = (self.phones[k].ipa.is_empty(), self.phones[k].duration_s);
                if !pause || length >= PHRASE_PAUSE_S || self.phones[k - 1].ipa.is_empty() {
                    k += 1;
                } else if length > 0.0 && nucleus(&self.phones[k + 1]) {
                    let (start_s, text) = (self.phones[k].start_s, self.phones[k + 1].text);
                    self.phones[k] = Phone { sampa: "?".into(), start_s, duration_s: length, ipa: "ʔ".into(), text, ..Phone::default() };
                    k += 1;
                } else {
                    self.phones[k - 1].duration_s += length;
                    self.phones.remove(k);
                }
            }
            let spoken: Vec<usize> = (0..self.phones.len()).filter(|&k| !self.phones[k].ipa.is_empty()).collect();
            if let (Some(&first), Some(&last)) = (spoken.first(), spoken.last()) {
                self.utterances = vec![(first, last + 1)];
            }
        }
        for k in 0..self.phones.len() {
            if !segments::is_plosive(&self.phones[k].sampa) || self.phones[k].sampa == "?" || self.phones[k].timed_by.is_some() {
                continue;
            }
            let least = if segments::is_voiced(&self.phones[k].sampa) { manner.voiced_plosive_s } else { manner.voiceless_plosive_s };
            let lacks = least - self.phones[k].duration_s;
            if lacks <= 0.0 {
                continue;
            }
            let after_pause = k == 0 || self.phones[k - 1].ipa.is_empty();
            let take = if k == 0 { 0.0 } else if after_pause { lacks.min(self.phones[k - 1].duration_s) } else { lacks.min(PLOSIVE_TAKES_MOST * self.phones[k - 1].duration_s) };
            if take > 0.0 {
                self.phones[k - 1].duration_s -= take;
                self.phones[k].start_s -= take;
                self.phones[k].duration_s += take;
            }
            let more = lacks - take;
            if after_pause && more > 0.0 {
                let from = self.phones[k].start_s + self.phones[k].duration_s;
                self.phones[k].duration_s += more;
                for later in self.phones[k + 1..].iter_mut() {
                    later.start_s += more;
                }
                for mark in self.marks.iter_mut().filter(|mark| mark.1 >= from) {
                    mark.1 += more;
                }
                for span in self.spans.iter_mut() {
                    span.begin_ms = span.begin_ms.map(|ms| if ms >= from * 1000.0 { ms + more * 1000.0 } else { ms });
                    span.end_ms = span.end_ms.map(|ms| if ms >= from * 1000.0 { ms + more * 1000.0 } else { ms });
                }
                for point in self.intonation.iter_mut().chain(&mut self.loudness).filter(|point| point.0 >= from * MS_PER_SECOND) {
                    point.0 += more * 1000.0;
                }
            }
        }
        let n = self.phones.len();
        if n == 0 || [manner.stressed, manner.unstressed, manner.last, manner.consonant, manner.pause].iter().all(|x| *x == 1.0) {
            return;
        }
        let factors: Vec<f64> = (0..n)
            .map(|k| {
                let p = &self.phones[k];
                if p.ipa.is_empty() {
                    manner.pause
                } else if nucleus(p) {
                    let last = !self.phones[k + 1..].iter().take_while(|q| !q.ipa.is_empty()).any(nucleus);
                    manner.vowel(p.stress) * if last { manner.last } else { 1.0 }
                } else {
                    manner.consonant
                }
            })
            .collect();
        let lengths: Vec<f64> = self.phones.iter().zip(&factors).map(|(p, f)| p.duration_s * f).collect();
        self.relay(&lengths);
    }

    /**
        Its phones given these lengths (s), each following the last as it did, and with them all that is timed by them:
        the marks, each <prosody>'s and <phoneme>'s span and the intonation's points, each kept at its place within the
        phone it lay in. */
    /*
        (Knots: each phone's old start and end against its new ones, s; a time between two keeps its share of the way.) */
    pub(crate) fn relay(&mut self, lengths: &[f64]) {
        let mut knots: Vec<(f64, f64)> = vec![(self.phones[0].start_s, self.phones[0].start_s)];
        for (p, &length) in self.phones.iter_mut().zip(lengths) {
            let (old_start, old_end) = (p.start_s, p.start_s + p.duration_s);
            let (last_old, last_new) = *knots.last().unwrap();
            p.start_s = last_new + (old_start - last_old).max(0.0);
            if old_start > last_old {
                knots.push((old_start, p.start_s));
            }
            p.duration_s = length;
            knots.push((old_end, p.start_s + length));
        }
        let moved = |t: f64| -> f64 {
            let k = knots.partition_point(|knot| knot.0 <= t);
            if k == 0 {
                return t + knots[0].1 - knots[0].0;
            }
            if k == knots.len() {
                return t + knots[k - 1].1 - knots[k - 1].0;
            }
            let ((a, x), (b, y)) = (knots[k - 1], knots[k]);
            if b > a {
                x + (y - x) * (t - a) / (b - a)
            } else {
                x
            }
        };
        for mark in self.marks.iter_mut() {
            mark.1 = moved(mark.1);
        }
        for span in self.spans.iter_mut() {
            span.begin_ms = span.begin_ms.map(|ms| moved(ms / 1000.0) * 1000.0);
            span.end_ms = span.end_ms.map(|ms| moved(ms / 1000.0) * 1000.0);
        }
        for point in self.intonation.iter_mut().chain(&mut self.loudness) {
            point.0 = moved(point.0 / 1000.0) * 1000.0;
        }
    }

    /// Its pauses taken out, and all that is timed by them so much sooner.
    pub(crate) fn run_on(&mut self) {
        let lengths: Vec<f64> = self.phones.iter().map(|p| if p.ipa.is_empty() { 0.0 } else { p.duration_s }).collect();
        self.relay(&lengths);
        self.phones.retain(|p| !p.ipa.is_empty());
    }

    /// All of it so many seconds later.
    pub(crate) fn later(&mut self, seconds: f64) {
        self.phones.iter_mut().for_each(|p| p.start_s += seconds);
        self.marks.iter_mut().for_each(|mark| mark.1 += seconds);
        let ms = MS_PER_SECOND * seconds;
        self.spans.iter_mut().flat_map(|span| [&mut span.begin_ms, &mut span.end_ms]).flatten().for_each(|t| *t += ms);
        self.intonation.iter_mut().chain(&mut self.loudness).for_each(|point| point.0 += ms);
    }

    /// The sounds of the utterance whose score begins at `origin_s`, on that score's own time.
    pub fn sounds_from(&self, origin_s: f64) -> Vec<crate::measures::Segment> {
        let begun = |first: usize| self.phones[first].start_s - self.reach_s - origin_s;
        let of = |&(first, end): &(usize, usize)| {
            let sound = |p: &Phone| crate::measures::Segment::of(&p.sampa, p.stress, p.start_s - origin_s, p.start_s - origin_s + p.duration_s);
            self.phones[first..end].iter().map(sound).collect()
        };
        self.utterances.iter().min_by(|a, b| begun(a.0).abs().total_cmp(&begun(b.0).abs())).map(of).unwrap_or_default()
    }

    /// Its phones as a speaker's timing sees them (timing.rs), each by the sound it is counted as (hisses.rs) and its word by where it begins in the text.
    pub fn sounds(&self) -> Vec<Sound> {
        self.phones.iter().map(|p| Sound { phone: crate::hisses::counted(&p.sampa).into(), stress: p.stress, word: p.text, closes: p.closes }).collect()
    }

    /**
        How each phrase ends told by its last phone (`Phone::closes`), from the punctuation of the text, as eSpeak NG was
        given it, between it and the next; and which pauses are to stay as eSpeak makes them, by their place among the
        phones: a sentence's end's, a <break>'s, and a long one's (`PHRASE_PAUSE_S`) that no punctuation asks for. */
    pub(crate) fn close_phrases(&mut self) -> Vec<bool> {
        let text = std::mem::take(&mut self.written);
        let mut kept = vec![false; self.phones.len()];
        let spoken: Vec<usize> = (0..self.phones.len()).filter(|&k| !self.phones[k].ipa.is_empty()).collect();
        for (i, &k) in spoken.iter().enumerate() {
            let next = spoken.get(i + 1).copied();
            let until = next.unwrap_or(self.phones.len());
            if next == Some(k + 1) {
                continue;
            }
            let begins = |k: usize| self.phones[k].text.map_or(text.len(), |at| (at.max(1) as usize - 1).min(text.len()));
            let to = next.map_or(text.len(), begins);
            let between: String = text[begins(k).min(to)..to].iter().collect();
            let (mut tagged, mut written) = (false, String::new());
            for c in between.chars() {
                tagged = c == '<' || (tagged && c != '>');
                if !tagged && c != '>' {
                    written.push(c);
                }
            }
            let pause_s: f64 = self.phones[k + 1..until].iter().map(|p| p.duration_s).sum();
            if next.is_some() && pause_s < LEAST_PAUSE_S {
                continue;
            }
            let (asked, over, goes_on) = (written.contains(ASKED), next.is_none() || written.contains(OVER), written.contains(GOES_ON) || written.contains(DASH));
            let (long, broken) = (pause_s >= PHRASE_PAUSE_S, between.contains("<break"));
            let end = if asked { Some(End::Asked) } else if over { Some(End::Over) } else { (broken || long || goes_on).then_some(End::GoesOn) };
            let own = broken || asked || over || (long && !goes_on);
            kept[k + 1..until].iter_mut().for_each(|k| *k = own);
            self.phones[k].closes = end;
        }
        self.written = text;
        kept
    }

    /// What is written from `at` in the text up to `next`, where the reader's next word begins, without its tags: a word, or several said as one.
    pub fn written_at(&self, at: i32, next: Option<i32>) -> String {
        let place = |at: i32| (at.max(1) as usize - 1).min(self.written.len());
        let to = next.map_or(self.written.len(), place);
        let mut tagged = false;
        let bare = self.written[place(at).min(to)..to].iter().filter(|c| {
            let out = tagged || **c == '<';
            tagged = out && **c != '>';
            !out
        });
        unescape(&bare.collect::<String>())
    }

    /**
        Its phones' lengths as the speakers who time them make them, in the place of eSpeak NG's: each by its stress and its
        place; and no pause but the `kept` ones, which are its phrases' (phrases.rs) or eSpeak's. The reading is then one utterance, its pauses its own. A sound of no kind the
        speakers were heard to make, and one that no speaker times, keep eSpeak's lengths. */
    pub(crate) fn lay_lengths(&mut self, kept: &[bool]) {
        if self.phones.iter().all(|p| p.timed_by.is_none() && !p.mandarin_timing) {
            return;
        }
        said_together(&mut self.phones, |p, k| p.ipa.is_empty() && !kept[k]);
        let all = self.sounds();
        let spoken: Vec<usize> = (0..self.phones.len()).filter(|&k| !self.phones[k].ipa.is_empty()).collect();
        let sounds: Vec<Sound> = spoken.iter().map(|&k| all[k].clone()).collect();
        let mut lengths: Vec<f64> = (0..self.phones.len())
            .map(|k| match spoken.binary_search(&k) {
                Ok(at) => self.phones[k].timed_by.and_then(|s| s.lasts_s(&sounds, at, &self.phones[k].sampa)).unwrap_or(self.phones[k].duration_s),
                _ if kept[k] => self.phones[k].duration_s,
                _ => 0.0,
            })
            .collect();
        for k in 1..self.phones.len() {
            let (p, gap) = (&self.phones[k], &self.phones[k - 1]);
            if p.mandarin_timing && gap.ipa.is_empty() && !kept[k - 1] && gap.duration_s < PHRASE_PAUSE_S {
                let extra = (gap.duration_s - lengths[k - 1]).max(0.);
                mandarin::give_closure(&self.phones[k..], &mut lengths[k..], extra);
            }
        }
        mandarin::affricates(&mut self.phones, &mut lengths);
        self.relay(&lengths);
        self.through();
        let first = self.phones.iter().position(|p| !p.ipa.is_empty());
        self.utterances = first.map(|first| (first, self.phones.iter().rposition(|p| !p.ipa.is_empty()).map_or(first, |last| last + 1))).into_iter().collect();
    }

    /**
        The pauses shorter than any gesture left out: the voice goes on through them, where a pause of any length, even one
        that notes' times rounded leave, ends its breath; and each sound said as it is between those it then stands between. */
    pub(crate) fn through(&mut self) {
        self.phones.retain(|p| !p.ipa.is_empty() || p.duration_s >= crate::gestural::MIN_GESTURE_DURATION_S);
        said_together(&mut self.phones, none_passed);
    }

    /**
        Its intonation as the speakers who accent its vowels make it (accents.rs), in the place of eSpeak NG's: a point in
        the middle of each third of a vowel, and one where each phrase's voice ends. A question keeps eSpeak's: nobody
        measured asks any. */
    pub(crate) fn lay_accents(&mut self) {
        let sounds = self.sounds();
        let ms = |t: f64| MS_PER_SECOND * t;
        let mut points: Vec<(f64, f64)> = Vec::new();
        let mut laid: Vec<(f64, f64)> = Vec::new();
        let mut k = 0;
        while k < sounds.len() {
            let phrase = timing::phrase(&sounds, k);
            k = phrase.end;
            let phones = &self.phones[phrase.clone()];
            let Some(speaker) = phones.iter().find_map(|p| p.accented_by) else { continue };
            let closes = phones.last().and_then(|p| p.closes);
            let mut last = None;
            for (p, places) in phones.iter().zip(phrase.clone()).map(|(p, k)| (p, accents::places(&sounds, k))).filter(|(_, places)| closes != Some(End::Asked) && !places.is_empty()) {
                let st = speaker.pitch.at(Some(&p.sampa), &places);
                points.extend((0..st.len()).map(|third| (ms(p.start_s + accents::middle(third) * p.duration_s), st[third])));
                last = Some(st[st.len() - 1]);
            }
            let (Some(last), Some(first)) = (last, phones.first()) else { continue };
            let ends = phones.iter().rev().find(|p| segments::is_voiced(&p.sampa)).map_or(first.start_s, |p| p.start_s + p.duration_s);
            points.push((ms(ends), last + if closes == Some(End::GoesOn) { speaker.goes_on_st } else { speaker.falls_st }));
            laid.push((ms(first.start_s), phones.last().map_or(0.0, |p| ms(p.start_s + p.duration_s))));
        }
        if laid.is_empty() {
            return;
        }
        points.extend(self.intonation.iter().filter(|p| !laid.iter().any(|(from, to)| p.0 >= *from && p.0 <= *to)));
        points.sort_by(|a, b| a.0.total_cmp(&b.0));
        points.dedup_by(|a, b| a.0 <= b.0);
        self.intonation = points;
    }

    /// How loud the same speakers make each vowel by where it stands (`Reading::loudness`), sentence by sentence; a question's as loud as before, alike.
    pub(crate) fn lay_loudness(&mut self) {
        let sounds = self.sounds();
        let mut k = 0;
        while k < sounds.len() {
            let sentence = timing::sentence(&sounds, k);
            k = sentence.end;
            let phones = &self.phones[sentence.clone()];
            let Some(speaker) = phones.iter().find_map(|p| p.accented_by).filter(|_| phones.iter().all(|p| p.closes != Some(End::Asked))) else { continue };
            let vowels = phones.iter().zip(sentence).map(|(p, k)| (p, accents::places(&sounds, k))).filter(|(_, places)| !places.is_empty());
            let said: Vec<(f64, f64)> = vowels
                .flat_map(|(p, places)| {
                    let db = speaker.level.at(None, &places);
                    (0..db.len()).map(move |third| (MS_PER_SECOND * (p.start_s + accents::middle(third) * p.duration_s), db[third]))
                })
                .collect();
            let middle = median(said.iter().map(|p| p.1).collect());
            self.loudness.extend(said.iter().map(|(ms, db)| (*ms, db - middle)));
        }
    }

    /**
        What points on the time line give at `ms`: a line between them, held before the first and after the last; nothing
        where there is none. */
    fn along(points: &[(f64, f64)], ms: f64) -> f64 {
        match points.iter().position(|p| p.0 > ms) {
            None => points.last().map(|p| p.1).unwrap_or(0.0),
            Some(0) => points[0].1,
            Some(k) => points[k - 1].1 + (points[k].1 - points[k - 1].1) * (ms - points[k - 1].0) / (points[k].0 - points[k - 1].0),
        }
    }

    /**
        The factor on the lung pressure at `at_s` on eSpeak's time line for its vowels to be as loud as `loudness` and its
        notes have them, by how the body answers its breath, and for its folds to swing at its notes' pitches as easily as at
        their own (`Settings::raised`), as far as those are meant; 1 where the body's returns are not known. */
    pub fn pressed(&self, s: &Settings, at_s: f64) -> f64 {
        let ms = MS_PER_SECOND * at_s;
        let louder = noted(&self.notes, ms, &|n, _| n.level_db) + Reading::along(&self.loudness, ms) + Reading::along(&self.leant[0], ms);
        let raised = noted(&self.notes, ms, &|n, ms| {
            let (st, meant) = n.at(ms);
            meant * s.raised(st).ln()
        });
        s.returns.as_ref().map_or(1.0, |returns| returns.pressed(s.pressure(), louder) * raised.exp())
    }

    /// Its sounds leaning so, each in its turn: once its time line stands.
    pub fn lean(&mut self, leans: &[Leans]) {
        self.phones.iter_mut().zip(leans).for_each(|(p, own)| p.leans = *own);
        self.leant = [Lever::Louder, Lever::Apart].map(|lever| {
            let held = |p: &Phone| LEANT_WITHIN.map(|share| (MS_PER_SECOND * (p.start_s + share * p.duration_s), p.leans.by(lever)));
            if self.phones.iter().any(|p| p.leans.by(lever) != 0.0) { self.phones.iter().flat_map(held).collect() } else { Vec::new() }
        });
    }

    /// How much further apart the folds rest at `at_s` on eSpeak's time line than their modal gap has them (cm), by how the sounds there lean; none where none does.
    pub fn apart(&self) -> Option<impl Fn(f64) -> f64 + '_> {
        Some(&self.leant[1]).filter(|points| !points.is_empty()).map(|points| move |at_s: f64| Reading::along(points, MS_PER_SECOND * at_s))
    }

    /**
        What it was performed as, in JSON, for what hears or measures it (measures.rs, vtl-speech): the version and its
        rate, where a part's own time begins, how long it is, how long it took to read and until it was sounded, where each
        utterance's score begins, each mark, what was substituted or left unread, its intonation and its phones; the times (s)
        on its sound's own line, `lead_s` before eSpeak's. */
    pub fn report(&self, version: &str, rate: f64, lead_s: f64, utterances: &[(f64, Vec<f64>)], samples: usize, (read_s, wall_s): (f64, f64)) -> String {
        let to = |x: f64| (x / REPORTED).round() * REPORTED;
        let at = |s: f64| to(s + lead_s);
        let mut warnings = self.warnings.clone();
        warnings.sort();
        warnings.dedup();
        let phones: Vec<serde_json::Value> = self
            .phones
            .iter()
            .map(|p| {
                let mut told = serde_json::json!({"sampa": p.sampa, "ipa": p.ipa, "start": at(p.start_s), "duration": to(p.duration_s), "stress": p.stress, "word": p.text, "closes": p.closes});
                if let Some((leans, by)) = p.leans.labels().pop() {
                    told[leans] = by.into();
                }
                told
            })
            .collect();
        let marks: Vec<serde_json::Value> = self.marks.iter().map(|(name, s)| serde_json::json!({"name": name, "time": at(*s)})).collect();
        let report = serde_json::json!({
            "version": version, "rate": rate, "zero": at(self.zero_s), "seconds": to(samples as f64 / rate), "read_s": to(read_s), "wall_s": to(wall_s),
            "utterances": utterances.iter().map(|(s, _)| at(*s)).collect::<Vec<f64>>(), "marks": marks, "warnings": warnings,
            "intonation": self.intonation.iter().map(|(ms, st)| (at(ms / MS_PER_SECOND), to(*st))).collect::<Vec<_>>(), "phones": phones,
        });
        report.to_string()
    }

    /**
        Its utterances' sounds, each from where its score begins on eSpeak's time line (s), as one at `rate`, `lead_s` of it
        before that line's zero: the document's volumes on it, the gain moving over each of the curves' frames. */
    pub fn mixed(&self, utterances: &[(f64, Vec<f64>)], rate: f64, lead_s: f64) -> Result<Vec<f64>, String> {
        let mut out: Vec<f64> = Vec::new();
        for (origin_s, audio) in utterances {
            let at = ((origin_s + lead_s) * rate).round().max(0.0) as usize;
            out.resize(out.len().max(at + audio.len()), 0.0);
            out[at..].iter_mut().zip(audio).for_each(|(sum, x)| *sum += x);
        }
        let frame = (rate / CURVE_SAMPLING_RATE as f64) as usize;
        let gains = (0..=out.len().div_ceil(frame)).map(|k| self.gain_at(((k * frame) as f64 / rate - lead_s) * MS_PER_SECOND)).collect::<Result<Vec<f64>, String>>()?;
        out.iter_mut().enumerate().for_each(|(n, x)| {
            let (k, share) = (n / frame, (n % frame) as f64 / frame as f64);
            *x *= gains[k] + (gains[k + 1] - gains[k]) * share;
        });
        Ok(out)
    }

    /// The output's gain (amplitude) at `ms` on eSpeak's time line, from each enclosing <prosody volume>.
    pub fn gain_at(&self, ms: f64) -> Result<f64, String> {
        let mut db = 0.0;
        for span in self.spans.iter().filter(|x| x.kind == "prosody" && x.contains(ms)) {
            let Some(v) = span.attr("volume") else { continue };
            let v = v.trim();
            let level = ["x-soft", "soft", "medium", "loud", "x-loud"].iter().position(|l| *l == v);
            db = match (v, level) {
                ("silent", _) => return Ok(0.0),
                ("default", _) => 0.0,
                (_, Some(k)) => self.volume_levels_db[k],
                _ => {
                    let x: f64 = v.trim_end_matches("dB").parse().map_err(|_| format!("volume \"{v}\": SSML has no such value"))?;
                    if v.ends_with("dB") && (v.starts_with('+') || v.starts_with('-')) {
                        db + x
                    } else {
                        return Err(format!("volume \"{v}\": SSML has no such value"));
                    }
                }
            };
        }
        Ok(10f64.powf(db / 20.0))
    }
}

/**
    Reads an SSML document: its phones and their times by eSpeak, its marks, its pitches and volumes; the scores are made
    from it for either version (Reading::scores, scores_v24). */
/*
    The document as eSpeak is given it, each span's and mark's character there counted as eSpeak counts.

    (What each open element must close: a span's end, and a voice of eSpeak's given inside it for its language.)

    (Where eSpeak's intonation is asked for, the document's pitches are the reader's alone: eSpeak hears its
    rate and volume, so its own intonation is its own. Otherwise it hears the whole tag, its timing -- which
    its pitch moves by a few milliseconds -- as it was.)

    (eSpeak keeps a <p>'s, <s>'s or <lang>'s language for what follows it; inside a voice of its own it does not.)

    (Its language's phones for what it holds.)

    eSpeak NG's intonation: each vowel's F0 in eSpeak's own audio -- the median of its voiced 10 ms frames over the
    vowel's middle half, by VocalTractLab's estimator, as the comparison measured it -- in semitones from their mean;
    and each phrase's end, the median of its last voiced frames before the pause after it. eSpeak lays a phrase's
    boundary there, after its last vowel's middle: its English question "good?" falls to 88 Hz and rises to 99 in
    its last 50 ms, through the [d], so that read at the vowels' middles alone it ended 1.9 st under the statement.

    (A phone with a vowel's letter is a nucleus, as the intonation models' comparison counted them.)

    (The last nucleus before a pause, or before the reading's end: its phrase's end read from its middle to
    that pause, through whatever is voiced after it, at the middle of the frames read.)

    A phone's language: the innermost <p>, <s> or <lang> with an xml:lang that holds it, else the document's.

    (A phone the speaker makes as several shares its time among them equally: designed.)

    (eSpeak's phone events hold 8 bytes: one that fills them may be cut short.)

    (A phone learned from a corpus: its language's nearest for a speaker with no shape of it.)

    <phoneme>: its phones in place of eSpeak's for its text, taking their times one for one where they are as many,
    else sharing the text's time equally (designed).

    Each span's time: from its first phone's start to its last's end.

    A mark: the start of the first word after it, else the end of the last phone; on the output's time line.

    Utterances: the phones between eSpeak's pauses. */
pub(crate) fn spoken(doc: &str, s: &Settings, wholly_sung: bool) -> Result<Spoken, String> {
    let mut out = String::new();
    let mut count: i32 = 0;
    let emit = |out: &mut String, count: &mut i32, x: &str| {
        out.push_str(x);
        *count += x.chars().count() as i32;
    };
    let mut spans: Vec<Span> = Vec::new();
    let mut stack: Vec<(Option<usize>, bool)> = Vec::new();
    let mut user_marks: Vec<(String, i32)> = Vec::new();
    let mut lang: Option<String> = None;
    let mut warnings = Vec::new();
    let mut i = 0;
    let mut in_sub = false;
    while i < doc.len() {
        if doc[i..].starts_with("<!--") {
            i = doc[i..].find("-->").map(|k| i + k + 3).ok_or("an unclosed comment")?;
            continue;
        }
        if !doc[i..].starts_with('<') {
            let next = doc[i..].find('<').map(|k| i + k).unwrap_or(doc.len());
            if !in_sub {
                emit(&mut out, &mut count, &doc[i..next]);
            }
            i = next;
            continue;
        }
        let end = doc[i..].find('>').map(|k| i + k + 1).ok_or("an unclosed tag")?;
        let raw = &doc[i..end];
        i = end;
        if raw.starts_with("<?") || raw.starts_with("<!") {
            emit(&mut out, &mut count, raw);
            continue;
        }
        let (name, attrs, closing, empty) = tag(raw);
        let local = name.rsplit(':').next().unwrap_or(&name).to_string();
        if closing {
            let (span, voice) = stack.pop().unwrap_or((None, false));
            if let Some(k) = span {
                spans[k].chars.1 = count + 1;
            }
            if local == "sub" {
                in_sub = false;
            }
            if voice {
                emit(&mut out, &mut count, "</voice>");
            }
            if local != "sub" && local != "mark" {
                emit(&mut out, &mut count, raw);
            }
            continue;
        }
        match local.as_str() {
            "speak" => lang = attrs.iter().find(|(k, _)| k == "xml:lang").map(|(_, v)| v.clone()),
            "mark" => {
                let name = attrs.iter().find(|(k, _)| k == "name").map(|(_, v)| v.clone()).unwrap_or_default();
                user_marks.push((name, count + 1));
                if !empty {
                    stack.push((None, false));
                }
                continue;
            }
            "sub" => {
                let alias = attrs.iter().find(|(k, _)| k == "alias").map(|(_, v)| v.clone()).ok_or("<sub> without alias")?;
                emit(&mut out, &mut count, &escape(&alias));
                if !empty {
                    in_sub = true;
                    stack.push((None, false));
                }
                continue;
            }
            "prosody" => {
                if s.intonation != Intonation::None {
                    let kept: String = attrs.iter().filter(|(k, _)| !matches!(k.as_str(), "pitch" | "contour" | "range")).map(|(k, v)| format!(" {k}=\"{}\"", escape(v).replace('"', "&quot;"))).collect();
                    emit(&mut out, &mut count, &format!("<{name}{kept}{}>", if empty { "/" } else { "" }));
                } else {
                    emit(&mut out, &mut count, raw);
                }
                if !empty {
                    for (k, _) in attrs.iter().filter(|(k, _)| k == "range" || k == "duration") {
                        warnings.push(format!("<prosody {k}> is not read"));
                    }
                    spans.push(Span { kind: "prosody", attrs, chars: (count + 1, i32::MAX), begin_ms: None, end_ms: None });
                    stack.push((Some(spans.len() - 1), false));
                }
                continue;
            }
            _ => {}
        }
        if matches!(local.as_str(), "speak" | "p" | "s" | "lang") && attrs.iter().any(|(k, v)| k == "xml:lang" && mandarin::voice(v) != v) {
            let changed: String = attrs.iter().map(|(k, v)| {
                let value = if k == "xml:lang" { mandarin::voice(v) } else { v };
                format!(" {k}=\"{}\"", escape(value).replace('"', "&quot;"))
            }).collect();
            emit(&mut out, &mut count, &format!("<{name}{changed}{}>", if empty { "/" } else { "" }));
        } else {
            emit(&mut out, &mut count, raw);
        }
        if empty {
            continue;
        }
        let voice = matches!(local.as_str(), "p" | "s" | "lang") && attrs.iter().any(|(k, _)| k == "xml:lang");
        if voice {
            let l = attrs.iter().find(|(k, _)| k == "xml:lang").map(|(_, v)| v.clone()).unwrap_or_default();
            emit(&mut out, &mut count, &format!("<voice xml:lang=\"{}\">", escape(mandarin::voice(varieties::words(&l))).replace('"', "&quot;")));
        }
        if local == "phoneme" {
            spans.push(Span { kind: "phoneme", attrs, chars: (count + 1, i32::MAX), begin_ms: None, end_ms: None });
            stack.push((Some(spans.len() - 1), voice));
        } else if voice {
            spans.push(Span { kind: "lang", attrs, chars: (count + 1, i32::MAX), begin_ms: None, end_ms: None });
            stack.push((Some(spans.len() - 1), voice));
        } else {
            stack.push((None, voice));
        }
    }
    let lang = lang.ok_or("<speak> names no xml:lang: the language is the document's to say")?;
    let lower = lang.to_lowercase();
    let primary = lower.split(['-', '_']).next().unwrap_or("").to_string();
    let language_at = |pos: i32| spans.iter().rev().find(|x| x.kind == "lang" && x.holds(pos)).and_then(|x| x.attr("xml:lang")).map(str::to_lowercase).unwrap_or_else(|| lower.clone());
    let speak = |x: &str| espeak::spoken(x, mandarin::voice(varieties::words(&lower)), s.intonation != Intonation::None)
        .or_else(|_| espeak::spoken(x, &primary, s.intonation != Intonation::None));
    let first = speak(&out)?;
    let suffixes = mandarin::suffixes(&out, &first.0, &language_at);
    let (events, audio, rate) = if suffixes.is_empty() { first } else { speak(&mandarin::stems(&out, &suffixes))? };
    let mut raw: Vec<(String, i32, i32)> = Vec::new();
    let mut last_ms = 0;
    for e in &events {
        match e {
            Event::Phone { ipa, ms, text } => {
                raw.push((ipa.clone(), *ms, *text));
                last_ms = last_ms.max(*ms);
            }
            Event::Mark { ms, .. } | Event::Word { ms, .. } | Event::Sentence { ms } | Event::End { ms } => last_ms = last_ms.max(*ms),
        }
    }
    let mut intonation: Vec<(f64, f64)> = Vec::new();
    if s.intonation != Intonation::None {
        let samples: Vec<f64> = audio.iter().map(|&x| x as f64).collect();
        let f0 = Yin::new(rate as f64).f0(&samples);
        let follow_nasals = !wholly_sung && s.intonation == Intonation::Speakers;
        for (k, (ipa, ms, text)) in raw.iter().enumerate() {
            let language = language_at(*text);
            let mandarin = crate::phones::mandarin(&language);
            if !(crate::phones::has_vowel_letter(ipa) || (mandarin && follow_nasals && mandarin::nasal(ipa, &language))) {
                continue;
            }
            let end = raw.get(k + 1).map(|r| r.1).unwrap_or(last_ms) as f64;
            if mandarin {
                let lo = (*ms as f64 / F0_FRAME_MS).ceil() as usize;
                let hi = ((end / F0_FRAME_MS).ceil() as usize).min(f0.len());
                if lo < hi {
                    intonation.extend(f0[lo..hi].windows(F0_END_FRAMES).enumerate().filter_map(|(i, frame)| {
                        let voiced = frame.iter().all(|&x| x > 0.);
                        let time = (lo + i + F0_END_FRAMES / 2) as f64 * F0_FRAME_MS;
                        voiced.then(|| (time, f0_st(median(frame.to_vec()))))
                    }));
                }
                continue;
            }
            let (a, b) = (*ms as f64 + 0.25 * (end - *ms as f64), *ms as f64 + 0.75 * (end - *ms as f64));
            let (lo, hi) = ((a / F0_FRAME_MS) as usize, ((b / F0_FRAME_MS).ceil() as usize + 1).min(f0.len()));
            let mut v: Vec<f64> = if lo < hi { f0[lo..hi].iter().cloned().filter(|&x| x > 0.0).collect() } else { Vec::new() };
            if v.len() >= 2 {
                v.sort_by(|x, y| x.partial_cmp(y).unwrap());
                intonation.push(((a + b) / 2.0, f0_st(v[v.len() / 2])));
            }
            let pause = raw[k + 1..].iter().position(|r| r.0.is_empty()).map_or(raw.len(), |j| k + 1 + j);
            if raw[k + 1..pause].iter().any(|r| crate::phones::has_vowel_letter(&r.0)) {
                continue;
            }
            let till = raw.get(pause).map(|r| r.1).unwrap_or(last_ms) as f64;
            let (lo, hi) = (((a + b) / (2.0 * F0_FRAME_MS)).ceil() as usize, ((till / F0_FRAME_MS) as usize).min(f0.len()));
            let voiced: Vec<usize> = (lo..hi).filter(|&i| f0[i] > 0.0).collect();
            if voiced.len() >= F0_END_FRAMES {
                let last = &voiced[voiced.len() - F0_END_FRAMES..];
                let mut v: Vec<f64> = last.iter().map(|&i| f0[i]).collect();
                v.sort_by(|x, y| x.partial_cmp(y).unwrap());
                intonation.push((last[F0_END_FRAMES / 2] as f64 * F0_FRAME_MS, f0_st(v[F0_END_FRAMES / 2])));
            }
        }
        let mean = intonation.iter().map(|p| p.1).sum::<f64>() / intonation.len().max(1) as f64;
        for p in intonation.iter_mut() {
            p.1 -= mean;
        }
    }
    let mut phones: Vec<Phone> = Vec::new();
    for (k, (ipa, ms, text)) in raw.iter().enumerate() {
        let next = raw.get(k + 1).map(|(_, m, _)| *m).unwrap_or(last_ms);
        let duration_s = (next - ms) as f64 / 1000.0;
        let stress = if ipa.contains('ˈ') { 1 } else if ipa.contains('ˌ') { 2 } else { 0 };
        let mut stand_in: Option<String> = None;
        let mut sampa: Vec<&str> = if ipa.is_empty() {
            vec![""]
        } else {
            let language = language_at(*text);
            let cut = ipa.len() == 8 || ipa.ends_with('\u{FFFD}');
            match phones_in(ipa, &language).or_else(|| if cut { phones_begun(ipa, &language) } else { None }) {
                Some((x, substituted)) => {
                    if substituted {
                        warnings.push(format!("[{ipa}] sung as the speaker's /{}/", x.join(" ")));
                    }
                    if let ([one], Some(near)) = (x.as_slice(), crate::phones::stand_in(ipa, &language).filter(|n| n.len() == 1)) {
                        stand_in = Some(near[0].to_string()).filter(|near| near != one);
                    }
                    x
                }
                None => {
                    warnings.push(format!("[{ipa}] has no phone of the speaker's: a pause"));
                    vec![""]
                }
            }
        };
        let cmn = crate::phones::mandarin(&language_at(*text));
        if cmn { mandarin::glide(phones.last_mut(), *text, &mut sampa); }
        let release = if cmn && s.timing == Timing::Speakers { mandarin::split(ipa, &mut sampa) } else { None };
        let accent = if cmn { sampa.iter().position(|name| segments::is_nucleus(name)).unwrap_or(0) } else { 0 };
        let each = duration_s / sampa.len() as f64;
        for (j, x) in sampa.iter().enumerate() {
            let (offset, share) = match (j, release) {
                (0, Some(h)) => (0., duration_s * (1. - h)),
                (_, Some(h)) => (duration_s * (1. - h), duration_s * h),
                _ => (j as f64 * each, each),
            };
            let start_s = *ms as f64 / MS_PER_SECOND + offset;
            phones.push(Phone { sampa: x.to_string(), start_s, duration_s: share, stress: if j == accent { stress } else { 0 }, ipa: ipa.clone(), text: if ipa.is_empty() { None } else { Some(*text) }, stand_in: stand_in.clone(), ..Phone::default() });
        }
    }
    mandarin::colour(&mut phones, &suffixes)?;
    phones.iter_mut().for_each(|p| p.written = p.text.map(|at| (p.sampa.clone(), language_at(at))));
    said_together(&mut phones, none_passed);
    for span in spans.iter().filter(|x| x.kind == "phoneme") {
        let ph = span.attr("ph").ok_or("<phoneme> without ph")?;
        let alphabet = span.attr("alphabet").unwrap_or("ipa");
        if alphabet != "ipa" && alphabet != "x-sampa" {
            return Err(format!("<phoneme alphabet=\"{alphabet}\">: only ipa, and x-sampa as VocalTractLab's German SAMPA"));
        }
        let new = phoneme_phones(ph, alphabet, &language_at(span.chars.0))?;
        let inside: Vec<usize> = (0..phones.len()).filter(|&k| phones[k].text.map(|t| span.holds(t)).unwrap_or(false)).collect();
        let (Some(&first), Some(&last)) = (inside.first(), inside.last()) else { continue };
        let start = phones[first].start_s;
        let total = phones[last].start_s + phones[last].duration_s - start;
        let text = phones[first].text;
        let made: Vec<Phone> = if new.len() == inside.len() {
            new.iter().zip(&inside).map(|((n, st), &k)| Phone { sampa: n.clone(), stress: *st, ipa: ph.to_string(), written: None, stand_in: None, ..phones[k].clone() }).collect()
        } else {
            let d = total / new.len() as f64;
            new.iter().enumerate().map(|(j, (n, st))| Phone { sampa: n.clone(), start_s: start + j as f64 * d, duration_s: d, stress: *st, ipa: ph.to_string(), text, ..Phone::default() }).collect()
        };
        phones.splice(first..=last, made);
    }
    for p in phones.iter_mut().filter(|_| s.timing == Timing::Speakers) {
        p.mandarin_timing = p.written.as_ref().is_some_and(|(_, language)| crate::phones::mandarin(language));
        p.timed_by = p.text.and_then(|at| timing::speaker(&language_at(at), &s.performer));
        p.moved_by = p.text.and_then(|at| resonances::moves(&language_at(at), &s.performer));
        p.nose_by = p.text.and_then(|at| nasals::opens(&language_at(at)));
        p.joined_by = p.text.and_then(|at| coils::of(&language_at(at))).and_then(|of| of.together.as_ref());
        p.crosses_by = p.text.and_then(|at| crossings::of(&language_at(at)));
        p.pauses_by = p.text.map(|at| postures::pauses(&language_at(at)));
    }
    for p in phones.iter_mut().filter(|_| s.intonation == Intonation::Speakers) {
        p.accented_by = p.text.and_then(|at| accents::speaker(&language_at(at), &s.performer));
    }
    for span in spans.iter_mut() {
        let inside: Vec<&Phone> = phones.iter().filter(|p| p.text.map(|t| span.holds(t)).unwrap_or(false)).collect();
        if let (Some(f), Some(l)) = (inside.first(), inside.last()) {
            span.begin_ms = Some(f.start_s * 1000.0);
            span.end_ms = Some((l.start_s + l.duration_s) * 1000.0);
        }
    }
    let end_s = phones.iter().filter(|p| p.text.is_some()).map(|p| p.start_s + p.duration_s).fold(0.0, f64::max);
    let marks = user_marks
        .iter()
        .map(|(n, c)| (n.clone(), phones.iter().find(|p| p.text.map(|t| t >= *c).unwrap_or(false)).map(|p| p.start_s).unwrap_or(end_s)))
        .collect();
    let mut utterances = Vec::new();
    let mut k = 0;
    while k < phones.len() {
        if phones[k].ipa.is_empty() {
            k += 1;
            continue;
        }
        let first = k;
        while k < phones.len() && !phones[k].ipa.is_empty() {
            k += 1;
        }
        utterances.push((first, k));
    }
    let reading = Reading { phones, utterances, marks, warnings, intonation, loudness: Vec::new(), leant: Default::default(), spans, volume_levels_db: s.volume_levels_db, reach_s: s.reach_s(), notes: Vec::new(), zero_s: 0.0, written: out.chars().collect() };
    Ok(Spoken { reading, marked: user_marks })
}

/// Each sound a text has said as its language says it between those beside it (phones.rs `said_between`), the pauses `passed` over no pauses: the last as it is said, the next as it is written, in its word or beginning another of its phrase, which nothing parts from it, a pause passed over neither.
pub(crate) fn said_together(phones: &mut [Phone], passed: impl Fn(&Phone, usize) -> bool) {
    let heard: Vec<usize> = (0..phones.len()).filter(|&k| !passed(&phones[k], k)).collect();
    for (at, &k) in heard.iter().enumerate() {
        let Some((name, language)) = &phones[k].written else { continue };
        let last = at.checked_sub(1).map_or("", |at| &phones[heard[at]].sampa);
        let next = heard.get(at + 1).map(|&k| &phones[k]);
        let written = next.map_or("", |p| p.written.as_ref().map_or(&p.sampa, |(name, _)| name));
        let across = phones[k].closes.is_none() && heard.get(at + 1) == Some(&(k + 1)) && next.is_some_and(|p| p.text != phones[k].text);
        phones[k].sampa = said_between(last, name, (written, across), language).to_string();
    }
}

/// None of a reading's pauses passed over.
pub(crate) fn none_passed(_: &Phone, _: usize) -> bool {
    false
}

/// Reads an SSML document as it is said by itself: its phones as eSpeak NG has them, in the phrases of its language's readers, and the lengths, the pitch and the loudness of its speakers, where they are measured.
pub fn read(doc: &str, s: &Settings) -> Result<Reading, String> {
    read_by(doc, s, true)
}

/// The same with a phrase ended at each of its marks and nowhere else: what a recording, which has pauses of its own, is laid beside (recorded.rs).
pub(crate) fn read_as_marked(doc: &str, s: &Settings) -> Result<Reading, String> {
    read_by(doc, s, false)
}

fn read_by(doc: &str, s: &Settings, parted: bool) -> Result<Reading, String> {
    let mut reading = spoken(doc, s, false)?.reading;
    let mut kept = reading.close_phrases();
    if parted {
        reading.part_sentences(&mut kept);
    }
    reading.lay_lengths(&kept);
    reading.lay_accents();
    reading.lay_loudness();
    Ok(reading)
}

impl Reading {
    /** Keep the stock speech tier. On the passive instrument only,
    extend its upper end to the highest note or bend the singer was
    actually given. The voice's own range is applied by the fitter. */
    fn sung_ceiling(&self, upper_hz: f64) -> Result<f64, String> {
        if upper_hz.is_finite() { return Ok(0.) }
        let mut top = 0_f64;
        for note in &self.notes {
            if !note.pitched.is_empty() && note.pitched.iter().all(|&(_, share)| share == 0.) { continue }
            let bend = note.bend.iter().map(|&(_, b)| b).fold(0., f64::max);
            let target = note.st + bend;
            if !target.is_finite() || !f0_hz(target).is_finite() { return Err("nonfinite sung pitch".into()) }
            top = top.max(target);
        }
        Ok(top)
    }

    /**
        The segments of each utterance begin `reach_s` before its first phone (its rules' least pause, and its breath's
        lead), each with how the speaker who times it breaks the voice and goes to it, made by 2.4's rules, which end it with
        100 ms of pause. */
    /*
        (A manner's reach given each vowel as the rules lay it, before they seek a closure in it; its lung
        pressure once the score is made.) */
    pub fn scores_v24(&self, s: &Settings, vt: &mut crate::v24::tract::VocalTract, pitches: (f64, f64)) -> Result<Vec<(f64, crate::v24::gestural::GesturalScore, crate::v24::segments::Laid)>, String> {
        let (mut out, sounds, laying) = (Vec::new(), self.sounds(), s.laying());
        let ceiling = self.sung_ceiling(pitches.1)?;
        let voiced = |at: Option<usize>| at.and_then(|at| sounds.get(at)).is_some_and(|x| segments::is_voiced(&x.phone));
        let voicing = s.manner.as_ref().map_or(0.0, |m| m.voicing);
        for &(first, end) in &self.utterances {
            let mut segs = vec![Segment { name: String::new(), duration_s: self.reach_s, labels: Vec::new() }];
            for (k, p) in (first..end).zip(&self.phones[first..end]) {
                let times = p.natural_s.filter(|s| *s > 0.0).map_or(1.0, |s| p.duration_s / s);
                let first = !p.sampa.is_empty() && (k == first || self.phones[k - 1].sampa.is_empty());
                let begun_st = self.pitch_at(p.start_s * MS_PER_SECOND, s)?;
                let pressure = s.pressure() * self.pressed(s, p.start_s);
                let (arrives_s, waits_cm) = s.rising().filter(|_| first).map(|returns| returns.arrives(pressure, begun_st)).unzip();
                let gone_s = s.returns.as_ref().filter(|_| voiced(k.checked_sub(1)) && voiced(Some(k + 1))).map_or(0.0, |returns| returns.at(pressure).gone_s());
                let timed = p.timed_by.and_then(|s| s.breaks(&sounds, k, &p.sampa, p.duration_s)).map(|b| p.leans.timed(b.stretched(times)).voiced_for(voicing, p.duration_s, gone_s));
                let breaks = timed.or_else(|| mandarin::breaks(p)).or(arrives_s.map(|_| Breaks::default())).map(|b| Breaks { arrives_s, waits_cm, ..b }.labels()).unwrap_or_default();
                let goes = p.moved_by.map(|m| m.goes(&p.sampa, p.duration_s, p.first_s).labels()).unwrap_or_default();
                let crosses = p.crosses_by.map(|by| by.to(&p.sampa).label()).into_iter().collect();
                let placed = environment::placed(&sounds, k).filter(|name| vt.shape(&segments::said_shape(name, 1)).is_some());
                let name = placed.unwrap_or_else(|| p.on(|x| vt.shape(x).is_some()));
                let nose = crate::v24::segments::nose_labels(p.nose_by.and_then(|n| n.before(&sounds, k)).map(|half_s| half_s + p.leans.by(Lever::NoseSooner)));
                let joined = p.joined_by.map(|by| by.joins(&sounds, k, k.checked_sub(1).map_or(0.0, |k| self.phones[k].duration_s)).labels()).unwrap_or_default();
                segs.push(Segment { name, duration_s: p.duration_s, labels: [vec![("stress".into(), p.stress.to_string())], breaks, goes, crosses, nose, joined, p.leans.labels()].concat() });
            }
            let mut score = crate::v24::gestural::GesturalScore::new();
            let mut vowels_laid = |score: &mut crate::v24::gestural::GesturalScore, vt: &mut crate::v24::tract::VocalTract, spoken: &[crate::manner::Spoken]| {
                if let Some(manner) = &s.manner {
                    manner.lay_reach(score, vt, spoken);
                }
            };
            let laid = score.from_segments_spoken(&segs, vt, &mut vowels_laid, &laying);
            if let Some(manner) = &s.manner {
                manner.lay_pressure(&mut score);
            }
            let duration = score.duration_s();
            if duration <= 0.0 {
                continue;
            }
            let origin_ms = self.phones[first].start_s * 1000.0 - self.reach_s * 1000.0;
            let slopes = (score.seq[F0].min_slope, score.seq[F0].max_slope);
            score.seq[F0].max_value = score.seq[F0].max_value.max(ceiling);
            let values = crate::f0_targets::range(&score.seq[F0], pitches)?;
            score.seq[F0].gestures = self.f0_tier(s, origin_ms, duration, self.spoken(first, end, origin_ms), slopes, values)?;
            out.push((origin_ms / 1000.0, score, laid));
        }
        Ok(out)
    }

    /**
        Where an utterance's phones `first..end` are spoken on its score beginning at `origin_ms`: its first's start and
        its last's end, s from the score's start. */
    fn spoken(&self, first: usize, end: usize, origin_ms: f64) -> (f64, f64) {
        let last = &self.phones[end - 1];
        ((self.phones[first].start_s * 1000.0 - origin_ms) / 1000.0, ((last.start_s + last.duration_s) * 1000.0 - origin_ms) / 1000.0)
    }

    /**
        An utterance's F0 tier, its score beginning at `origin_ms` on eSpeak's time line and lasting `duration`, its
        phones `spoken` (s from the score's start, its first's start to its last's end): breakpoints where a pitch
        begins, ends or turns (eSpeak's vowels' middles and phrases' ends among them) and where the phones begin and
        end, the F0 a line between -- the contour as heard, each of its pieces one target, those whose approach on the
        engine passes nearest it while it is spoken, their slopes in the tier's range `slopes` and their lines within
        the pitches the voice has, `values` (f0_targets; 15 November 2026, fit the pitch targets). */
    /*
        (A fry's beginning is a breakpoint too.)

        (A manner's steepness: the pitch approaches each target that much faster.) */
    fn f0_tier(&self, s: &Settings, origin_ms: f64, duration: f64, spoken: (f64, f64), slopes: (f64, f64), values: (f64, f64)) -> Result<Vec<Gesture>, String> {
        let mut cuts: Vec<f64> = vec![0.0, duration];
        let fry = s.manner.as_ref().and_then(|m| m.fry_from(spoken));
        for t in [Some(spoken.0), Some(spoken.1), fry].into_iter().flatten() {
            if t > 0.0 && t < duration {
                cuts.push(t);
            }
        }
        for &(ms, _) in &self.intonation {
            let t = (ms - origin_ms) / 1000.0;
            if t > 0.0 && t < duration {
                cuts.push(t);
            }
        }
        for t in self.notes.iter().flat_map(|n| [n.begin_ms, n.until_ms].into_iter().chain(n.pitched.iter().chain(&n.bend).map(|p| p.0))).map(|ms| (ms - origin_ms) / MS_PER_SECOND) {
            if t > 0.0 && t < duration {
                cuts.push(t);
            }
        }
        for span in self.spans.iter().filter(|x| x.kind == "prosody") {
            let (Some(b), Some(e)) = (span.begin_ms, span.end_ms) else { continue };
            let mut at = vec![b as f64, e as f64];
            if let Some(c) = span.attr("contour") {
                for (pos, _) in contour_points(c)? {
                    at.push(b as f64 + pos * (e - b) as f64);
                }
            }
            for ms in at {
                let t = (ms - origin_ms) / 1000.0;
                if t > 0.0 && t < duration {
                    cuts.push(t);
                }
            }
        }
        cuts.sort_by(|a, b| a.partial_cmp(b).unwrap());
        cuts.dedup_by(|a, b| (*a - *b).abs() < 1e-9);
        const EDGE: f64 = 1e-9;
        let mut tier = Vec::new();
        for w in cuts.windows(2) {
            let (a, b) = (w[0], w[1]);
            let pa = self.pitch_at(origin_ms + (a + EDGE) * 1000.0, s)?;
            let pb = self.pitch_at(origin_ms + (b - EDGE) * 1000.0, s)?;
            let tau_s = s.f0_tau_s / s.manner.as_ref().map_or(1.0, |m| m.steepness);
            tier.push(Gesture { duration_s: b - a, d_val: pa, slope: (pb - pa) / (b - a), s_val: String::new(), tau_s, neutral: false });
        }
        Ok(crate::f0_targets::fitted(&tier, slopes, values, spoken))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn only_fully_sung_windows_have_a_tuning_target() {
        let mut n = Held { begin_ms: 100., until_ms: 500., ..Held::default() };
        assert!(n.sung_through(100., 500.));
        assert!(!n.sung_through(90., 110.) && !n.sung_through(475., 510.));
        for share in [0., 0.5, 0.999] {
            n.pitched = vec![(100., share)];
            assert!(!n.sung_through(150., 300.));
            n.pitched = vec![(100., 1.), (200., 1.), (300., share), (400., 1.)];
            assert!(n.sung_through(100., 200.) && n.sung_through(400., 475.));
            assert!(!n.sung_through(160., 450.));
            assert!(!n.sung_through(220., 250.));
        }
    }

    /** A mark of stress stands before its syllable, and that syllable's vowel bears it, whatever consonants begin it. */
    #[test]
    fn a_stress_is_its_syllables_vowels() {
        let borne = |ph: &str| phoneme_phones(ph, "ipa", "en-us").unwrap().into_iter().map(|(_, stress)| stress).collect::<Vec<_>>();
        assert_eq!(borne("\u{251}\u{2d0}\u{2c8}st\u{251}\u{2d0}"), [0, 0, 0, 1]);
        assert_eq!(borne("\u{2c8}\u{251}\u{2d0}t\u{2cc}\u{251}\u{2d0}n"), [1, 0, 2, 0]);
    }

    /** A mark of length on a sound that has no longer one is read and changes nothing; one with a longer is it; what is no sound is refused. */
    #[test]
    fn a_length_is_read_on_any_sound() {
        let names = |ph: &str| phoneme_phones(ph, "ipa", "en-us").map(|all| all.into_iter().map(|(name, _)| name).collect::<Vec<_>>());
        assert_eq!(names("\u{289}\u{2d0}"), names("\u{289}"));
        assert_eq!(names("jy\u{2d1}n"), names("jyn"));
        assert_eq!(names("i\u{2d0}"), Ok(vec!["i:".to_string()]));
        assert!(names("\u{2d0}").is_err());
    }
}
