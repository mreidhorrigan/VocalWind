/*
    SSML read aloud by the vocal tract (the owner, 11 November 2026: "If possible ..., add SSML support"). The document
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
use crate::espeak::{self, Event};
use crate::gestural::{f0_hz, f0_st, Gesture, GesturalScore, F0};
use crate::segments::{self, Segment};
use crate::yin::Yin;

/**
    The farthest VocalTractLab's rules reach before an utterance's first phone (a lateral's gesture, 65 ms): the silence
    each utterance's score begins with (2.3's). */
pub const RULES_REACH_S: f64 = 0.065;
pub use crate::phones::{phones_begun, phones_in, RULES_REACH_24_S};

/**
    The pause that parts two phrases (s): shorter ones are a phrase's own -- the brief pauses, under 200 ms, of E.
    Campione & J. Véronis 2002, "A large-scale multilingual study of silent pause duration", Speech Prosody, 199-202. */
const PHRASE_PAUSE_S: f64 = 0.2;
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

    `intonation`: eSpeak NG's own intonation over the document's pitches (else the document's pitches alone).

    `manner`: The manner it is spoken in, where one is asked (crate::manner: 2.4's scores'): its pitch here, its vowels'
    reach and its lung pressure on each score as it is made; its lengths by `Reading::retime`. */
#[derive(Clone, Debug)]
pub struct Settings {
    pub base_hz: f64,
    pub pitch_levels_st: [f64; 5],
    pub volume_levels_db: [f64; 5],
    pub f0_tau_s: f64,
    pub intonation: bool,
    pub manner: Option<crate::manner::Manner>,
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

    `stand_in`: What a speaker with no shape of it says it as, in its language: a phone learned from a corpus (src/phones.rs
    stand_in), else none. */
#[derive(Clone, Debug)]
pub struct Phone {
    pub sampa: String,
    pub start_s: f64,
    pub duration_s: f64,
    pub stress: u8,
    pub ipa: String,
    pub text: Option<i32>,
    pub stand_in: Option<String>,
}

/**
    A document read: its phones, its utterances (index ranges into the phones), its marks (name, time on eSpeak's time
    line), and what was substituted or left unread; its scores made from it for 2.3 (scores) or 2.4 (scores_v24).

    `intonation`: eSpeak NG's intonation where asked: each vowel's middle (ms, eSpeak's time line) and its F0 there, and each
    phrase's voice's end and its F0 there, in semitones from the document's mean.

    `reach_s`: How long before its first phone each 2.4 score begins (s): the rules' least pause, RULES_REACH_24_S, and with a
    manner's breath's lead that pause before the breath begins (`retime`). */
pub struct Reading {
    pub phones: Vec<Phone>,
    pub utterances: Vec<(usize, usize)>,
    pub marks: Vec<(String, f64)>,
    pub warnings: Vec<String>,
    pub intonation: Vec<(f64, f64)>,
    spans: Vec<Span>,
    volume_levels_db: [f64; 5],
    pub reach_s: f64,
}

impl Phone {
    /**
        The phone a speaker says (`has`: whether it has a shape of that name): its own, or its stand-in where the
        speaker has no shape of it. */
    fn on(&self, has: impl Fn(&str) -> bool) -> String {
        match (&self.stand_in, crate::inventory::phone(&self.sampa).and_then(|p| p.vowel_shape())) {
            (Some(near), Some(shape)) if !has(shape) => near.clone(),
            _ => self.sampa.clone(),
        }
    }
}

fn unescape(s: &str) -> String {
    s.replace("&lt;", "<").replace("&gt;", ">").replace("&quot;", "\"").replace("&apos;", "'").replace("&amp;", "&")
}

fn escape(s: &str) -> String {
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

/**
    A <phoneme ph> string as phones: IPA tokens by the longest that is a phone in the document's language (one token
    may be several phones, its stress on the first), or x-sampa as VocalTractLab's SAMPA. */
fn phoneme_phones(ph: &str, alphabet: &str, language: &str) -> Result<Vec<(String, u8)>, String> {
    let chars: Vec<char> = ph.chars().filter(|c| !c.is_whitespace() && *c != '.').collect();
    let mut out = Vec::new();
    let mut i = 0;
    let mut stress = 0u8;
    while i < chars.len() {
        let c = chars[i];
        if c == 'ˈ' || (alphabet == "x-sampa" && c == '"') {
            stress = 1;
            i += 1;
            continue;
        }
        if c == 'ˌ' || (alphabet == "x-sampa" && c == '%') {
            stress = 2;
            i += 1;
            continue;
        }
        let mut found = None;
        for len in (1..=4.min(chars.len() - i)).rev() {
            let tok: String = chars[i..i + len].iter().collect();
            let names: Option<Vec<String>> = if alphabet == "ipa" { phones_in(&tok, language).map(|(p, _)| p.iter().map(|s| s.to_string()).collect()) } else if segments::is_phoneme(&tok) { Some(vec![tok.clone()]) } else { None };
            if let Some(n) = names {
                found = Some((n, len));
                break;
            }
        }
        let Some((names, len)) = found else { return Err(format!("<phoneme ph=\"{ph}\">: no phone at \"{}\"", chars[i..].iter().collect::<String>())) };
        for (j, name) in names.into_iter().enumerate() {
            out.push((name, if j == 0 { stress } else { 0 }));
        }
        stress = 0;
        i += len;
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

impl Reading {
    /**
        The F0 (semitones re 1 Hz) at `ms` on eSpeak's time line: the base, then each enclosing <prosody>'s pitch or
        contour from the outermost in. */
    /*
        (A manner's pitch: the intonation's departures by its span, then its level, its tilt over the utterance and
        its end's move over the last nucleus -- crate::manner.)

        (In a fry the pitch is the fry's own.) */
    fn pitch_at(&self, ms: f64, s: &Settings) -> Result<f64, String> {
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
        match &s.manner {
            None => Ok(p + self.intonation_at(ms)),
            Some(manner) => {
                let at = self.utterance_at(ms);
                if let Some(from) = at.and_then(|(spoken, _)| manner.fry_from(spoken)) {
                    if ms / 1000.0 >= from {
                        return Ok(f0_st(manner.fry_hz));
                    }
                }
                let added = at.map_or(manner.level_st, |(spoken, last)| manner.pitch_added(ms / 1000.0, spoken, last));
                Ok(p + manner.span * self.intonation_at(ms) + added)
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
        let nucleus = self.phones[first..end].iter().rev().find(|p| segments::is_vowel(&p.sampa) || segments::is_diphthong(&p.sampa));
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
        (The breath's lead, where stated: each score begins the rules' least pause before its breath does, so that
        the lung pressure rises from none as the rules' own does -- a tier's first gesture stands at its target
        from the start.)

        (Spoken whole: pauses in a row made one; each within the speech and under a phrase's pause is no pause of the
        breath -- before a vowel a glottal stop, as a word begins on a vowel, elsewhere the phone before held through
        it -- and the reading is one utterance, from its first phone to its last.)

        (A plosive's least length: what it lacks taken from the phone before it, no more than half of that. After a
        pause -- a phrase's first sound -- it is taken from the pause, all of it if need be, and what the pause has
        not is added, everything after it that much later: its closure is formed before its breath has risen, and a
        plosive begun at its release, as the reader's phones begin one, has no pressure behind it to release.)

        (A glottal stop closes no tract: it keeps its own time.)

        (Every factor 1: nothing moves, and no time is made again from its parts.)

        (Knots: each phone's old start and end against its new ones, s; a time between two keeps its share of the way.) */
    pub fn retime(&mut self, manner: &crate::manner::Manner) {
        let nucleus = |p: &Phone| segments::is_vowel(&p.sampa) || segments::is_diphthong(&p.sampa);
        if let Some(lead) = manner.breath_lead_s {
            self.reach_s = RULES_REACH_24_S + lead;
        }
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
                    self.phones[k] = Phone { sampa: "?".into(), start_s, duration_s: length, stress: 0, ipa: "ʔ".into(), text, stand_in: None };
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
            if !segments::is_plosive(&self.phones[k].sampa) || self.phones[k].sampa == "?" {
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
                for point in self.intonation.iter_mut().filter(|point| point.0 >= from * 1000.0) {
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
        let mut knots: Vec<(f64, f64)> = vec![(self.phones[0].start_s, self.phones[0].start_s)];
        for k in 0..n {
            let (old_start, old_end) = (self.phones[k].start_s, self.phones[k].start_s + self.phones[k].duration_s);
            let (last_old, last_new) = *knots.last().unwrap();
            let start = last_new + (old_start - last_old).max(0.0);
            if old_start > last_old {
                knots.push((old_start, start));
            }
            self.phones[k].start_s = start;
            self.phones[k].duration_s *= factors[k];
            knots.push((old_end, start + self.phones[k].duration_s));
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
        for point in self.intonation.iter_mut() {
            point.0 = moved(point.0 / 1000.0) * 1000.0;
        }
    }

    /**
        eSpeak NG's intonation at `ms` (semitones): a line between its points (its vowels' middles and its phrases'
        ends), held before the first and after the last; nothing where none was asked. */
    fn intonation_at(&self, ms: f64) -> f64 {
        let n = &self.intonation;
        match n.iter().position(|p| p.0 > ms) {
            None => n.last().map(|p| p.1).unwrap_or(0.0),
            Some(0) => n[0].1,
            Some(k) => n[k - 1].1 + (n[k].1 - n[k - 1].1) * (ms - n[k - 1].0) / (n[k].0 - n[k - 1].0),
        }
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
pub fn read(doc: &str, s: &Settings) -> Result<Reading, String> {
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
                if s.intonation {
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
        emit(&mut out, &mut count, raw);
        if empty {
            continue;
        }
        let voice = matches!(local.as_str(), "p" | "s" | "lang") && attrs.iter().any(|(k, _)| k == "xml:lang");
        if voice {
            let l = attrs.iter().find(|(k, _)| k == "xml:lang").map(|(_, v)| v.clone()).unwrap_or_default();
            emit(&mut out, &mut count, &format!("<voice xml:lang=\"{}\">", escape(&l).replace('"', "&quot;")));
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
    let (events, audio, rate) = espeak::spoken(&out, &lower, s.intonation).or_else(|_| espeak::spoken(&out, &primary, s.intonation))?;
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
    if s.intonation {
        let samples: Vec<f64> = audio.iter().map(|&x| x as f64).collect();
        let f0 = Yin::new(rate as f64).f0(&samples);
        for (k, (ipa, ms, _)) in raw.iter().enumerate() {
            if !crate::phones::has_vowel_letter(ipa) {
                continue;
            }
            let end = raw.get(k + 1).map(|r| r.1).unwrap_or(last_ms) as f64;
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
    let language_at = |pos: i32| spans.iter().rev().find(|x| x.kind == "lang" && x.holds(pos)).and_then(|x| x.attr("xml:lang")).map(str::to_lowercase).unwrap_or_else(|| lower.clone());
    let mut phones: Vec<Phone> = Vec::new();
    for (k, (ipa, ms, text)) in raw.iter().enumerate() {
        let next = raw.get(k + 1).map(|(_, m, _)| *m).unwrap_or(last_ms);
        let duration_s = (next - ms) as f64 / 1000.0;
        let stress = if ipa.contains('ˈ') { 1 } else if ipa.contains('ˌ') { 2 } else { 0 };
        let mut stand_in: Option<String> = None;
        let sampa: Vec<&str> = if ipa.is_empty() {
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
                        if segments::is_vowel(one) {
                            stand_in = Some(near[0].to_string());
                        }
                    }
                    x
                }
                None => {
                    warnings.push(format!("[{ipa}] has no phone of the speaker's: a pause"));
                    vec![""]
                }
            }
        };
        let share = duration_s / sampa.len() as f64;
        for (j, x) in sampa.iter().enumerate() {
            let start_s = *ms as f64 / 1000.0 + j as f64 * share;
            phones.push(Phone { sampa: x.to_string(), start_s, duration_s: share, stress: if j == 0 { stress } else { 0 }, ipa: ipa.clone(), text: if ipa.is_empty() { None } else { Some(*text) }, stand_in: stand_in.clone() });
        }
    }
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
            new.iter().zip(&inside).map(|((n, st), &k)| Phone { sampa: n.clone(), stress: *st, ipa: ph.to_string(), stand_in: None, ..phones[k].clone() }).collect()
        } else {
            let d = total / new.len() as f64;
            new.iter().enumerate().map(|(j, (n, st))| Phone { sampa: n.clone(), start_s: start + j as f64 * d, duration_s: d, stress: *st, ipa: ph.to_string(), text, stand_in: None }).collect()
        };
        phones.splice(first..=last, made);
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
    Ok(Reading { phones, utterances, marks, warnings, intonation, spans, volume_levels_db: s.volume_levels_db, reach_s: RULES_REACH_24_S })
}

impl Reading {
    /**
        Each utterance's 2.3 score and where it begins on eSpeak's time line: its segments from RULES_REACH_S before its
        first phone, made by 2.3's rules (`vt`, the speaker's tract, its geometry used by their searches), its F0 from
        the document's pitches, within those its voice has (`pitches`, Hz: its glottis's pitch control's least and
        most; f0_targets::range). */
    pub fn scores(&self, s: &Settings, vt: &mut crate::tract::VocalTract, pitches: (f64, f64)) -> Result<Vec<(f64, GesturalScore)>, String> {
        let mut out = Vec::new();
        for &(first, end) in &self.utterances {
            let mut segs = vec![Segment { name: String::new(), duration_s: RULES_REACH_S, labels: Vec::new() }];
            for p in &self.phones[first..end] {
                segs.push(Segment { name: p.on(|x| vt.shape(x).is_some()), duration_s: p.duration_s, labels: vec![("stress".into(), p.stress.to_string())] });
            }
            let mut score = GesturalScore::new();
            score.from_segments(&segs, vt);
            let duration = score.duration_s();
            if duration <= 0.0 {
                continue;
            }
            let origin_ms = self.phones[first].start_s * 1000.0 - RULES_REACH_S * 1000.0;
            let slopes = (score.seq[F0].min_slope, score.seq[F0].max_slope);
            let values = crate::f0_targets::range(&score.seq[F0], pitches)?;
            score.seq[F0].gestures = self.f0_tier(s, origin_ms, duration, self.spoken(first, end, origin_ms), slopes, values)?;
            out.push((origin_ms / 1000.0, score));
        }
        Ok(out)
    }

    /**
        The same for 2.4: its segments from `reach_s` before its first phone (its rules' least pause, or a manner's
        breath's lead), made by 2.4's rules, which end it with 100 ms of pause. */
    /*
        (A manner's reach given each vowel as the rules lay it, before they seek a closure in it; its lung
        pressure once the score is made.) */
    pub fn scores_v24(&self, s: &Settings, vt: &mut crate::v24::tract::VocalTract, pitches: (f64, f64)) -> Result<Vec<(f64, crate::v24::gestural::GesturalScore, crate::v24::segments::Laid)>, String> {
        let mut out = Vec::new();
        for &(first, end) in &self.utterances {
            let mut segs = vec![Segment { name: String::new(), duration_s: self.reach_s, labels: Vec::new() }];
            for p in &self.phones[first..end] {
                segs.push(Segment { name: p.on(|x| vt.shape(x).is_some()), duration_s: p.duration_s, labels: vec![("stress".into(), p.stress.to_string())] });
            }
            let mut score = crate::v24::gestural::GesturalScore::new();
            let mut laid = crate::v24::segments::Laid::default();
            match &s.manner {
                None => score.from_segments(&segs, vt),
                Some(manner) => {
                    let mut begin_s = self.reach_s;
                    let spoken: Vec<crate::manner::Spoken> = self.phones[first..end]
                        .iter()
                        .map(|p| {
                            let at = crate::manner::Spoken { begin_s, end_s: begin_s + p.duration_s, nucleus: segments::is_vowel(&p.sampa) || segments::is_diphthong(&p.sampa), stress: p.stress };
                            begin_s += p.duration_s;
                            at
                        })
                        .collect();
                    laid = score.from_segments_with(&segs, vt, &mut |score, vt| manner.lay_reach(score, vt, &spoken), manner.onset, manner.breath_lead_s, manner.breath_hold_s);
                    manner.lay_pressure(&mut score);
                }
            }
            let duration = score.duration_s();
            if duration <= 0.0 {
                continue;
            }
            let origin_ms = self.phones[first].start_s * 1000.0 - self.reach_s * 1000.0;
            let slopes = (score.seq[F0].min_slope, score.seq[F0].max_slope);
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
        the pitches the voice has, `values` (f0_targets; the owner, 15 November 2026: "Targets fitted"). */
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
