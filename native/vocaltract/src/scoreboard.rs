/*!
    A voice beside recorded people, every sound by every measure at once (research/VOCALWIND_FITS.md, "The spoken
    scoreboard"): the same sentences said by each of a corpus's speakers and by the voice, each read in one way
    (`Saying::of`, on measures.rs) and each sound set beside the same sound of the same sentence.

    What is read of a sound: how loud it is in each of `BANDS_HZ` over each third of it, or over a plosive's closure, its
    burst and what follows the burst; when it stops the voice, when it is let go and when the voice is back; how much of each third
    is voiced; where its first three resonances are near its beginning, about its middle and near its end; and how far its
    loudest hundredth of a second of hiss stands over the rest of it, where a click is heard. A silence is read too: the one before a sentence, those in
    it, and the one after it.

    A distance is counted in how far recorded people lie from one another in that measure of that sound (`Board`), so that
    decibels, milliseconds and cents are one scale, and a person set beside the others has a line of their own to compare
    with. Three things that are no matter of speech are taken out first: a room's noise, which a recording has and the
    engine has not, by hearing every level over the noisiest of the rooms; a voice's colour and its microphone's, by
    carrying each speaker's levels in a band to the others' by what most of their sounds ask; and a body's size, by carrying
    their resonances by what most of their vowels ask.

    So whatever is changed is judged on all it touches, and a fit moves its settings against everything at once. */
use crate::heading::is_read;
use crate::inventory::{phone, Manner};
use crate::laws::median;
use crate::measures::{self, Part, Segment, BANDS_HZ};
use crate::recorded::Sentence;
use crate::segments::is_nucleus;
use crate::timing::Sound;
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;
use musebots_registry::arithmetic::HALF;
use musebots_registry::own::MAD_NORMAL_SCALE;
use musebots_registry::units::{DB_PER_BEL, DECADE, MS_PER_SECOND, PERCENT};

/// The bands a level is read in, the thirds of a sound, and its first resonances.
const BANDS: usize = BANDS_HZ.len() - 1;
const THIRDS: usize = 3;
/// Where a sound's row keeps its breaks in the voice, its voicing, its resonances and its click, after its levels.
const BREAKS_AT: usize = THIRDS * BANDS;
const VOICED_AT: usize = BREAKS_AT + THIRDS;
const RESONANCES_AT: usize = VOICED_AT + THIRDS;
const CLICK_AT: usize = RESONANCES_AT + THIRDS * THIRDS;
/// How many measures a sound has.
pub const MEASURES: usize = CLICK_AT + 1;
/// What was read of a sound: none of what it has not.
pub type Row = [Option<f64>; MEASURES];
/// Which sound of a sentence: its place among the reader's, and whether it is the silence before that one.
pub type At = (usize, bool);
/// How much of the silence before a sentence and after it is read (s).
const AROUND_S: f64 = 0.25;
/// A burst's length (s), and how far into its plosive it is looked for: later than what the sound before leaves in the closure.
const BURST_S: f64 = 0.01;
const BURST_FROM: f64 = 0.3;
/// How long a stretch a room's noise is read over (s), and the centile of such stretches it is.
const ROOM_S: f64 = 0.03;
const ROOM_CENTILE: f64 = 0.05;
/// The share of a sound, about its middle, a click is looked for in.
const CLICK_WITHIN: f64 = 0.7;
/// How many tokens' weight the measure's own spread over every sound has in one sound's.
const SHARED: f64 = 4.0;
/// The most spreads a measure counts as off by: past that it is only wrong.
const MOST: f64 = 5.0;
/// Cents an octave.
const OCTAVE: f64 = 1200.0;
/// The least two people are taken to differ by (`Kind::unit`): in a level (dB), a time (ms), a voiced share (%) and a resonance (cents).
const APART: (f64, f64, f64, f64) = (1.5, 5.0, 10.0, 40.0);

/// What a measure is of, each counted alike in a sound's score however many measures it has.
#[derive(Clone, Copy, Debug, Deserialize, Eq, Ord, PartialEq, PartialOrd, Serialize)]
#[serde(rename_all = "kebab-case")]
pub enum Kind {
    Low,
    Middle,
    High,
    Stops,
    Release,
    Back,
    Voiced,
    First,
    Second,
    Third,
    Click,
}

/// The highest frequency counted low, and middle (Hz): a voice's own band, and a vowel's resonances'.
const LOW_TO_HZ: f64 = 700.0;
const MIDDLE_TO_HZ: f64 = 3000.0;

impl Kind {
    pub const ALL: [Kind; 11] = [Kind::Low, Kind::Middle, Kind::High, Kind::Stops, Kind::Release, Kind::Back, Kind::Voiced, Kind::First, Kind::Second, Kind::Third, Kind::Click];

    /// What the measure `m` of a row is of.
    pub fn of(m: usize) -> Kind {
        match m {
            m if m < BREAKS_AT && BANDS_HZ[m % BANDS] < LOW_TO_HZ => Kind::Low,
            m if m < BREAKS_AT && BANDS_HZ[m % BANDS] < MIDDLE_TO_HZ => Kind::Middle,
            m if m < BREAKS_AT => Kind::High,
            m if m < VOICED_AT => [Kind::Stops, Kind::Release, Kind::Back][m - BREAKS_AT],
            m if m < RESONANCES_AT => Kind::Voiced,
            m if m < CLICK_AT => [Kind::First, Kind::Second, Kind::Third][(m - RESONANCES_AT) / THIRDS],
            _ => Kind::Click,
        }
    }

    /// Its unit, and the least people are taken to differ by in it: what a reading of one sound twice may.
    pub fn unit(self) -> (&'static str, f64) {
        match self {
            Kind::Low | Kind::Middle | Kind::High | Kind::Click => ("dB", APART.0),
            Kind::Stops | Kind::Release | Kind::Back => ("ms", APART.1),
            Kind::Voiced => ("%", APART.2),
            Kind::First | Kind::Second | Kind::Third => ("cents", APART.3),
        }
    }
}

/// One saying of a sentence: what was read of each of its sounds and silences, its levels against its vowels' (dB), how loud each hisses for most of its time (`click`), and its room's noise in each band and in that hiss.
#[derive(Clone, Debug)]
pub struct Saying {
    rows: BTreeMap<At, Row>,
    steady: BTreeMap<At, f64>,
    room: [f64; BANDS],
    room_hisses: f64,
}

fn power_of(db: f64) -> f64 {
    DECADE.powf(db / DB_PER_BEL)
}

/// A level heard in a room as noisy as `room` that was read in one no noisier, of noise `own` (dB): what it lacks of that noise added.
fn over(db: f64, own: f64, room: f64) -> f64 {
    DB_PER_BEL * (power_of(db) + (power_of(room) - power_of(own)).max(0.0)).log10()
}

impl Saying {
    /// A sentence as a recorded speaker said it: each of the reader's sounds that they said.
    pub fn recorded(sound: &[f64], rate: f64, sentence: &Sentence) -> Result<Saying, String> {
        let mut next = 0;
        let mut at = Vec::new();
        for p in &sentence.sounds {
            let pause = p.sound.phone.is_empty();
            at.extend(p.said.map(|_| (next, pause)));
            next += usize::from(!pause);
        }
        Saying::of(sound, rate, &sentence.segments(), &at)
    }

    /**
        The same as the voice said it, `segments` its sounds and its silences: as the speaker of `like` said the sentence, none
        that speaker left out; or whole, every sound the reader says. */
    pub fn ours(sound: &[f64], rate: f64, segments: &[Segment], like: &Sentence) -> Result<Saying, String> {
        let names = |said: bool| -> Vec<(usize, &str)> {
            let sounds = like.sounds.iter().filter(|p| !p.sound.phone.is_empty()).enumerate();
            sounds.filter(|(_, p)| !said || p.said.is_some()).map(|(k, p)| (k, p.sound.phone.as_str())).collect()
        };
        let own: Vec<&str> = segments.iter().map(|s| s.phone.as_str()).filter(|p| !p.is_empty()).collect();
        let same = |them: &Vec<(usize, &str)>| them.iter().map(|(_, p)| *p).eq(own.iter().copied());
        let them = [names(true), names(false)].into_iter().find(same).ok_or("the voice's sounds are not the sentence's")?;
        let mut sounds = them.iter().map(|(k, _)| *k).peekable();
        let last = them.last().map_or(0, |(k, _)| k + 1);
        let at: Vec<At> = segments.iter().map(|s| if s.phone.is_empty() { (sounds.peek().copied().unwrap_or(last), true) } else { (sounds.next().unwrap_or(last), false) }).collect();
        Saying::of(sound, rate, segments, &at)
    }

    /// `segments` read, each where `at` says it stands, with the silence before the first and after the last.
    fn of(sound: &[f64], rate: f64, segments: &[Segment], at: &[At]) -> Result<Saying, String> {
        let signal = measures::thinned(sound, rate)?;
        let (rate, ends_s) = (measures::READ_RATE, signal.len() as f64 / measures::READ_RATE);
        let (first, last) = (segments.first().ok_or("nothing said")?, segments.last().ok_or("nothing said")?);
        let silent = |from: f64, to: f64| Segment::of("", 0, from.max(0.0), to.min(ends_s));
        let ends_at = at.last().map_or(0, |(k, silence)| k + usize::from(!silence));
        let around = [(first.phone.is_empty(), silent(first.begin_s - AROUND_S, first.begin_s)), (last.phone.is_empty(), silent(last.end_s, last.end_s + AROUND_S))];
        let [before, after] = around.map(|(already, s)| Some(s).filter(|s| !already && s.end_s - s.begin_s > BURST_S));
        let at: Vec<At> = before.iter().map(|_| (0, true)).chain(at.iter().copied()).chain(after.iter().map(|_| (ends_at, true))).collect();
        let segments: Vec<Segment> = before.into_iter().chain(segments.iter().cloned()).chain(after).collect();
        let hiss = measures::hissing(&signal, rate)?;
        let spans: Vec<[(f64, f64); THIRDS]> = segments.iter().map(|s| parts(s, &hiss)).collect();
        let nuclei: Vec<(f64, f64)> = segments.iter().filter(|s| s.part == Part::Nucleus).map(|s| (s.begin_s, s.end_s)).collect();
        let vowels = measures::together(&signal, rate, &nuclei)?;
        let levels = measures::banded(&signal, rate, &spans.concat())?;
        let breaks = measures::breaks(&signal, rate, &segments)?;
        let voiced = measures::voicing(&signal, rate, &segments)?;
        let resonances = measures::formants(&signal, rate, &segments)?;
        let (mut rows, mut steady) = (BTreeMap::new(), BTreeMap::new());
        for (k, s) in segments.iter().enumerate() {
            let mut row: Row = [None; MEASURES];
            for (third, level) in levels[THIRDS * k..THIRDS * (k + 1)].iter().enumerate() {
                for (band, db) in level.iter().flatten().enumerate() {
                    row[third * BANDS + band] = Some(db - vowels);
                }
            }
            if let Some(found) = &breaks[k] {
                for (m, seconds) in [found.stops_s, found.release_s, found.starts_s.map(|back| back - (s.end_s - s.begin_s))].into_iter().enumerate() {
                    row[BREAKS_AT + m] = seconds.map(|s| MS_PER_SECOND * s);
                }
            }
            if s.part != Part::Pause {
                (0..THIRDS).for_each(|third| row[VOICED_AT + third] = Some(PERCENT * voiced[k][third]));
            }
            if is_read(&s.phone) {
                for (third, three) in resonances[k].iter().enumerate() {
                    for (f, peak) in three.iter().flatten().enumerate() {
                        row[RESONANCES_AT + f * THIRDS + third] = Some(OCTAVE * peak.hz.log2());
                    }
                }
            }
            if let Some((loudest, most)) = click(s, &hiss) {
                row[CLICK_AT] = Some(loudest - vowels);
                steady.insert(at[k], most - vowels);
            }
            rows.insert(at[k], row);
        }
        let stretches: Vec<(f64, f64)> = (0..(ends_s / ROOM_S) as usize).map(|k| (k as f64 * ROOM_S, (k + 1) as f64 * ROOM_S)).collect();
        let quiet = measures::banded(&signal, rate, &stretches)?;
        let least = |mut levels: Vec<f64>| {
            levels.sort_by(f64::total_cmp);
            levels.get((ROOM_CENTILE * levels.len() as f64) as usize).map_or(f64::NEG_INFINITY, |db| db - vowels)
        };
        let room = std::array::from_fn(|band| least(quiet.iter().flatten().map(|level| level[band]).collect()));
        Ok(Saying { rows, steady, room, room_hisses: least(hundredths(&hiss)) })
    }
}

/// The three stretches of a sound its levels are read over: a plosive's and an affricate's closure, burst -- where it hisses most -- and what follows; any other's thirds.
fn parts(s: &Segment, hiss: &[f64]) -> [(f64, f64); THIRDS] {
    let length = s.end_s - s.begin_s;
    if !phone(&s.phone).is_some_and(|p| matches!(p.manner, Some(Manner::Plosive | Manner::Affricate))) {
        return std::array::from_fn(|k| (s.begin_s + k as f64 * length / THIRDS as f64, s.begin_s + (k + 1) as f64 * length / THIRDS as f64));
    }
    let from = s.begin_s + BURST_FROM * length;
    let burst = loudest(hiss, from, s.end_s).unwrap_or(s.end_s);
    let half = HALF * BURST_S;
    let closed = (burst - half).max(from);
    [(HALF * (s.begin_s + closed), closed), (burst - half, burst + half), (burst + half, s.end_s.max(burst + BURST_S))]
}

fn within(hiss: &[f64], from_s: f64, to_s: f64) -> std::ops::Range<usize> {
    let at = |t: f64| ((t / measures::BREAK_HOP_S).round().max(0.0) as usize).min(hiss.len());
    at(from_s)..at(to_s)
}

/// When it hisses most between two times (s).
fn loudest(hiss: &[f64], from_s: f64, to_s: f64) -> Option<f64> {
    within(hiss, from_s, to_s).max_by(|a, b| hiss[*a].total_cmp(&hiss[*b])).map(|i| i as f64 * measures::BREAK_HOP_S)
}

/// How loud each hundredth of a second of a hiss is (dB), one begun every `BREAK_HOP_S`.
fn hundredths(hiss: &[f64]) -> Vec<f64> {
    let n = (BURST_S / measures::BREAK_HOP_S) as usize;
    hiss.windows(n).map(|w| DB_PER_BEL * (w.iter().map(|db| power_of(*db)).sum::<f64>() / n as f64).log10()).collect()
}

/// How loud a sound's loudest hundredth of a second of hiss is about its middle, and the median one (dB); none of a plosive or an affricate, whose burst is one.
fn click(s: &Segment, hiss: &[f64]) -> Option<(f64, f64)> {
    let edge = HALF * (1.0 - CLICK_WITHIN) * (s.end_s - s.begin_s);
    let frames = hundredths(&hiss[within(hiss, s.begin_s + edge, s.end_s - edge)]);
    let bursts = phone(&s.phone).is_some_and(|p| matches!(p.manner, Some(Manner::Plosive | Manner::Affricate)));
    (!bursts && !frames.is_empty()).then(|| (frames.iter().copied().fold(f64::NEG_INFINITY, f64::max), median(frames)))
}

/// Several sentences each as one speaker said them, by their names.
pub type Sayings = BTreeMap<String, Saying>;

/// How a sound stands beside people's: how many of it, and by each measure how far from theirs most of them lie, in its unit; how far theirs lie from one another; and the mean square of its distances, each in that spread and none counted as more than `MOST`.
#[derive(Clone, Debug, Default, Deserialize, Serialize)]
pub struct Stand {
    pub said: usize,
    pub off: Vec<Option<f64>>,
    pub spread: Vec<f64>,
    pub square: Vec<Option<f64>>,
}

impl Stand {
    /// The mean square of what is read of one kind.
    fn squared(&self, kind: Kind) -> Option<f64> {
        let all: Vec<f64> = (0..MEASURES).filter(|m| Kind::of(*m) == kind).filter_map(|m| self.square[m]).collect();
        (!all.is_empty()).then(|| all.iter().sum::<f64>() / all.len() as f64)
    }

    /// How far off it is by one kind of measure: the median distance, in its unit, and the root of the mean square in people's spreads.
    pub fn by(&self, kind: Kind) -> Option<(f64, f64)> {
        let off: Vec<f64> = (0..MEASURES).filter(|m| Kind::of(*m) == kind).filter_map(|m| self.off[m]).collect();
        Some((median(off), self.squared(kind)?.sqrt()))
    }

    /// How far off it is, in people's spreads: each kind of measure counted alike.
    pub fn score(&self) -> f64 {
        let all: Vec<f64> = Kind::ALL.iter().filter_map(|kind| self.squared(*kind)).collect();
        (all.iter().sum::<f64>() / all.len().max(1) as f64).sqrt()
    }
}

/// Every sound of some sentences beside people's, by its phone, "" a silence, and where `places` was asked by its place in its word.
#[derive(Clone, Debug, Default, Deserialize, Serialize)]
pub struct Board {
    pub sounds: BTreeMap<String, Stand>,
}

/// Where a sound is in its word: its first, its last, or between; "" for a vowel or a silence.
fn stands(sounds: &[Sound], k: usize) -> &'static str {
    let beside = |i: Option<usize>| i.and_then(|i| sounds.get(i)).is_some_and(|s| s.word == sounds[k].word);
    match (is_nucleus(&sounds[k].phone), beside(k.checked_sub(1)), beside(Some(k + 1))) {
        (true, ..) => "",
        (_, false, _) => " first",
        (_, _, false) => " last",
        _ => " inside",
    }
}

/// The least people are taken to lie from one another in a measure, and what they do lie: the median distance of each from their mean.
fn spread(m: usize, apart: &[f64], everywhere: Option<f64>) -> f64 {
    let least = Kind::of(m).unit().1;
    let own = (!apart.is_empty()).then(|| MAD_NORMAL_SCALE * median(apart.to_vec()));
    let n = apart.len() as f64 / THIRDS as f64;
    let squared = match (own, everywhere) {
        (Some(own), Some(all)) => (n * own * own + SHARED * all * all) / (n + SHARED),
        (one, other) => one.or(other).map_or(0.0, |s| s * s),
    };
    squared.sqrt().max(least)
}

fn mean(rows: &[Row], m: usize) -> Option<f64> {
    let x: Vec<f64> = rows.iter().filter_map(|row| row[m]).collect();
    (!x.is_empty()).then(|| x.iter().sum::<f64>() / x.len() as f64)
}

/// One sound of a sentence beside people's: its sentence's name and its place there, its own name, and what was read of the voice's and of each person's, over one room, in one colour and of one size.
#[derive(Clone, Debug)]
pub struct Compared {
    pub id: String,
    pub at: At,
    pub name: String,
    rows: Vec<Row>,
}

impl Compared {
    /// How far the voice's lies from the mean of people's by the measure `m`, in its unit: none where either was not read.
    pub fn off(&self, m: usize) -> Option<f64> {
        Some(self.rows[0][m]? - mean(&self.rows[1..], m)?)
    }
}

/// Some sentences' sounds beside people's, each by itself, and how far people lie from one another in each measure of each, by its name.
#[derive(Clone, Debug)]
pub struct Comparison {
    pub tokens: Vec<Compared>,
    pub spreads: BTreeMap<String, Vec<f64>>,
}

impl Comparison {
    /**
        `one` beside `others`, `sounds` each sentence's as the reader has them. In each sentence every level is heard over the
        noisiest of their rooms; each speaker's levels in a band are carried by what the median of their sounds' asks to the
        mean of the others', and each resonance by what the median of their vowels' does. */
    pub fn of(one: &Sayings, others: &[&Sayings], sounds: &BTreeMap<String, Vec<Sound>>, places: bool) -> Comparison {
        let everyone: Vec<&Sayings> = std::iter::once(one).chain(others.iter().copied()).collect();
        let mut tokens: Vec<Compared> = Vec::new();
        let mut nuclei: Vec<usize> = Vec::new();
        for (id, said) in one {
            let of = &sounds[id];
            let there: Vec<Option<&Saying>> = everyone.iter().map(|s| s.get(id)).collect();
            let noisiest = |of: &dyn Fn(&Saying) -> f64| there.iter().flatten().map(|s| of(s)).fold(f64::NEG_INFINITY, f64::max);
            let (room, hisses): ([f64; BANDS], f64) = (std::array::from_fn(|b| noisiest(&|s| s.room[b])), noisiest(&|s| s.room_hisses));
            for at in said.rows.keys() {
                let heard = |s: &Saying| -> Option<Row> {
                    let row = s.rows.get(at)?;
                    let steady = s.steady.get(at).map(|db| over(*db, s.room_hisses, hisses));
                    Some(std::array::from_fn(|m| match m {
                        m if m < BREAKS_AT => row[m].map(|db| over(db, s.room[m % BANDS], room[m % BANDS])),
                        CLICK_AT => Some(over(row[m]?, s.room_hisses, hisses) - steady?),
                        _ => row[m],
                    }))
                };
                let rows: Vec<Row> = there.iter().map(|s| s.and_then(heard).unwrap_or([None; MEASURES])).collect();
                let name = if at.1 { String::new() } else { format!("{}{}", of[at.0].phone, if places { stands(of, at.0) } else { "" }) };
                if !at.1 && is_nucleus(&of[at.0].phone) {
                    nuclei.push(tokens.len());
                }
                tokens.push(Compared { id: id.clone(), at: *at, name, rows });
            }
        }
        let sounding: Vec<usize> = (0..tokens.len()).filter(|&t| !tokens[t].name.is_empty()).collect();
        let mut carry = |who: usize, asked_of: &[usize], about: &[usize], carried: &[usize]| {
            let asked: Vec<f64> = asked_of.iter().flat_map(|&t| about.iter().map(move |&m| (t, m))).filter_map(|(t, m)| Some(mean(&tokens[t].rows[1..], m)? - tokens[t].rows[who][m]?)).collect();
            let by = if asked.is_empty() { 0.0 } else { median(asked) };
            tokens.iter_mut().for_each(|t| carried.iter().for_each(|&m| t.rows[who][m] = t.rows[who][m].map(|x| x + by)));
        };
        for who in 0..everyone.len() {
            for band in 0..BANDS {
                let levels: [usize; THIRDS] = std::array::from_fn(|third| third * BANDS + band);
                carry(who, &sounding, &levels, &levels);
            }
            for f in 0..THIRDS {
                let resonance: [usize; THIRDS] = std::array::from_fn(|third| RESONANCES_AT + f * THIRDS + third);
                carry(who, &nuclei, &resonance[THIRDS / 2..=THIRDS / 2], &resonance);
            }
        }
        let apart = |tokens: &[&Compared], m: usize| -> Vec<f64> {
            let of = |token: &&Compared| {
                let x: Vec<f64> = token.rows[1..].iter().filter_map(|row| row[m]).collect();
                let (n, middle) = (x.len() as f64, x.iter().sum::<f64>() / x.len().max(1) as f64);
                let fair = if n > 1.0 { (n / (n - 1.0)).sqrt() } else { 0.0 };
                x.into_iter().filter(|_| n > 1.0).map(|x| fair * (x - middle).abs()).collect::<Vec<f64>>()
            };
            tokens.iter().flat_map(of).collect()
        };
        let every: Vec<&Compared> = tokens.iter().collect();
        let everywhere: Vec<Option<f64>> = (0..MEASURES).map(|m| Some(apart(&every, m)).filter(|x| !x.is_empty()).map(|x| MAD_NORMAL_SCALE * median(x))).collect();
        let spreads = named(&tokens).into_iter().map(|(name, all)| (name.to_string(), (0..MEASURES).map(|m| spread(m, &apart(&all, m), everywhere[m])).collect())).collect();
        Comparison { tokens, spreads }
    }

    /// How far a sound lies from people's by the measure `m`, in the spreads they lie from one another by, no more than `MOST`.
    pub fn far(&self, token: &Compared, m: usize) -> Option<f64> {
        Some((token.off(m)? / self.spreads[&token.name][m]).clamp(-MOST, MOST))
    }

    /// Every sound's stand, all of its sayings together.
    pub fn board(&self) -> Board {
        let stand = |name: &str, tokens: &[&Compared]| {
            let mut out = Stand { said: tokens.len(), spread: self.spreads[name].clone(), ..Stand::default() };
            for m in 0..MEASURES {
                let off: Vec<f64> = tokens.iter().filter_map(|t| t.off(m)).collect();
                let square = tokens.iter().filter_map(|t| self.far(t, m)).map(|x| x * x).sum::<f64>() / off.len().max(1) as f64;
                out.square.push((!off.is_empty()).then_some(square));
                out.off.push((!off.is_empty()).then(|| median(off)));
            }
            out
        };
        Board { sounds: named(&self.tokens).iter().map(|(name, tokens)| (name.to_string(), stand(name, tokens))).collect() }
    }
}

/// Every sound's sayings by its name.
fn named(tokens: &[Compared]) -> BTreeMap<&str, Vec<&Compared>> {
    let mut named: BTreeMap<&str, Vec<&Compared>> = BTreeMap::new();
    tokens.iter().for_each(|t| named.entry(&t.name).or_default().push(t));
    named
}

impl Board {
    /// The root of the mean of what `of` squares of each sound, each counted as often as it is said.
    fn over_all(&self, of: impl Fn(&Stand) -> Option<f64>) -> f64 {
        let (sum, said) = self.sounds.values().filter_map(|s| Some((s.said as f64, of(s)?))).fold((0.0, 0.0), |(sum, all), (said, square)| (sum + said * square, all + said));
        (sum / f64::max(said, 1.0)).sqrt()
    }

    /// How far off all of it is, in people's own spreads.
    pub fn score(&self) -> f64 {
        self.over_all(|s| Some(s.score().powi(2)))
    }

    /// The same by one kind of measure.
    pub fn by(&self, kind: Kind) -> f64 {
        self.over_all(|s| s.squared(kind))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::recorded::Placed;

    /// A word said twice, "see": its hiss and its vowel.
    fn sounds() -> Vec<Sound> {
        let sound = |phone: &str, stress, word| Sound { phone: phone.into(), stress, word: Some(word), closes: None };
        vec![sound("s", 0, 0), sound("i:", 1, 0), sound("s", 0, 1), sound("i:", 1, 1)]
    }

    /// Those four sounds with every level at `level` by its band and place, each resonance at its own cents, in a room of `room` (dB).
    fn said(level: impl Fn(usize, usize) -> f64, raised: impl Fn(usize, usize) -> f64, room: f64) -> Sayings {
        let row = |k: usize| -> Row {
            std::array::from_fn(|m| match m {
                m if m < BREAKS_AT => Some(over(level(k, m % BANDS), f64::NEG_INFINITY, room)),
                m if (RESONANCES_AT..CLICK_AT).contains(&m) && k % 2 == 1 => Some(10000.0 + 1000.0 * ((m - RESONANCES_AT) / THIRDS) as f64 + raised(k, m)),
                _ => None,
            })
        };
        let rows = (0..4).map(|k| ((k, false), row(k))).collect();
        [("one".to_string(), Saying { rows, steady: BTreeMap::new(), room: [room; BANDS], room_hisses: room })].into()
    }

    fn beside(one: &Sayings, others: &[&Sayings], places: bool) -> Board {
        Comparison::of(one, others, &[("one".to_string(), sounds())].into(), places).board()
    }

    fn loud(k: usize, band: usize) -> f64 {
        -10.0 * ((k + band) % 4) as f64
    }

    /** The same sounds said in a noisy room, through a microphone of its own colour, by a body a fifth smaller are the same speech: nothing is off. */
    #[test]
    fn a_room_a_colour_and_a_size_are_no_matter_of_speech() {
        let plain = said(loud, |_, _| 0.0, f64::NEG_INFINITY);
        let coloured = said(|k, band| loud(k, band) + band as f64, |_, _| 400.0, f64::NEG_INFINITY);
        let noisy = said(loud, |_, _| 0.0, -25.0);
        for other in [&coloured, &noisy] {
            let board = beside(&plain, &[other], false);
            assert!(board.score() < 1e-6, "{} off", board.score());
        }
    }

    /** One vowel's first resonance a third too high among people's: that measure of that vowel says so in cents, no other measure and no other sound anything. */
    #[test]
    fn what_is_off_is_said_of_the_sound_and_the_measure_it_is_off_by() {
        let person = |by: f64| said(loud, move |k, m| by * ((k + m) % 3) as f64, -60.0);
        let people = [person(0.0), person(20.0), person(40.0)];
        let high = said(loud, |k, m| if k == 3 && Kind::of(m) == Kind::First { 400.0 } else { 20.0 }, -60.0);
        let words = [(0, "first"), (1, ""), (2, "first"), (3, "")];
        assert!(words.iter().all(|(k, place)| stands(&sounds(), *k).trim() == *place));
        let board = beside(&high, &people.each_ref(), true);
        let vowel = &board.sounds["i:"];
        let (first, off) = vowel.by(Kind::First).unwrap();
        assert!((150.0..=400.0).contains(&first) && off > 2.0, "{first} cents, {off} off");
        assert!(vowel.by(Kind::Second).unwrap().1 < 1.0 && vowel.by(Kind::Low).unwrap().1 < 1e-6);
        assert!(board.sounds["s first"].score() < 1e-6 && board.score() > 0.5);
    }

    /** A plosive's three parts lie before its burst, on it and after it; and a tick in a hiss stands over the rest of it as high as it is made. */
    #[test]
    fn a_burst_is_a_plosives_and_a_click_a_hisses() {
        let at = |t: f64| (t / measures::BREAK_HOP_S).round() as usize;
        let mut hiss = vec![-60.0; at(0.2)];
        hiss[at(0.07)..at(0.08)].fill(-30.0);
        let [closed, burst, after] = parts(&Segment::of("t", 0, 0.0, 0.1), &hiss);
        assert!(closed.1 <= 0.075 && burst.0 >= 0.065 - 1e-9 && burst.1 <= 0.085 && after == (burst.1, 0.1), "{closed:?} {burst:?} {after:?}");
        let (loudest, most) = click(&Segment::of("s", 0, 0.0, 0.15), &hiss).unwrap();
        assert!((loudest - most - 30.0).abs() < 1e-9, "{loudest} over {most}");
        assert!(click(&Segment::of("t", 0, 0.0, 0.15), &hiss).is_none());
    }

    /** What the voice says is laid by what the speaker said of the sentence, a sound they left out left out of it; other sounds are none of it. */
    #[test]
    fn a_saying_stands_where_its_sentence_has_it() {
        const RATE: f64 = measures::READ_RATE;
        let buzz: Vec<f64> = (0..(0.8 * RATE) as usize).map(|i| (1..=20).map(|h| (i as f64 * h as f64 * 0.05).sin() / h as f64).sum::<f64>() * 0.1).collect();
        let times = [Some((0.1, 0.2)), Some((0.2, 0.4)), None, Some((0.4, 0.6))];
        let like = Sentence { sounds: sounds().into_iter().zip(times).map(|(sound, said)| Placed { sound, said }).collect(), pauses: Vec::new() };
        let segments = |names: &[&str]| -> Vec<Segment> { names.iter().enumerate().map(|(k, name)| Segment::of(name, 1, 0.1 + 0.15 * k as f64, 0.25 + 0.15 * k as f64)).collect() };
        let ours = Saying::ours(&buzz, RATE, &segments(&["s", "i:", "i:"]), &like).unwrap();
        let theirs = Saying::recorded(&buzz, RATE, &like).unwrap();
        let of = |s: &Saying| s.rows.keys().copied().collect::<Vec<At>>();
        assert_eq!(of(&ours), [(0, false), (0, true), (1, false), (3, false), (4, true)]);
        assert_eq!(of(&ours), of(&theirs));
        assert!(Saying::ours(&buzz, RATE, &segments(&["z", "i:", "i:"]), &like).is_err());
    }
}
