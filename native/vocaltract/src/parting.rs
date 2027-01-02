/*!
    How folds the air moves are parted for a voiceless sound (research/VOCALWIND_SPEAKING.md, "The folds' partings").

    The voice does not begin when the folds have come near enough to swing: at the widest gap they swing across, a swing
    grows out of the breath's noise at no speed at all. It is back some time after they begin to close, the longer the
    wider they stood -- as Kim read off X-ray films of Korean plosives, whose aspiration lasts as long as the glottis takes
    to close from its width at the release (C.-W. Kim 1970, "A theory of aspiration", Phonetica 21(2), 107-116,
    doi:10.1159/000259293). How long is each body's own, and is read on the engine (`Returns::read`; vtl-speech `returns`,
    voices/voice-returns.json): much the same after any consonant and at any speaking pitch, the longer the softer the
    breath.

    A stretch of voiceless sounds is one parting. The folds begin to open so long before the voice is to stop as this
    body's takes to, and to close so long before it is to be back as this body's takes from the width they have; where that
    is wanted the recorded speakers say (timing.rs). So an aspirated plosive's folds are widest as it is released, and as
    wide as its voice onset time asks; and a plosive after an [s] shares the [s]'s parting, closing before its release, and
    is not aspirated (A. Lofqvist & H. Yoshioka 1980, "Laryngeal activity in Swedish obstruent clusters", J. Acoust. Soc.
    Am. 68(3), 792-801, doi:10.1121/1.384774).

    What stops a voice is how far apart its folds stand for the pressure across them. As a plosive shuts the mouth nothing is
    held behind it yet, and as it is let go nothing is any longer; so its folds stand at least as wide as this body's voice
    was read to stop at with the mouth open, under the breath it has there (`Returns::silent_cm`), or as much of it as its
    time allows, and where its voice is back at once they are closing before its release. JD2's voice goes on at 1.3 mm beyond the
    modal gap under the rules' pressure and stops at 1.8 mm; under three fifths of it, at 0.9 mm. A closure alone stops them
    at 0.6 mm, but only after 80 ms: parted so they swung through most of a [t] shut for 58 ms, and again as it was let go.
    With partings under a millimetre "cup" was heard as "cub". A plosive that ends a run has its breath behind it after its release (`Breaks::breath_s`), and its folds
    stay apart: at least so wide, and as wide as its voice would take so long to come back from.

    A hiss's folds stand as wide as leaves the breath its pressure for the passage: where they take the share of it people's
    were measured to (languages/phones.json `hisses`), a sixth in an [s] and over a half in a [z], whose folds go on
    swinging. Where a body's voice goes on in its [s] at that gap, its folds stand as much wider as its voice stops at
    (`Returns::quiet_cm`): M01's went on at his own, through the whole of an [s] after [u]. An [h]'s stand as wide as lets through the breath people's do, and between two voiced sounds it is a breathy
    voice. Those gaps are the body's own too, and read on the engine (`Returns::hisses_cm`).

    At a run's end the lungs' pressure is let go and the folds part to several times their modal area, as speakers' were
    measured to (acoustics/tract.json `speechBreath`): both begun so long before the voice is to stop as this body's takes so
    (`Returns::ends_s`). So the lungs keep the air they have left, and nothing is heard of it; parted as wide as they go under
    the whole pressure, they let out some 50 to 70 cm3 as the voice stopped, a hiss 20 dB over recorded speakers'. Where a
    manner has the breath go on after the voice, a sigh, they part so.

    A run begins as people's do: its folds stand apart to breathe in, and come together from there as its breath begins to
    rise, so that its flow sets them swinging on their way. People's voices begin some 70 ms after their breath does, at two
    fifths of its peak (J. Slifka 2003, in languages/phones.json `breath`), as folds that take 104 to 227 ms to close slow
    down before they meet (M. Diaz-Cadiz, V. S. McKenna, J. M. Vojtech & C. E. Stepp 2019, J. Speech Lang. Hear. Res. 62(6),
    1685-1706, doi:10.1044/2019_jslhr-s-18-0405). Folds pressed as they are to swing do not all begin to by themselves: JD2's
    took 0.7 s at 4 semitones over their rest pitch, where a sentence's first word often lies, and "low" was said with hardly
    a voice, "zoo" 0.4 s too early. Standing 0.2 mm further apart they swing after 0.14 s. So a run that begins with a voice
    has its folds wait for it so far apart as it comes soonest from (`Returns::waits_cm`), and go on to where they swing once it is there.

    Folds shut over a sound, a glottal stop or an ejective, are laid by the body's own times too: it takes long to stop
    its voice by shutting them, and long for the voice to be back once they begin to come apart (`Returns::shuts_s`,
    `opens_s`).

    A speaker knows their own voice's pitch as well. Folds the air swings do not swing at the pitch their muscles are set
    for: told a sentence's inflection as it was to sound, JD2's went about two thirds of the way. So what each pitch told them
    sounds at is read of the body too, on a vowel gliding through its voice (`Returns::sounds_st`), and they are given it
    as a singer's folds are given theirs (`Returns::pitch_map`). */
use crate::inventory::inventory;
use crate::gestural::{f0_hz, f0_st, Gesture, F0, LUNG_PRESSURE};
use crate::hisses;
use crate::measures::{self, Segment as Heard};
use crate::muscles;
use crate::pieces::Work;
use crate::postures::Unspoken;
use crate::rules::rules24;
use crate::segments::Segment;
use crate::v24::constants::{AUDIO_SAMPLING_RATE_HZ, BREATH_OPENS_TIMES, GLOTTIS_BREATHING};
use crate::v24::gestural::{Curves, GesturalScore, APPROACH_ORDER, CURVE_SAMPLING_RATE, DEFAULT_TIME_CONSTANT_S as TAU_S, FIRST_SHAPE_PARAM};
use crate::v24::glottis::{Glottis2025, CHINK_AREA, FREQUENCY, LOWER_END_X, NUM_CONTROL_PARAMS, PRESSURE, REGISTER, REST_F0, REST_LENGTH, UPPER_END_X};
use crate::v24::masses::PitchMap;
use crate::v24::passive::Trace;
use crate::v24::segments::{UNHURRIED_S, Breaks, Breathy, Laid, Laying, Run, Shut, Stretch};
use crate::v24::tissue::tensions;
use crate::v24::tract::{VocalTract, NUM_PARAMS};
use crate::v24::voice::{self, Voice};
use crate::v24::setup;
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;
use musebots_registry::arithmetic::{HALF, PAIR, QUARTER, TRIPLE, TWO};

/// How many of the tiers' time constants after it begins to close a parting is laid for: by then all but a part in two thousand is back.
const CLOSED_TAUS: f64 = 16.0;
/// A semitone, in cents.
pub const CENTS_ST: f64 = 100.0;
/// How often the stretch between a width too wide for its time and none is halved to find the widest that is not.
const HALVINGS: usize = 30;
/// A plosive, voiceless and voiced, and a fricative every speaker's file has the shapes of, a glottal stop, a breath through the open mouth and an open vowel: what a body says to have its returns read.
const PLOSIVE: &str = "t";
const BARRED: &str = "d";
const FRICATIVE: &str = "s";
const STOP: &str = "?";
pub const BREATH: &str = "h";
const OPEN: &str = "a";
/// The voiced hiss a body's voice is heard to arrive in: a glide's and a nasal's arrive within a cycle or two of it.
const BUZZ: &str = "z";
/// How near two readings of a voice's arrival are to agree (s), a cycle of a low voice's, whose first pulse is heard anywhere in one; and how often it is read at most (`arrived`).
const ARRIVED_WITHIN_S: f64 = 0.01;
const ARRIVED_READ: usize = 8;
/// How near two readings of a voice's end behind a shut mouth are to one (s; `closed`).
const CLOSED_WITHIN_S: f64 = 0.003;
/// What of the settings a body's returns were read on its voice speaks on, unless asked otherwise.
const SPOKEN_ON: &str = "section";

/// How many of its time constants a gesture takes to come half its way (`approached`).
pub const HALF_WAY_TAUS: f64 = 4.671;

/**
    How far a gesture has come toward its target after `x` of its time constants: VocalTractLab's approach, a critically
    damped system of the fifth order (v24::gestural, its curves). */
pub fn approached(x: f64) -> f64 {
    if x <= 0.0 {
        return 0.0;
    }
    let (mut term, mut sum) = (1.0, 1.0);
    for k in 1..APPROACH_ORDER {
        term *= x / k as f64;
        sum += term;
    }
    1.0 - (-x).exp() * sum
}

/// The greatest speed of that approach, a share of its way in a time constant: as many of those after it begins as its order is, less one.
pub fn fastest() -> f64 {
    let at = (APPROACH_ORDER - 1) as f64;
    (1..APPROACH_ORDER).fold((-at).exp(), |speed, k| speed * at / k as f64)
}

/**
    A parting of the folds: the gap at the vocal processes (cm, the lower margin's; the upper's its own modal distance from
    it) going from `begin_s` toward `toward_cm` as a gesture approaches its target, at the tiers' own time constant, until
    `closes_s`, and from there back to the modal gap alike; staying where none is said. */
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Parting {
    pub begin_s: f64,
    pub toward_cm: f64,
    pub closes_s: Option<f64>,
}

/// The folds shut over a sound, `share` of the way to the speaker's own glottal stop as a gesture approaches its target: beginning to shut at `begin_s`, and to come apart again at `opens_s`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Shutting {
    pub begin_s: f64,
    pub opens_s: f64,
    pub share: f64,
}

/**
    What a body's voice does as its folds part and come back, at each of `pressures` (a factor on the rules' lung pressure):
    `arrives_s` how long after the breath begins to rise, as people's does at an utterance's beginning, it is there, its folds
    told each of `begun_st` (from their own rest pitch, `rest_st`, from 1 Hz) and waiting for it `waits_cm` beyond the modal gap, whence
    it comes soonest: slack folds are blown apart before they swing, and begin late; `quiet_cm` the
    gap its voice stops at in an [s] (beyond the modal one), its own [s]'s where it does at that, else the narrowest of `widths_cm`
    it does, and `stops_s` how long after the folds begin to part to it; `opened_s` how long after they begin to part to each of `widths_cm` (beyond the modal
    gap, the first none) it stops with the mouth open, in an [h], as long as the [h] where it did not, and `silent_cm` the
    narrowest of them at which it did; `back_s` how long after they begin to close from each, a plosive let go, it is back; `shuts_s` how long after they begin to shut it stops, and `opens_s` how long after they
    begin to come apart again it is back; `ends_s` how long after the breath is let go and they begin to part to a run's end it
    stops, and `closed_s` how long after they begin to part as a voiceless plosive's do for it to stop with the mouth shut `shut_s`, the breath not let go; `levels_db` how loud its vowel is (measures.rs `loudness`), so that a vowel asked to be
    so much louder is breathed so much harder; `hisses_cm` how far beyond the modal gap its folds stand in each hiss
    measured (languages/phones.json `hisses`), taking the share of the breath's pressure people's do, and in an [h], letting as much through;
    `sounds_st` at what pitch its vowel sounds with its folds told each of `pitches_st` (both from their own rest pitch). */
#[derive(Clone, Debug, Default, Deserialize, PartialEq, Serialize)]
#[serde(deny_unknown_fields)]
pub struct Returns {
    pub pressures: Vec<f64>,
    pub widths_cm: Vec<f64>,
    #[serde(skip)]
    pub rest_st: f64,
    pub begun_st: Vec<f64>,
    pub arrives_s: Vec<Vec<f64>>,
    pub waits_cm: Vec<Vec<f64>>,
    pub quiet_cm: Vec<f64>,
    pub stops_s: Vec<f64>,
    pub opened_s: Vec<Vec<f64>>,
    pub silent_cm: Vec<f64>,
    pub back_s: Vec<Vec<f64>>,
    pub shuts_s: Vec<f64>,
    pub opens_s: Vec<f64>,
    pub ends_s: Vec<f64>,
    pub shut_s: f64,
    pub closed_s: Vec<f64>,
    pub levels_db: Vec<f64>,
    pub hisses_cm: BTreeMap<String, Vec<f64>>,
    pub pitches_st: Vec<f64>,
    pub sounds_st: Vec<Vec<f64>>,
}

/// A body's returns at one lung pressure (`Returns::at`): its numbers there, `opened_s` and `back_s` for each of `widths_cm`.
#[derive(Clone, Debug, PartialEq)]
pub struct AtPressure {
    pub quiet_cm: f64,
    pub stops_s: f64,
    pub widths_cm: Vec<f64>,
    pub opened_s: Vec<f64>,
    pub silent_cm: f64,
    pub back_s: Vec<f64>,
    pub shuts_s: f64,
    pub opens_s: f64,
    pub ends_s: f64,
    pub shut_s: f64,
    pub closed_s: f64,
    pub hisses_cm: BTreeMap<String, f64>,
}

/**
    How a body's returns are read (voices/voice-returns.json `read`): the pressures, those its muscles were found at at its
    rest pitch (muscles.rs `Sought::breaths`: past the loudest its folds are blown apart); how well folds repeat their swing where there is a voice at
    all (`Sought::least_repeat`); the widths, and how it says each --
    a vowel, a consonant, a vowel, each so long (s), its breath led (s); for a hiss's gap, the widths it is said at and how
    long (s), its last quarter taken; how long its mouth is to have been shut as the voice of a last voiced plosive stops, about what four Americans' was (s; languages/timing.json `last_voiced_s`); the pitches a run is begun at, and how far beyond the modal gap its folds may wait for its voice (cm); and those told its folds, from their rest pitch (st), and
    how fast a vowel glides through them (st/s). */
#[derive(Clone, Debug, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct Reading {
    #[serde(skip)]
    pub pressures: Vec<f64>,
    #[serde(skip)]
    pub least_repeat: f64,
    pub widths_cm: Vec<f64>,
    pub lead_s: f64,
    pub vowel_s: f64,
    pub consonant_s: f64,
    pub hiss_widths_cm: Vec<f64>,
    pub hiss_s: f64,
    pub shut_s: f64,
    pub begun_st: Vec<f64>,
    pub waits_cm: Vec<f64>,
    pub pitches_st: Vec<f64>,
    pub glide_st_s: f64,
}

impl Reading {
    /// What is said at one lung pressure for what a voice does as its folds part, shut and come back, and how wide they part (cm beyond the modal gap): a plosive and an [h] at each width, an [s] at its own gap `hiss` and at each that is wider, a glottal stop.
    fn breaks(&self, pressure: f64, hiss: f64) -> impl Iterator<Item = (f64, &'static str, f64)> + '_ {
        let at = move |name: &'static str, widths: Vec<f64>| widths.into_iter().map(move |width| (pressure, name, width));
        let hissed = std::iter::once(hiss).chain(self.widths_cm.iter().copied().filter(|width| *width > hiss)).collect();
        at(PLOSIVE, self.widths_cm.clone()).chain(at(BREATH, self.widths_cm.clone())).chain(at(FRICATIVE, hissed)).chain(at(STOP, vec![0.0]))
    }
}

/// voices/voice-returns.json: how the returns are read, on which settings of the engine, and each speaker's.
#[derive(Clone, Debug, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct File {
    pub about: String,
    pub read: Reading,
    pub settings: Vec<String>,
    pub speakers: BTreeMap<String, Returns>,
}

impl File {
    pub fn path() -> String {
        format!("{}/voices/voice-returns.json", crate::home())
    }

    pub fn open() -> Result<File, String> {
        let path = File::path();
        let mut file: File = crate::read_json(&path)?;
        let sought = muscles::File::open()?.sought;
        (file.read.pressures, file.read.least_repeat) = (sought.breaths()?, sought.least_repeat);
        Ok(file)
    }

    /// The settings a voice speaks on: those asked, and where its folds are laid from their section, the section its returns were read on, where none is asked for.
    pub fn spoken_on(&self, asked: &[String]) -> Result<Vec<String>, String> {
        let folds = setup::masses_asked(asked)?;
        let laid = folds.sectioned && folds.plate && !folds.own_modes;
        let given = |s: &&String| laid && voice::asked(std::slice::from_ref(*s), SPOKEN_ON).is_some() && voice::asked(asked, SPOKEN_ON).is_none();
        Ok(asked.iter().chain(self.settings.iter().filter(given)).cloned().collect())
    }
}

/// Where `x` lies among `at`, which rise: the two beside it and the second's share; held at the ends.
fn beside(at: &[f64], x: f64) -> (usize, usize, f64) {
    let after = at.iter().position(|a| *a >= x).unwrap_or(at.len() - 1);
    let before = after.saturating_sub(1);
    let width = at[after] - at[before];
    (before, after, if width > 0.0 { ((x - at[before]) / width).clamp(0.0, 1.0) } else { 1.0 })
}

/// What `ys` are at `x` on the lines between those `xs`, rising, are read at; held at the ends.
pub(crate) fn along(xs: &[f64], ys: &[f64], x: f64) -> f64 {
    let (a, b, share) = beside(xs, x);
    ys[a] + share * (ys[b] - ys[a])
}

impl Returns {
    /// The returns of a body weighed from speakers (`blend::weights`), each number theirs weighed, whose folds rest at `rest_hz`; an error where one was not read.
    pub fn of(body: &[(String, f64)], rest_hz: f64) -> Result<Returns, String> {
        let file = File::open()?;
        let total: f64 = body.iter().map(|(_, w)| w).sum();
        let theirs: Vec<(f64, &Returns)> = body
            .iter()
            .filter(|(_, w)| *w > 0.0)
            .map(|(id, w)| file.speakers.get(id).map(|r| (w / total, r)).ok_or_else(|| format!("voices/voice-returns.json: {id}'s are not read (vtl-speech returns)")))
            .collect::<Result<_, _>>()?;
        let (_, first) = theirs.first().ok_or("a body of no speaker")?;
        let row = |of: &dyn Fn(&Returns) -> Vec<f64>| -> Vec<f64> { (0..of(first).len()).map(|i| theirs.iter().map(|(w, r)| w * of(r)[i]).sum()).collect() };
        Ok(Returns {
            pressures: first.pressures.clone(),
            widths_cm: first.widths_cm.clone(),
            rest_st: f0_st(rest_hz),
            begun_st: first.begun_st.clone(),
            arrives_s: (0..first.arrives_s.len()).map(|p| row(&|r| r.arrives_s[p].clone())).collect(),
            waits_cm: (0..first.waits_cm.len()).map(|p| row(&|r| r.waits_cm[p].clone())).collect(),
            quiet_cm: row(&|r| r.quiet_cm.clone()),
            stops_s: row(&|r| r.stops_s.clone()),
            opened_s: (0..first.opened_s.len()).map(|p| row(&|r| r.opened_s[p].clone())).collect(),
            silent_cm: row(&|r| r.silent_cm.clone()),
            back_s: (0..first.back_s.len()).map(|p| row(&|r| r.back_s[p].clone())).collect(),
            shuts_s: row(&|r| r.shuts_s.clone()),
            opens_s: row(&|r| r.opens_s.clone()),
            ends_s: row(&|r| r.ends_s.clone()),
            shut_s: first.shut_s,
            closed_s: row(&|r| r.closed_s.clone()),
            levels_db: row(&|r| r.levels_db.clone()),
            hisses_cm: first.hisses_cm.keys().map(|name| (name.clone(), row(&|r| r.hisses_cm[name].clone()))).collect(),
            pitches_st: first.pitches_st.clone(),
            sounds_st: (0..first.sounds_st.len()).map(|p| row(&|r| r.sounds_st[p].clone())).collect(),
        })
    }

    /// At one lung pressure, a factor on the rules': each number on the line between those read beside it.
    pub fn at(&self, pressure: f64) -> AtPressure {
        let (a, b, share) = beside(&self.pressures, pressure);
        let mixed = |x: f64, y: f64| x + share * (y - x);
        AtPressure {
            quiet_cm: mixed(self.quiet_cm[a], self.quiet_cm[b]),
            stops_s: mixed(self.stops_s[a], self.stops_s[b]),
            widths_cm: self.widths_cm.clone(),
            opened_s: self.opened_s[a].iter().zip(&self.opened_s[b]).map(|(x, y)| mixed(*x, *y)).collect(),
            silent_cm: mixed(self.silent_cm[a], self.silent_cm[b]),
            back_s: self.back_s[a].iter().zip(&self.back_s[b]).map(|(x, y)| mixed(*x, *y)).collect(),
            shuts_s: mixed(self.shuts_s[a], self.shuts_s[b]),
            opens_s: mixed(self.opens_s[a], self.opens_s[b]),
            ends_s: mixed(self.ends_s[a], self.ends_s[b]),
            shut_s: self.shut_s,
            closed_s: mixed(self.closed_s[a], self.closed_s[b]),
            hisses_cm: self.hisses_cm.iter().map(|(name, cm)| (name.clone(), mixed(cm[a], cm[b]))).collect(),
        }
    }

    /**
        The pitch to be told the body's folds for each it is to sound at: at each pressure read, by the line between the two
        that sounded beside it; beyond them, as far from it as at the last. */
    pub fn pitch_map(&self) -> PitchMap {
        let cents = |sounds: &[f64], st: f64| CENTS_ST * (along(sounds, &self.pitches_st, st) - st.clamp(sounds[0], sounds[sounds.len() - 1]));
        let dpa = |pressure: f64| rules24().lungs.pressure_dpa * pressure;
        PitchMap::of(self.pitches_st.iter().map(|&st| (f0_hz(self.rest_st + st), self.pressures.iter().zip(&self.sounds_st).map(|(&p, sounds)| (dpa(p), cents(sounds, st))).collect())).collect())
    }

    /// How long after its breath begins to rise a run's voice is there (s), at one lung pressure, where it is to sound at `st` (from 1 Hz), and how far beyond the modal gap its folds wait for it (cm).
    pub fn arrives(&self, pressure: f64, st: f64) -> (f64, f64) {
        let (a, b, share) = beside(&self.pressures, pressure);
        let at = |rows: &[Vec<f64>], p: usize| along(&self.begun_st, &rows[p], along(&self.sounds_st[p], &self.pitches_st, st - self.rest_st));
        let between = |rows: &[Vec<f64>]| at(rows, a) + share * (at(rows, b) - at(rows, a));
        (between(&self.arrives_s), between(&self.waits_cm))
    }

    /** The fricative gaps and the times back from them were measured
    at rest pitch, up to the last pressure in this body's table. Above
    that pressure, blend across one further interval. At the upper end
    of the pitch range use the opening from which a voiced hiss begins
    soonest, and allow a complete transition to return from a voiceless
    one. Keep the measured response inside the pressure table. */
    fn fricative(&self, pressure: f64, hz: f64) -> AtPressure {
        let mut at = self.at(pressure);
        let [.., p, high] = self.pressures[..] else { return at };
        let [.., from, to] = self.begun_st[..] else { return at };
        if pressure <= high || high <= p || to <= from || hz <= 0. { return at }
        let st = f0_st(hz);
        let command = along(self.sounds_st.last().unwrap(), &self.pitches_st, st - self.rest_st);
        let fraction = ((pressure - high) / (high - p)).min(1.) * ((command - from) / (to - from)).clamp(0., 1.);
        if fraction == 0. { return at }
        let (_, wait) = self.arrives(pressure, st);
        for (name, gap) in &mut at.hisses_cm {
            if hisses::voiceless(name) != name {
                *gap += fraction * (wait - *gap).min(0.);
            }
        }
        let transition = rules24().fricatives.transition_taus * TAU_S;
        for lead in &mut at.back_s {
            *lead += fraction * (transition - *lead).max(0.);
        }
        at
    }

    /// The longest its voice was read to take to arrive (s).
    pub fn latest_s(&self) -> f64 {
        self.arrives_s.iter().flatten().fold(0.0, |most, s| s.max(most))
    }

    /// The factor on the lung pressure `pressure` under which the body's vowel is `db` louder, as far as it was read: 1 for none, also where more breath makes it no louder.
    pub fn pressed(&self, pressure: f64, db: f64) -> f64 {
        let here_db = along(&self.pressures, &self.levels_db, pressure);
        let least = |level_db: f64| along(&self.levels_db, &self.pressures, level_db);
        least(here_db + db) / least(here_db)
    }

    /**
        The returns of a voice, read on the engine: it says [ata] with its folds parted to each width as the plosive is let
        go, [aha] with them parted so in the [h], [asa] with them parted to its own [s]'s and to each that is wider, and a vowel with them shut in its
        middle, at each pressure, at its folds' own rest pitch, and its voice is heard as a recorded speaker's is (measures.rs); each hiss's gap first
        (`hisses_read`), and how each pitch sounds (`glided`). */
    pub fn read(voice: &Voice, how: &Reading, work: &Work) -> Result<Returns, String> {
        let read = Returns {
            pressures: how.pressures.clone(),
            widths_cm: how.widths_cm.clone(),
            ends_s: Returns::ends(voice, how, work)?,
            hisses_cm: hisses_read(voice, how, work)?,
            pitches_st: how.pitches_st.clone(),
            sounds_st: work.each("sounds", &how.pressures, |&pressure| glided(voice, how, pressure))?,
            ..Returns::default()
        };
        read.begun(voice, how, work)?.broken(voice, how, work)
    }

    /// These returns with what the voice does as its folds part, shut and come back read again on the engine, at the widths and the pressures of `how`: the [s]'s gap is theirs.
    pub fn broken(self, voice: &Voice, how: &Reading, work: &Work) -> Result<Returns, String> {
        let hiss = self.hisses_cm.get(FRICATIVE).ok_or("no gap for [s] is measured (languages/phones.json `hisses`)")?;
        let asked: Vec<(f64, &str, f64)> = how.pressures.iter().zip(hiss).flat_map(|(&p, &hiss)| how.breaks(p, hiss)).collect();
        let said = work.each("breaks", &asked, |&(pressure, consonant, width)| Said::on(voice, how, pressure, consonant, width))?;
        let of = |pressure: f64, consonant: &str| -> Vec<(f64, &Said)> { asked.iter().zip(&said).filter(|(a, _)| a.0 == pressure && a.1 == consonant).map(|(a, s)| (a.2, s)).collect() };
        let needed = |x: Option<f64>, what: &str, (p, consonant, width): (f64, &str, f64)| x.ok_or_else(|| format!("the voice's returns: {what} (pressure x{p}, [{consonant}] parted {width} cm)"));
        let within = |s: &Said| s.stops_s.filter(|t| *t < how.consonant_s);
        let narrowest = |consonant: &str, p: f64| -> (f64, f64) {
            let each = of(p, consonant);
            let widest = each.last().map_or(0.0, |(width, _)| *width);
            each.iter().find_map(|(width, s)| Some((*width, within(s)?))).unwrap_or((widest, how.consonant_s))
        };
        let row = |read: &dyn Fn(f64) -> Result<f64, String>| -> Result<Vec<f64>, String> { how.pressures.iter().map(|&p| read(p)).collect() };
        let shut = |p: f64, what: &str, read: fn(&Said) -> Option<f64>| needed(of(p, STOP).first().and_then(|(_, s)| read(s)), what, (p, STOP, 0.0));
        let back = |p: f64| of(p, PLOSIVE).into_iter().map(|(width, s)| needed(s.back_s, "it is never back", (p, PLOSIVE, width))).collect::<Result<Vec<f64>, _>>().map(rising);
        Returns {
            quiet_cm: row(&|p| Ok(narrowest(FRICATIVE, p).0))?,
            stops_s: row(&|p| Ok(narrowest(FRICATIVE, p).1))?,
            shuts_s: row(&|p| shut(p, "it never stops", |s| s.stops_s))?,
            opens_s: row(&|p| shut(p, "it is never back", |s| s.back_s))?,
            silent_cm: row(&|p| Ok(narrowest(BREATH, p).0))?,
            opened_s: how.pressures.iter().map(|&p| falling(of(p, BREATH).into_iter().map(|(_, s)| within(s).unwrap_or(how.consonant_s)).collect())).collect(),
            back_s: how.pressures.iter().map(|&p| back(p)).collect::<Result<_, _>>()?,
            levels_db: rising(how.pressures.iter().filter_map(|&p| Some(of(p, PLOSIVE).first()?.1.level_db)).collect()),
            ..self
        }
        .closed(voice, how, work)
    }

    /// These returns with `arrives_s` and `waits_cm` read again on the engine at each pressure: a voiced hiss begun as a run is, its folds told each of `how.begun_st` and waiting at each of `how.waits_cm`, that taken which it comes soonest from; at a pitch it comes at later than any of people's (`Breath::voice_latest_s`), or not at all, as at the nearest it does.
    pub fn begun(self, voice: &Voice, how: &Reading, work: &Work) -> Result<Returns, String> {
        let asked: Vec<(f64, f64, f64)> = how.pressures.iter().flat_map(|&pressure| how.begun_st.iter().flat_map(move |&st| how.waits_cm.iter().map(move |&wait_cm| (pressure, st, wait_cm)))).collect();
        let took_s = work.each("arrives", &asked, |&(pressure, st, wait_cm)| arrived(voice, how, pressure, st, wait_cm))?;
        let latest_s = inventory().breath.voice_latest_s;
        let soonest = |took_s: &[Option<f64>]| took_s.iter().zip(&how.waits_cm).filter_map(|(s, &cm)| Some((s.filter(|s| *s <= latest_s)?, cm))).min_by(|x, y| x.0.total_cmp(&y.0));
        let started = |row: &[Option<(f64, f64)>]| -> Result<(Vec<f64>, Vec<f64>), String> {
            let nearest = |k: usize| (0..row.len()).filter(|&j| row[j].is_some()).min_by_key(|j| j.abs_diff(k)).and_then(|j| row[j]);
            (0..row.len()).map(|k| nearest(k).ok_or_else(|| "the voice's returns: it never arrives".to_string())).collect()
        };
        let begun: Vec<Option<(f64, f64)>> = took_s.chunks_exact(how.waits_cm.len()).map(soonest).collect();
        let (arrives_s, waits_cm) = begun.chunks_exact(how.begun_st.len()).map(started).collect::<Result<_, _>>()?;
        Ok(Returns { begun_st: how.begun_st.clone(), arrives_s, waits_cm, ..self })
    }

    /// `ends_s` alone, read on the engine at each pressure: a vowel ended as a run is.
    pub fn ends(voice: &Voice, how: &Reading, work: &Work) -> Result<Vec<f64>, String> {
        work.each("ends", &how.pressures, |&pressure| ended(voice, how, pressure))
    }

    /// These returns with `closed_s` read again on the engine at each pressure, its folds parted as far as `silent_cm` asks there.
    pub fn closed(self, voice: &Voice, how: &Reading, work: &Work) -> Result<Returns, String> {
        let asked: Vec<(f64, f64)> = how.pressures.iter().copied().zip(self.silent_cm.iter().copied()).collect();
        let closed_s = work.each("closed", &asked, |&(pressure, silent_cm)| closed(voice, how, pressure, silent_cm))?;
        Ok(Returns { shut_s: how.shut_s, closed_s, ..self })
    }
}

/**
    Each measured hiss's gap at each pressure (`Returns::hisses_cm`): at each place, its voiceless hiss said with the folds held
    at each width, and the width between them at which they take the share people's do. They and the passage are two
    narrows the same flow goes through, so the root of the pressure's ratio across the two is as the ratio of their areas,
    near a line in the width: it is what is read between. A sound the folds alone make is said so too, and its gap is where
    the measured flow for folds as long goes through them, as the root of the pressure is more or less. */
pub fn hisses_read(voice: &Voice, how: &Reading, work: &Work) -> Result<BTreeMap<String, Vec<f64>>, String> {
    let of = |share: f64| (1.0 / share - 1.0).max(0.0).sqrt();
    let measured: Vec<&str> = hisses::all().collect();
    let mut places: Vec<&str> = measured.iter().map(|name| hisses::voiceless(name)).chain(hisses::at_folds().map(|(name, _)| name)).collect();
    places.sort_unstable();
    places.dedup();
    let asked: Vec<(&str, f64, f64)> = places.iter().flat_map(|&place| how.pressures.iter().flat_map(move |&p| how.hiss_widths_cm.iter().map(move |&w| (place, p, w)))).collect();
    let taken = work.each("hisses", &asked, |&(place, pressure, width)| taken(voice, how, pressure, place, width))?;
    let widths = how.hiss_widths_cm.len();
    let gap = |place: &str, pressure: usize, read: &dyn Fn(&Taken) -> f64, sought: f64| -> Option<f64> {
        let from = (places.iter().position(|p| *p == place)? * how.pressures.len() + pressure) * widths;
        let (a, b, share) = beside(&rising(taken[from..from + widths].iter().map(read).collect()), sought);
        Some(how.hiss_widths_cm[a] + share * (how.hiss_widths_cm[b] - how.hiss_widths_cm[a]))
    };
    let length_cm = voice.speaker.glottis.statics[REST_LENGTH].x;
    let row = |name: &str, one: &dyn Fn(usize) -> Option<f64>| Some((name.to_string(), (0..how.pressures.len()).map(one).collect::<Option<Vec<f64>>>()?));
    let hissed = measured.iter().map(|name| row(name, &|p| gap(hisses::voiceless(name), p, &|t| of(t.share), of(hisses::across_folds(name)?))));
    let breathed = hisses::at_folds().map(|(name, flow)| row(name, &|p| gap(name, p, &|t| t.flow, flow * length_cm * how.pressures[p].sqrt())));
    hissed.chain(breathed).collect::<Option<_>>().ok_or_else(|| "the voice's returns: a hiss with no place".into())
}

/**
    At what pitch each of `how.pitches_st` told the folds sounds (st from their rest pitch) at one lung pressure: two
    vowels are said (`glides`), one gliding from their rest pitch down through all under it and one up through all over it,
    as a voice that is going reaches them; where its voice is not heard, as far from what was told as at the nearest where
    it is. */
fn glided(voice: &Voice, how: &Reading, pressure: f64) -> Result<Vec<f64>, String> {
    let told = &how.pitches_st;
    let rest = told.iter().position(|st| *st >= 0.0).unwrap_or(0);
    let down: Vec<f64> = told[..=rest].iter().rev().copied().collect();
    let (under, over) = (glides(voice, how, pressure, &down)?, glides(voice, how, pressure, &told[rest..])?);
    let off: Vec<(usize, f64)> = under.into_iter().rev().chain(over.into_iter().skip(1)).enumerate().filter_map(|(k, st)| st.map(|st| (k, st - told[k]))).collect();
    let nearest = |k: usize| off.iter().min_by_key(|(j, _)| j.abs_diff(k)).map(|(_, off)| told[k] + off);
    (0..told.len()).map(nearest).collect::<Option<Vec<f64>>>().map(rising).ok_or_else(|| "the voice's returns: a glide with no voice".into())
}

/// At what pitch each of `through` sounds (st from the folds' rest pitch), none where no voice is heard, in one vowel begun at the first of them and gliding evenly to the last: its pitch is heard as a recorded speaker's is about each one's time.
fn glides(voice: &Voice, how: &Reading, pressure: f64, through: &[f64]) -> Result<Vec<Option<f64>>, String> {
    let [first, .., last] = through else { return Ok(vec![None; through.len()]) };
    let half_s = HALF * (last - first).abs() / ((through.len() - 1) as f64 * how.glide_st_s);
    let long = Reading { vowel_s: how.vowel_s + TWO * half_s * through.len() as f64, ..how.clone() };
    let mut asked = Asked::on(voice, &long, pressure, None, (OPEN, how.consonant_s), 0.0, 0.0)?;
    let (rest, begins_s, rate) = (f0_st(voice.speaker.glottis.statics[REST_F0].x), asked.vowel_s + how.vowel_s, CURVE_SAMPLING_RATE as f64);
    for (i, hz) in asked.curves.glottis[FREQUENCY].iter_mut().enumerate() {
        let gone = ((i as f64 / rate - begins_s - half_s) / (TWO * half_s)).clamp(0.0, through.len() as f64 - 1.0);
        *hz = f0_hz(rest + first + (last - first) * gone / (through.len() - 1) as f64);
    }
    let (sound, _) = voice.sound(&asked.tract, &asked.score, &asked.curves, Trace::default());
    let times: Vec<f64> = (0..=through.len()).map(|k| begins_s + TWO * half_s * k as f64).collect();
    Ok(measures::pitches(&sound, AUDIO_SAMPLING_RATE_HZ as f64, &times)?.into_iter().map(|st| st.map(|st| st - rest)).collect())
}

/**
    How long after its breath begins to rise the voice of a run is there at one lung pressure (s), the run begun with a voiced
    hiss, its folds told `st` from their rest pitch and waiting `wait_cm` beyond the modal gap, so that it is there as soon after the hiss's beginning as people's
    (`Breath::voice_after_s`): what moves meanwhile sets the folds swinging, so it is read again as laid by what the last
    reading found, until the two agree; none where they do not, or it never is, the folds in the hiss's second half repeating
    themselves less well than any voice's: breath alone is as loud from its beginning, and was taken for one. A faint voice's
    own breath is as loud before it: it is there no sooner than its folds repeat themselves (`swings_from`). */
fn arrived(voice: &Voice, how: &Reading, pressure: f64, st: f64, wait_cm: f64) -> Result<Option<f64>, String> {
    let (after_s, mut led) = (inventory().breath.voice_after_s, how.clone());
    let told_hz = f0_hz(f0_st(voice.speaker.glottis.statics[REST_F0].x) + st);
    for _ in 0..ARRIVED_READ {
        let mut asked = Asked::on(voice, &led, pressure, Some((BUZZ, wait_cm)), (OPEN, how.vowel_s), 0.0, 0.0)?;
        asked.curves.glottis[FREQUENCY].fill(told_hz);
        let (sound, mut synth) = voice.sound(&asked.tract, &asked.score, &asked.curves, Trace::breath());
        let breath = synth.passive.as_mut().ok_or("the voice's returns: read on the passive core")?.trace.take_breath();
        let rate = f64::from(AUDIO_SAMPLING_RATE_HZ) * voice.steps() as f64;
        let from_s = rules24().start_end_pause_s;
        let flow = |from: f64| -> Vec<f64> {
            let at = |s: f64| ((s * rate) as usize).min(breath.len());
            breath[at(from)..at(asked.begin_s)].iter().map(|b| b.flow).collect()
        };
        if muscles::cycle(&flow(asked.begin_s - HALF * how.vowel_s), rate / told_hz).1 < how.least_repeat {
            return Ok(None);
        }
        let heard_s = measures::voice_begins(&sound, AUDIO_SAMPLING_RATE_HZ as f64, (from_s, asked.begin_s))?;
        let Some((heard_s, swings_s)) = heard_s.zip(swings_from(&flow(from_s), rate, told_hz, how.least_repeat)) else { return Ok(None) };
        let took_s = heard_s.max(swings_s);
        if (took_s - after_s - led.lead_s).abs() <= ARRIVED_WITHIN_S {
            return Ok(Some(took_s));
        }
        led.lead_s = took_s - after_s;
    }
    Ok(None)
}

/// How long into the folds' `flow` (`rate` of it a second) it first repeats itself as well as any voice's, over three cycles of its pitch (s); none where it never does.
fn swings_from(flow: &[f64], rate: f64, hz: f64, least_repeat: f64) -> Option<f64> {
    let look = (TRIPLE as f64 * rate / hz) as usize;
    let swings = |i: &usize| muscles::cycle(&flow[*i..*i + look], rate / hz).1 >= least_repeat;
    (0..flow.len().saturating_sub(look)).step_by((measures::BREAK_HOP_S * rate) as usize).find(swings).map(|i| i as f64 / rate)
}

/// The gap the folds part to behind a run's last voiced plosive (cm, the lower margin's): as at any run's end, and no less than a voiceless one's (`silent_cm`), since the mouth is opened on them with the breath still there.
fn behind_cm(glottis: &Glottis2025, silent_cm: f64) -> Result<f64, String> {
    Ok(breathes_cm(glottis)?.max(modal_cm(glottis)? + own_cm(glottis, "voiceless-plosive")?.max(silent_cm)))
}

/// How long after its folds begin to part so (`behind_cm`) a voiced one's voice stops at one lung pressure (s), its breath not let go, heard as a recorded speaker's last one is: read again as laid by what the last reading found, until its mouth has been shut `Reading::shut_s` as it stops. A voice that the breath held behind the mouth has stopped before they part takes none.
fn closed(voice: &Voice, how: &Reading, pressure: f64, silent_cm: f64) -> Result<f64, String> {
    let glottis = &voice.speaker.glottis;
    let laid = Asked::on(voice, how, pressure, None, (BARRED, how.vowel_s), 0.0, 0.0)?;
    let heard = [Heard::of(OPEN, 0, laid.vowel_s, laid.begin_s), Heard::of(BARRED, 0, laid.begin_s, laid.closes_s)];
    let (mut led_s, mut last_off_s) = (0.0, 0.0);
    for _ in 0..ARRIVED_READ {
        let mut curves = laid.curves.clone();
        lay(&[Parting { begin_s: laid.begin_s + how.shut_s - led_s, toward_cm: behind_cm(glottis, silent_cm)?, closes_s: None }], &mut curves, glottis)?;
        let (sound, _) = voice.sound(&laid.tract, &laid.score, &curves, Trace::default());
        let found = measures::breaks(&sound, AUDIO_SAMPLING_RATE_HZ as f64, &heard)?[1].and_then(|b| b.stops_s);
        let took_s = found.map(|s| (s - how.shut_s + led_s).max(0.0)).ok_or_else(|| format!("the voice's returns: it never ends behind a shut mouth (pressure x{pressure})"))?;
        let off_s = took_s - led_s;
        if off_s.abs() <= CLOSED_WITHIN_S {
            return Ok(took_s);
        }
        led_s += if off_s * last_off_s < 0.0 { HALF * off_s } else { off_s };
        last_off_s = off_s;
    }
    Ok(led_s)
}

/// How long after its breath is let go and its folds begin to part to a run's end (`breathes_cm`) a vowel stops at one lung pressure (s), heard as a recorded speaker's voice is before a pause.
fn ended(voice: &Voice, how: &Reading, pressure: f64) -> Result<f64, String> {
    let glottis = &voice.speaker.glottis;
    let mut asked = Asked::on(voice, how, pressure, None, (OPEN, how.vowel_s), 0.0, 0.0)?;
    let begin_s = asked.begin_s;
    lay(&[Parting { begin_s, toward_cm: breathes_cm(glottis)?, closes_s: None }], &mut asked.curves, glottis)?;
    press(&mut asked.curves, &|t| 1.0 - approached((t - begin_s) / rules24().lungs.offset_tau_s));
    let (sound, _) = voice.sound(&asked.tract, &asked.score, &asked.curves, Trace::default());
    let heard = [Heard::of(OPEN, 0, asked.vowel_s, begin_s), Heard::of("", 0, begin_s, asked.ends_s)];
    let found = measures::breaks(&sound, AUDIO_SAMPLING_RATE_HZ as f64, &heard)?;
    found[1].and_then(|b| b.stops_s).ok_or_else(|| format!("the voice's returns: it never ends (pressure x{pressure})"))
}

impl AtPressure {
    /// The folds' gap in a hiss or an [h] (cm beyond the modal one), none for a sound that is no measured one's like.
    fn hiss(&self, name: &str) -> Option<f64> {
        self.hisses_cm.get(hisses::taken_as(name)).copied()
    }

    /// How far apart the folds stand in the breathiest voice (cm beyond the modal gap): as in an [h] between vowels.
    pub fn breathy_cm(&self) -> f64 {
        self.hiss(BREATH).unwrap_or(0.0)
    }

    /// How far the folds of a creaky voice are pressed together, a share of the way to the glottal stop: so much of the way on which the voice stops as they shut.
    fn creaky(&self) -> f64 {
        inventory().phonation.creaky * approached(self.shuts_s / TAU_S)
    }

    /// On the line through `row`'s numbers, one for each of `widths_cm`, at `width_cm`.
    fn across(&self, row: &[f64], width_cm: f64) -> f64 {
        let (a, b, share) = beside(&self.widths_cm, width_cm);
        row[a] + share * (row[b] - row[a])
    }

    /// How long after the folds begin to close from `width_cm` the voice is back (s).
    fn back(&self, width_cm: f64) -> f64 {
        self.across(&self.back_s, width_cm)
    }

    /// How long after the folds begin to part to `width_cm` the voice stops (s): with the breath going freely through the mouth, as before a closure and in an [h], or in a hiss.
    fn stops(&self, freely: bool, width_cm: f64) -> f64 {
        if freely { self.across(&self.opened_s, width_cm) } else { self.stops_s }
    }

    /// How long after the folds begin to part behind a mouth that will have been shut `shut_s` as it does the voice stops (s): from what it takes with the mouth open until it shuts, toward `closed_s` as that is as long as it was read for.
    fn behind(&self, shut_s: f64) -> f64 {
        let open = self.stops(true, self.silent_cm);
        open + (shut_s / self.shut_s).clamp(0.0, 1.0) * (self.closed_s - open)
    }

    /// The shortest this body's voice can be gone (s): its folds parted as far as stops it, half of a gesture's way, and let come together at once.
    pub fn gone_s(&self) -> f64 {
        (HALF_WAY_TAUS * TAU_S + self.back(self.quiet_cm) - self.stops_s).max(0.0)
    }

    /// The width from which the voice is back after `seconds`: none under the shortest, the widest over the longest.
    fn width(&self, seconds: f64) -> f64 {
        let (a, b, share) = beside(&self.back_s, seconds);
        if seconds <= self.back_s[0] { 0.0 } else { self.widths_cm[a] + share * (self.widths_cm[b] - self.widths_cm[a]) }
    }
}

/// Numbers that fall nowhere: each no less than the one before, against the voice heard a period early or late.
fn rising(mut numbers: Vec<f64>) -> Vec<f64> {
    (1..numbers.len()).for_each(|i| numbers[i] = numbers[i].max(numbers[i - 1]));
    numbers
}

/// Numbers that rise nowhere, as `rising`'s fall nowhere.
fn falling(mut numbers: Vec<f64>) -> Vec<f64> {
    (1..numbers.len()).for_each(|i| numbers[i] = numbers[i].min(numbers[i - 1]));
    numbers
}

/// What one saying of a vowel, a consonant with the folds parted, and a vowel showed: two of `Returns`' times (s), none where it did not happen, a voice that never stopped back at once; and how loud the first vowel's second half was (dB).
#[derive(Deserialize, Serialize)]
struct Said {
    stops_s: Option<f64>,
    back_s: Option<f64>,
    level_db: f64,
}

/// A vowel, a consonant with the folds parted, or shut, and a vowel or none, laid on a voice: its tract, its score and curves, and when each begins and the last ends (s).
struct Asked {
    tract: VocalTract,
    score: GesturalScore,
    curves: Curves,
    vowel_s: f64,
    begin_s: f64,
    closes_s: f64,
    ends_s: f64,
}

impl Asked {
    /// The folds parted to `width_cm` beyond the modal gap as the consonant, so long (s), ends; or for a glottal stop shut from its beginning until it does. Where `first` names a sound, that is said in the first vowel's place, on a breath that rises as people's does, the folds waiting so far beyond the modal gap (cm) for its voice.
    fn on(voice: &Voice, how: &Reading, pressure: f64, first: Option<(&str, f64)>, (consonant, consonant_s): (&str, f64), width_cm: f64, after_s: f64) -> Result<Asked, String> {
        let mut tract = voice.speaker.tract.clone();
        let released = Breaks { onset_s: (consonant == PLOSIVE).then_some(0.0), ..Breaks::default() };
        let (first, waits_cm) = first.unzip();
        let begun = Breaks { arrives_s: Some(how.lead_s + inventory().breath.voice_after_s), waits_cm, ..Breaks::default() };
        let begins_s = rules24().start_end_pause_s;
        let segment = |name: &str, duration_s: f64| Segment { name: name.into(), duration_s, labels: if name == consonant { released.labels() } else if first == Some(name) { begun.labels() } else { Vec::new() } };
        let mut said = vec![segment("", begins_s + how.lead_s), segment(first.unwrap_or(OPEN), how.vowel_s), segment(consonant, consonant_s)];
        said.extend((after_s > 0.0).then(|| segment(OPEN, after_s)));
        let mut score = GesturalScore::new();
        let laying = Laying { breath_lead: Some(how.lead_s), breath_hold: Some(0.0), rising: first.is_some(), standing: true, parted: true, ..Laying::default() };
        let laid = score.from_segments_with(&said, &mut tract, &mut |_, _| {}, &laying);
        score.seq[LUNG_PRESSURE].gestures.iter_mut().for_each(|g| (g.d_val, g.slope) = (g.d_val * pressure, g.slope * pressure));
        score.seq[F0].gestures = vec![Gesture { duration_s: score.duration_s(), d_val: f0_st(voice.speaker.glottis.statics[REST_F0].x), slope: 0.0, s_val: String::new(), tau_s: TAU_S, neutral: false }];
        let mut curves = voice.curves(&tract, &score);
        lay(&begun_by(&laid, &voice.speaker.glottis)?, &mut curves, &voice.speaker.glottis)?;
        let vowel_s = begins_s + how.lead_s;
        let begin_s = vowel_s + how.vowel_s;
        let closes_s = begin_s + consonant_s;
        if consonant == STOP {
            shut(&[Shutting { begin_s, opens_s: closes_s, share: 1.0 }], &mut curves, &voice.speaker.glottis)?;
        } else {
            let modal = modal_cm(&voice.speaker.glottis)?;
            let parting = Parting { begin_s, toward_cm: modal + width_cm / approached(consonant_s / TAU_S), closes_s: Some(closes_s) };
            lay(&[parting], &mut curves, &voice.speaker.glottis)?;
        }
        let hissed = hisses::measured(consonant).is_some_and(|name| name == hisses::voiceless(name));
        let voiceless = (consonant == PLOSIVE || hissed).then(|| Stretch { stops_s: begin_s, back_s: Some(closes_s), onset_s: Some(0.0), hisses: vec![consonant.into()], shuts: consonant == PLOSIVE, ..Stretch::default() });
        let tense = tensions(&Laid { stretches: voiceless.into_iter().collect(), ..Laid::default() }, &curves);
        curves.tract.push(tense);
        Ok(Asked { tract, score, curves, vowel_s, begin_s, closes_s, ends_s: closes_s + after_s })
    }
}

impl Said {
    fn on(voice: &Voice, how: &Reading, pressure: f64, consonant: &str, width_cm: f64) -> Result<Said, String> {
        let asked = Asked::on(voice, how, pressure, None, (consonant, how.consonant_s), width_cm, how.vowel_s)?;
        let (sound, _) = voice.sound(&asked.tract, &asked.score, &asked.curves, Trace::default());
        let heard = [Heard::of(OPEN, 0, asked.vowel_s, asked.begin_s), Heard::of(consonant, 0, asked.begin_s, asked.closes_s), Heard::of(OPEN, 0, asked.closes_s, asked.ends_s)];
        let rate = AUDIO_SAMPLING_RATE_HZ as f64;
        let found = measures::breaks(&sound, rate, &heard)?[1].ok_or("the voice's returns: no consonant heard")?;
        let level_db = measures::loudness(&sound, rate, (asked.vowel_s + HALF * how.vowel_s, asked.begin_s))?;
        Ok(Said { level_db, stops_s: found.stops_s, back_s: found.starts_s.map(|s| (s - how.consonant_s).max(0.0)) })
    }
}

/// What the breath did at the folds as a hiss was said: the share of its pressure they took, and its flow (cm3/s).
#[derive(Deserialize, Serialize)]
struct Taken {
    share: f64,
    flow: f64,
}

/// What the breath does at the folds over the last quarter of a hiss said with them parted `width_cm` beyond the modal gap.
fn taken(voice: &Voice, how: &Reading, pressure: f64, hiss: &str, width_cm: f64) -> Result<Taken, String> {
    let asked = Asked::on(voice, how, pressure, None, (hiss, how.hiss_s), width_cm, 0.0)?;
    let (_, mut synth) = voice.sound(&asked.tract, &asked.score, &asked.curves, Trace::breath());
    let breath = synth.passive.as_mut().ok_or("the voice's returns: read on the passive core")?.trace.take_breath();
    let rate = AUDIO_SAMPLING_RATE_HZ as f64 * voice.steps() as f64;
    let at = |s: f64| ((s * rate) as usize).min(breath.len());
    let some = &breath[at(asked.closes_s - QUARTER * how.hiss_s)..at(asked.closes_s)];
    let (under, over, flow) = some.iter().fold((0.0, 0.0, 0.0), |(under, over, flow), b| (under + b.under, over + b.over, flow + b.flow));
    if under > 0.0 { Ok(Taken { share: (under - over) / under, flow: flow / some.len() as f64 }) } else { Err("the voice's returns: no breath under the folds".into()) }
}

/// The speaker's modal gap at the vocal processes (cm, the lower margin's).
fn modal_cm(glottis: &Glottis2025) -> Result<f64, String> {
    glottis.shape("modal").map(|m| m[LOWER_END_X]).ok_or_else(|| "a glottis with no modal shape".into())
}

/// How far beyond the modal gap one of the speaker's own shapes parts the folds (cm).
fn own_cm(glottis: &Glottis2025, shape: &str) -> Result<f64, String> {
    let own = glottis.shape(shape).ok_or_else(|| format!("a glottis with no shape \"{shape}\""))?;
    Ok(own[LOWER_END_X] - modal_cm(glottis)?)
}

/// The gap at the vocal processes the folds part to at a run's end (cm, the lower margin's): where their glottis, a triangle from it and the chink behind, has BREATH_OPENS_TIMES its modal area.
fn breathes_cm(glottis: &Glottis2025) -> Result<f64, String> {
    let chink_cm = glottis.shape("modal").map(|m| m[CHINK_AREA]).ok_or("a glottis with no modal shape")? / glottis.statics[REST_LENGTH].x;
    Ok(BREATH_OPENS_TIMES * (modal_cm(glottis)? + chink_cm) - chink_cm)
}

/** The body as it stands when nothing is said: from when a run's voice or its last breath is gone until the next one's
breath begins, and before the first. The folds part as far at the vocal processes as was measured of people breathing, and
the rest of the measured area lies behind them. The mouth goes to its `unspoken` postures, at rest before the first run and
after the last and to its language's between two, and is back where the rules have it as the breath to speak begins; in a
silence too short to go there and back unhurried it goes as far as it can. The soft palate comes down with it: between
phrases people breathe in through nose and mouth together (R. A. Lester & J. D. Hoit 2014, J. Speech Lang. Hear. Res. 57(3),
734-742, doi:10.1044/1092-4388(2013/13-0096)). */
fn breathe(laid: &Laid, curves: &mut Curves, glottis: &Glottis2025, unspoken: Option<&Unspoken>) -> Result<(), String> {
    let mut free_s = None;
    let ends = laid.runs.iter().map(|run| (Some(run.breath_s), run.fades_s)).chain([(None, f64::INFINITY)]);
    for (until_s, next_s) in ends {
        let from_s = std::mem::replace(&mut free_s, Some(next_s));
        let posture = unspoken.map(|u| if from_s.is_some() && until_s.is_some() { &u.pause } else { &u.rest });
        aired(curves, glottis, posture, (from_s, until_s))?;
    }
    Ok(())
}

/// How far the folds stand apart to breathe, as was measured of people (GLOTTIS_BREATHING): each of their controls that opens them, and what it is then, both margins (cm) and the area behind the vocal processes (cm2).
pub(crate) fn breathing(glottis: &Glottis2025) -> Result<[(usize, f64); TRIPLE], String> {
    let [between_cm, whole_cm2] = GLOTTIS_BREATHING;
    let apart_cm = HALF * between_cm;
    let behind_cm2 = whole_cm2 - apart_cm * glottis.statics[REST_LENGTH].x;
    let upper = glottis.shape("modal").ok_or("a glottis with no modal shape")?[UPPER_END_X] - modal_cm(glottis)?;
    Ok([(LOWER_END_X, apart_cm), (UPPER_END_X, apart_cm + upper), (CHINK_AREA, behind_cm2)])
}

/// The folds and the mouth opened to breathe between two times (s; none, before the curves' beginning or past their end), the mouth to `posture`.
pub(crate) fn aired(curves: &mut Curves, glottis: &Glottis2025, posture: Option<&[f64; NUM_PARAMS]>, (from_s, until_s): (Option<f64>, Option<f64>)) -> Result<(), String> {
    for (c, wide) in breathing(glottis)? {
        toward(&mut curves.glottis[c], |x| wide.max(x), (from_s, until_s), (TAU_S, 1.0));
    }
    let share = from_s.zip(until_s).map_or(1.0, |(from, until)| ((until - from) / (PAIR as f64 * UNHURRIED_S)).clamp(0.0, 1.0));
    let there_s = share * UNHURRIED_S;
    for (curve, &goal) in curves.tract.iter_mut().zip(posture.into_iter().flatten()).filter(|_| share > 0.0) {
        toward(curve, |_| goal, (from_s, until_s.map(|s| s - there_s)), (there_s / CLOSED_TAUS, share));
    }
    Ok(())
}

/// A curve drawn a share of the way to `goal` and back between two times (s; none, before its beginning or past its end), at `tau_s` either way.
fn toward(curve: &mut [f64], goal: impl Fn(f64) -> f64, (from_s, until_s): (Option<f64>, Option<f64>), (tau_s, most): (f64, f64)) {
    let rate = CURVE_SAMPLING_RATE as f64;
    let from_s = from_s.unwrap_or(-CLOSED_TAUS * tau_s);
    let back_s = until_s.map(|s| s.max(from_s));
    let last = back_s.map_or(f64::INFINITY, |s| (s + CLOSED_TAUS * tau_s) * rate) as usize;
    for (i, x) in curve.iter_mut().enumerate().take(last).skip((from_s * rate).max(0.0) as usize) {
        let t = i as f64 / rate;
        let share = approached((t - from_s) / tau_s) - back_s.map_or(0.0, |s| approached((t - s) / tau_s));
        *x += most * share.max(0.0) * (goal(*x) - *x);
    }
}

/// The folds as a score's runs begin: apart as they are to breathe in until the first's breath begins, and coming together from then on; and each run's wait for its voice from its breath's beginning (`Run::waits`).
fn begun_by(laid: &Laid, glottis: &Glottis2025) -> Result<Vec<Parting>, String> {
    let (modal, breathes) = (modal_cm(glottis)?, breathes_cm(glottis)?);
    let coming = laid.runs.first().map(|run| Parting { begin_s: -CLOSED_TAUS * TAU_S, toward_cm: breathes, closes_s: Some(run.breath_s) });
    let waits = |run: &Run| run.waits.map(|(cm, until_s)| Parting { begin_s: run.breath_s, toward_cm: modal + cm, closes_s: Some(until_s) });
    Ok(coming.into_iter().chain(laid.runs.iter().filter_map(waits)).collect())
}

/**
    One stretch's parting: begun as `begins` has it for its width, and the voice back at `back_s`, from the width that takes
    its plosive's onset `onset_s` to come back from, no less than its own `least`, or the widest the larynx reaches in the
    time between. */
fn parted(begins: &dyn Fn(f64) -> f64, (back_s, onset_s): (f64, Option<f64>), returns: &AtPressure, least: f64, (modal, most): (f64, f64)) -> Parting {
    let closes = |width: f64| back_s - returns.back(width);
    let there = |width: f64| approached((closes(width) - begins(width)) / TAU_S);
    let mut width = onset_s.map_or(0.0, |s| returns.width(s)).max(least).min(most);
    if width > most * there(width) {
        let mut least = 0.0;
        for _ in 0..HALVINGS {
            let middle = HALF * (least + width);
            *(if middle > most * there(middle) { &mut width } else { &mut least }) = middle;
        }
        width = least;
    }
    let (begin_s, reached) = (begins(width), there(width));
    Parting { begin_s, toward_cm: modal + if reached > 0.0 { width / reached } else { 0.0 }, closes_s: Some(closes(width).max(begin_s)) }
}

/**
    A hiss's parting with a voice in it: to its width `cm` and back, half the way at its beginning and at its end as the rules' gestures are, or as wide as the larynx goes; where it begins a run, no
    sooner than its voice is there, and the wider aimed the less time that leaves it: four Americans begin a sentence's first [z] with its voice, 60 to 100 ms before the vowel, and its hiss grows under it. */
fn breathed(hiss: &Breathy, cm: f64, (modal, most): (f64, f64)) -> Parting {
    let half = HALF * rules24().fricatives.transition_taus * TAU_S;
    let (begins_s, closes_s) = (hiss.begin_s - half, hiss.end_s - half);
    let begin_s = hiss.voice_s.map_or(begins_s, |voice_s| begins_s.max(voice_s)).min(closes_s);
    let reached = approached((closes_s - begin_s) / TAU_S);
    Parting { begin_s, toward_cm: modal + if reached > 0.0 { (cm / reached).min(most) } else { 0.0 }, closes_s: Some(closes_s) }
}

/// The folds' partings on a score, from what the rules laid of it and the body's returns under the breath's pressure at each time (`Returns::at`).
pub fn partings(laid: &Laid, returns: &dyn Fn(f64) -> AtPressure, glottis: &Glottis2025) -> Result<Vec<Parting>, String> {
    planned(laid, returns, returns, glottis, 1.)
}

fn planned(laid: &Laid, returns: &dyn Fn(f64) -> AtPressure, fricative: &dyn Fn(f64) -> AtPressure, glottis: &Glottis2025, voiced_gap: f64) -> Result<Vec<Parting>, String> {
    let (modal, widest) = (modal_cm(glottis)?, glottis.control[LOWER_END_X].max);
    let plosive = own_cm(glottis, "voiceless-plosive")?;
    let least = |stretch: &Stretch, at: &AtPressure| {
        let silent = if stretch.begins_freely() { at.silent_cm } else { at.quiet_cm };
        stretch.hisses.iter().filter_map(|name| at.hiss(hisses::voiceless(name)).or(at.hiss(FRICATIVE))).fold(plosive.max(silent), f64::max)
    };
    let together = |k: usize| laid.runs.get(k + 1).map(|next: &Run| next.breath_s.max(laid.runs[k].fades_s));
    let begins = |stops_s: f64, freely: bool, width: f64| stops_s - returns(stops_s).stops(freely, width);
    let breathes = breathes_cm(glottis)?;
    let breathing = laid.runs.iter().enumerate().map(|(k, run)| {
        let at = returns(run.fades_s);
        let (begin_s, toward_cm) = match run.shut_s {
            Some(shut_s) => (run.fades_s - at.behind(shut_s), behind_cm(glottis, at.silent_cm)?),
            None if run.let_go_s < run.fades_s => (run.let_go_s, breathes),
            None => (begins(run.fades_s, false, widest - modal), widest),
        };
        Ok(Parting { begin_s, toward_cm, closes_s: together(k) })
    });
    let breathing: Vec<Parting> = breathing.collect::<Result<_, String>>()?;
    let voiceless = laid.stretches.iter().map(|s| match s.back_s {
        Some(back_s) => {
            let at = if !s.begins_freely() && !s.hisses.is_empty() && s.onset_s.is_none() { fricative(back_s) } else { returns(back_s) };
            parted(&|width| begins(s.stops_s, s.begins_freely(), width), (back_s, s.onset_s), &at, least(s, &at), (modal, widest - modal))
        }
        None => {
            let at = returns(s.stops_s);
            let width = s.onset_s.map_or(0.0, |lasts_s| at.width(lasts_s)).max(least(s, &at)).min(widest - modal);
            Parting { begin_s: begins(s.stops_s, s.begins_freely(), width), toward_cm: modal + width, closes_s: laid.run_at(s.stops_s).and_then(together) }
        }
    });
    let breathy = laid.breathy.iter().filter_map(|b| {
        let cm = fricative(HALF * (b.begin_s + b.end_s)).hiss(&b.name)?;
        let oral = crate::inventory::manner(&b.name) == Some(crate::inventory::Manner::Fricative);
        Some(breathed(b, if oral { voiced_gap * cm } else { cm }, (modal, widest - modal)))
    });
    Ok(voiceless.chain(breathy).chain(breathing).chain(begun_by(laid, glottis)?).collect())
}

/**
    The folds' shuttings on a score, as `partings`: begun so long before the voice is to stop as this body's takes to, and
    let go so long before it is to be back as it takes to be; and their pressings together for what is creaky, half the way
    there as it begins and back as it ends. */
pub fn shuttings(laid: &Laid, returns: &dyn Fn(f64) -> AtPressure) -> Vec<Shutting> {
    let shutting = |s: &Shut| {
        let begin_s = s.stops_s - returns(s.stops_s).shuts_s;
        Shutting { begin_s, opens_s: (s.back_s - returns(s.back_s).opens_s).max(begin_s), share: 1.0 }
    };
    let half_s = HALF_WAY_TAUS * TAU_S;
    let pressing = |&(begin_s, end_s): &(f64, f64)| Shutting { begin_s: begin_s - half_s, opens_s: end_s - half_s, share: returns(begin_s).creaky() };
    laid.shut.iter().map(shutting).chain(laid.creaky.iter().map(pressing)).collect()
}

/**
    What a body does for a score's sounds laid on its curves, spoken or sung, read from a document or played live: its folds
    parted for what has no voice and for the breath, and shut where the rules shut them, as its `table` of returns says under
    the breath's `pressure` at each time and at the pitch there; and its walls tensed for what shuts or narrows the mouth
    without voice (v24::tissue), a row after the tract's own. `voiced_gap` is the share kept of a voiced fricative's parting.
    `unspoken` is how its mouth stands when nothing is said. `posture` is laid once the folds are parted, before they are shut. */
pub(crate) fn lay_folds(laid: &Laid, table: &Returns, pressure: &dyn Fn(f64) -> f64, curves: &mut Curves, (glottis, unspoken): (&Glottis2025, Option<&Unspoken>), voiced_gap: f64, posture: impl FnOnce(&mut Curves)) -> Result<(), String> {
    let hz = &curves.glottis[FREQUENCY];
    let returns = |s: f64| table.at(pressure(s));
    let fricative = |s: f64| {
        let k = (s * CURVE_SAMPLING_RATE as f64).round() as usize;
        table.fricative(pressure(s), hz.get(k).or(hz.last()).copied().unwrap_or_default())
    };
    let partings = planned(laid, &returns, &fricative, glottis, voiced_gap)?;
    lay(&partings, curves, glottis)?;
    breathe(laid, curves, glottis, unspoken)?;
    posture(curves);
    shut(&shuttings(laid, &returns), curves, glottis)?;
    curves.tract.push(tensions(laid, curves));
    Ok(())
}

/**
    The curves given these shuttings: whatever the speaker's glottal stop has other than its modal glottis goes to it, or
    so much of the way, and back, from what was laid, as the tiers' own courses do: one let go on its way goes on as it was going, and turns. */
pub fn shut(shuttings: &[Shutting], curves: &mut Curves, glottis: &Glottis2025) -> Result<(), String> {
    let shape = |name: &str| glottis.shape(name).ok_or_else(|| format!("a glottis with no shape \"{name}\""));
    let (modal, stop) = (shape("modal")?, shape("stop")?);
    let rate = CURVE_SAMPLING_RATE as f64;
    for s in shuttings {
        let share = |t: f64| s.share * (approached((t - s.begin_s) / TAU_S) - approached((t - s.opens_s) / TAU_S));
        let (from, until) = ((s.begin_s * rate).max(0.0) as usize, ((s.opens_s + CLOSED_TAUS * TAU_S) * rate) as usize);
        for c in (FIRST_SHAPE_PARAM..NUM_CONTROL_PARAMS).filter(|&c| modal[c] != stop[c]) {
            for (i, x) in curves.glottis[c].iter_mut().enumerate().take(until).skip(from) {
                *x += share(i as f64 / rate) * (stop[c] - *x);
            }
        }
    }
    Ok(())
}

/// The curves' lung pressure times `pressed` at each time (s).
pub fn press(curves: &mut Curves, pressed: &dyn Fn(f64) -> f64) {
    let rate = CURVE_SAMPLING_RATE as f64;
    curves.glottis[PRESSURE].iter_mut().enumerate().for_each(|(i, p)| *p *= pressed(i as f64 / rate));
}

/// The folds' two margins rested so much further apart at each time (cm).
pub fn rest(curves: &mut Curves, apart: &dyn Fn(f64) -> f64) {
    rest_at_note(curves, |s, _, _| apart(s));
}

/// Apply the same displacement at both margins, read once at the time, pitch and register of each frame.
pub(crate) fn rest_at_note(curves: &mut Curves, apart: impl Fn(f64, f64, f64) -> f64) {
    let rate = CURVE_SAMPLING_RATE as f64;
    let controls = &mut curves.glottis;
    for i in 0..controls[LOWER_END_X].len() {
        let cm = apart(i as f64 / rate, controls[FREQUENCY][i], controls[REGISTER][i]);
        for k in [LOWER_END_X, UPPER_END_X] { controls[k][i] += cm; }
    }
}

/// The curves given these partings: each margin no nearer than a parting's course.
pub fn lay(partings: &[Parting], curves: &mut Curves, glottis: &Glottis2025) -> Result<(), String> {
    let modal = modal_cm(glottis)?;
    let upper = glottis.shape("modal").map_or(0.0, |m| m[UPPER_END_X] - modal);
    let rate = CURVE_SAMPLING_RATE as f64;
    let n = curves.glottis[LOWER_END_X].len();
    for p in partings {
        let toward = |t: f64| (p.toward_cm - modal) * approached((t - p.begin_s) / TAU_S);
        let gap = |t: f64| match p.closes_s {
            Some(closes) if t > closes => toward(closes) * (1.0 - approached((t - closes) / TAU_S)),
            _ => toward(t),
        };
        let until = p.closes_s.map_or(n, |closes| ((closes + CLOSED_TAUS * TAU_S) * rate) as usize);
        for i in (p.begin_s * rate).max(0.0) as usize..until.min(n) {
            let own = modal + gap(i as f64 / rate);
            for (c, own) in [(LOWER_END_X, own), (UPPER_END_X, own + upper)] {
                curves.glottis[c][i] = curves.glottis[c][i].max(own);
            }
        }
    }
    Ok(())
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;
    use crate::v24::segments::Stretch;
    use crate::v24::setup;
    use crate::v24::speaker::Speaker;
    use crate::v24::synth::Synthesizer;
    use crate::v24::tds::TdsModel;
    use crate::v24::tract::{TCX, VO};

    #[test]
    fn both_margins_take_the_same_note_opening_with_the_pressure_untouched() {
        let mut curves = Curves { tract: Vec::new(), glottis: vec![vec![0.0; 2]; NUM_CONTROL_PARAMS] };
        curves.glottis[FREQUENCY] = vec![100.0, 200.0];
        curves.glottis[REGISTER] = vec![0.0, 0.5];
        curves.glottis[PRESSURE] = vec![6000.0, 4000.0];
        curves.glottis[LOWER_END_X].fill(0.02);
        let mut expected = curves.clone();
        expected.glottis[LOWER_END_X][1] += 0.005;
        expected.glottis[UPPER_END_X][1] += 0.005;
        rest_at_note(&mut curves, |s, pitch, register| {
            if s == 0.0 { return 0.0 }
            assert_eq!((pitch, register), (200.0, 0.5));
            0.005
        });
        assert_eq!(curves.glottis, expected.glottis);
    }

    /// JD2 with the glottis its folds moved by the air are laid on, where the file is on this machine.
    pub(crate) fn jd2() -> Option<Speaker> {
        speaker("JD2")
    }

    /// A speaker so.
    pub(crate) fn speaker(who: &str) -> Option<Speaker> {
        let file = crate::blend::Voices::read(&crate::blend::voices_file()).unwrap().file(&crate::blend::synthesis_home(), who).unwrap();
        if !std::path::Path::new(&file).exists() {
            eprintln!("skipped: {who}'s file is not on this machine");
            return None;
        }
        let mut speaker = Speaker::read(&file).unwrap_or_else(|e| panic!("{e}"));
        speaker.triangular.as_ref().unwrap_or_else(|| panic!("{who}'s triangular glottis")).lay_on(&mut speaker.glottis);
        Some(speaker)
    }

    /// Returns a tenth of a second per half millimetre, a fiftieth to stop, and a vowel 9 dB louder for twice the breath.
    fn returns() -> Returns {
        Returns { pressures: vec![0.5, 1.0], widths_cm: vec![0.0, 0.05, 0.25], rest_st: f0_st(110.0), begun_st: vec![-5.0, 5.0], arrives_s: vec![vec![0.3, 0.2], vec![0.2, 0.1]], waits_cm: vec![vec![0.0, 0.02], vec![0.0, 0.03]], quiet_cm: vec![0.16, 0.15], stops_s: vec![0.04, 0.02], opened_s: vec![vec![0.1, 0.06, 0.05], vec![0.1, 0.05, 0.03]], silent_cm: vec![0.05, 0.05], back_s: vec![vec![0.04, 0.1, 0.14], vec![0.02, 0.05, 0.07]], shuts_s: vec![0.05, 0.04], opens_s: vec![0.06, 0.045], ends_s: vec![0.09, 0.11], shut_s: 0.06, closed_s: vec![0.05, 0.04], levels_db: vec![-30.0, -21.0], hisses_cm: [("s", 0.15), ("z", 0.05), ("f", 0.25), ("h", 0.09)].map(|(name, cm)| (name.to_string(), vec![cm + 0.01, cm])).into(), pitches_st: vec![-10.0, 0.0, 10.0], sounds_st: vec![vec![-5.0, 1.0, 9.0], vec![-5.0, 0.0, 9.0]] }
    }

    /** A voice under its own breath's hiss is there once its folds repeat themselves, not as soon as the breath flows; hiss alone never is. */
    #[test]
    fn a_voice_is_there_once_its_folds_repeat_themselves() {
        const RATE: f64 = 48_000.0;
        const HZ: f64 = 110.0;
        const SWINGS_S: f64 = 0.1;
        let mut noise = crate::rng::Mt19937::new(1);
        let mut flow = |swing: f64| -> Vec<f64> {
            (0..(TWO * SWINGS_S * RATE) as usize).map(|i| i as f64 / RATE).map(|t| 100.0 + noise.normal(3.0) + if t > SWINGS_S { swing * (std::f64::consts::TAU * HZ * t).sin() } else { 0.0 }).collect()
        };
        let there = swings_from(&flow(30.0), RATE, HZ, 0.8).unwrap();
        assert!((there - SWINGS_S).abs() < 1.0 / HZ, "there {there} s in");
        assert_eq!(swings_from(&flow(0.0), RATE, HZ, 0.8), None);
    }

    /** A pitch is told so that it sounds as wanted: at each pitch read by the line between those that sounded beside it, beyond them as far off as the last. */
    #[test]
    fn a_pitch_is_told_as_it_is_to_sound() {
        let (map, full) = (returns().pitch_map(), rules24().lungs.pressure_dpa);
        let cents = |st: f64, pressure: f64| map.cents(110.0 * (st / 12.0).exp2(), pressure * full, 0.0, Default::default());
        for (st, pressure, told) in [(0.0, 1.0, 0.0), (10.0, 1.0, 11.0), (-10.0, 1.0, -15.0), (-10.0, 0.5, -15.0), (0.0, 0.5, -10.0 / 6.0), (30.0, 1.0, 31.0), (10.0, 4.0, 11.0)] {
            assert!((cents(st, pressure) - 100.0 * (told - st)).abs() < 1e-6, "{st} at {pressure}: {}", cents(st, pressure));
        }
    }

    /** Half of the way after 4.67 of its time constants, as the fifth-order approach has it. */
    #[test]
    fn a_gesture_approaches_its_target_as_the_tiers_curves_do() {
        assert_eq!((approached(0.0), approached(-1.0)), (0.0, 0.0));
        assert!((approached(4.67) - 0.5).abs() < 2e-3, "{}", approached(4.67));
        assert!(approached(CLOSED_TAUS) > 0.999 && approached(2.0) < approached(3.0));
    }

    /** Between two pressures and two widths each number lies on the line; beyond the last it stays. */
    #[test]
    fn returns_lie_between_those_read() {
        let r = returns().at(0.75);
        assert!((r.stops_s - 0.03).abs() < 1e-12);
        assert!((r.back(0.05) - 0.075).abs() < 1e-12 && (r.back(0.025) - 0.0525).abs() < 1e-12 && (r.back(9.0) - 0.105).abs() < 1e-12);
        assert!((r.width(0.0525) - 0.025).abs() < 1e-12 && r.width(0.001) == 0.0 && (r.width(9.0) - 0.25).abs() < 1e-12);
        assert!((returns().at(1.0).gone_s() - HALF_WAY_TAUS * TAU_S - 0.04).abs() < 1e-12);
        assert_eq!(returns().at(7.0).stops_s, 0.02);
        let wider = Returns { silent_cm: vec![0.05, 0.25], quiet_cm: vec![0.1, 0.2], ..returns() };
        assert!((wider.at(0.75).silent_cm - 0.15).abs() < 1e-12 && (wider.at(0.75).quiet_cm - 0.15).abs() < 1e-12);
    }

    /** A voice arrives as late as was read at the pitch its folds are told, so that they sound the one asked, and they wait for it as far apart: later the lower it is and the softer the breath; beyond what was read, as at the last. */
    #[test]
    fn a_voice_arrives_by_its_pitch_and_its_breath() {
        for (pressure, st, arrives_s, waits_cm) in [(1.0, 0.0, 0.15, 0.015), (1.0, 4.5, 0.1, 0.03), (1.0, -2.5, 0.2, 0.0), (1.0, -30.0, 0.2, 0.0), (0.5, 5.0, 0.2, 0.02), (0.75, 0.0, (0.15 + 0.8 / 3.0) / 2.0, (0.015 + 0.02 / 3.0) / 2.0), (9.0, 0.0, 0.15, 0.015)] {
            let (read_s, read_cm) = returns().arrives(pressure, f0_st(110.0) + st);
            assert!((read_s - arrives_s).abs() < 1e-12 && (read_cm - waits_cm).abs() < 1e-12, "{st} at {pressure}: {read_s} from {read_cm}");
        }
        assert_eq!(returns().latest_s(), 0.3);
    }

    /** A vowel is breathed as hard as it is to be loud, within what the body was read at, and as before where it is to be no louder. */
    #[test]
    fn a_louder_vowel_is_breathed_harder() {
        let r = returns();
        assert!((r.pressed(1.0, -4.5) - 0.75).abs() < 1e-12 && (r.pressed(0.75, 4.5) - 1.0 / 0.75).abs() < 1e-12);
        assert!((r.pressed(1.0, -60.0) - 0.5).abs() < 1e-12 && (r.pressed(0.5, 60.0) - 2.0).abs() < 1e-12);
        assert!([0.6, 1.0, 3.0].iter().all(|p| (r.pressed(*p, 0.0) - 1.0).abs() < 1e-12));
        let level = Returns { pressures: vec![0.6, 1.0, 1.7], levels_db: vec![-53.0, -31.0, -31.0], ..returns() };
        assert!([0.6, 1.0, 1.3, 1.7].iter().all(|p| level.pressed(*p, 0.0) == 1.0), "a voice no louder for more breath is still breathed as hard as asked");
    }

    /**
        A long stretch is as wide as its onset asks, and closes so long before its voice is back as that width takes; one with a
        hiss in it, its onset short, as wide as the widest of its hisses, or as its voice stops at in an [s] where that is wider, and closes before the plosive's release; one with none, as
        the speaker's own plosive, or the narrowest its voice stops at with the mouth open where that is wider; one that ends a run as
        wide, begun as long before; a short one as wide as its time allows. */
    #[test]
    fn a_stretch_parts_the_folds_for_its_voice_to_be_back_on_time() {
        let Some(speaker) = jd2() else { return };
        let glottis = &speaker.glottis;
        let (modal, plosive) = (modal_cm(glottis).unwrap(), own_cm(glottis, "voiceless-plosive").unwrap());
        let r = returns().at(1.0);
        let by = |r: &AtPressure, hisses: &[&str], stops_s: f64, back_s: f64, onset_s: f64| {
            let laid = Laid { stretches: vec![Stretch { stops_s, back_s: Some(back_s), onset_s: Some(onset_s), hisses: hisses.iter().map(|x| x.to_string()).collect(), shuts: hisses.is_empty(), ..Stretch::default() }], ..Laid::default() };
            partings(&laid, &|_| r.clone(), glottis).unwrap()[0]
        };
        let one = |hisses: &[&str], stops_s: f64, back_s: f64, onset_s: f64| by(&r, hisses, stops_s, back_s, onset_s);
        let peak = |p: &Parting| (p.toward_cm - modal) * approached((p.closes_s.unwrap() - p.begin_s) / TAU_S);
        let long = one(&[], 1.0, 1.5, 0.065);
        assert!((peak(&long) - 0.2).abs() < 1e-3 && (long.closes_s.unwrap() - 1.435).abs() < 1e-9 && (long.begin_s - 0.965).abs() < 1e-9);
        let after_hiss = one(&["s"], 1.0, 1.5, 0.01);
        assert!((peak(&after_hiss) - 0.15).abs() < 1e-3 && after_hiss.closes_s.unwrap() < 1.49);
        assert!((peak(&one(&["s", "T"], 1.0, 1.5, 0.01)) - 0.25).abs() < 1e-3 && (peak(&one(&[], 1.0, 1.5, 0.01)) - 0.05).abs() < 1e-3 && plosive < 0.05);
        let goes_on = AtPressure { quiet_cm: 0.2, ..r.clone() };
        assert!((peak(&by(&goes_on, &["s"], 1.0, 1.5, 0.01)) - 0.2).abs() < 1e-3 && (peak(&by(&goes_on, &["f"], 1.0, 1.5, 0.01)) - 0.25).abs() < 1e-3);
        let last = Laid { stretches: vec![Stretch { stops_s: 1.0, shuts: true, ..Stretch::default() }], ..Laid::default() };
        let last = partings(&last, &|_| r.clone(), glottis).unwrap()[0];
        assert!((last.toward_cm - modal - 0.05).abs() < 1e-9 && (last.begin_s - 0.95).abs() < 1e-9 && last.closes_s.is_none(), "{last:?}");
        let short = one(&["s"], 1.0, 1.06, 0.065);
        assert!(peak(&short) < 0.15 && short.toward_cm <= glottis.control[LOWER_END_X].max + 1e-9, "{short:?}, {}", peak(&short));
    }

    #[test]
    fn a_high_hiss_keeps_its_voice_on_the_body_s_own_starting_gap() {
        let mut table = returns();
        table.back_s[1][2] = 0.14;
        let plain = table.at(1.5);
        assert_eq!(table.fricative(1., 240.), table.at(1.));
        assert_eq!(table.fricative(1.5, 70.), plain);
        let high = table.fricative(1.5, 240.);
        let half = table.fricative(1.25, 240.);
        assert_eq!(high.hiss("z"), Some(0.03));
        assert_eq!(high.hiss("s"), plain.hiss("s"));
        assert_eq!(high.hiss("h"), plain.hiss("h"));
        assert!((half.hiss("z").unwrap() - 0.04).abs() < 1e-12);
        assert!(high.back(0.05) > plain.back(0.05));
        assert_eq!(high.back(0.25), plain.back(0.25));
        let Some(speaker) = jd2() else { return };
        let g = &speaker.glottis;
        let base = Stretch { stops_s: 0.5, back_s: Some(0.7), hisses: vec!["s".into()], ..Stretch::default() };
        let only = |segment, guarded| {
            let laid = Laid { stretches: vec![segment], ..Laid::default() };
            let now = |_| plain.clone();
            let hiss = |_| if guarded { high.clone() } else { plain.clone() };
            planned(&laid, &now, &hiss, g, 1.).unwrap()[0]
        };
        assert!(only(base.clone(), true).closes_s < only(base.clone(), false).closes_s);
        for stop in [Stretch { shuts: true, ..base.clone() }, Stretch { onset_s: Some(0.05), ..base.clone() }, Stretch { open: true, ..base }] {
            assert_eq!(only(stop.clone(), true), only(stop, false));
        }
        eprintln!("JD2 keeps its release, aspiration and free-breath timing");
    }

    /** A [z]'s folds part to its own gap about its middle, and an [h]'s to its; both are half back as the next sound begins; and one a run begins with not before its voice is there, its gap as wide by the time it closes though it has less of it. */
    #[test]
    fn a_hiss_with_a_voice_in_it_parts_the_folds_and_brings_them_back() {
        let Some(speaker) = jd2() else { return };
        let glottis = &speaker.glottis;
        let (modal, r) = (modal_cm(glottis).unwrap(), returns().at(1.0));
        for (name, cm) in [("z", 0.05), ("h", 0.09)] {
            let laid = Laid { breathy: vec![Breathy { name: name.into(), begin_s: 1.0, end_s: 1.09, voice_s: None }], ..Laid::default() };
            let mut curves = Curves { tract: Vec::new(), glottis: glottis.shape("modal").unwrap().iter().map(|&x| vec![x; (2.0 * CURVE_SAMPLING_RATE as f64) as usize]).collect() };
            let at = |_| r.clone();
            let usual = partings(&laid, &at, glottis).unwrap();
            let gap = |share| planned(&laid, &at, &at, glottis, share).unwrap()[0];
            let m = crate::manner::Manner::asked(&["manner=voicing:1,voiced_gap:0".to_string()]).unwrap().unwrap();
            let held = gap(m.voiced_gap);
            assert_eq!(held.toward_cm, if name == "z" { modal } else { usual[0].toward_cm });
            assert_eq!((held.begin_s, held.closes_s), (usual[0].begin_s, usual[0].closes_s));
            assert!((gap(0.5).toward_cm - 0.5 * (held.toward_cm + usual[0].toward_cm)).abs() < 1e-12);
            lay(&usual, &mut curves, glottis).unwrap();
            let gap = |t: f64| curves.glottis[LOWER_END_X][(t * CURVE_SAMPLING_RATE as f64) as usize] - modal;
            let widest = curves.glottis[LOWER_END_X].iter().fold(0.0f64, |m, x| m.max(x - modal));
            assert!((widest - cm).abs() < 0.03 * cm && gap(0.9) == 0.0 && gap(1.25) < 0.02 * cm, "{name}: {widest} for {cm}");
            assert!((gap(1.09) / cm - 0.5).abs() < 0.1 && gap(1.045) > 0.75 * cm && gap(0.98) < 0.5 * cm, "{name}: {} {} {}", gap(0.98), gap(1.045), gap(1.09));
        }
        let one = |voice_s: Option<f64>| {
            let laid = Laid { breathy: vec![Breathy { name: "z".into(), begin_s: 1.0, end_s: 1.09, voice_s }], ..Laid::default() };
            partings(&laid, &|_| r.clone(), glottis).unwrap()[0]
        };
        let (within, first) = (one(None), one(Some(1.01)));
        assert!(within.begin_s < 1.0 && first.begin_s == 1.01, "{within:?} {first:?}");
        let peak = |p: &Parting| (p.toward_cm - modal) * approached((p.closes_s.unwrap() - p.begin_s) / TAU_S);
        assert!((peak(&within) - 0.05).abs() < 1e-9 && (peak(&first) - 0.05).abs() < 1e-9, "{} {}", peak(&within), peak(&first));
    }

    /**
        Folds shut over a sound begin to so long before the voice is to stop as this body's takes, stand at the speaker's own
        stop, its chink shut too, and begin to come apart so long before the voice is to be back as it takes; where they
        were parted before, from there. */
    #[test]
    fn shut_folds_come_apart_for_their_voice_to_be_back_on_time() {
        let Some(speaker) = jd2() else { return };
        let glottis = &speaker.glottis;
        let (modal, stop, r) = (glottis.shape("modal").unwrap(), glottis.shape("stop").unwrap(), returns().at(1.0));
        let laid = Laid { shut: vec![Shut { stops_s: 1.0, back_s: 1.2 }], ..Laid::default() };
        let shuttings = shuttings(&laid, &|_| r.clone());
        assert!((shuttings[0].begin_s - 0.96).abs() < 1e-12 && (shuttings[0].opens_s - 1.155).abs() < 1e-12, "{shuttings:?}");
        let mut curves = Curves { tract: Vec::new(), glottis: modal.iter().map(|&x| vec![x; (2.0 * CURVE_SAMPLING_RATE as f64) as usize]).collect() };
        lay(&[Parting { begin_s: 0.8, toward_cm: 0.2, closes_s: Some(0.95) }], &mut curves, glottis).unwrap();
        let before = curves.clone();
        shut(&shuttings, &mut curves, glottis).unwrap();
        let at = |c: usize, t: f64| curves.glottis[c][(t * CURVE_SAMPLING_RATE as f64) as usize];
        for c in [LOWER_END_X, UPPER_END_X, crate::v24::glottis::CHINK_AREA] {
            assert_eq!(at(c, 0.95), before.glottis[c][(0.95 * CURVE_SAMPLING_RATE as f64) as usize]);
            assert!((at(c, 1.15) - stop[c]).abs() < 0.01 * (modal[c] - stop[c]).abs(), "{c}: {} for {}", at(c, 1.15), stop[c]);
            assert!((at(c, 1.4) - modal[c]).abs() < 0.01 * (modal[c] - stop[c]).abs(), "{c}: {} for {}", at(c, 1.4), modal[c]);
        }
        assert_eq!(curves.glottis[PRESSURE], before.glottis[PRESSURE]);
    }

    /**
        A run's breath rises as people's is measured to: at a first hiss's beginning, a first plosive's release and a first
        vowel's beginning it stands at what it was measured at there, the folds shut over it until the vowel; it begins sooner
        where the voice in a sound or after it would come too late, by as long as that takes to arrive; and a run said soon after another has its breath begin once that one has ended. */
    #[test]
    fn a_run_begins_as_the_breath_comes_to_it() {
        let Some(speaker) = jd2() else { return };
        let (breath, full) = (&inventory().breath, rules24().lungs.pressure_dpa);
        let laying = Laying { breath_ends: Some(0.1), rising: true, standing: true, parted: true, ..Laying::default() };
        let laid = |said: &[(&str, f64)], arrives_s: f64| {
            let own = |name: &str| Breaks { onset_s: (name == PLOSIVE).then_some(0.06), arrives_s: Some(arrives_s), ..Breaks::default() };
            let segments: Vec<Segment> = said.iter().map(|&(name, duration_s)| Segment { name: name.into(), duration_s, labels: own(name).labels() }).collect();
            let (mut score, mut tract) = (GesturalScore::new(), speaker.tract.clone());
            let laid = score.from_segments_with(&segments, &mut tract, &mut |_, _| {}, &laying);
            let curves = score.curves(&tract, &speaker.glottis);
            (laid, move |s: f64| curves.glottis[PRESSURE][(s * CURVE_SAMPLING_RATE as f64).round() as usize] / full)
        };
        for (first, heard_s, share) in [("s", 0.4, breath.hiss_at), (PLOSIVE, 0.44, breath.burst_at), (OPEN, 0.4, breath.vowel_at)] {
            let (laid, pressure) = laid(&[("", 0.4), (first, 0.1), ("a", 0.4)], 0.1);
            let begins_s = laid.runs[0].breath_s;
            assert!((pressure(heard_s) - share).abs() < 0.03 && pressure(begins_s) < 0.05 && pressure(begins_s + breath.peak_s) > 0.97, "{first}: {} for {share}", pressure(heard_s));
            assert!((laid.risen(heard_s) - share).abs() < 1e-9 && laid.risen(0.0) == 1.0 && laid.risen(0.7) == 1.0);
            assert_eq!(laid.shut, if first == OPEN { vec![Shut { stops_s: begins_s, back_s: heard_s }] } else { Vec::new() });
        }
        let begun = 0.4 + breath.voice_after_s;
        let bursts_s = 0.06 + breath.takes_s(breath.burst_at);
        for (first, long_s, arrives_s, begins_s) in [("i_^", 0.1, 0.1, begun - 0.1), ("m", 0.1, 0.1, begun - 0.1), (BUZZ, 0.1, 0.15, begun - 0.15), ("h", 0.03, 0.1, 0.43 - 0.1), (PLOSIVE, 0.07, 0.1, 0.47 - bursts_s.max(0.1))] {
            let (laid, _) = laid(&[("", 0.4), (first, long_s), ("a", 0.4)], arrives_s);
            assert!((laid.runs[0].breath_s - begins_s).abs() < 1e-9 && laid.shut.is_empty(), "{first}: {} for {begins_s}", laid.runs[0].breath_s);
        }
        let (laid, pressure) = laid(&[("", 0.4), ("m", 0.1), ("a", 0.3), ("", 0.1), ("a", 0.3)], 0.1);
        assert_eq!(laid.shut.len(), 1);
        assert!((laid.runs[1].breath_s - laid.runs[0].fades_s).abs() < 1e-9 && (pressure(0.9) - breath.vowel_at).abs() < 0.05, "{:?} {}", laid.runs, pressure(0.9));
    }

    /** A run that ends on a voiceless sound has its breath behind it until its speaker's is measured to have halved, however soon the body's voice would end; one that ends on a vowel is let go for its voice. */
    #[test]
    fn a_last_voiceless_sound_keeps_its_breath() {
        let Some(speaker) = jd2() else { return };
        let laying = Laying { breath_ends: Some(0.1), rising: true, standing: true, parted: true, ..Laying::default() };
        let full = rules24().lungs.pressure_dpa;
        for (last, breath_s) in [(PLOSIVE, 0.03), ("s", 0.03), (PLOSIVE, 0.0)] {
            let held = Breaks { breath_s: Some(breath_s), ..Breaks::default() };
            let segments = [("", 0.4), ("a", 0.3), (last, 0.13), ("", 0.6)].map(|(name, duration_s)| Segment { name: name.into(), duration_s, labels: if name == last { held.labels() } else { Vec::new() } });
            let (mut score, mut tract) = (GesturalScore::new(), speaker.tract.clone());
            let laid = score.from_segments_with(&segments, &mut tract, &mut |_, _| {}, &laying);
            let curves = score.curves(&tract, &speaker.glottis);
            let pressure = |s: f64| curves.glottis[PRESSURE][(s * CURVE_SAMPLING_RATE as f64).round() as usize] / full;
            assert!((pressure(0.83 + breath_s) - 0.5).abs() < 0.05 && pressure(0.76 + breath_s) > 0.85, "{last}: {} at its half, {} before", pressure(0.83 + breath_s), pressure(0.76 + breath_s));
            assert!((laid.runs[0].fades_s - 0.83).abs() < 1e-9);
        }
        let at = |s: f64| returns().at(s);
        for (shut_s, takes_s) in [(0.0, 0.05), (0.03, 0.045), (0.06, 0.04), (0.2, 0.04)] {
            let behind = Laid { runs: vec![Run { let_go_s: 0.9, fades_s: 1.0, shut_s: Some(shut_s), ..Run::default() }], ..Laid::default() };
            let parted = partings(&behind, &|_| at(1.0), &speaker.glottis).unwrap();
            assert!(matches!(parted[..], [Parting { begin_s, .. }, ..] if (begin_s - 1.0 + takes_s).abs() < 1e-9), "{shut_s}: {parted:?}");
        }
        let released = |onset_s| Laid { stretches: vec![Stretch { stops_s: 1.0, onset_s, shuts: true, ..Stretch::default() }], runs: vec![Run { let_go_s: 1.1, fades_s: 1.13, ..Run::default() }], ..Laid::default() };
        let [held, breathed] = [None, Some(0.09)].map(|lasts_s| partings(&released(lasts_s), &|_| at(1.0), &speaker.glottis).unwrap()[0].toward_cm);
        let modal = modal_cm(&speaker.glottis).unwrap();
        assert!((breathed - modal - at(1.0).width(0.09)).abs() < 1e-9 && breathed > held, "{held} and {breathed} cm");
    }

    /** Before a voice their first sound has, a run's folds stand as far apart as it comes soonest from, and go on together once it is there; before a first vowel they are shut, and before a first voiceless sound parted for it. */
    #[test]
    fn folds_wait_for_the_voice_of_a_run() {
        let Some(speaker) = jd2() else { return };
        let laying = Laying { breath_ends: Some(0.1), rising: true, standing: true, parted: true, ..Laying::default() };
        let modal = modal_cm(&speaker.glottis).unwrap();
        for (first, waits) in [("m", true), ("l", true), (BUZZ, true), (OPEN, false), ("s", false), (PLOSIVE, false)] {
            let own = Breaks { onset_s: (first == PLOSIVE).then_some(0.06), arrives_s: Some(0.15), waits_cm: Some(0.02), ..Breaks::default() };
            let segments = [("", 0.4), (first, 0.1), ("a", 0.4), ("", 0.4)].map(|(name, duration_s): (&str, f64)| Segment { name: name.into(), duration_s, labels: if name == first { own.labels() } else { Vec::new() } });
            let (mut score, mut tract) = (GesturalScore::new(), speaker.tract.clone());
            let laid = score.from_segments_with(&segments, &mut tract, &mut |_, _| {}, &laying);
            let run = laid.runs[0];
            assert_eq!(run.waits.is_some(), waits, "{first}");
            let Some((cm, until_s)) = run.waits else { continue };
            let mut curves = score.curves(&tract, &speaker.glottis);
            let before = curves.clone();
            lay(&begun_by(&laid, &speaker.glottis).unwrap(), &mut curves, &speaker.glottis).unwrap();
            let gap = |curves: &Curves, s: f64| curves.glottis[LOWER_END_X][(s * CURVE_SAMPLING_RATE as f64).round() as usize];
            assert!((until_s - run.breath_s - 0.15).abs() < 1e-9 && cm == 0.02, "{first}: {run:?}");
            let apart = breathes_cm(&speaker.glottis).unwrap() - modal;
            assert!((gap(&curves, until_s) - modal - cm).abs() < 0.05 * apart && gap(&curves, 0.0) - modal > 0.99 * apart, "{first}: {} as its voice comes", gap(&curves, until_s));
            assert_eq!(gap(&curves, until_s + 0.2), gap(&before, until_s + 0.2), "{first}");
        }
    }

    /** Folds a run's last sound parted come together as the next run's breath begins, also where the voice was to go on past that sound's end, as into a last [h]. */
    #[test]
    fn a_run_s_last_parting_lasts_until_the_next_begins() {
        let Some(speaker) = jd2() else { return };
        let run = |begin_s: f64| Run { breath_s: begin_s, rises_s: 0.1, let_go_s: begin_s + 0.5, fades_s: begin_s + 0.6, ..Run::default() };
        for stops_s in [0.55, 0.62] {
            let laid = Laid { stretches: vec![Stretch { stops_s, hisses: vec!["h".into()], ..Stretch::default() }], runs: vec![run(0.0), run(1.0), run(2.0)], ..Laid::default() };
            let parted = &partings(&laid, &|_| returns().at(1.0), &speaker.glottis).unwrap()[0];
            assert_eq!(parted.closes_s, Some(1.0), "{stops_s}");
        }
    }

    /**
        The mouth is set for a run's first vowel before its breath begins, the first run's from the score's beginning, so that
        nothing it moves is heard behind shut lips; and a hiss the run begins with waits for its voice. */
    #[test]
    fn a_mouth_is_set_before_its_breath() {
        let Some(speaker) = jd2() else { return };
        let laying = Laying { breath_ends: Some(0.1), rising: true, standing: true, parted: true, ..Laying::default() };
        let segments: Vec<Segment> = [("", 0.4), ("b", 0.09), ("a", 0.3), ("", 0.5), ("z", 0.09), ("i", 0.3)].iter().map(|&(name, duration_s)| Segment { name: name.into(), duration_s, labels: Vec::new() }).collect();
        let (mut score, mut tract) = (GesturalScore::new(), speaker.tract.clone());
        crate::hisses::own_anatomy(&mut tract);
        let laid = score.from_segments_with(&segments, &mut tract, &mut |_, _| {}, &laying);
        let curves = score.curves(&tract, &speaker.glottis);
        let tongue = |s: f64| curves.tract[TCX][(s * CURVE_SAMPLING_RATE as f64).round() as usize];
        let begun: f64 = segments.iter().take(4).map(|s| s.duration_s).sum();
        let whole = (tongue(1.7) - tongue(0.7)).abs();
        assert!(whole > 1.0, "[a] and [i] a centimetre apart: {whole}");
        for (run, heard_s) in laid.runs.iter().zip([0.4, begun]) {
            assert!((tongue(heard_s) - tongue(run.breath_s)).abs() < 0.1 * whole, "{} to {} cm as the breath rises", tongue(run.breath_s), tongue(heard_s));
        }
        let first = &laid.breathy[0];
        assert!(first.name == "z" && first.voice_s.is_some_and(|voice_s| voice_s >= begun), "{first:?}");
    }

    /**
        Before a run the folds stand apart to breathe, to several times their modal area, and come together as its breath
        begins; after the last they stay apart: so far as the breath is let go, and as wide as they go where it is let go only
        after the voice. */
    /** What a breath asks of the folds is what the engine's do, all the way there and back: none of their controls stops short of how far people's stand apart, which one that did would change speed at in a step, and tick. */
    #[test]
    fn the_engines_folds_go_all_the_way_to_breathe() {
        const SPEAKS_S: f64 = 0.2;
        const BREATHES_S: f64 = 0.5;
        let Some(Speaker { tract, glottis, .. }) = jd2() else { return };
        let (model, _) = setup::vocalwind(&tract, &glottis, TdsModel::new().options, &["step=sample".to_string()]);
        let mut synth = Synthesizer::new(glottis.clone(), TdsModel::new());
        synth.use_vocalfork(model);
        let samples = ((SPEAKS_S + BREATHES_S + SPEAKS_S) * CURVE_SAMPLING_RATE as f64) as usize;
        let mut curves = Curves { tract: Vec::new(), glottis: glottis.shape("modal").unwrap().iter().map(|&x| vec![x; samples]).collect() };
        aired(&mut curves, &glottis, None, (Some(SPEAKS_S), Some(SPEAKS_S + BREATHES_S))).unwrap();
        for (c, wide) in breathing(&glottis).unwrap() {
            assert!(curves.glottis[c].iter().any(|x| (x / wide - 1.0).abs() < 0.01), "control {c} is never asked for {wide}");
            for &asked in &curves.glottis[c] {
                synth.glottis.control[c].x = asked;
                synth.glottis.calc_geometry();
                assert_eq!(synth.glottis.control[c].x, asked, "control {c} stops short");
            }
        }
    }

    #[test]
    fn the_folds_part_to_breathe_before_and_between_two_runs() {
        let Some(speaker) = jd2() else { return };
        let glottis = &speaker.glottis;
        let (modal, r) = (modal_cm(glottis).unwrap(), returns().at(1.0));
        let laid = Laid { stretches: vec![Stretch { stops_s: 0.9, shuts: true, ..Stretch::default() }], runs: vec![Run { breath_s: 0.4, let_go_s: 0.9, fades_s: 1.0, ..Run::default() }, Run { breath_s: 1.6, let_go_s: 2.4, fades_s: 2.0, ..Run::default() }], ..Laid::default() };
        let mut curves = Curves { tract: Vec::new(), glottis: glottis.shape("modal").unwrap().iter().map(|&x| vec![x; (3.0 * CURVE_SAMPLING_RATE as f64) as usize]).collect() };
        lay(&partings(&laid, &|_| r.clone(), glottis).unwrap(), &mut curves, glottis).unwrap();
        let gap = |t: f64| curves.glottis[LOWER_END_X][(t * CURVE_SAMPLING_RATE as f64) as usize] - modal;
        let area = |cm: f64| glottis.shape("modal").unwrap()[CHINK_AREA] + glottis.statics[REST_LENGTH].x * cm;
        assert!((area(breathes_cm(glottis).unwrap()) / area(modal) - BREATH_OPENS_TIMES).abs() < 1e-9);
        let open = breathes_cm(glottis).unwrap().max(modal + own_cm(glottis, "voiceless-plosive").unwrap().max(r.silent_cm)) - modal;
        assert!(gap(0.8) == 0.0 && gap(0.97) > 0.02 && (gap(1.35) - open).abs() < 0.01 * open, "{} {} {} for {open}", gap(0.8), gap(0.97), gap(1.35));
        let breathed = breathes_cm(glottis).unwrap() - modal;
        for (apart_s, begins_s) in [(0.1, 0.4), (1.5, 1.6)] {
            let half_s = begins_s + HALF_WAY_TAUS * TAU_S;
            let a_step = 0.2 / (TAU_S * CURVE_SAMPLING_RATE as f64);
            assert!(gap(apart_s) > 0.99 * breathed && gap(begins_s) > 0.99 * breathed && (gap(half_s) / gap(begins_s) - 0.5).abs() < a_step && gap(begins_s + 0.2) == 0.0, "{} {} {}", gap(apart_s), gap(half_s), gap(begins_s + 0.2));
        }
        assert!(gap(2.9) > 0.2, "{}", gap(2.9));
        curves.tract = vec![vec![1.0; curves.glottis[0].len()]; NUM_PARAMS];
        breathe(&laid, &mut curves, glottis, Some(&Unspoken { rest: [0.0; NUM_PARAMS], pause: [0.5; NUM_PARAMS] })).unwrap();
        let mouth = |t: f64| curves.tract[VO][(t * CURVE_SAMPLING_RATE as f64) as usize];
        assert!(mouth(0.0) < 0.5 && mouth(2.9) < 0.5 && mouth(1.3) < 0.9 && mouth(1.3) > 0.5, "{} {} {}", mouth(0.0), mouth(1.3), mouth(2.9));
        assert!([0.41, 0.8, 1.61, 1.9].into_iter().all(|t| (mouth(t) - 1.0).abs() < 0.01), "{} {}", mouth(0.41), mouth(1.61));
        let read = |c: usize, t: f64| curves.glottis[c][(t * CURVE_SAMPLING_RATE as f64) as usize];
        let whole = |t: f64| read(CHINK_AREA, t) + glottis.statics[REST_LENGTH].x * read(LOWER_END_X, t);
        for breathes_s in [0.2, 1.5, 2.9] {
            assert!((whole(breathes_s) / GLOTTIS_BREATHING[1] - 1.0).abs() < 0.01 && (2.0 * read(LOWER_END_X, breathes_s) / GLOTTIS_BREATHING[0] - 1.0).abs() < 0.01, "{}", whole(breathes_s));
        }
        assert!((whole(0.8) - area(modal)).abs() < 1e-9 && (whole(1.9) - area(modal)).abs() < 1e-3, "{} {}", whole(0.8), whole(1.9));
    }
}
