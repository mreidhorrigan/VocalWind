/*
    VocalWind's speech beside recorded speakers' (languages/corpora.json; research/VOCALWIND_LANGUAGES.md): what is
    measured of them, on the reader's own phones, for the reader to say each language as its speakers do.
      vtl-speech timing <corpora's folder> <corpus> [write]
          how each of the corpus's speakers times each sound by its stress and its place (src/timing.rs): their laws of
          its length, of a plosive's voice onset time and of how long a closure is held, how far what was measured lies
          about each, and how far that of the half of their sentences it was not measured on lies about a law of the
          other half's; and when their voice stops and is back; `write` puts them in languages/timing.json. The corpora's
          folder is data/Test-Corpora's, each corpus under its own name.
      vtl-speech accents <corpora's folder> <corpus> [write]
          how high and how loud each of the corpus's speakers says each vowel by its stress and its place in its phrase
          (src/accents.rs): their laws of its pitch and of its level, told as the timing's are; `write` puts them in
          languages/accents.json.
      vtl-speech returns <speaker of voices/speakers.json> [threads=<so many>] [minutes=<at most>] [kept=<folder>] [write]
      vtl-speech returns <speaker> arrives|ends|breaks|hisses [threads=...] [minutes=...] [kept=...] write
          how long that speaker's voice, its folds moved by the air, takes to arrive, to stop as they part and to be back
          as they close, by their width and the breath's pressure (src/parting.rs Returns), read on the engine; `write`
          puts it in voices/voice-returns.json. `ends`: how long it takes to end alone; `breaks`: what it does as its
          folds part, shut and come back alone, the hisses' gaps as they were read; `hisses`: those gaps, then that.
      vtl-speech beside <corpora's folder> <corpus> <speaker> <sentence>
          one sentence as the reader would say it beside its labels: each sound, its stress, and the label it is, with
          how long it was said (ms).
      vtl-speech sounds <corpora's folder> <corpus> <every Nth sentence> [<report.json> <sound.f32> ...]
          each sound as it goes (src/measures.rs `courses`): its level by band over each third of it, against its
          utterance's vowels' -- the corpus's speakers' mean, and how far the engine's readings given (vtl-say's reports
          and sounds) lie from it (dB), the sounds furthest from every speaker first.
      vtl-speech formants <corpora's folder> <corpus> <every Nth sentence> [<report.json> <sound.f32> ...]
          every sound, one a line, the speakers' and the engine's readings': who said it and in what, its phone, its
          stress, the sounds beside it, its length (ms), its first three resonances near its beginning, about its
          middle and near its end, and how wide each is about its middle (Hz).
      vtl-speech stresses <corpora's folder> <corpus> <every Nth sentence> [<report.json> <sound.f32> ...]
          how a stress is heard: each vowel's pitch against its sentence's median (semitones), its level against its
          sentence's vowels' and its length, by its stress and its place among its phrase's stresses, each speaker's mean
          and the engine's readings'.
      vtl-speech ahead <corpora's folder> <corpus> [<speaker> <body.speaker> <every Nth> SETTINGS]
          how far an articulograph's record of each of the corpus's speakers runs ahead of the sound recorded with it
          (src/ahead.rs): what languages/corpora.json says of each (`coils_ahead_s`), and every coil is read by. With a voice of
          ours, the same of it saying every Nth of a speaker's sentences as they did: nothing, if the measure is right.
      vtl-speech lets-go <corpora's folder> <corpus>
          how the lips and the tongue of each of the corpus's speakers come away from a stop, a nasal or an [l] between two
          vowels (src/coils.rs `away`): how far back they are as it opens, and how fast they go: what languages/phones.json
          `releases` lays them by.
      vtl-speech whose <language>
          whose each part of saying each of the language's sounds is (src/borrowed.rs): its own speakers', a wider variety's,
          one's that stands in for it, or nobody's but the scanned Germans' and VocalTractLab's rules.
      vtl-speech openings <body.speaker> <how its shapes' names begin> <language>
      vtl-speech held <body.speaker> <language>
          how far (mm) the body holds its tongue, jaw and lips in each sound from where the language's speakers do.
      vtl-speech reached <corpora's folder> <corpus> <every Nth sentence> <body.speaker> [each] <setting=value> ...
          how near a body's moving tract comes to what the speakers did: each sentence laid by the rules at the times it
          was said, the tract stopped in each voiced sound near its beginning, about its middle and near its end and read
          still (src/still.rs), nothing sounded: how far its first three resonances are from the speaker's there, each
          speaker's carried to the body's size by what both have for the sound (the median, cents), and how far all lie.
          With `each`, every sound first, one a line: its sentence, the sound before it, its shape's name, the one after,
          its length (ms) and the nine.
      vtl-speech said <corpora's folder> <corpus> <speaker> <body.speaker> <folder> <sentence>[,<sentence>...] <setting=value> ...
          those sentences said by a body as the speaker said them (src/recorded.rs `as_said`): their lengths, their pauses,
          their pitch and how loud their vowels were, so that what is unlike them is no matter of rhythm nor of melody; each
          one's sound and report in the folder, as vtl-say's, whose settings these are.
      vtl-speech moved <corpora's folder> <corpus> <speaker> <body.speaker> <folder> <every Nth sentence> <setting=value> ...
          those sentences performed so and not sounded: when each sound is, and where the tongue's back, middle and tip, the
          lips and the jaw are all through it (v24::ema), a file of the folder each: for a recorded articulograph's.
      vtl-speech scoreboard <corpora's folder> <corpus> <speaker> <folder> [places] [to=<board.json>] [against=<board.json>] [tokens=<sounds.tsv>]
          the sentences `said` left in that folder, every sound beside the corpus's speakers' by every measure at once
          (src/scoreboard.rs), and that speaker beside the others: how far off each sound is, in people's own spreads, what is
          furthest off first. `places` tells a consonant that begins its word from one inside it and one that ends it; `to` keeps the
          board, `against` says what has come nearer and what has gone further since one that was kept; `tokens` keeps every
          sound by itself: its sentence, its place there, whether it is a silence, its name, and how far off it is by each measure.
      vtl-speech voicing <corpora's folder> <corpus> <every Nth sentence> [<report.json> <sound.f32> ...]
          how much of each third of each sound is voiced (per cent), by what stands before it and after it: the
          corpus's speakers together, and the engine's readings.
      vtl-speech releases <corpora's folder> <corpus> [<report.json> <sound.f32> ...]
          how often each of the corpus's speakers is heard to let a plosive go, its burst clear of its closure: by what comes after it,
          whether that is made in the same place, whether it begins another word, and which plosive; of how many; and so the engine's
          readings given.
      vtl-speech taps <corpora's folder> <corpus>
          how often each goes on voicing all through a [t] or a [d] between two vowels, as an American's tap does, of how many, and how long
          it lasts (ms): by whether the second vowel begins another word, and whether it is stressed.
      vtl-speech onsets <corpora's folder> <corpus> <every Nth sentence> [<report.json> <sound.f32> ...]
          how each consonant breaks the voice (measures.rs `breaks`; the median, ms), by where it stands in its word: how
          long after its beginning the voice stops, how long its closure is held, its voice onset time, and how long
          after its end the voice is back: the corpus's speakers together, and the engine's readings.
      vtl-speech resonances <corpora's folder> <corpus> [write]
          where each of the corpus's speakers' first three resonances are heading in each voiced sound -- a diphthong's
          twice -- and how they go from one to the next (src/heading.rs); `write` puts them in
          languages/resonances.json. The schwa's is where its speakers head in it on the whole: it goes with its neighbours.
      vtl-speech consonants <language> [chart]
          a document for vtl-say with every consonant the language's speakers were timed in, or every one of the IPA's
          chart: each begun on, between two vowels and ended on, by itself (folds=: whether its voice is as it is meant).
      vtl-speech read <language> <text>
          each sound the reader says a text in, its stress, how long eSpeak NG makes it and how long the language's
          recorded speakers would (ms). */
use musebots_vocaltract::accents;
use musebots_vocaltract::ahead;
use musebots_vocaltract::blend::{self, Voices};
use musebots_vocaltract::borrowed;
use musebots_vocaltract::coils;
use musebots_vocaltract::corpora::{self, Corpus, Measured, Performer, Recorded};
use musebots_vocaltract::crossings;
use musebots_vocaltract::environment;
use musebots_vocaltract::fitting::read_wav;
use musebots_vocaltract::heading::heading;
use musebots_vocaltract::hisses::lay_passages;
use musebots_vocaltract::inventory::{inventory, phone, Articulator, Kind, Manner, Phone};
use musebots_vocaltract::joined::{parted, shut_or_not};
use musebots_vocaltract::laws::{median, Thirds, ThirdsLaw};
use musebots_vocaltract::muscles;
use musebots_vocaltract::measures::{self, courses, Break, Course, Part, Peak, Segment, BANDS_HZ};
use musebots_vocaltract::parting::{self, Returns};
use musebots_vocaltract::phrasing;
use musebots_vocaltract::pieces::{several, shared, Work, GOES_ON, MORE_TO_DO};
use musebots_vocaltract::recorded::{self as readings, as_said, document, Sentence};
use musebots_vocaltract::resonances::{self, Moves, Sounds, Spoken, Three};
use musebots_vocaltract::rules::rules24;
use musebots_vocaltract::scoreboard::{Board, Compared, Comparison, Kind as Of, Saying, Sayings, Stand, MEASURES};
use musebots_vocaltract::segments::{is_nucleus, is_voiced, said_shape, Segment as Laid};
use musebots_vocaltract::ssml::{self, Intonation, Settings, Timing};
use musebots_vocaltract::still::Still;
use musebots_vocaltract::timing::{self, hisses, phrase, Beside, End, Law, Next, Sound, Speaker as Timed, Token, Voiced};
use musebots_vocaltract::v24::constants::AUDIO_SAMPLING_RATE_HZ;
use musebots_vocaltract::v24::ema;
use musebots_vocaltract::v24::gestural::{Curves, GesturalScore, CURVE_SAMPLING_RATE};
use musebots_vocaltract::v24::glottis::Glottis2025;
use musebots_vocaltract::v24::passive::PassiveModel;
use musebots_vocaltract::v24::performed;
use musebots_vocaltract::v24::segments::Laying;
use musebots_vocaltract::v24::speaker::Speaker;
use musebots_vocaltract::v24::tract::{VocalTract, NUM_PARAMS};
use musebots_vocaltract::v24::voice::{asked as asked_for, number, Voice};
use serde::Serialize;
use std::collections::{BTreeMap, BTreeSet};
use std::path::Path;
use musebots_registry::arithmetic::{HALF, PAIR, TRIPLE};
use musebots_registry::computing::USAGE;
use musebots_registry::pitch::ratio_cents;
use musebots_registry::units::{CENTS_PER_OCTAVE, DECADE, MS_PER_SECOND, PERCENT, SEMITONES_PER_OCTAVE};

/// The digits a written number keeps.
const DIGITS: i32 = 4;

fn fail(e: impl std::fmt::Display) -> ! {
    eprintln!("vtl-speech: {e}");
    std::process::exit(1)
}

fn rounded(x: f64) -> f64 {
    let scale = DECADE.powi(DIGITS - 1 - if x == 0.0 { 0 } else { x.abs().log10().floor() as i32 });
    (x * scale).round() / scale
}

fn rounded_law<P: Ord>(l: ThirdsLaw<P>) -> ThirdsLaw<P> {
    ThirdsLaw { spread: rounded(l.spread), moves: rounded(l.moves), own: l.own.into_iter().map(|(p, x)| (p, x.map(rounded))).collect(), places: l.places.into_iter().map(|(p, x)| (p, x.map(rounded))).collect() }
}

/// `value` as this crate's data files are written: one space a level.
fn written(value: &impl Serialize) -> String {
    let mut out = Vec::new();
    let mut to = serde_json::Serializer::with_formatter(&mut out, serde_json::ser::PrettyFormatter::with_indent(b" "));
    value.serialize(&mut to).unwrap_or_else(|e| fail(e));
    String::from_utf8(out).unwrap_or_else(|e| fail(e)) + "\n"
}

/// How far these tokens' times lie from a law, by the mean distance of their logarithm, its own median taken out.
fn about(law: &Law, tokens: &[Token]) -> f64 {
    let left: Vec<f64> = tokens
        .iter()
        .filter(|t| t.seconds > 0.0 && law.sounds.contains_key(&t.phone))
        .filter_map(|t| law.at(t).map(|s| (t.seconds / s).ln()))
        .collect();
    let middle = median(left.clone());
    left.iter().map(|x| (x - middle).abs()).sum::<f64>() / left.len().max(1) as f64
}

fn recorded(folder: &Path, name: &str, corpus: &Corpus, speaker: &str) -> Vec<Recorded> {
    corpora::recorded(folder, name, corpus, speaker).unwrap_or_else(|e| fail(e))
}

/// A recorded sentence's sound, its rate, and the reading laid on it.
fn heard(r: &Recorded, language: &str) -> (Vec<f64>, f64, Sentence) {
    Sentence::of(r, language).unwrap_or_else(|e| fail(e))
}

/// The same, its sounds as segments.
fn segments_of(r: &Recorded, language: &str) -> (Vec<f64>, f64, Vec<Segment>) {
    let (sound, rate, sentence) = heard(r, language);
    (sound, rate, sentence.segments())
}

/// What times a speaker's sounds in some sentences: `timing::Speaker`'s laws' tokens, and the times its medians are of (s).
#[derive(Default)]
struct Times {
    lengths: Vec<Token>,
    onsets: Vec<Token>,
    voiced_onsets: Vec<Token>,
    closures: Vec<Token>,
    voiced: Vec<Voiced>,
    pauses: Vec<f64>,
    stops: Vec<f64>,
    last_voiced: Vec<f64>,
    back_in_vowel: Vec<f64>,
    back_in_consonant: Vec<f64>,
    h_stops: Vec<f64>,
    h_back: Vec<f64>,
    fades: Vec<f64>,
    fades_share: Vec<f64>,
    breaths: Vec<f64>,
}

/// A sentence as its timing is measured: its sounds and when they were said, how each breaks the voice, and how much of each third of each is voiced.
type Heard = (Sentence, Vec<Option<Break>>, Vec<Option<[f64; TRIPLE]>>);

impl Times {
    fn of(read: &[Heard]) -> Times {
        let mut out = Times::default();
        for (sentence, breaks, voicing) in read {
            out.lengths.extend(sentence.tokens());
            out.pauses.extend(&sentence.pauses);
            let sounds: Vec<Sound> = sentence.sounds.iter().map(|p| p.sound.clone()).collect();
            out.voiced.extend(voicing.iter().enumerate().filter_map(|(k, thirds)| Some((sounds[k].phone.clone(), timing::beside(&sounds, k)?, (*thirds)?.map(Some)))));
            for (k, found) in breaks.iter().enumerate() {
                let (Some(found), Some((begin, end))) = (found, sentence.sounds[k].said) else { continue };
                if sounds[k].phone.is_empty() {
                    out.fades(&sounds, k, found, sentence.sounds[..k].last().and_then(|s| s.said));
                } else {
                    out.take(&sounds, k, found, end - begin);
                }
            }
        }
        out
    }

    /// A pause's break: where the voice of the vowel or sonorant before it, `said` from when to when, stops.
    fn fades(&mut self, sounds: &[Sound], k: usize, found: &Break, said: Option<(f64, f64)>) {
        let voices = |s: &Sound| phone(&s.phone).is_some_and(|p| !matches!(p.manner, Some(Manner::Plosive | Manner::Affricate | Manner::Fricative | Manner::GlottalFricative)));
        if let (Some(stops_s), Some((begin, end))) = (found.stops_s, said.filter(|_| voices(&sounds[k - 1]))) {
            self.fades.push(stops_s);
            self.fades_share.push(1.0 + stops_s / (end - begin));
        }
    }

    /// One sound's break: a closure no burst is heard to end is held through its sound, one after a pause is unheard, and no onset is told from less than the voice's own window.
    fn take(&mut self, sounds: &[Sound], k: usize, found: &Break, seconds: f64) {
        let name = &sounds[k].phone;
        let Some(p) = phone(name) else { return };
        let token = |seconds: f64| Token::of(sounds, k, seconds);
        let after = sounds.get(k + 1).filter(|s| is_voiced(&s.phone));
        if matches!(p.manner, Some(Manner::Plosive | Manner::Affricate)) && k > 0 && !sounds[k - 1].phone.is_empty() {
            self.closures.push(token(found.release_s.unwrap_or(seconds)));
        }
        if let (Some(Manner::Plosive), Some(_), Some(from), Some(back)) = (p.manner, after, found.release_s, found.starts_s) {
            (if p.voiced == Some(false) { &mut self.onsets } else { &mut self.voiced_onsets }).push(token((back - from).max(measures::VOICE_WINDOW_S / 2.0)));
        }
        if p.manner == Some(Manner::GlottalFricative) {
            self.h_stops.extend(found.stops_s);
            self.h_back.extend(after.and(found.starts_s).map(|back| back - seconds));
        }
        self.breaths.extend(found.breath_s);
        let last = sounds.get(k + 1).is_none_or(|s| s.phone.is_empty());
        if last && p.voiced == Some(true) && matches!(p.manner, Some(Manner::Plosive | Manner::Affricate)) {
            self.last_voiced.extend(found.stops_s);
        }
        if p.voiced == Some(false) && p.manner != Some(Manner::GlottalFricative) {
            self.stops.extend(found.stops_s);
            if let (Some(after), Some(back)) = (after, found.starts_s) {
                (if is_nucleus(&after.phone) { &mut self.back_in_vowel } else { &mut self.back_in_consonant }).push(back - seconds);
            }
        }
    }

    fn speaker(&self) -> Result<Timed, String> {
        let made: Vec<f64> = self.pauses.iter().copied().filter(|s| *s > 0.0).collect();
        let heard = |times: &[f64]| (!times.is_empty()).then(|| median(times.to_vec()));
        Ok(Timed {
            lengths: Law::fitted(&self.lengths)?,
            onsets: Law::fitted(&self.onsets)?,
            voiced_onsets: Law::fitted(&self.voiced_onsets)?,
            closures: Law::fitted(&self.closures)?,
            voiced: timing::voicing(&self.voiced)?,
            pause_share: (!self.pauses.is_empty()).then(|| made.len() as f64 / self.pauses.len() as f64),
            pause_s: heard(&made),
            stops_s: median(self.stops.clone()),
            last_voiced_s: median(self.last_voiced.clone()),
            back_in_vowel_s: median(self.back_in_vowel.clone()),
            back_in_consonant_s: median(self.back_in_consonant.clone()),
            h_stops_s: heard(&self.h_stops),
            h_back_s: heard(&self.h_back),
            fades_s: median(self.fades.clone()),
            fades_share: median(self.fades_share.clone()),
            breath_s: median(self.breaths.clone()),
        })
    }
}

/// One law as it is told: its tokens, how far they lie about it and about a law of the other half's, its contexts and its sounds, each with its shortest and longest (ms).
fn told(what: &str, law: &Law, halves: Result<(Law, &[Token]), String>) -> String {
    let unseen = halves.map_or_else(|e| e, |(half, other)| format!("{:.3} about one of the other half", about(&half, other)));
    let sounds = law.sounds.iter().map(|(p, s)| (p, s, law.within(p).map(|x| MS_PER_SECOND * x))).map(|(p, s, [least, most])| format!("{p} {:.0} ({least:.0}-{most:.0})", MS_PER_SECOND * s)).collect::<Vec<_>>().join(", ");
    let pairs: usize = law.after.values().chain(law.before.values()).map(|of| of.len()).sum();
    let own: usize = law.own.values().map(|of| of.len()).sum();
    format!("  {what}: {} sounds; their logarithm lies {:.3} about the law, {unseen}; {pairs} pairs, {own} sounds' own in a place\n    {}\n    {sounds}", law.tokens, law.spread, law.contexts.iter().map(|(c, f)| format!("{c:?} x{f:.2}")).collect::<Vec<_>>().join(", "))
}

/// How much of each third of each voiced fricative is voiced, as it is told: its own, what each neighbour adds, and how far its tokens lie about its law and about the other half's.
fn told_voiced(laws: &BTreeMap<String, ThirdsLaw<Beside>>, half: &BTreeMap<String, ThirdsLaw<Beside>>, other: &[Voiced]) -> String {
    let row = |x: &Thirds| x.iter().map(|x| format!("{x:.2}")).collect::<Vec<_>>().join("/");
    let off = |name: &str| {
        let law = half.get(name)?;
        let far: Vec<f64> = other.iter().filter(|(sound, ..)| sound == name).flat_map(|(_, places, thirds)| thirds.iter().zip(law.at(Some(name), places)).filter_map(|(x, law)| Some((x.as_ref()? - law).abs())).collect::<Vec<_>>()).collect();
        Some(format!(", {:.2} about the other half's", far.iter().sum::<f64>() / far.len().max(1) as f64))
    };
    let one = |(name, law): (&String, &ThirdsLaw<Beside>)| {
        let each = law.own.values().map(row).chain(law.places.iter().map(|(p, x)| format!("{p:?} {}", row(x)))).collect::<Vec<_>>().join(", ");
        format!("\n    {name} {each}; {:.2} about the law{}", law.spread, off(name).unwrap_or_default())
    };
    format!("  voiced fricatives' thirds:{}", laws.iter().map(one).collect::<String>())
}

fn timed(folder: &str, name: &str, corpus: &Corpus, speaker: &str) -> Result<(Timed, String), String> {
    let read = recorded(Path::new(folder), name, corpus, speaker)
        .iter()
        .map(|r| {
            let (sound, rate, sentence) = Sentence::of(r, &corpus.language)?;
            let (breaks, mut voicing) = (sentence.breaks(&sound, rate)?, measures::voicing(&sound, rate, &sentence.segments())?.into_iter());
            let voicing = sentence.sounds.iter().map(|p| p.said.and_then(|_| voicing.next())).collect();
            Ok((sentence, breaks, voicing))
        })
        .collect::<Result<Vec<_>, String>>()?;
    let all = Times::of(&read).speaker()?;
    let (half, other) = read.split_at(read.len() / 2);
    let (half, other) = (Times::of(half), Times::of(other));
    let ms = |s: f64| (MS_PER_SECOND * s).round();
    let heard = |s: Option<f64>| s.map_or("(none heard)".to_string(), |s| ms(s).to_string());
    let line = format!(
        "{speaker}: {} sentences; a pause where the reader's is {}% of the time, {} ms; the voice stops {} ms into a voiceless consonant and {} into a last voiced plosive, is back {} ms after its end in a vowel and {} in a consonant; {} ms into an [h] and {} after it; and stops {} ms after a phrase's end, {:.0}% through its last vowel or sonorant, the breath behind a last voiceless sound halved after {}\n{}\n{}\n{}\n{}\n{}",
        read.len(), all.pause_share.map_or("(none read) ".to_string(), |share| (PERCENT * share).round().to_string()), heard(all.pause_s), ms(all.stops_s), ms(all.last_voiced_s), ms(all.back_in_vowel_s), ms(all.back_in_consonant_s), heard(all.h_stops_s), heard(all.h_back_s), ms(all.fades_s), PERCENT * all.fades_share, ms(all.breath_s),
        told("lengths", &all.lengths, Law::fitted(&half.lengths).map(|l| (l, &other.lengths[..]))),
        told("voiceless onsets", &all.onsets, Law::fitted(&half.onsets).map(|l| (l, &other.onsets[..]))),
        told("voiced onsets", &all.voiced_onsets, Law::fitted(&half.voiced_onsets).map(|l| (l, &other.voiced_onsets[..]))),
        told("closures", &all.closures, Law::fitted(&half.closures).map(|l| (l, &other.closures[..]))),
        told_voiced(&all.voiced, &timing::voicing(&half.voiced)?, &other.voiced)
    );
    Ok((all, line))
}

/// How often each plosive is heard let go, by what comes after it: how many, of how many.
type LetGo = BTreeMap<(timing::Follows, String), (usize, usize)>;

/// A saying's plosives told among those heard, each by how it breaks the voice (measures.rs `breaks`).
fn let_go(heard: &mut LetGo, sounds: &[Sound], breaks: &[Option<Break>]) {
    for (k, found) in breaks.iter().enumerate() {
        let (Some(found), Some(follows)) = (found, timing::follows(sounds, k)) else { continue };
        let of = heard.entry((follows, sounds[k].phone.clone())).or_default();
        *of = (of.0 + usize::from(found.release_s.is_some()), of.1 + 1);
    }
}

/// How often each speaker of a corpus is heard to let each plosive go, by what comes after it: the share with a burst, of how many; and, as one more, the engine's readings.
fn releases(folder: &str, name: &str, readings: &[&str]) -> Result<(), String> {
    let corpus = corpora::corpus(name)?;
    let mut all: Vec<(String, LetGo)> = Vec::new();
    for speaker in corpus.speakers.keys() {
        let mut heard = LetGo::new();
        for r in recorded(Path::new(folder), name, corpus, speaker) {
            let (sound, rate, sentence) = Sentence::of(&r, &corpus.language)?;
            let sounds: Vec<Sound> = sentence.sounds.iter().map(|p| p.sound.clone()).collect();
            let_go(&mut heard, &sounds, &sentence.breaks(&sound, rate)?);
        }
        all.push((speaker.clone(), heard));
    }
    let mut engine = LetGo::new();
    for pair in readings.chunks_exact(PAIR) {
        let (sound, rate, segments) = said(pair[0], pair[1]);
        let_go(&mut engine, &words(pair[0]), &measures::breaks(&sound, rate, &segments)?);
    }
    all.push(("engine".into(), engine));
    for (speaker, heard) in &all {
        for ((follows, phone), (let_go, of)) in heard {
            println!("{speaker}\t{:?}\t{}\t{}\t{phone}\t{let_go}\t{of}", follows.next, if follows.same { "same" } else { "other" }, if follows.across { "across" } else { "within" });
        }
    }
    Ok(())
}

/// How often each speaker of a corpus taps a [t] or a [d] between a vowel, or one coloured as [ɹ] is, and another vowel: of how many their voice goes on through it, and how long it lasts in the median (ms), by whether that vowel begins another word and is stressed.
fn taps(folder: &str, name: &str) -> Result<(), String> {
    let corpus = corpora::corpus(name)?;
    let at_the_ridge = |name: &str| phone(name).is_some_and(|p| p.manner == Some(Manner::Plosive) && p.closure == phone("t").and_then(|t| t.closure.clone()));
    for speaker in corpus.speakers.keys() {
        let mut heard: BTreeMap<(String, bool, bool), Vec<(bool, f64)>> = BTreeMap::new();
        for r in recorded(Path::new(folder), name, corpus, speaker) {
            let (sound, rate, sentence) = Sentence::of(&r, &corpus.language)?;
            let breaks = sentence.breaks(&sound, rate)?;
            for (k, [before, here, after]) in sentence.sounds.array_windows().enumerate() {
                let between = environment::opens(&before.sound.phone) && is_nucleus(&after.sound.phone) && at_the_ridge(&here.sound.phone);
                let (true, Some((begin_s, end_s)), Some(stops_s)) = (between, here.said, breaks[k + 1].and_then(|found| found.stops_s)) else { continue };
                heard.entry((here.sound.phone.clone(), here.sound.word != after.sound.word, after.sound.stress > 0)).or_default().push((stops_s >= end_s - begin_s, (end_s - begin_s) * MS_PER_SECOND));
            }
        }
        for ((phone, across, stressed), all) in &heard {
            let lasts_ms = median(all.iter().map(|x| x.1).collect());
            println!("{speaker}\t{phone}\t{}\t{}\t{}\t{}\t{lasts_ms:.0}", if *across { "across" } else { "within" }, if *stressed { "stressed" } else { "unstressed" }, all.iter().filter(|x| x.0).count(), all.len());
        }
    }
    Ok(())
}

fn timing(folder: &str, name: &str, write: bool) {
    let corpus = corpora::corpus(name).unwrap_or_else(|e| fail(e));
    let measured: Vec<(String, Timed, String)> = std::thread::scope(|scope| {
        let each: Vec<_> = corpus.speakers.keys().map(|speaker| (speaker, scope.spawn(move || timed(folder, name, corpus, speaker)))).collect();
        each.into_iter().map(|(speaker, t)| t.join().unwrap_or_else(|_| fail(speaker)).map(|(timed, line)| (speaker.clone(), timed, line)).unwrap_or_else(|e| fail(e))).collect()
    });
    let mut speakers = BTreeMap::new();
    for (speaker, mut timed, line) in measured {
        println!("{line}");
        for law in [&mut timed.lengths, &mut timed.onsets, &mut timed.voiced_onsets, &mut timed.closures] {
            let pairs = law.after.values_mut().chain(law.before.values_mut()).flat_map(|of| of.values_mut());
            [&mut law.spread].into_iter().chain(law.contexts.values_mut()).chain(law.classes.values_mut()).chain(law.sounds.values_mut()).chain(law.within.values_mut().flatten()).chain(law.own.values_mut().flat_map(|of| of.values_mut())).chain(pairs).for_each(|x| *x = rounded(*x));
        }
        timed.voiced = timed.voiced.into_iter().map(|(name, law)| (name, rounded_law(law))).collect();
        [&mut timed.pause_s, &mut timed.pause_share, &mut timed.h_stops_s, &mut timed.h_back_s].into_iter().flatten().for_each(|x| *x = rounded(*x));
        [&mut timed.stops_s, &mut timed.last_voiced_s, &mut timed.back_in_vowel_s, &mut timed.back_in_consonant_s, &mut timed.fades_s, &mut timed.fades_share, &mut timed.breath_s].into_iter().for_each(|x| *x = rounded(*x));
        speakers.insert(speaker, timed);
    }
    if write {
        put("timing.json", corpus, &Measured { corpus: name.into(), speakers });
    }
}

/// A speaker's voice as its returns are read: its file, on the settings of voices/voice-returns.json with its own walls, airways and piriform fossa.
fn voice(id: &str, settings: &[String]) -> Voice {
    let voices = Voices::read(&blend::voices_file()).unwrap_or_else(|e| fail(e));
    let own = voices.beside(&[(id.into(), 1.0)]).unwrap_or_else(|e| fail(format!("{e} (vtl-blend list)")));
    let file = voices.file(&blend::synthesis_home(), id).unwrap_or_else(|e| fail(e));
    let args: Vec<String> = settings.iter().cloned().chain(own).collect();
    let mut voice = Voice::asked(&file, &args).unwrap_or_else(|e| fail(e));
    if asked_for(&args, muscles::ASKED).is_none() {
        muscles::File::open().and_then(|found| found.lay_on(&[(id.into(), 1.0)], &mut voice.speaker.glottis)).unwrap_or_else(|e| fail(e));
    }
    voice
}

/// What a speaker's returns tell of its voice as its folds part, shut and come back, a line a pressure.
fn told_returns(read: &Returns) -> String {
    let ms = |v: &[f64]| v.iter().map(|s| format!("{:4.0}", MS_PER_SECOND * s)).collect::<String>();
    let one = |(k, p): (usize, &f64)| format!("  pressure x{p}: {:.1} dB, arrives after {} ms at {:?} st, its folds waiting{} cm apart, stops after {} in a hiss and{} with the mouth open, back after{}, shut after {}, back from it after {}, ending after {}, behind a shut mouth {}\n", read.levels_db[k], ms(&read.arrives_s[k]), read.begun_st, read.waits_cm[k].iter().map(|cm| format!(" {cm:.2}")).collect::<String>(), ms(&read.stops_s[k..=k]), ms(&read.opened_s[k]), ms(&read.back_s[k]), ms(&read.shuts_s[k..=k]), ms(&read.opens_s[k..=k]), ms(&read.ends_s[k..=k]), ms(&read.closed_s[k..=k]));
    format!("widths beyond modal (cm) {:?}\n{}", read.widths_cm, read.pressures.iter().enumerate().map(one).collect::<String>())
}

/// A speaker's returns put in their file, each number of so many digits (`rounded`).
fn put_returns(mut file: parting::File, id: &str, mut read: Returns) {
    let rows = read.back_s.iter_mut().chain(&mut read.arrives_s).chain(&mut read.waits_cm).chain(&mut read.opened_s).chain(&mut read.sounds_st).chain(read.hisses_cm.values_mut());
    let each = [&mut read.stops_s, &mut read.shuts_s, &mut read.opens_s, &mut read.ends_s, &mut read.closed_s, &mut read.levels_db, &mut read.silent_cm, &mut read.quiet_cm];
    rows.chain(each).flatten().for_each(|x| *x = rounded(*x));
    file.speakers.insert(id.into(), read);
    std::fs::write(parting::File::path(), written(&file)).unwrap_or_else(|e| fail(e));
    println!("written: {}", parting::File::path());
}

/// The work a command's own settings ask for.
fn work_asked(asked: &[&str]) -> Work {
    let asked: Vec<String> = asked.iter().map(|a| a.to_string()).collect();
    Work::asked(&asked).unwrap_or_else(|e| fail(e))
}

/// A speaker's returns as they were read; where the work came to its time, the program ends as one that goes on by the same command.
fn as_read(id: &str, read: Result<Returns, String>) -> Returns {
    read.unwrap_or_else(|e| {
        if e == MORE_TO_DO {
            println!("{id}: {e}");
            std::process::exit(GOES_ON);
        }
        fail(format!("{id}: {e}"))
    })
}

fn returns(id: &str, asked: &[&str], write: bool) {
    let file = parting::File::open().unwrap_or_else(|e| fail(e));
    let voice = voice(id, &file.settings);
    let read = as_read(id, Returns::read(&voice, &file.read, &work_asked(asked)));
    println!("{id}: {}", told_returns(&read));
    for (k, p) in read.pressures.iter().enumerate() {
        println!("  pressure x{p}: gaps {}", read.hisses_cm.iter().map(|(name, cm)| format!("{name} {:.3}", cm[k])).collect::<Vec<_>>().join(" "));
        println!("    told and sounding (st from its rest pitch): {}", read.pitches_st.iter().zip(&read.sounds_st[k]).map(|(told, st)| format!("{told:.0}:{st:.1}")).collect::<Vec<_>>().join(" "));
    }
    if write {
        put_returns(file, id, read);
    }
}

/// One part of a speaker's returns read alone, and written beside what was read of the others before: how long its voice takes to arrive, and how far apart its folds wait for it (`Returns::begun`), or to end (`ends_s`); what it does as its folds part, shut and come back (`Returns::broken`); or each hiss's gap, and that again, the [s]'s gap being its own.
fn part(id: &str, which: &str, asked: &[&str]) {
    let file = parting::File::open().unwrap_or_else(|e| fail(e));
    let before = file.speakers.get(id).cloned().unwrap_or_else(|| fail(format!("{id}: its other returns are not read")));
    let (voice, how, work) = (voice(id, &file.settings), &file.read, work_asked(asked));
    let read = match which {
        "arrives" => before.begun(&voice, how, &work),
        "ends" => Returns::ends(&voice, how, &work).and_then(|ends_s| Returns { ends_s, ..before }.closed(&voice, how, &work)),
        "hisses" => parting::hisses_read(&voice, how, &work).and_then(|hisses_cm| Returns { hisses_cm, ..before }.broken(&voice, how, &work)),
        _ => before.broken(&voice, how, &work),
    };
    let read = as_read(id, read);
    println!("{id}: {}", told_returns(&read));
    put_returns(file, id, read);
}

/// What was measured of a corpus put in one of languages/' files, under its language.
fn put(file: &str, corpus: &Corpus, measured: &impl Serialize) {
    put_to(file, &corpus.measures, measured);
}

/// The same of the variety so named.
fn put_to(file: &str, tag: &str, measured: &impl Serialize) {
    let file = format!("{}/languages/{file}", musebots_vocaltract::home());
    let mut now: serde_json::Value = serde_json::from_str(&std::fs::read_to_string(&file).unwrap_or_else(|e| fail(e))).unwrap_or_else(|e| fail(e));
    now["languages"][tag] = serde_json::to_value(measured).unwrap_or_else(|e| fail(e));
    std::fs::write(&file, written(&now)).unwrap_or_else(|e| fail(e));
    println!("written: {file} {tag}");
}

/// A variety's law of phrasing (phrasing.rs), found on a corpus's first readers and judged on its others, and, asked to, written.
fn phrasing_of(tag: &str, file: &str, zip: &str, of: &str, write: bool) -> Result<(), String> {
    let (told, file, zip) = (phrasing::told(), Path::new(file), Path::new(zip));
    let read = phrasing::readers::sentences(file, told)?;
    let (found_on, others) = read.split_at(told.found_on.min(read.len()));
    let heard = |read: &[phrasing::readers::Read]| read.iter().map(|read| read.words.clone()).collect::<Vec<_>>();
    let name = file.file_name().map_or(String::new(), |name| name.to_string_lossy().into_owned());
    let mut law = told.law(&name, &heard(found_on)).ok_or("the sentences decide no law")?;
    let (tells, [theirs, ours, both]) = law.stands(told, &heard(others));
    println!("{} sentences, {} parts; on {} others: {:.1}% of what is uncertain told; they part them {theirs} times, the law {ours}, both {both}", found_on.len(), law.sum.len(), others.len(), PERCENT * tells);
    let (timed, ends_s) = phrasing::readers::silences(found_on, zip, of)?;
    law.rested(told, &timed, ends_s);
    println!("{} sentences timed; rests {:?}; between two {:.2} s", timed.len(), law.rests, law.ends_s);
    if write {
        let variety = musebots_vocaltract::varieties::name(tag).ok_or_else(|| format!("{tag}: no variety"))?;
        [&mut law.ends_s].into_iter().chain(law.sum.values_mut()).chain(law.rests.values_mut().flat_map(|rest| [&mut rest.share, &mut rest.from, &mut rest.lasts_s])).for_each(|x| *x = rounded(*x));
        put_to("phrasing.json", variety, &law);
    }
    Ok(())
}

fn beside(folder: &str, name: &str, speaker: &str, id: &str) {
    let corpus = corpora::corpus(name).unwrap_or_else(|e| fail(e));
    let said = recorded(Path::new(folder), name, corpus, speaker);
    let one = said.iter().find(|r| r.id == id).unwrap_or_else(|| fail(format!("{speaker}: no sentence {id}")));
    println!("{}", one.text);
    println!("  labels: {}", one.labels.iter().map(|l| if l.phone.is_empty() { format!("({:.0})", MS_PER_SECOND * (l.end_s - l.begin_s)) } else { l.phone.clone() }).collect::<Vec<_>>().join(" "));
    let (_, _, sentence) = heard(one, &corpus.language);
    let of = |t: f64| one.labels.iter().find(|l| l.begin_s == t).map_or("", |l| l.phone.as_str());
    let line = |p: &musebots_vocaltract::recorded::Placed| match p.said {
        _ if p.sound.phone.is_empty() => p.said.map_or("|".to_string(), |(a, b)| format!("(paused {:.0})", MS_PER_SECOND * (b - a))),
        None => format!("{}{}:-", marked(p.sound.stress), p.sound.phone),
        Some((a, b)) => format!("{}{}:{}{:.0}", marked(p.sound.stress), p.sound.phone, if of(a) == p.sound.phone { String::new() } else { format!("{}=", of(a)) }, MS_PER_SECOND * (b - a)),
    };
    println!("  read: {}", sentence.sounds.iter().map(line).collect::<Vec<_>>().join(" "));
    println!("  pauses where the reader's are: {:?} ms", sentence.pauses.iter().map(|s| (MS_PER_SECOND * s).round()).collect::<Vec<_>>());
}

/// Each phone's courses in one speaker's speech: their mean, and how many.
type Courses = BTreeMap<String, (Course, usize)>;

fn gathered(read: impl Iterator<Item = (Vec<f64>, f64, Vec<Segment>)>) -> Courses {
    let mut out: BTreeMap<String, Vec<Course>> = BTreeMap::new();
    for (sound, rate, segments) in read {
        for (s, course) in segments.iter().zip(courses(&sound, rate, &segments).unwrap_or_else(|e| fail(e))) {
            if let Some(course) = course {
                out.entry(s.phone.clone()).or_default().push(course);
            }
        }
    }
    let mean = |list: &[Course]| -> Course { std::array::from_fn(|t| std::array::from_fn(|b| list.iter().map(|c| c[t][b]).sum::<f64>() / list.len() as f64)) };
    out.into_iter().map(|(phone, list)| (phone, (mean(&list), list.len()))).collect()
}

/// vtl-say's report.
fn reported(report: &str) -> serde_json::Value {
    serde_json::from_str(&std::fs::read_to_string(report).unwrap_or_else(|e| fail(e))).unwrap_or_else(|e| fail(e))
}

/// The phones of vtl-say's report, each with its stress and its word.
fn words(report: &str) -> Vec<Sound> {
    let report = reported(report);
    let phones = report["phones"].as_array().unwrap_or_else(|| fail("a report without phones"));
    phones.iter().filter(|p| p["duration"].as_f64().is_some_and(|d| d > 0.0)).map(|p| Sound { phone: musebots_vocaltract::hisses::counted(p["sampa"].as_str().unwrap_or("")).into(), stress: p["stress"].as_u64().unwrap_or(0) as u8, word: p["word"].as_i64().map(|at| at as i32), closes: serde_json::from_value(p["closes"].clone()).unwrap_or_else(|e| fail(e)) }).collect()
}

/// vtl-say's report and its sound: the sound, its rate, its phones as segments.
fn said(report: &str, sound: &str) -> (Vec<f64>, f64, Vec<Segment>) {
    readings::said(report, sound).unwrap_or_else(|e| fail(e))
}

fn sounds(folder: &str, name: &str, every: usize, readings: &[&str]) {
    let corpus = corpora::corpus(name).unwrap_or_else(|e| fail(e));
    let speakers: Vec<Courses> = corpus
        .speakers
        .keys()
        .map(|speaker| {
            gathered(recorded(Path::new(folder), name, corpus, speaker).iter().step_by(every).map(|r| segments_of(r, &corpus.language)))
        })
        .collect();
    let engine = gathered(readings.chunks_exact(PAIR).map(|pair| said(pair[0], pair[1])));
    println!("dB against the utterance's vowels; bands from {BANDS_HZ:?} Hz; each sound's thirds in turn");
    let mut lines: Vec<(f64, String)> = Vec::new();
    for (phone, (first, _)) in &speakers[0] {
        let of: Vec<&(Course, usize)> = speakers.iter().filter_map(|s| s.get(phone)).collect();
        let at = |t: usize, b: usize| of.iter().map(|c| c.0[t][b]).sum::<f64>() / of.len() as f64;
        let said: usize = of.iter().map(|c| c.1).sum();
        let row = |cell: &dyn Fn(usize, usize) -> f64| (0..first.len()).map(|t| (0..first[t].len()).map(|b| format!("{:4.0}", cell(t, b))).collect::<String>()).collect::<Vec<_>>().join(" |");
        let mut line = format!("{phone:4} recorded {said:6}: {}", row(&at));
        let mut beyond = 0.0;
        if let Some((course, n)) = engine.get(phone) {
            let past = |t: usize, b: usize| {
                let (low, high) = of.iter().map(|c| c.0[t][b]).fold((f64::MAX, f64::MIN), |s, x| (s.0.min(x), s.1.max(x)));
                (course[t][b] - high).max(low - course[t][b]).max(0.0)
            };
            let cells = (first.len() * first[0].len()) as f64;
            beyond = ((0..first.len()).flat_map(|t| (0..first[t].len()).map(move |b| (t, b))).map(|(t, b)| past(t, b).powi(2)).sum::<f64>() / cells).sqrt();
            line += &format!("\n     engine's {n:7}: {}   {beyond:.1} beyond every speaker", row(&|t, b| course[t][b] - at(t, b)));
        }
        lines.push((beyond, line));
    }
    lines.sort_by(|a, b| b.0.total_cmp(&a.0));
    lines.iter().for_each(|(_, line)| println!("{line}"));
}

/// A board's line for one sound: how many, how far off, and by each kind of measure how far off most of it is, in its unit and in people's spreads.
fn board_line(name: &str, s: &Stand) -> String {
    let cell = |kind: Of| s.by(kind).map_or(format!("{:>12}", "-"), |(off, z)| format!("{off:6.0} {z:4.1} "));
    format!("{:9} {:4} {:4.1} |{}", if name.is_empty() { "silence" } else { name }, s.said, s.score(), Of::ALL.map(cell).concat())
}

/// How far a board's sounds must have moved to be told, in people's spreads.
const MOVED: f64 = 0.3;

/// Sentences said as a speaker said them, beside all of the corpus's (src/scoreboard.rs).
fn scoreboard(folder: &str, name: &str, speaker: &str, readings: &str, asked: &[String]) -> Result<(), String> {
    let corpus = corpora::corpus(name)?;
    let kept = |path: &str| -> Result<Board, String> { musebots_vocaltract::read_json(path) };
    let mut ids: Vec<String> = std::fs::read_dir(readings).map_err(|e| format!("{readings}: {e}"))?.filter_map(|f| f.ok()?.file_name().to_str()?.strip_suffix(".f32").map(str::to_string)).collect();
    ids.sort();
    let mut people: BTreeMap<&str, Sayings> = BTreeMap::new();
    let mut sounds: BTreeMap<String, Vec<Sound>> = BTreeMap::new();
    let mut ours = Sayings::new();
    for one in corpus.speakers.keys() {
        for r in recorded(Path::new(folder), name, corpus, one).iter().filter(|r| ids.contains(&r.id)) {
            let (sound, rate, sentence) = heard(r, &corpus.language);
            people.entry(one).or_default().insert(r.id.clone(), Saying::recorded(&sound, rate, &sentence)?);
            if one == speaker {
                let at = |ends: &str| format!("{readings}/{}.{ends}", r.id);
                let (sound, rate, segments) = said(&at("json"), &at("f32"));
                ours.insert(r.id.clone(), Saying::ours(&sound, rate, &segments, &sentence).map_err(|e| format!("{}: {e}", r.id))?);
                sounds.insert(r.id.clone(), sentence.sounds.into_iter().map(|p| p.sound).filter(|s| !s.phone.is_empty()).collect());
            }
        }
    }
    let places = asked.iter().any(|a| a == "places");
    let own = people.get(speaker).ok_or_else(|| format!("{speaker} is none of {name}'s"))?;
    let beside = Comparison::of(&ours, &people.values().collect::<Vec<_>>(), &sounds, places);
    let board = beside.board();
    let theirs = Comparison::of(own, &people.iter().filter(|(who, _)| **who != speaker).map(|(_, s)| s).collect::<Vec<_>>(), &sounds, places).board();
    println!("{} sentences, in people's own spreads: the voice {:.2} off, {speaker} beside the others {:.2}", ours.len(), board.score(), theirs.score());
    println!("{:9} {:>4} {:>4} |{}", "", "said", "off", Of::ALL.map(|kind| format!("{:>11} ", format!("{kind:?} {}", kind.unit().0))).concat());
    for (who, of) in [("the voice", &board), (speaker, &theirs)] {
        println!("{who:14} {:5.2} |{}", of.score(), Of::ALL.map(|kind| format!("{:11.2} ", of.by(kind))).concat());
    }
    let mut lines: Vec<(&String, &Stand)> = board.sounds.iter().collect();
    let weight = |(name, s): &(&String, &Stand)| s.said as f64 * (s.score().powi(2) - theirs.sounds.get(*name).map_or(0.0, |t| t.score().powi(2)));
    lines.sort_by(|a, b| weight(b).total_cmp(&weight(a)));
    for (name, s) in &lines {
        println!("{}", board_line(name, s));
    }
    if let Some(path) = asked_for(asked, "against") {
        let before = kept(path)?;
        println!("since {path}: {:.2} to {:.2}", before.score(), board.score());
        let mut moved: Vec<(f64, String)> = Vec::new();
        for (name, now) in &board.sounds {
            let Some(was) = before.sounds.get(name) else { continue };
            for kind in Of::ALL {
                let (Some((from, z0)), Some((to, z1))) = (was.by(kind), now.by(kind)) else { continue };
                moved.push((z1 - z0, format!("{name:9} {kind:?}: {from:.0} to {to:.0} {}, {z0:.1} to {z1:.1} off", kind.unit().0)));
            }
        }
        moved.sort_by(|a, b| b.0.total_cmp(&a.0));
        println!("gone further:");
        moved.iter().filter(|(by, _)| *by > MOVED).for_each(|(_, line)| println!("  {line}"));
        println!("come nearer:");
        moved.iter().rev().filter(|(by, _)| *by < -MOVED).for_each(|(_, line)| println!("  {line}"));
    }
    if let Some(path) = asked_for(asked, "to") {
        std::fs::write(path, written(&board)).map_err(|e| format!("{path}: {e}"))?;
    }
    if let Some(path) = asked_for(asked, "tokens") {
        let cell = |x: Option<f64>| x.map_or("-".to_string(), |x| format!("{x:.3}"));
        let line = |t: &Compared| format!("{}\t{}\t{}\t{}\t{}\n", t.id, t.at.0, u8::from(t.at.1), t.name, (0..MEASURES).map(|m| cell(beside.far(t, m))).collect::<Vec<_>>().join("\t"));
        std::fs::write(path, beside.tokens.iter().map(line).collect::<String>()).map_err(|e| format!("{path}: {e}"))?;
    }
    Ok(())
}

/// Every sound that resonates, one a line: who said it, its phone, stress, neighbours and length (ms), and its resonances (Hz).
fn formants(folder: &str, name: &str, every: usize, readings: &[&str]) {
    let corpus = corpora::corpus(name).unwrap_or_else(|e| fail(e));
    let show = |who: &str, id: &str, (sound, rate, segments): (Vec<f64>, f64, Vec<Segment>)| {
        let found = measures::formants(&sound, rate, &segments).unwrap_or_else(|e| fail(e));
        let near = |k: Option<usize>| k.and_then(|k| segments.get(k)).map_or("|", |s| if s.phone.is_empty() { "|" } else { &s.phone });
        for (k, (s, read)) in segments.iter().zip(&found).enumerate().filter(|(_, (s, _))| s.part != Part::Pause) {
            let at = |f: &Option<[Peak; TRIPLE]>, of: fn(&Peak) -> f64| f.map_or("- - -".to_string(), |f| f.map(|p| format!("{:.0}", of(&p))).join(" "));
            let length = MS_PER_SECOND * (s.end_s - s.begin_s);
            println!("{who} {id} {} {} {} {} {length:.0} {} {}", s.phone, s.stress, near(k.checked_sub(1)), near(Some(k + 1)), read.each_ref().map(|f| at(f, |p| p.hz)).join(" "), at(&read[1], |p| p.width_hz));
        }
    };
    for speaker in corpus.speakers.keys() {
        for r in recorded(Path::new(folder), name, corpus, speaker).iter().step_by(every) {
            show(speaker, &r.id, segments_of(r, &corpus.language));
        }
    }
    readings.chunks_exact(PAIR).for_each(|pair| show("engine", pair[0].rsplit('/').next().unwrap_or(pair[0]), said(pair[0], pair[1])));
}

/// What stands beside a sound, as its voicing hears it.
fn neighbour(s: Option<&Segment>) -> &'static str {
    match s.and_then(|s| Some((s, phone(&s.phone)?))) {
        None => "pause",
        Some((s, p)) if p.voiced == Some(false) || s.phone == "h" => "voiceless",
        Some(_) => "voiced",
    }
}

/// Each sound's voicing by third, with what stands beside it.
type Voicings = BTreeMap<(String, &'static str, &'static str), Vec<[f64; TRIPLE]>>;

fn voicings(read: impl Iterator<Item = (Vec<f64>, f64, Vec<Segment>)>) -> Voicings {
    let mut out = Voicings::new();
    for (sound, rate, segments) in read {
        let found = measures::voicing(&sound, rate, &segments).unwrap_or_else(|e| fail(e));
        for (k, (s, thirds)) in segments.iter().zip(found).enumerate().filter(|(_, (s, _))| s.part != Part::Pause) {
            let beside = (neighbour(k.checked_sub(1).and_then(|k| segments.get(k))), neighbour(segments.get(k + 1)));
            out.entry((s.phone.clone(), beside.0, beside.1)).or_default().push(thirds);
        }
    }
    out
}

fn voicing(folder: &str, name: &str, every: usize, readings: &[&str]) {
    let corpus = corpora::corpus(name).unwrap_or_else(|e| fail(e));
    let said_by = |speaker: &String| recorded(Path::new(folder), name, corpus, speaker);
    let people = voicings(corpus.speakers.keys().flat_map(said_by).step_by(every).map(|r| segments_of(&r, &corpus.language)));
    let engine = voicings(readings.chunks_exact(PAIR).map(|pair| said(pair[0], pair[1])));
    let mean = |v: &[[f64; TRIPLE]]| (0..TRIPLE).map(|k| format!("{:4.0}", PERCENT * v.iter().map(|x| x[k]).sum::<f64>() / v.len() as f64)).collect::<String>();
    println!("per cent of each third voiced: the speakers' (how many), then the engine's (how many)");
    for ((phone, before, after), v) in &people {
        let own = engine.get(&(phone.clone(), *before, *after));
        if own.is_some() || engine.is_empty() {
            println!("{phone:4} after {before:9} before {after:9} {} ({:4})  {} ({})", mean(v), v.len(), own.map_or(String::new(), |v| mean(v)), own.map_or(0, Vec::len));
        }
    }
}

/// Where a consonant stands in its word, as its break in the voice hears it: what is before it and what after.
fn stands(sounds: &[Sound], k: usize) -> (&'static str, &'static str) {
    let beside = |i: Option<usize>| i.and_then(|i| sounds.get(i)).filter(|s| !s.phone.is_empty() && s.word == sounds[k].word);
    let before = match beside(k.checked_sub(1)) {
        None => "first",
        Some(s) if hisses(&s.phone) => "after a hiss",
        Some(_) => "inside",
    };
    let after = match beside(Some(k + 1)) {
        None => "last",
        Some(s) if is_nucleus(&s.phone) && s.stress == 1 => "stressed vowel",
        Some(s) if is_nucleus(&s.phone) => "weaker vowel",
        Some(s) if phone(&s.phone).is_some_and(|p| p.kind == Kind::Glide || p.manner == Some(Manner::Lateral)) => "glide, liquid",
        Some(_) => "consonant",
    };
    (before, after)
}

/// Each consonant's breaks in the voice and its length (s), by where it stands.
type Breaks = BTreeMap<(String, &'static str, &'static str), Vec<(Break, f64)>>;

fn broken(read: impl Iterator<Item = (Vec<f64>, f64, Vec<(Sound, Segment)>)>) -> Breaks {
    let mut out = Breaks::new();
    for (sound, rate, placed) in read {
        let (sounds, segments): (Vec<Sound>, Vec<Segment>) = placed.into_iter().unzip();
        for (k, found) in measures::breaks(&sound, rate, &segments).unwrap_or_else(|e| fail(e)).into_iter().enumerate() {
            let Some(found) = found else { continue };
            let (before, after) = stands(&sounds, k);
            out.entry((sounds[k].phone.clone(), before, after)).or_default().push((found, segments[k].end_s - segments[k].begin_s));
        }
    }
    out
}

fn onsets(folder: &str, name: &str, every: usize, readings: &[&str]) {
    let corpus = corpora::corpus(name).unwrap_or_else(|e| fail(e));
    let said_by = |speaker: &String| recorded(Path::new(folder), name, corpus, speaker);
    let people = broken(corpus.speakers.keys().flat_map(said_by).step_by(every).map(|r| {
        let (sound, rate, sentence) = heard(&r, &corpus.language);
        (sound, rate, sentence.placed())
    }));
    let engine = broken(readings.chunks_exact(PAIR).map(|pair| {
        let (sound, rate, segments) = said(pair[0], pair[1]);
        (sound, rate, words(pair[0]).into_iter().zip(segments).collect())
    }));
    let row = |v: &[(Break, f64)]| {
        let median = |of: &dyn Fn(&(Break, f64)) -> Option<f64>| {
            let x: Vec<f64> = v.iter().filter_map(of).collect();
            if x.is_empty() { "     -".to_string() } else { format!("{:6.0}", MS_PER_SECOND * median(x)) }
        };
        format!("{} {} {} {} ({:4})", median(&|(b, _)| b.stops_s), median(&|(b, _)| b.release_s), median(&|(b, _)| Some(b.starts_s? - b.release_s?)), median(&|(b, length)| Some(b.starts_s? - length)), v.len())
    };
    println!("ms: the voice stops after the consonant's beginning, its closure held, its voice onset time, the voice back after its end: the speakers' (how many), then the engine's");
    for (at, v) in &people {
        let own = engine.get(at);
        if own.is_some() || engine.is_empty() {
            println!("{:3} {:12} {:14} {}  {}", at.0, at.1, at.2, row(v), own.map_or(String::new(), |v| row(v)));
        }
    }
}

/// Where a sound is read as it goes: shares of its length (measures.rs reads a recorded one's there).
const AT: [f64; 3] = [0.2, 0.5, 0.8];

/// A sound's phone, whether a vowel follows it, how far the body's tract is from the speaker's at each of `AT` (cents), and where it stands: its sentence, its neighbours and its length.
type Reached = (String, bool, [Option<Three>; TRIPLE], String);

/// A body's own resonances for a sound of the language's, near its beginning, about its middle and near its end.
fn own(body: &mut VocalTract, still: &mut Still, name: &str) -> Option<[Option<Three>; TRIPLE]> {
    let mut read = |shape: &str| -> Option<Three> {
        body.calculate(&body.shape(shape)?);
        still.forget();
        <Three>::try_from(still.resonances(&body.tube(), TRIPLE)).ok()
    };
    match phone(name)?.kind {
        Kind::Diphthong => Some([read(&said_shape(name, 1)), None, read(&said_shape(name, PAIR))]),
        Kind::Vowel | Kind::Glide => Some([None, read(&said_shape(name, 1)), None]),
        _ => Some([None, read(&format!("{}(a)", phone(name)?.oral.clone()?)), None]),
    }
}

/// Sounds laid on the body by the rules at the times they were said, the first `start_end_pause_s` after the score begins, the tongue going as the language's does.
fn laid_as_said(segments: &[Segment], names: &[String], (moves, language): (&Moves, &str), (tract, glottis): (&mut VocalTract, &Glottis2025)) -> (GesturalScore, Curves) {
    let first = segments.first().map_or(0.0, |s| s.begin_s);
    let crosses = crossings::of(language);
    let (mut laid, mut at) = (vec![Laid { name: String::new(), duration_s: rules24().start_end_pause_s, labels: Vec::new() }], 0.0);
    for (s, name) in segments.iter().zip(names) {
        let begin = s.begin_s - first;
        if begin > at {
            laid.push(Laid { name: String::new(), duration_s: begin - at, labels: Vec::new() });
        }
        laid.push(Laid { name: name.clone(), duration_s: s.end_s - s.begin_s, labels: moves.goes(&s.phone, s.end_s - s.begin_s, None).labels().into_iter().chain(crosses.map(|by| by.to(&s.phone).label())).collect() });
        at = s.end_s - first;
    }
    let mut score = GesturalScore::new();
    score.from_segments_with(&laid, tract, &mut |_, _| {}, &Laying { standing: true, ..Laying::default() });
    let curves = score.curves(tract, glottis);
    (score, curves)
}

/// Each sound's shape on a tract: its own by its place where the tract has one, else its plain one.
fn shapes_of(sentence: &Sentence, segments: &[Segment], tract: &VocalTract) -> Vec<String> {
    let shaped = |name: &String| tract.shape(&said_shape(name, 1)).is_some();
    sentence.by_place().into_iter().zip(segments).map(|(placed, s)| Some(placed.phone).filter(shaped).unwrap_or(s.phone.clone())).collect()
}

/// One sentence laid on the body by the rules at the times it was said, and its tract's resonances beside the speaker's.
fn reached_in(r: &Recorded, corpus: &Corpus, (speaker, moves): (&Sounds, &Moves), (tract, glottis): (&mut VocalTract, &Glottis2025), still: &mut Still, sizes: &BTreeMap<String, Three>) -> Vec<Reached> {
    let (sound, rate, sentence) = heard(r, &corpus.language);
    let segments = sentence.segments();
    let names = shapes_of(&sentence, &segments, tract);
    let read = measures::formants(&sound, rate, &segments).unwrap_or_else(|e| fail(e));
    let lead = rules24().start_end_pause_s;
    let Some(first) = segments.first().map(|s| s.begin_s) else { return Vec::new() };
    let (_, curves) = laid_as_said(&segments, &names, (moves, &corpus.language), (tract, glottis));
    let mut out = Vec::new();
    for (k, s) in segments.iter().enumerate() {
        let (Some(size), Some(_)) = (sizes.get(&names[k]), speaker.get(&names[k])) else { continue };
        let before_vowel = segments.get(k + 1).is_some_and(|n| n.part == Part::Nucleus);
        let far = std::array::from_fn(|i| {
            let said = read[k][i]?;
            let t = (lead + s.begin_s - first + AT[i] * (s.end_s - s.begin_s)) * CURVE_SAMPLING_RATE as f64;
            let shape: [f64; NUM_PARAMS] = std::array::from_fn(|p| curves.tract[p][t.round() as usize]);
            tract.calculate(&shape);
            still.forget();
            let here = <Three>::try_from(still.resonances(&tract.tube(), TRIPLE)).ok()?;
            Some(std::array::from_fn(|f| ratio_cents(here[f] / (said[f].hz * size[f]))))
        });
        let beside = |k: Option<usize>| k.and_then(|k| segments.get(k)).map(|s| s.phone.as_str()).filter(|name| !name.is_empty()).unwrap_or("|");
        let stood = format!("{} {} {} {} {:.0}", r.id, beside(k.checked_sub(1)), names[k], beside(Some(k + 1)), MS_PER_SECOND * (s.end_s - s.begin_s));
        out.push((s.phone.clone(), before_vowel, far, stood));
    }
    out
}

/// Sentences of a speaker's said by a body in their rhythm and their melody, each's sound and report written in `to`.
fn said_so(folder: &str, name: &str, speaker: &str, body: &str, to: &str, sentences: &str, asked: &[String]) -> Result<(), String> {
    let corpus = corpora::corpus(name)?;
    let (voice, settings) = Voice::reader_with(body, asked, |file| blend::speaking(file, Some(&corpus.language)))?;
    let tail_s = number(asked, "tail")?;
    let all = recorded(Path::new(folder), name, corpus, speaker);
    let version = asked_for(asked, "version").ok_or("version= is asked for (none is assumed)")?;
    for id in sentences.split(',') {
        let sentence = all.iter().find(|r| r.id == id).ok_or_else(|| format!("{speaker} said no {id}"))?;
        let mut reading = as_said(sentence, &corpus.language, &settings)?;
        performed::written(Path::new(to), id, &voice.say(&mut reading, &settings, tail_s, version)?)?;
    }
    Ok(())
}

/** Every so many of a speaker's sentences performed by a body as the speaker said them and not sounded, each one's sounds
(name, beginning and end, s) and where an articulograph's six places are all through it (s, then each one's way to the front
and up, cm) in a file of the folder. */
fn moved(folder: &str, name: &str, speaker: &str, body: &str, to: &str, every: usize, asked: &[String]) -> Result<(), String> {
    let corpus = corpora::corpus(name)?;
    let (voice, settings) = Voice::reader_with(body, asked, |file| blend::speaking(file, Some(&corpus.language)))?;
    let tail_s = number(asked, "tail")?;
    let points = ema::coils();
    for sentence in recorded(Path::new(folder), name, corpus, speaker).iter().step_by(every) {
        let mut reading = as_said(sentence, &corpus.language, &settings)?;
        let mut tract = voice.speaker.tract.clone();
        let mut told = String::new();
        for said in voice.perform(&mut reading, &settings, &mut tract, tail_s)? {
            for sound in &said.sounds {
                told += &format!("sound\t{}\t{:.4}\t{:.4}\n", sound.phone, said.origin_s + sound.begin_s, said.origin_s + sound.end_s);
            }
            let places = ema::places(&said.score, &said.curves, &mut voice.technique.motion.sounding(&tract).into_owned(), &points);
            for (frame, place) in places.iter().enumerate() {
                let place: Vec<String> = place.iter().map(|x| format!("{x:.4}")).collect();
                told += &format!("at\t{:.4}\t{}\n", said.origin_s + frame as f64 / ema::EMA_SAMPLING_RATE_HZ, place.join("\t"));
            }
        }
        let file = Path::new(to).join(format!("{}.tsv", sentence.id));
        std::fs::write(&file, told).map_err(|e| format!("{}: {e}", file.display()))?;
    }
    Ok(())
}

/// A body as a voice is played with it, its own anatomy laid, and the switches `settings` ask its walls, airways and pockets by: what is read of it held still is then what is heard of it.
fn played(file: &str, settings: &[String]) -> Result<(Speaker, Vec<String>), String> {
    let mut body = Voice::asked(file, settings)?.speaker;
    lay_passages(&mut body.tract)?;
    Ok((body, PassiveModel::acoustics(settings).ok_or("acoustics= is asked for (none is assumed)")?))
}

/** What a voice's resonances do as its mouth goes evenly from one shape to another: at each tenth of the way, how much of each
resonance's own way (in its logarithm) is behind it, the first two's. */
fn ways(file: &str, shapes: &[&str], settings: &[String]) -> Result<(), String> {
    const STEPS: usize = 10;
    let (mut body, switches) = played(file, settings)?;
    let mut still = Still::new(&body.tract, &switches);
    for pair in shapes.chunks_exact(PAIR) {
        let [from, to] = [pair[0], pair[1]].map(|name| body.tract.shape(name).ok_or_else(|| format!("{name}: no such shape")));
        let (from, to) = (from?, to?);
        let mut at = Vec::new();
        for k in 0..=STEPS {
            let share = k as f64 / STEPS as f64;
            let between: [f64; NUM_PARAMS] = std::array::from_fn(|m| from[m] + share * (to[m] - from[m]));
            body.tract.calculate(&between);
            still.forget();
            at.push(<Three>::try_from(still.resonances(&body.tract.tube(), TRIPLE)).map_err(|_| format!("{} {}: not three resonances at {share}", pair[0], pair[1]))?.map(f64::ln));
        }
        let whole: Three = std::array::from_fn(|f| at[STEPS][f] - at[0][f]);
        let sounds = |k: usize| at[k].map(|x| format!("{:.0}", x.exp())).join(" ");
        println!("{} ({} Hz) > {} ({} Hz): {} cents", pair[0], sounds(0), pair[1], sounds(STEPS), whole.map(|x| format!("{:.0}", x * CENTS_PER_OCTAVE / std::f64::consts::LN_2)).join(" "));
        for f in 0..PAIR {
            println!("  resonance {}: {}", f + 1, at.iter().map(|x| format!("{:.2}", (x[f] - at[0][f]) / whole[f])).collect::<Vec<_>>().join(" "));
        }
    }
    Ok(())
}

fn reached(folder: &str, name: &str, every: usize, file: &str, each: bool, settings: &[String]) {
    let corpus = corpora::corpus(name).unwrap_or_else(|e| fail(e));
    let language = resonances::language(&corpus.language).unwrap_or_else(|| fail(format!("{}: no resonances measured", corpus.language)));
    let (mut body, switches) = played(file, settings).unwrap_or_else(|e| fail(e));
    let mut still = Still::new(&body.tract, &switches);
    let bodys: BTreeMap<&str, [Option<Three>; TRIPLE]> = language.phones().filter_map(|p| Some((p, own(&mut body.tract, &mut still, p)?))).collect();
    let mut all: Vec<Reached> = Vec::new();
    for (speaker, Spoken { sounds, moves }) in &language.speakers {
        let sizes: BTreeMap<String, Three> = sounds
            .iter()
            .filter_map(|(p, ends)| {
                let mine: Vec<&Three> = bodys.get(p.as_str())?.iter().flatten().collect();
                (mine.len() == ends.len()).then(|| (p.clone(), std::array::from_fn(|f| (mine.iter().zip(ends).map(|(a, b)| (a[f] / b[f]).ln()).sum::<f64>() / ends.len() as f64).exp())))
            })
            .collect();
        let said = recorded(Path::new(folder), name, corpus, speaker);
        let some: Vec<&Recorded> = said.iter().step_by(every).collect();
        let begin = || (body.tract.clone(), Still::new(&body.tract, &switches));
        all.extend(shared(several(some.len()), &some, begin, |(tract, still), r| reached_in(r, corpus, (sounds, moves), (tract, &body.glottis), still, &sizes)).into_iter().flatten());
    }
    let mut groups: BTreeMap<(String, bool), Vec<&[Option<Three>; TRIPLE]>> = BTreeMap::new();
    let three = |x: &Option<Three>| x.map_or("- - -".to_string(), |x| x.map(|x| format!("{x:.0}")).join(" "));
    for (_, _, far, stood) in all.iter().filter(|_| each) {
        println!("{stood} {}", far.each_ref().map(three).join(" "));
    }
    for (phone, before_vowel, far, _) in &all {
        groups.entry((phone.clone(), *before_vowel)).or_default().push(far);
    }
    println!("cents from what the speakers did: first, second and third resonance, each near the sound's beginning, about its middle and near its end");
    for ((phone, before_vowel), far) in &groups {
        let row = |f: usize| (0..TRIPLE).map(|i| format!("{:6.0}", median(far.iter().filter_map(|x| x[i].map(|x| x[f])).filter(|x| x.is_finite()).collect()))).collect::<String>();
        println!("{phone:4} {:12} {:5} {}", if *before_vowel { "before vowel" } else { "" }, far.len(), (0..TRIPLE).map(row).collect::<Vec<_>>().join(" |"));
    }
    for f in 0..TRIPLE {
        let size: Vec<f64> = all.iter().flat_map(|(_, _, far, _)| far.iter().flatten().map(|x| x[f].abs()).filter(|x| x.is_finite())).collect();
        println!("resonance {}: half of all within {:.0} cents", f + 1, median(size));
    }
}

/// A sentence's vowels as its speaker's accents are fitted on them, and how far its phrases' ends, those voiced past their last vowels, lie from these (st): where the sentence is over, and where it goes on.
type Accented = (Vec<accents::Token>, Vec<f64>, Vec<f64>);

fn accented(sentence: &Sentence, sound: &[f64], rate: f64) -> Result<Accented, String> {
    let mut found = measures::accents(sound, rate, &sentence.segments())?.into_iter();
    let heard: Vec<measures::Accented> = sentence.sounds.iter().map(|p| p.said.and_then(|_| found.next()).unwrap_or_default()).collect();
    let sounds: Vec<Sound> = sentence.sounds.iter().map(|p| p.sound.clone()).collect();
    let (mut vowels, mut over, mut goes_on) = (Vec::new(), Vec::new(), Vec::new());
    for (k, (sound, here)) in sounds.iter().zip(&heard).enumerate() {
        let places = accents::places(&sounds, k);
        if !places.is_empty() {
            vowels.push(accents::Token { phone: sound.phone.clone(), places, st: here.st, db: here.db });
        }
        let Some(closes) = sound.closes else { continue };
        let within = phrase(&sounds, k);
        let Some(last) = within.clone().rev().find(|&j| is_nucleus(&sounds[j].phone)) else { continue };
        let ends = heard[last + 1..within.end].iter().flat_map(|a| a.st).rev().find_map(|x| x);
        if let (Some(from), Some(to)) = (heard[last].st[2], ends) {
            (if closes == End::GoesOn { &mut goes_on } else { &mut over }).push(to - from);
        }
    }
    Ok((vowels, over, goes_on))
}

/// A law of accents as it is told: how far the vowels lie from their sentence's, from it and from the other half's, what each place adds and each vowel's own.
fn told_accents(what: &str, all: &accents::Law, half: &accents::Law, other: &[accents::Token], of: fn(&accents::Token) -> [Option<f64>; TRIPLE]) -> String {
    let off: Vec<f64> = other.iter().flat_map(|t| of(t).into_iter().zip(half.at(Some(&t.phone), &t.places)).filter_map(|(x, law)| Some((x? - law).abs())).collect::<Vec<_>>()).collect();
    let line = |name: String, x: &accents::Thirds| format!("    {name:16} {}", x.iter().map(|x| format!("{x:6.2}")).collect::<String>());
    let places = all.places.iter().map(|(p, x)| line(format!("{p:?}"), x)).collect::<Vec<_>>().join("\n");
    let own = all.own.iter().map(|(p, x)| format!("{p} {}", x.iter().map(|x| format!("{x:.1}")).collect::<Vec<_>>().join("/"))).collect::<Vec<_>>().join(", ");
    format!("  {what}: {:.2} from their sentence's in the mean, {:.2} about the law and {:.2} about the other half's\n{places}\n    {own}", all.moves, all.spread, off.iter().sum::<f64>() / off.len().max(1) as f64)
}

fn accents_of(folder: &str, name: &str, write: bool) {
    let corpus = corpora::corpus(name).unwrap_or_else(|e| fail(e));
    let of = |speaker: &str| -> Result<(accents::Speaker, String), String> {
        let each = recorded(Path::new(folder), name, corpus, speaker)
            .iter()
            .map(|r| {
                let (sound, rate, sentence) = Sentence::of(r, &corpus.language)?;
                accented(&sentence, &sound, rate).map_err(|e| format!("{speaker} {}: {e}", r.id))
            })
            .collect::<Result<Vec<Accented>, String>>()?;
        let vowels = |of: &[Accented]| of.iter().flat_map(|p| p.0.clone()).collect::<Vec<_>>();
        let law = |of: &[Accented]| accents::Speaker::fitted(&vowels(of), of.iter().flat_map(|p| p.1.clone()).collect(), of.iter().flat_map(|p| p.2.clone()).collect());
        let (half, other) = each.split_at(each.len() / 2);
        let (all, half, other) = (law(&each)?, law(half)?, vowels(other));
        let told = [told_accents("pitch (st)", &all.pitch, &half.pitch, &other, |t| t.st), told_accents("level (dB)", &all.level, &half.level, &other, |t| t.db)].join("\n");
        let line = format!("{speaker}: {} vowels; a phrase's end {:+.2} st from its last vowel's where the sentence is over, {:+.2} where it goes on\n{told}", all.vowels, all.falls_st, all.goes_on_st);
        Ok((all, line))
    };
    let measured: Vec<(String, accents::Speaker, String)> = std::thread::scope(|scope| {
        let each: Vec<_> = corpus.speakers.keys().map(|speaker| (speaker, scope.spawn(|| of(speaker)))).collect();
        each.into_iter().map(|(speaker, t)| t.join().unwrap_or_else(|_| fail(speaker)).map(|(s, line)| (speaker.clone(), s, line)).unwrap_or_else(|e| fail(e))).collect()
    });
    measured.iter().for_each(|(_, _, line)| println!("{line}"));
    if write {
        let speakers = measured.into_iter().map(|(name, s, _)| (name, accents::Speaker { vowels: s.vowels, falls_st: rounded(s.falls_st), goes_on_st: rounded(s.goes_on_st), pitch: rounded_law(s.pitch), level: rounded_law(s.level) })).collect();
        put("accents.json", corpus, &Measured { corpus: name.into(), speakers });
    }
}

/// Where a vowel stands among its phrase's primary stresses: before the first, on one, between two, on the last, after it.
const PLACES: [&str; 6] = [BEFORE, FIRST, BETWEEN, ONE_BETWEEN, LAST, AFTER];
const BEFORE: &str = "before the first";
const FIRST: &str = "the first";
const BETWEEN: &str = "between";
const ONE_BETWEEN: &str = "one between";
const LAST: &str = "the last";
const AFTER: &str = "after the last";

/// A vowel as its stress is heard: its place (`PLACES`), whether it has a secondary stress, and its pitch (st), level (dB) and length (ms).
type Stressed = (&'static str, bool, Option<f64>, f64, f64);

fn stresses_in(sound: &[f64], rate: f64, segments: &[Segment]) -> Vec<Stressed> {
    let read = measures::measured(sound, rate, segments).unwrap_or_else(|e| fail(e));
    let (Some(pitch), Some(spectrum)) = (&read.pitch, &read.spectrum) else { return Vec::new() };
    let mut out = Vec::new();
    for phrase in read.vowels.split_inclusive(|v| v.last) {
        let stresses: Vec<usize> = (0..phrase.len()).filter(|&k| phrase[k].stress == 1).collect();
        let (Some(&first), Some(&last)) = (stresses.first(), stresses.last()) else { continue };
        for (k, v) in phrase.iter().enumerate() {
            let place = match (k.cmp(&first), k.cmp(&last)) {
                (_, std::cmp::Ordering::Equal) => LAST,
                (std::cmp::Ordering::Equal, _) => FIRST,
                (std::cmp::Ordering::Less, _) => BEFORE,
                (_, std::cmp::Ordering::Greater) => AFTER,
                _ if v.stress == 1 => ONE_BETWEEN,
                _ => BETWEEN,
            };
            out.push((place, v.stress > 1, v.f0_hz.map(|hz| SEMITONES_PER_OCTAVE * (hz / pitch.median_hz).log2()), v.level_db - spectrum.level_db, MS_PER_SECOND * v.seconds));
        }
    }
    out
}

fn stresses(folder: &str, name: &str, every: usize, readings: &[&str]) {
    let corpus = corpora::corpus(name).unwrap_or_else(|e| fail(e));
    let mut all: Vec<(String, Vec<Stressed>)> = corpus
        .speakers
        .keys()
        .map(|speaker| {
            let said = recorded(Path::new(folder), name, corpus, speaker);
            let each = said.iter().step_by(every).flat_map(|r| {
                let (sound, rate, segments) = segments_of(r, &corpus.language);
                stresses_in(&sound, rate, &segments)
            });
            (speaker.clone(), each.collect())
        })
        .collect();
    all.push(("engine".into(), readings.chunks_exact(PAIR).map(|pair| said(pair[0], pair[1])).flat_map(|(sound, rate, segments)| stresses_in(&sound, rate, &segments)).collect()));
    println!("each vowel by its place among its phrase's primary stresses: pitch from the sentence's median (st), level from its vowels' (dB), length (ms), how many");
    for named in PLACES {
        for (who, accents) in all.iter().filter(|(_, a)| !a.is_empty()) {
            let of: Vec<&Stressed> = accents.iter().filter(|a| a.0 == named).collect();
            let mean = |x: &dyn Fn(&Stressed) -> Option<f64>| {
                let v: Vec<f64> = of.iter().filter_map(|a| x(a)).collect();
                v.iter().sum::<f64>() / v.len().max(1) as f64
            };
            println!("{named:16} {who:8} {:5.1} st {:5.1} dB {:4.0} ms  {}", mean(&|a| a.2), mean(&|a| Some(a.3)), mean(&|a| Some(a.4)), of.len());
        }
    }
}

fn resonances_of(folder: &str, name: &str, write: bool) {
    let corpus = corpora::corpus(name).unwrap_or_else(|e| fail(e));
    let read = |speaker: &str| {
        let said = recorded(Path::new(folder), name, corpus, speaker);
        let heard: Vec<_> = said.iter().map(|r| heard(r, &corpus.language)).map(|(sound, rate, sentence)| measures::resonating(&sound, rate, &sentence.by_place()).unwrap_or_else(|e| fail(e))).collect();
        heading(&heard).unwrap_or_else(|e| fail(format!("{speaker}: {e}")))
    };
    let mut speakers: BTreeMap<String, Spoken> = std::thread::scope(|scope| {
        let each: Vec<_> = corpus.speakers.keys().map(|speaker| (speaker, scope.spawn(move || read(speaker)))).collect();
        each.into_iter().map(|(speaker, t)| (speaker.clone(), t.join().unwrap_or_else(|_| fail(speaker)))).collect()
    });
    for (speaker, Spoken { moves, sounds }) in &mut speakers {
        sounds.values_mut().flatten().flatten().for_each(|hz| *hz = hz.round());
        let show = |ends: &[Three]| ends.iter().map(|f| f.map(|hz| format!("{hz:.0}")).join("/")).collect::<Vec<_>>().join(" > ");
        println!("{speaker}: goes in {:.0} ms, half way {:+.0} ms after a sound's beginning; its diphthongs' second parts {:?}", MS_PER_SECOND * moves.any.tau_s, MS_PER_SECOND * moves.any.half_s, moves.parts);
        println!("  its own paces, ms: {}", moves.own.iter().map(|(p, pace)| format!("{p} {:.0} {:+.0}", MS_PER_SECOND * pace.tau_s, MS_PER_SECOND * pace.half_s)).collect::<Vec<_>>().join(", "));
        println!("  {}", sounds.iter().map(|(p, ends)| format!("{p} {}", show(ends))).collect::<Vec<_>>().join(", "));
    }
    if write {
        put("resonances.json", corpus, &Measured { corpus: name.into(), speakers });
    }
}

/// An articulograph's record beside a sentence, its six places at each time it was read, by the sound's clock (s), ahead of which it runs so far: the columns of its table by their coils. None where it has none.
fn sixes(folder: &Path, corpus: &Corpus, (speaker, ahead_s): (&str, f64), id: &str) -> Result<Option<Vec<(f64, coils::Six)>>, String> {
    const COILS: [&str; 6] = ["TT", "TB", "TD", "UL", "LL", "JAW"];
    let file = folder.join(&corpus.folder).join("coils").join(speaker).join(format!("{id}.tsv"));
    let Ok(text) = std::fs::read_to_string(&file) else { return Ok(None) };
    let mut lines = text.lines().map(|line| line.split('\t'));
    let heads: Vec<&str> = lines.next().ok_or_else(|| format!("{}: empty", file.display()))?.collect();
    let mut at = Vec::new();
    for coil in COILS {
        let column = |way: &str| heads.iter().position(|head| *head == format!("{coil} {way}")).ok_or_else(|| format!("{}: no {coil} {way}", file.display()));
        at.push([column("front")?, column("up")?]);
    }
    let row = |line: std::str::Split<char>| {
        let row: Vec<f64> = line.map(|x| x.parse().unwrap_or(f64::NAN)).collect();
        (row[0] + ahead_s, std::array::from_fn(|k| at[k].map(|column| row[column])))
    };
    Ok(Some(lines.map(row).collect()))
}

/// Whether the mouth stands open through a sound and its voice sounds: a vowel, a glide, a liquid.
fn stands_open(p: &Phone) -> bool {
    p.kind != Kind::Consonant || matches!(p.manner, Some(Manner::Lateral | Manner::Approximant))
}

/// What a sound's levels are at each of a record's rows at which the mouth stands open and the voice sounds, well inside one of `open_s`, for its lead to be read of them (ahead.rs).
fn told_at(rows: Vec<(f64, Vec<f64>)>, levels: &[Vec<f64>], open_s: &[(f64, f64)]) -> ahead::Said {
    let inside_s = corpora::ahead().inside_s;
    let inside = |t: f64| open_s.iter().any(|(begin_s, end_s)| begin_s + inside_s < t && t < end_s - inside_s);
    let told = rows.iter().enumerate().filter(|(_, (t, _))| inside(*t)).filter_map(|(at, (t, _))| {
        let bands = levels.get((t / measures::CROSS_HOP_S).round() as usize)?;
        let mean = bands.iter().sum::<f64>() / bands.len() as f64;
        Some((at, bands.iter().map(|db| db - mean).collect()))
    });
    ahead::Said { told: told.collect(), places: rows.into_iter().map(|(_, places)| places).collect() }
}

/// How far some sentences' coils run ahead of their sound, by all of them and by every other one.
fn tell_lead(whose: &str, said: Vec<ahead::Said>, step_s: f64) -> Result<(), String> {
    let of = |said: &[ahead::Said]| corpora::ahead().of(said, step_s).ok_or_else(|| format!("{whose}: no shift tells the sound best"));
    let (all, instants) = (of(&said)?, said.iter().map(|s| s.told.len()).sum::<usize>());
    let (mut odd, mut even) = (Vec::new(), Vec::new());
    said.into_iter().enumerate().for_each(|(k, s)| if k % PAIR == 0 { even.push(s) } else { odd.push(s) });
    let ms = |found: ahead::Found| MS_PER_SECOND * found.ahead_s;
    println!("{whose}: the coils run {:.1} ms ahead of the sound, and tell {:.0}% of its spectrum then, {instants} instants; by every other sentence {:.1} and {:.1}", ms(all), PERCENT * all.tells, ms(of(&even)?), ms(of(&odd)?));
    Ok(())
}

/// How far each of a corpus's speakers' coils run ahead of the sound recorded with them (ahead.rs).
fn ahead_of(folder: &str, name: &str) -> Result<(), String> {
    let corpus = corpora::corpus(name)?;
    for speaker in corpus.speakers.keys() {
        let (mut said, mut step_s) = (Vec::new(), None);
        for sentence in recorded(Path::new(folder), name, corpus, speaker) {
            let Some(rows) = sixes(Path::new(folder), corpus, (speaker, 0.0), &sentence.id)?.filter(|rows| rows.iter().flat_map(|(_, six)| six.iter().flatten()).all(|cm| !cm.is_nan())) else { continue };
            let (sound, rate) = read_wav(&sentence.sound.to_string_lossy())?;
            let open_s: Vec<(f64, f64)> = sentence.labels.iter().filter(|l| phone(&l.phone).is_some_and(stands_open)).map(|l| (l.begin_s, l.end_s)).collect();
            step_s = step_s.or(rows.first().zip(rows.get(1)).map(|(a, b)| b.0 - a.0));
            said.push(told_at(rows.iter().map(|(s, six)| (*s, six.as_flattened().to_vec())).collect(), &measures::band_levels(&sound, rate)?, &open_s));
        }
        tell_lead(speaker, said, step_s.ok_or_else(|| format!("{speaker}: no coils read"))?)?;
    }
    Ok(())
}

/** The same of a voice of ours, whose shape and sound are made together: every so many of a speaker's sentences said by it in their rhythm and
their melody. What it reads is what the measure leans by. */
fn ahead_of_ours(folder: &str, name: &str, speaker: &str, body: &str, every: usize, asked: &[String]) -> Result<(), String> {
    let corpus = corpora::corpus(name)?;
    let (voice, settings) = Voice::reader_with(body, asked, |file| blend::speaking(file, Some(&corpus.language)))?;
    let (tail_s, version) = (number(asked, "tail")?, asked_for(asked, "version").ok_or("version= is asked for (none is assumed)")?);
    let (points, rate) = (ema::coils(), f64::from(AUDIO_SAMPLING_RATE_HZ));
    let mut all = Vec::new();
    for sentence in recorded(Path::new(folder), name, corpus, speaker).iter().step_by(every) {
        let (mut shaped, mut sounded) = (as_said(sentence, &corpus.language, &settings)?, as_said(sentence, &corpus.language, &settings)?);
        let (sound, _) = voice.say(&mut sounded, &settings, tail_s, version)?;
        let levels = measures::band_levels(&sound[(sounded.reach_s * rate) as usize..], rate)?;
        let mut tract = voice.speaker.tract.clone();
        for said in voice.perform(&mut shaped, &settings, &mut tract, tail_s)? {
            let open_s: Vec<(f64, f64)> = said.sounds.iter().filter(|s| phone(&s.phone).is_some_and(stands_open)).map(|s| (said.origin_s + s.begin_s, said.origin_s + s.end_s)).collect();
            let places = ema::places(&said.score, &said.curves, &mut voice.technique.motion.sounding(&tract).into_owned(), &points);
            all.push(told_at(places.into_iter().enumerate().map(|(k, at)| (said.origin_s + k as f64 / ema::EMA_SAMPLING_RATE_HZ, at)).collect(), &levels, &open_s));
        }
    }
    tell_lead(body, all, 1.0 / ema::EMA_SAMPLING_RATE_HZ)
}

/** How the parts of a corpus's speakers' mouths come away from a consonant between two vowels (coils.rs `away`), a speaker's each part a line, of all it makes and of each
manner alone: how far it has come back as the sound opens -- a stop's burst, or where a nasal's or a lateral's spectrum gives way to the vowel's --, what share that is of its whole way, and
how fast it goes at its fastest, by how long that way is. */
fn lets_go(folder: &str, name: &str) -> Result<(), String> {
    let (corpus, read) = (corpora::corpus(name)?, coils::read());
    let of = |each: &[coils::Away], what: &dyn Fn(&coils::Away) -> f64| median(each.iter().map(what).collect());
    for speaker in corpus.speakers.keys() {
        let ahead_s = corpus.coils_ahead_s(speaker)?;
        let mut all: BTreeMap<Articulator, BTreeMap<String, Vec<coils::Away>>> = BTreeMap::new();
        for sentence in recorded(Path::new(folder), name, corpus, speaker) {
            let Some(rows) = sixes(Path::new(folder), corpus, (speaker, ahead_s), &sentence.id)? else { continue };
            let (sound, rate, laid) = heard(&sentence, &corpus.language);
            let segments = laid.segments();
            let (breaks, turns) = (measures::breaks(&sound, rate, &segments)?, measures::crossings(&sound, rate, &segments)?);
            for (k, [before, here, after]) in segments.array_windows().enumerate().filter(|(_, [before, _, after])| is_nucleus(&before.phone) && is_nucleus(&after.phone)) {
                let Some((by, manner)) = phone(&here.phone).and_then(|p| p.articulator.zip(p.manner)) else { continue };
                let opens_s = match manner {
                    Manner::Plosive => breaks[k + 1].and_then(|found| found.release_s).map(|s| here.begin_s + s),
                    Manner::Nasal | Manner::Lateral => turns[k + 1],
                    _ => None,
                };
                let until_s = after.end_s.min(after.begin_s + read.goes_s);
                let away = opens_s.and_then(|opens_s| read.away(&rows, by, (before.begin_s.max(here.begin_s - read.astray_s), here.end_s), opens_s, until_s));
                all.entry(by).or_default().entry(format!("{manner:?}")).or_default().extend(away);
            }
        }
        for (by, each) in &all {
            let pooled: Vec<coils::Away> = each.values().flatten().copied().collect();
            let Some((least, more)) = read.goes_by(&pooled) else { continue };
            println!("{speaker}\t{by:?}\tall\t{}\t\t\t\t{least:.1} + {more:.1} a cm", pooled.len());
            for (manner, each) in each.iter().filter(|(_, each)| each.len() >= read.fewest) {
                println!("{speaker}\t{by:?}\t{manner}\t{}\t{:.2} cm gone\t{:.2} of {:.2} cm\t{:.1} cm/s", each.len(), of(each, &|a| a.gone_cm), of(each, &|a| a.gone_cm / a.way_cm), of(each, &|a| a.way_cm), of(each, &|a| a.fastest_cm_s));
            }
        }
    }
    Ok(())
}

/// A sound beside a consonant, by where it stands in its word, and which of its ends is nearer.
type BesideIt = (String, usize);

/// How a corpus's speakers hold the tongue, the jaw and the lips in each vowel, glide and liquid (coils.rs), by the articulograph's record beside their sentences.
fn coils_of(folder: &str, name: &str, write: bool) -> Result<(), String> {
    let (corpus, read) = (corpora::corpus(name)?, coils::read());
    let mut speakers: BTreeMap<(String, usize), Vec<(usize, coils::Held)>> = BTreeMap::new();
    let mut between: BTreeMap<String, Vec<coils::Sayings>> = BTreeMap::new();
    let mut together = Vec::new();
    for speaker in corpus.speakers.keys() {
        let mut pairs = coils::Pairs::default();
        let mut own: BTreeMap<String, Vec<[(BesideIt, coils::Six); TRIPLE]>> = BTreeMap::new();
        let mut said: BTreeMap<BesideIt, Vec<coils::Six>> = BTreeMap::new();
        let mut vowels = Vec::new();
        let ahead_s = corpus.coils_ahead_s(speaker)?;
        for sentence in recorded(Path::new(folder), name, corpus, speaker) {
            let Some(rows) = sixes(Path::new(folder), corpus, (speaker, ahead_s), &sentence.id)? else { continue };
            let (_, _, laid) = heard(&sentence, &corpus.language);
            let at = |s: &Segment, share: f64| {
                let at_s = s.begin_s + share * (s.end_s - s.begin_s);
                rows.iter().min_by(|a, b| (a.0 - at_s).abs().total_cmp(&(b.0 - at_s).abs())).map(|(_, six)| *six).filter(|six| six.iter().flatten().all(|cm| !cm.is_nan()))
            };
            let order = laid.by_place();
            let middle = |s: &Segment| HALF * (s.begin_s + s.end_s);
            let half_way = |of: &Segment, vowel: &Segment, (from, until): (&Segment, &Segment)| {
                let by = phone(&of.phone).filter(|_| is_nucleus(&vowel.phone))?.articulator?;
                read.half_way(&rows, by, middle(vowel), (from.begin_s, until.end_s), of.end_s - read.astray_s)
            };
            for [one, after] in order.array_windows().filter(|[one, _]| phone(&one.phone).is_some_and(|p| matches!(p.manner, Some(Manner::Plosive | Manner::Nasal)))) {
                pairs.alone_s.extend(half_way(one, after, (one, one)).map(|gone_s| gone_s - one.end_s));
            }
            for [before, one, next, after] in order.array_windows().filter(|[_, one, next, _]| parted(&one.phone, &next.phone)) {
                let during = (one, next);
                let [first_s, second_s] = [one, next].map(|of| half_way(of, before, during));
                pairs.next_s.extend(first_s.zip(second_s).map(|(first_s, second_s)| (shut_or_not(Next::of(&next.phone)), second_s - first_s)));
                pairs.gone_s.extend(half_way(one, after, during).map(|gone_s| gone_s - next.begin_s));
            }
            for three in order.windows(TRIPLE) {
                let [Some(before), Some(p), Some(after)] = [0, 1, PAIR].map(|k| phone(&three[k].phone)) else { continue };
                let plain = |p: &Phone| matches!(p.kind, Kind::Vowel | Kind::Diphthong) && !p.vowel_shape().is_some_and(blend::is_rhotic_shape);
                let glides = matches!(p.manner, Some(Manner::Lateral | Manner::Approximant));
                let Some(shape) = p.closure.clone().or(p.oral.clone()).filter(|_| p.kind == Kind::Consonant && !glides && plain(before) && plain(after)) else { continue };
                let beside = |k: usize, p: &Phone, end: usize| {
                    let (end, share) = if p.kind == Kind::Diphthong { (end, read.ends[end]) } else { (0, read.middle) };
                    at(&three[k], share).map(|six| ((three[k].phone.clone(), end), six))
                };
                let through = rows.iter().filter(|(t, _)| *t >= three[1].begin_s - read.astray_s && *t <= three[1].end_s + read.astray_s).map(|(_, six)| *six);
                if let (Some(a), Some(six), Some(b)) = (beside(0, before, 1), coils::nearest_shut(&shape, through), beside(PAIR, after, 0)) {
                    own.entry(shape).or_default().push([a, ((three[1].phone.clone(), 0), six), b]);
                }
            }
            let end = |s: &Segment, end: usize| at(s, if phone(&s.phone).is_some_and(|p| p.kind == Kind::Diphthong) { read.ends[end] } else { read.middle });
            for (k, s) in order.iter().enumerate() {
                let Some(p) = phone(&s.phone).filter(|p| stands_open(p)) else { continue };
                let beside = k.checked_sub(1).and_then(|k| end(&order[k], 1)).zip(order.get(k + 1).and_then(|s| end(s, 0)));
                if let Some((before, after)) = beside.filter(|_| matches!(p.kind, Kind::Glide | Kind::Consonant)) {
                    let within = rows.iter().filter(|(t, _)| *t >= s.begin_s && *t <= s.end_s).map(|(_, six)| *six);
                    said.entry((s.phone.clone(), 0)).or_default().extend(coils::most_itself(within, &before, &after));
                    continue;
                }
                let shares = if p.kind == Kind::Diphthong { read.ends.to_vec() } else { vec![read.middle] };
                for (end, share) in shares.into_iter().enumerate() {
                    let Some(six) = at(s, share) else { continue };
                    if matches!(p.kind, Kind::Vowel | Kind::Diphthong) {
                        vowels.push(six);
                    }
                    said.entry((s.phone.clone(), end)).or_default().push(six);
                }
            }
        }
        let middle = coils::medians(&vowels.iter().map(coils::held).collect::<Vec<_>>()).ok_or_else(|| format!("{speaker}: no vowel read"))?;
        let places = coils::middle_of(&vowels).ok_or_else(|| format!("{speaker}: no vowel read"))?;
        let placed: BTreeMap<&BesideIt, coils::Six> = said.iter().filter(|(_, all)| all.len() >= read.fewest).filter_map(|(sound, all)| Some((sound, coils::middle_of(all)?))).collect();
        let neighbour = |(sound, said): &(BesideIt, coils::Six)| placed.get(sound).map(|own| coils::Neighbour { own: *own, said: *said });
        let of_their_own = |said: Vec<[(BesideIt, coils::Six); TRIPLE]>| -> Vec<coils::Between> {
            said.iter().filter_map(|[before, at, after]| Some(coils::Between { before: neighbour(before)?, at: at.1, after: neighbour(after)? })).collect()
        };
        for (shape, all) in own {
            let all = (places, of_their_own(all));
            if let Some((share, stands)) = read.goes(std::slice::from_ref(&all)) {
                println!("  {shape}, {} said: with its neighbours {share:.2?}, from {stands:.2?}", all.1.len());
            }
            between.entry(shape).or_default().push(all);
        }
        for (sound, all) in said.iter().filter(|(_, all)| all.len() >= read.fewest) {
            let held = coils::medians(&all.iter().map(coils::held).collect::<Vec<_>>()).ok_or("nothing read")?;
            speakers.entry(sound.clone()).or_default().push((all.len(), std::array::from_fn(|k| held[k] - middle[k])));
        }
        println!("{speaker}: {} vowels read", vowels.len());
        println!("{speaker}: two consonants together {:?}", coils::Together::of(std::slice::from_ref(&pairs), read.fewest));
        together.push(pairs);
    }
    let thousandth = |s: f64| (s * MS_PER_SECOND).round() / MS_PER_SECOND;
    let together = coils::Together::of(&together, read.fewest).map(|t| coils::Together { next_s: t.next_s.iter().map(|(next, s)| (*next, thousandth(*s))).collect(), gone_s: thousandth(t.gone_s), alone_s: thousandth(t.alone_s), ..t });
    println!("two consonants together: {together:?}");
    let mut goes = BTreeMap::new();
    for (shape, all) in &between {
        let Some((share, stands)) = read.goes(all) else { continue };
        let sayings = all.iter().map(|(_, all)| all.len()).filter(|n| *n >= read.fewest).sum();
        println!("{shape}: with its neighbours {share:.2?}, from {stands:.2?}, {sayings} said");
        let [share, stands] = [share, stands].map(|parts| parts.map(|way| way.map(|x| (x * PERCENT).round() / PERCENT)));
        goes.insert(shape.clone(), coils::Beside { sayings, share, stands });
    }
    let mut sounds: BTreeMap<String, coils::Stands> = BTreeMap::new();
    for ((sound, end), each) in &speakers {
        let all: Vec<coils::Held> = each.iter().map(|x| x.1).collect();
        println!("{sound} {end}: {}", all.iter().map(|held| held.map(|cm| format!("{cm:.1}")).join(" ")).collect::<Vec<_>>().join(" | "));
        let Some(held) = coils::medians(&all).filter(|_| all.len() * PAIR > corpus.speakers.len()) else { continue };
        let stands = sounds.entry(sound.clone()).or_insert(coils::Stands { sayings: each.iter().map(|x| x.0).sum(), held: Vec::new() });
        stands.held.push(held.map(|cm| (cm * PERCENT).round() / PERCENT));
    }
    let each: Vec<Vec<coils::Held>> = speakers.values().map(|each| each.iter().map(|x| x.1).collect()).collect();
    let apart = coils::apart(&each).ok_or("no sound of two speakers'")?.map(|cm| (cm * PERCENT).round() / PERCENT);
    println!("one speaker from another in a sound, cm: {apart:?}");
    if write {
        put("coils.json", corpus, &coils::Measured { corpus: name.into(), apart, sounds, goes, together });
    }
    Ok(())
}

/// How far (mm) a body's coils stand, in each sound of a language, from where its speakers have them (coils.rs `astray`).
fn held(body: &str, tag: &str) -> Result<(), String> {
    let measured = coils::of(tag).ok_or_else(|| format!("{tag}: nobody's mouth was measured"))?;
    let each = measured.astray(&Speaker::read(body)?.tract).ok_or("no sound of the language's")?;
    println!("sound, mm off: jaw up, tip front, up, lips out, apart, tongue's middle front, up, back front, up");
    let line = |cm: &[f64]| cm.iter().map(|cm| format!("{:.1}", cm * DECADE)).collect::<Vec<_>>().join("\t");
    each.iter().for_each(|(name, off)| println!("{name}\t{}", line(off)));
    let half: Vec<f64> = (0..measured.apart.len()).map(|k| median(each.iter().map(|(_, off)| off[k].abs()).collect())).collect();
    println!("half of all within\t{}", line(&half));
    Ok(())
}

/// How narrow each shape of a body whose name begins so is (cm2): its tongue's tip, the tongue behind it, its lips and teeth, and its throat; and how far its coils stand from the body's middle place (mm), as `held` has them.
fn openings(body: &str, begins: &str, tag: &str) -> Result<(), String> {
    let mut tract = Speaker::read(body)?.tract;
    let measured = coils::of(tag).ok_or_else(|| format!("{tag}: nobody's mouth was measured"))?;
    let standing = measured.standing(&tract, &|name| name.starts_with(begins)).ok_or("no sound of the language's")?;
    println!("shape, cm2: tip, tongue, lips, throat; mm: jaw up, tip front, up, lips out, apart, tongue's middle front, up, back front, up");
    for (name, at) in standing {
        let shape = tract.shape(&name).ok_or_else(|| format!("{name}: no shape"))?;
        tract.calculate(&shape);
        let open = musebots_vocaltract::carry::least_closable_areas(&tract.tube()).map(|cm2| format!("{cm2:.3}")).join("\t");
        println!("{name}\t{open}\t{}", at.map(|cm| format!("{:.1}", cm * DECADE)).join("\t"));
    }
    Ok(())
}

/// Whose each part of each sound of a variety is (borrowed.rs): the sounds, by the part and by whose.
fn whose(tag: &str) {
    for (part, of) in borrowed::whose(tag) {
        let mut each: BTreeMap<String, Vec<&str>> = BTreeMap::new();
        for (sound, whose) in of {
            let named = whose.map_or("nobody's: a scanned German's shape, or VocalTractLab's rule".to_string(), |(relation, name)| format!("{relation:?} {name}"));
            each.entry(named).or_default().push(sound);
        }
        println!("{part:?}");
        each.iter().for_each(|(whose, sounds)| println!("  {whose}: {}", sounds.join(" ")));
    }
}

/// When a corpus's speakers' tongues go from vowel to vowel across consonants (crossings.rs), by the articulograph's record beside their sentences: the tongue's middle and back.
fn crossings_of(folder: &str, name: &str, write: bool) -> Result<(), String> {
    let (corpus, read) = (corpora::corpus(name)?, crossings::read());
    let to = |seen: &[crossings::Seen], glide: Option<&str>| read.fitted(&seen.iter().filter(|x| x.glide.as_deref() == glide).collect::<Vec<_>>());
    let mut all = Vec::new();
    for speaker in corpus.speakers.keys() {
        let (before, ahead_s) = (all.len(), corpus.coils_ahead_s(speaker)?);
        for sentence in recorded(Path::new(folder), name, corpus, speaker) {
            let Some(rows) = sixes(Path::new(folder), corpus, (speaker, ahead_s), &sentence.id)? else { continue };
            let [Some(first), Some(second)] = [rows.first(), rows.get(1)] else { continue };
            for tongue in [1, PAIR] {
                all.extend(read.seen(&sentence.labels, &crossings::Coil { from_s: first.0, every_s: second.0 - first.0, at: rows.iter().map(|(_, six)| six[tongue]).collect() }));
            }
        }
        let own = to(&all[before..], None).ok_or_else(|| format!("{speaker}: too few crossings"))?;
        println!("{speaker}: {own:.4?}");
    }
    let vowels = to(&all, None).ok_or("too few crossings")?;
    let sounds: BTreeSet<&str> = all.iter().filter_map(|x| x.glide.as_deref()).collect();
    let glides: BTreeMap<String, crossings::Found> = sounds.into_iter().filter_map(|sound| Some((sound.to_string(), to(&all, Some(sound))?))).collect();
    println!("all: {vowels:.4?}");
    glides.iter().for_each(|(sound, found)| println!("to {sound}: {found:.4?}"));
    if write {
        put("crossings.json", corpus, &crossings::Measured { corpus: name.into(), vowels, glides });
    }
    Ok(())
}

/// A stress as it is written before its sound: none, a primary one, or any other.
fn marked(stress: u8) -> &'static str {
    const STRESSES: [&str; 3] = ["", "'", ","];
    STRESSES[(stress as usize).min(STRESSES.len() - 1)]
}

fn read(language: &str, text: &str) {
    let settings = |timing| Settings { base_hz: 1.0, pitch_levels_st: [0.0; ssml::LEVELS], volume_levels_db: [0.0; ssml::LEVELS], f0_tau_s: 1.0, intonation: Intonation::None, timing, manner: None, performer: Performer::default(), returns: None, leans: None, threshold_kpa: None };
    let [spoken, own] = [Timing::Speakers, Timing::Espeak].map(|timing| ssml::read(&document(text, language), &settings(timing)).unwrap_or_else(|e| fail(e)));
    for (whose, reading) in [("the speakers'", &spoken), ("eSpeak's", &own)] {
        let each = reading.phones.iter().map(|p| format!("{}{} {:.0}", marked(p.stress), if p.sampa.is_empty() { "|" } else { &p.sampa }, MS_PER_SECOND * p.duration_s));
        println!("{whose}, ms: {}", each.collect::<Vec<_>>().join("  "));
    }
    println!("in phrases: {}", in_phrases(&spoken));
    spoken.warnings.iter().for_each(|w| println!("  {w}"));
}

/// A reading's words, a bar where a phrase ends and, in brackets, for how long its voice rests there (ms).
fn in_phrases(reading: &ssml::Reading) -> String {
    let places: Vec<i32> = reading.phones.iter().filter_map(|p| p.text).collect();
    let mut out = String::new();
    for (k, p) in reading.phones.iter().enumerate() {
        let begins = p.text.filter(|at| k == 0 || reading.phones[..k].iter().rev().find_map(|p| p.text) != Some(*at));
        if let Some(at) = begins {
            out.push_str(&reading.written_at(at, places.iter().copied().filter(|next| *next > at).min()));
        }
        if p.closes.is_some() {
            let rests_s: f64 = reading.phones[k + 1..].iter().take_while(|p| p.ipa.is_empty()).map(|p| p.duration_s).sum();
            out.push_str(&format!("| ({:.0}) ", MS_PER_SECOND * rests_s));
        }
    }
    out
}

/// A document with a language's consonants, or the whole chart's, each before an open vowel, between two and after one.
fn consonants(language: &str, chart: bool) -> Result<(), String> {
    let timed = timing::language(language).filter(|_| !chart);
    let heard = |name: &str| timed.is_some_and(|t| t.speakers.values().any(|s| s.lengths.sounds.contains_key(name)));
    let said = |(name, p): (&String, &Phone)| (p.kind == Kind::Consonant && (chart || heard(name))).then(|| p.ipa.first().cloned()).flatten();
    let sounds: Vec<String> = inventory().phones.iter().filter_map(said).collect();
    if sounds.is_empty() {
        return Err(format!("{language}: no speaker timed (languages/timing.json); the whole chart: chart"));
    }
    let word = |ipa: String| format!("<s><phoneme alphabet=\"ipa\" ph=\"{ipa}\">{ipa}</phoneme></s>");
    let lines: Vec<String> = sounds.iter().map(|c| [format!("ˈ{c}ɑː"), format!("ɑːˈ{c}ɑː"), format!("ˈɑː{c}")].map(word).join(" ")).collect();
    println!("<speak xml:lang=\"{language}\">\n{}\n</speak>", lines.join("\n"));
    Ok(())
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    match args.iter().map(String::as_str).collect::<Vec<_>>()[..] {
        ["timing", folder, corpus] => timing(folder, corpus, false),
        ["timing", folder, corpus, "write"] => timing(folder, corpus, true),
        ["accents", folder, corpus] => accents_of(folder, corpus, false),
        ["accents", folder, corpus, "write"] => accents_of(folder, corpus, true),
        ["returns", speaker, ref asked @ .., "write"] if asked.iter().all(|a| a.contains('=')) => returns(speaker, asked, true),
        ["returns", speaker, ref asked @ ..] if asked.iter().all(|a| a.contains('=')) => returns(speaker, asked, false),
        ["returns", speaker, which @ ("arrives" | "ends" | "breaks" | "hisses"), ref asked @ .., "write"] if asked.iter().all(|a| a.contains('=')) => part(speaker, which, asked),
        ["releases", folder, corpus, ref readings @ ..] if readings.len() % PAIR == 0 => releases(folder, corpus, readings).unwrap_or_else(|e| fail(e)),
        ["taps", folder, corpus] => taps(folder, corpus).unwrap_or_else(|e| fail(e)),
        ["resonances", folder, corpus] => resonances_of(folder, corpus, false),
        ["resonances", folder, corpus, "write"] => resonances_of(folder, corpus, true),
        ["crossings", folder, corpus, ref write @ ..] if matches!(write, [] | ["write"]) => crossings_of(folder, corpus, !write.is_empty()).unwrap_or_else(|e| fail(e)),
        ["lets-go", folder, corpus] => lets_go(folder, corpus).unwrap_or_else(|e| fail(e)),
        ["ahead", folder, corpus, speaker, body, every, ref rest @ ..] => ahead_of_ours(folder, corpus, speaker, body, every.parse().unwrap_or_else(|e| fail(e)), &args[args.len() - rest.len()..]).unwrap_or_else(|e| fail(e)),
        ["ahead", folder, corpus] => ahead_of(folder, corpus).unwrap_or_else(|e| fail(e)),
        ["coils", folder, corpus, ref write @ ..] if matches!(write, [] | ["write"]) => coils_of(folder, corpus, !write.is_empty()).unwrap_or_else(|e| fail(e)),
        ["phrasing", tag, file, zip, of, ref write @ ..] if matches!(write, [] | ["write"]) => phrasing_of(tag, file, zip, of, !write.is_empty()).unwrap_or_else(|e| fail(e)),
        ["beside", folder, corpus, speaker, id] => beside(folder, corpus, speaker, id),
        ["consonants", language] => consonants(language, false).unwrap_or_else(|e| fail(e)),
        ["consonants", language, "chart"] => consonants(language, true).unwrap_or_else(|e| fail(e)),
        ["read", language, text] => read(language, text),
        ["formants", folder, corpus, every, ref readings @ ..] if readings.len() % PAIR == 0 => formants(folder, corpus, every.parse().unwrap_or_else(|e| fail(e)), readings),
        ["stresses", folder, corpus, every, ref readings @ ..] if readings.len() % PAIR == 0 => stresses(folder, corpus, every.parse().unwrap_or_else(|e| fail(e)), readings),
        ["whose", tag] => whose(tag),
        ["openings", body, begins, tag] => openings(body, begins, tag).unwrap_or_else(|e| fail(e)),
        ["held", body, tag] => held(body, tag).unwrap_or_else(|e| fail(e)),
        ["reached", folder, corpus, every, body, ref asked @ ..] => reached(folder, corpus, every.parse().unwrap_or_else(|e| fail(e)), body, asked.contains(&"each"), &args),
        ["ways", file, ref asked @ ..] => {
            let shapes: Vec<&str> = asked.iter().copied().filter(|a| !a.contains('=')).collect();
            ways(file, &shapes, &args).unwrap_or_else(|e| fail(e))
        }
        ["said", folder, corpus, speaker, body, to, sentences, ref rest @ ..] => said_so(folder, corpus, speaker, body, to, sentences, &args[args.len() - rest.len()..]).unwrap_or_else(|e| fail(e)),
        ["moved", folder, corpus, speaker, body, to, every, ref rest @ ..] => moved(folder, corpus, speaker, body, to, every.parse().unwrap_or_else(|e| fail(e)), &args[args.len() - rest.len()..]).unwrap_or_else(|e| fail(e)),
        ["scoreboard", folder, corpus, speaker, readings, ref rest @ ..] => scoreboard(folder, corpus, speaker, readings, &args[args.len() - rest.len()..]).unwrap_or_else(|e| fail(e)),
        ["onsets", folder, corpus, every, ref readings @ ..] if readings.len() % PAIR == 0 => onsets(folder, corpus, every.parse().unwrap_or_else(|e| fail(e)), readings),
        ["voicing", folder, corpus, every, ref readings @ ..] if readings.len() % PAIR == 0 => voicing(folder, corpus, every.parse().unwrap_or_else(|e| fail(e)), readings),
        ["sounds", folder, corpus, every, ref readings @ ..] if readings.len() % PAIR == 0 => sounds(folder, corpus, every.parse().unwrap_or_else(|e| fail(e)), readings),
        _ => {
            eprintln!("vtl-speech timing <corpora's folder> <corpus> [write]\nvtl-speech accents <corpora's folder> <corpus> [write]\nvtl-speech crossings <corpora's folder> <corpus> [write]\nvtl-speech phrasing <language> <labelled sentences> <their words' times, a zip> <its folder> [write]\nvtl-speech ahead <corpora's folder> <corpus> [<speaker> <body.speaker> <every Nth> SETTINGS]\nvtl-speech lets-go <corpora's folder> <corpus>\nvtl-speech coils <corpora's folder> <corpus> [write]\nvtl-speech ways <body.speaker> <shape> <shape> ... <setting=value> ...\nvtl-speech returns <speaker> [write]\nvtl-speech returns <speaker> arrives|ends|breaks|hisses write\nvtl-speech releases <corpora's folder> <corpus> [<report.json> <sound.f32> ...]\nvtl-speech taps <corpora's folder> <corpus>\nvtl-speech beside <corpora's folder> <corpus> <speaker> <sentence>\nvtl-speech sounds <corpora's folder> <corpus> <every Nth sentence> [<report.json> <sound.f32> ...]\nvtl-speech formants <corpora's folder> <corpus> <every Nth sentence> [<report.json> <sound.f32> ...]\nvtl-speech stresses <corpora's folder> <corpus> <every Nth sentence> [<report.json> <sound.f32> ...]\nvtl-speech said <corpora's folder> <corpus> <speaker> <body.speaker> <folder> <sentence>[,<sentence>...] <setting=value> ...\nvtl-speech reached <corpora's folder> <corpus> <every Nth sentence> <body.speaker> [each] <setting=value> ...\nvtl-speech moved <corpora's folder> <corpus> <speaker> <body.speaker> <folder> <every Nth sentence> <setting=value> ...\nvtl-speech scoreboard <corpora's folder> <corpus> <speaker> <folder> [places] [to=<board.json>] [against=<board.json>] [tokens=<sounds.tsv>]\nvtl-speech voicing <corpora's folder> <corpus> <every Nth sentence> [<report.json> <sound.f32> ...]\nvtl-speech onsets <corpora's folder> <corpus> <every Nth sentence> [<report.json> <sound.f32> ...]\nvtl-speech resonances <corpora's folder> <corpus> [write]\nvtl-speech consonants <language> [chart]\nvtl-speech read <language> <text>");
            std::process::exit(USAGE)
        }
    }
}
