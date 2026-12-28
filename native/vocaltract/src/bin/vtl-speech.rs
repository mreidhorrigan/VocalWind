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
      vtl-speech reached <corpora's folder> <corpus> <every Nth sentence> <body.speaker>
          how near a body's moving tract comes to what the speakers did: each sentence laid by the rules at the times it
          was said, the tract stopped in each voiced sound near its beginning, about its middle and near its end and read
          still (src/still.rs), nothing sounded: how far its first three resonances are from the speaker's there, each
          speaker's carried to the body's size by what both have for the sound (the median, cents), and how far all lie.
      vtl-speech said <corpora's folder> <corpus> <speaker> <body.speaker> <folder> <sentence>[,<sentence>...] <setting=value> ...
          those sentences said by a body as the speaker said them (src/recorded.rs `as_said`): their lengths, their pauses,
          their pitch and how loud their vowels were, so that what is unlike them is no matter of rhythm nor of melody; each
          one's sound and report in the folder, as vtl-say's, whose settings these are.
      vtl-speech scoreboard <corpora's folder> <corpus> <speaker> <folder> [places] [to=<board.json>] [against=<board.json>] [tokens=<sounds.tsv>]
          the sentences `said` left in that folder, every sound beside the corpus's speakers' by every measure at once
          (src/scoreboard.rs), and that speaker beside the others: how far off each sound is, in people's own spreads, what is
          furthest off first. `places` tells a consonant that begins its word from one inside it and one that ends it; `to` keeps the
          board, `against` says what has come nearer and what has gone further since one that was kept; `tokens` keeps every
          sound by itself: its sentence, its place there, whether it is a silence, its name, and how far off it is by each measure.
      vtl-speech voicing <corpora's folder> <corpus> <every Nth sentence> [<report.json> <sound.f32> ...]
          how much of each third of each sound is voiced (per cent), by what stands before it and after it: the
          corpus's speakers together, and the engine's readings.
      vtl-speech onsets <corpora's folder> <corpus> <every Nth sentence> [<report.json> <sound.f32> ...]
          how each consonant breaks the voice (measures.rs `breaks`; the median, ms), by where it stands in its word: how
          long after its beginning the voice stops, how long its closure is held, its voice onset time, and how long
          after its end the voice is back: the corpus's speakers together, and the engine's readings.
      vtl-speech resonances <corpora's folder> <corpus> [write]
          where each of the corpus's speakers' first three resonances are heading in each voiced sound -- a diphthong's
          twice -- and how they go from one to the next (src/heading.rs); `write` puts them in
          languages/resonances.json. The schwa, which has no place of its own, is left out.
      vtl-speech consonants <language> [chart]
          a document for vtl-say with every consonant the language's speakers were timed in, or every one of the IPA's
          chart: each begun on, between two vowels and ended on, by itself (folds=: whether its voice is as it is meant).
      vtl-speech read <language> <text>
          each sound the reader says a text in, its stress, how long eSpeak NG makes it and how long the language's
          recorded speakers would (ms). */
use musebots_vocaltract::accents;
use musebots_vocaltract::blend::{self, Voices};
use musebots_vocaltract::corpora::{self, Corpus, Measured, Performer, Recorded};
use musebots_vocaltract::heading::heading;
use musebots_vocaltract::inventory::{inventory, phone, Kind, Manner, Phone};
use musebots_vocaltract::laws::{median, Thirds, ThirdsLaw};
use musebots_vocaltract::muscles;
use musebots_vocaltract::measures::{self, courses, Break, Course, Part, Peak, Segment, BANDS_HZ};
use musebots_vocaltract::parting::{self, Returns};
use musebots_vocaltract::pieces::{Work, GOES_ON, MORE_TO_DO};
use musebots_vocaltract::recorded::{self as readings, as_said, document, Sentence};
use musebots_vocaltract::resonances::{self, Moves, Sounds, Spoken, Three};
use musebots_vocaltract::rules::rules24;
use musebots_vocaltract::scoreboard::{Board, Compared, Comparison, Kind as Of, Saying, Sayings, Stand, MEASURES};
use musebots_vocaltract::segments::{is_nucleus, is_voiced, said_shape, Segment as Laid};
use musebots_vocaltract::ssml::{self, Intonation, Settings, Timing};
use musebots_vocaltract::still::Still;
use musebots_vocaltract::timing::{self, hisses, phrase, Beside, End, Law, Sound, Speaker as Timed, Token, Voiced};
use musebots_vocaltract::v24::gestural::{GesturalScore, CURVE_SAMPLING_RATE};
use musebots_vocaltract::v24::glottis::Glottis2025;
use musebots_vocaltract::v24::performed;
use musebots_vocaltract::v24::segments::Laying;
use musebots_vocaltract::v24::speaker::Speaker;
use musebots_vocaltract::v24::tract::{VocalTract, NUM_PARAMS};
use musebots_vocaltract::v24::voice::{asked as asked_for, number, Voice};
use serde::Serialize;
use std::collections::BTreeMap;
use std::path::Path;
use musebots_registry::arithmetic::{PAIR, TRIPLE};
use musebots_registry::computing::USAGE;
use musebots_registry::pitch::ratio_cents;
use musebots_registry::units::{DECADE, MS_PER_SECOND, PERCENT, SEMITONES_PER_OCTAVE};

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
    let (said, left) = match name {
        "cmu-arctic" => corpora::arctic(&folder.join(name), corpus, speaker).unwrap_or_else(|e| fail(e)),
        _ => fail(format!("{name}: no reader of its files")),
    };
    left.iter().for_each(|why| eprintln!("left out: {why}"));
    said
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
        Ok(Timed {
            lengths: Law::fitted(&self.lengths)?,
            onsets: Law::fitted(&self.onsets)?,
            voiced_onsets: Law::fitted(&self.voiced_onsets)?,
            closures: Law::fitted(&self.closures)?,
            voiced: timing::voicing(&self.voiced)?,
            pause_share: made.len() as f64 / self.pauses.len().max(1) as f64,
            pause_s: median(made),
            stops_s: median(self.stops.clone()),
            last_voiced_s: median(self.last_voiced.clone()),
            back_in_vowel_s: median(self.back_in_vowel.clone()),
            back_in_consonant_s: median(self.back_in_consonant.clone()),
            h_stops_s: median(self.h_stops.clone()),
            h_back_s: median(self.h_back.clone()),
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
    let line = format!(
        "{speaker}: {} sentences; a pause where the reader's is {:.0}% of the time, {} ms; the voice stops {} ms into a voiceless consonant and {} into a last voiced plosive, is back {} ms after its end in a vowel and {} in a consonant; {} ms into an [h] and {} after it; and stops {} ms after a phrase's end, {:.0}% through its last vowel or sonorant, the breath behind a last voiceless sound halved after {}\n{}\n{}\n{}\n{}\n{}",
        read.len(), PERCENT * all.pause_share, ms(all.pause_s), ms(all.stops_s), ms(all.last_voiced_s), ms(all.back_in_vowel_s), ms(all.back_in_consonant_s), ms(all.h_stops_s), ms(all.h_back_s), ms(all.fades_s), PERCENT * all.fades_share, ms(all.breath_s),
        told("lengths", &all.lengths, Law::fitted(&half.lengths).map(|l| (l, &other.lengths[..]))),
        told("voiceless onsets", &all.onsets, Law::fitted(&half.onsets).map(|l| (l, &other.onsets[..]))),
        told("voiced onsets", &all.voiced_onsets, Law::fitted(&half.voiced_onsets).map(|l| (l, &other.voiced_onsets[..]))),
        told("closures", &all.closures, Law::fitted(&half.closures).map(|l| (l, &other.closures[..]))),
        told_voiced(&all.voiced, &timing::voicing(&half.voiced)?, &other.voiced)
    );
    Ok((all, line))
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
        [&mut timed.pause_s, &mut timed.pause_share, &mut timed.stops_s, &mut timed.last_voiced_s, &mut timed.back_in_vowel_s, &mut timed.back_in_consonant_s, &mut timed.h_stops_s, &mut timed.h_back_s, &mut timed.fades_s, &mut timed.fades_share, &mut timed.breath_s].into_iter().for_each(|x| *x = rounded(*x));
        speakers.insert(speaker, timed);
    }
    if write {
        put("timing.json", corpus, &Measured { corpus: name.into(), speakers });
    }
}

/// A speaker's voice as its returns are read: its file, on the settings of voices/voice-returns.json with its own airways and piriform fossa.
fn voice(id: &str, settings: &[String]) -> Voice {
    let voices = Voices::read(&blend::voices_file()).unwrap_or_else(|e| fail(e));
    let entry = voices.speakers.get(id).unwrap_or_else(|| fail(format!("{id}: no such speaker (vtl-blend list)")));
    let file = voices.file(&blend::synthesis_home(), id).unwrap_or_else(|e| fail(e));
    let airways = if entry.child.is_some() { "duct" } else { &entry.walls };
    let fossa = voices.fossae(&[(id.into(), 1.0)]).map(|f| format!("fossa={}", f.told()));
    let args: Vec<String> = settings.iter().cloned().chain([format!("airways={airways}")]).chain(fossa).collect();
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
    let file = format!("{}/languages/{file}", musebots_vocaltract::home());
    let mut now: serde_json::Value = serde_json::from_str(&std::fs::read_to_string(&file).unwrap_or_else(|e| fail(e))).unwrap_or_else(|e| fail(e));
    let tag = corpus.language.split('-').next().unwrap_or_default();
    now["languages"][tag] = serde_json::to_value(measured).unwrap_or_else(|e| fail(e));
    std::fs::write(&file, written(&now)).unwrap_or_else(|e| fail(e));
    println!("written: {file} {tag}");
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
    let kept = |path: &str| -> Result<Board, String> { serde_json::from_str(&std::fs::read_to_string(path).map_err(|e| format!("{path}: {e}"))?).map_err(|e| format!("{path}: {e}")) };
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

/// A sound's phone, whether a vowel follows it, and how far the body's tract is from the speaker's at each of `AT` (cents).
type Reached = (String, bool, [Option<Three>; TRIPLE]);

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

/// One sentence laid on the body by the rules at the times it was said, and its tract's resonances beside the speaker's.
fn reached_in(r: &Recorded, corpus: &Corpus, (speaker, moves): (&Sounds, &Moves), (tract, glottis): (&mut VocalTract, &Glottis2025), still: &mut Still, sizes: &BTreeMap<String, Three>) -> Vec<Reached> {
    let (sound, rate, segments) = segments_of(r, &corpus.language);
    let read = measures::formants(&sound, rate, &segments).unwrap_or_else(|e| fail(e));
    let lead = rules24().start_end_pause_s;
    let (Some(first), mut laid, mut at) = (segments.first().map(|s| s.begin_s), vec![Laid { name: String::new(), duration_s: lead, labels: Vec::new() }], 0.0) else { return Vec::new() };
    for s in &segments {
        let begin = s.begin_s - first;
        if begin > at {
            laid.push(Laid { name: String::new(), duration_s: begin - at, labels: Vec::new() });
        }
        laid.push(Laid { name: s.phone.clone(), duration_s: s.end_s - s.begin_s, labels: moves.goes(&s.phone, s.end_s - s.begin_s, None).labels() });
        at = s.end_s - first;
    }
    let mut score = GesturalScore::new();
    score.from_segments_with(&laid, tract, &mut |_, _| {}, &Laying { standing: true, ..Laying::default() });
    let curves = score.curves(tract, glottis);
    let mut out = Vec::new();
    for (k, s) in segments.iter().enumerate() {
        let (Some(size), Some(_)) = (sizes.get(&s.phone), speaker.get(&s.phone)) else { continue };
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
        out.push((s.phone.clone(), before_vowel, far));
    }
    out
}

/// Sentences of a speaker's said by a body in their rhythm and their melody, each's sound and report written in `to`.
fn said_so(folder: &str, name: &str, speaker: &str, body: &str, to: &str, sentences: &str, asked: &[String]) -> Result<(), String> {
    let corpus = corpora::corpus(name)?;
    let (voice, settings) = Voice::reader(body, asked)?;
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

fn reached(folder: &str, name: &str, every: usize, file: &str) {
    let corpus = corpora::corpus(name).unwrap_or_else(|e| fail(e));
    let language = resonances::language(&corpus.language).unwrap_or_else(|| fail(format!("{}: no resonances measured", corpus.language)));
    let mut body = Speaker::parse(&std::fs::read_to_string(file).unwrap_or_else(|e| fail(e))).unwrap_or_else(|e| fail(e));
    body.tract.mended = true;
    let mut still = Still::new(&body.tract, &[]);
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
        let next = std::sync::atomic::AtomicUsize::new(0);
        let threads = std::thread::available_parallelism().map_or(1, |n| (n.get() / 2).max(1));
        all.extend(std::thread::scope(|scope| {
            let workers: Vec<_> = (0..threads)
                .map(|_| {
                    let (mut tract, glottis, some, next, sizes) = (body.tract.clone(), &body.glottis, &some, &next, &sizes);
                    scope.spawn(move || {
                        let mut still = Still::new(&tract, &[]);
                        let mut out = Vec::new();
                        while let Some(r) = some.get(next.fetch_add(1, std::sync::atomic::Ordering::Relaxed)) {
                            out.extend(reached_in(r, corpus, (sounds, moves), (&mut tract, glottis), &mut still, sizes));
                        }
                        out
                    })
                })
                .collect();
            workers.into_iter().flat_map(|w| w.join().unwrap_or_else(|_| fail("a sentence was not laid"))).collect::<Vec<_>>()
        }));
    }
    let mut groups: BTreeMap<(String, bool), Vec<&[Option<Three>; TRIPLE]>> = BTreeMap::new();
    for (phone, before_vowel, far) in &all {
        groups.entry((phone.clone(), *before_vowel)).or_default().push(far);
    }
    println!("cents from what the speakers did: first, second and third resonance, each near the sound's beginning, about its middle and near its end");
    for ((phone, before_vowel), far) in &groups {
        let row = |f: usize| (0..TRIPLE).map(|i| format!("{:6.0}", median(far.iter().filter_map(|x| x[i].map(|x| x[f])).filter(|x| x.is_finite()).collect()))).collect::<String>();
        println!("{phone:4} {:12} {:5} {}", if *before_vowel { "before vowel" } else { "" }, far.len(), (0..TRIPLE).map(row).collect::<Vec<_>>().join(" |"));
    }
    for f in 0..TRIPLE {
        let size: Vec<f64> = all.iter().flat_map(|(_, _, far)| far.iter().flatten().map(|x| x[f].abs()).filter(|x| x.is_finite())).collect();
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
        sounds.remove(&rules24().neutral_vowel);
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
    spoken.warnings.iter().for_each(|w| println!("  {w}"));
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
        ["resonances", folder, corpus] => resonances_of(folder, corpus, false),
        ["resonances", folder, corpus, "write"] => resonances_of(folder, corpus, true),
        ["beside", folder, corpus, speaker, id] => beside(folder, corpus, speaker, id),
        ["consonants", language] => consonants(language, false).unwrap_or_else(|e| fail(e)),
        ["consonants", language, "chart"] => consonants(language, true).unwrap_or_else(|e| fail(e)),
        ["read", language, text] => read(language, text),
        ["formants", folder, corpus, every, ref readings @ ..] if readings.len() % PAIR == 0 => formants(folder, corpus, every.parse().unwrap_or_else(|e| fail(e)), readings),
        ["stresses", folder, corpus, every, ref readings @ ..] if readings.len() % PAIR == 0 => stresses(folder, corpus, every.parse().unwrap_or_else(|e| fail(e)), readings),
        ["reached", folder, corpus, every, body] => reached(folder, corpus, every.parse().unwrap_or_else(|e| fail(e)), body),
        ["said", folder, corpus, speaker, body, to, sentences, ref rest @ ..] => said_so(folder, corpus, speaker, body, to, sentences, &args[args.len() - rest.len()..]).unwrap_or_else(|e| fail(e)),
        ["scoreboard", folder, corpus, speaker, readings, ref rest @ ..] => scoreboard(folder, corpus, speaker, readings, &args[args.len() - rest.len()..]).unwrap_or_else(|e| fail(e)),
        ["onsets", folder, corpus, every, ref readings @ ..] if readings.len() % PAIR == 0 => onsets(folder, corpus, every.parse().unwrap_or_else(|e| fail(e)), readings),
        ["voicing", folder, corpus, every, ref readings @ ..] if readings.len() % PAIR == 0 => voicing(folder, corpus, every.parse().unwrap_or_else(|e| fail(e)), readings),
        ["sounds", folder, corpus, every, ref readings @ ..] if readings.len() % PAIR == 0 => sounds(folder, corpus, every.parse().unwrap_or_else(|e| fail(e)), readings),
        _ => {
            eprintln!("vtl-speech timing <corpora's folder> <corpus> [write]\nvtl-speech accents <corpora's folder> <corpus> [write]\nvtl-speech returns <speaker> [write]\nvtl-speech returns <speaker> arrives|ends|breaks|hisses write\nvtl-speech beside <corpora's folder> <corpus> <speaker> <sentence>\nvtl-speech sounds <corpora's folder> <corpus> <every Nth sentence> [<report.json> <sound.f32> ...]\nvtl-speech formants <corpora's folder> <corpus> <every Nth sentence> [<report.json> <sound.f32> ...]\nvtl-speech stresses <corpora's folder> <corpus> <every Nth sentence> [<report.json> <sound.f32> ...]\nvtl-speech said <corpora's folder> <corpus> <speaker> <body.speaker> <folder> <sentence>[,<sentence>...] <setting=value> ...\nvtl-speech reached <corpora's folder> <corpus> <every Nth sentence> <body.speaker>\nvtl-speech scoreboard <corpora's folder> <corpus> <speaker> <folder> [places] [to=<board.json>] [against=<board.json>] [tokens=<sounds.tsv>]\nvtl-speech voicing <corpora's folder> <corpus> <every Nth sentence> [<report.json> <sound.f32> ...]\nvtl-speech onsets <corpora's folder> <corpus> <every Nth sentence> [<report.json> <sound.f32> ...]\nvtl-speech resonances <corpora's folder> <corpus> [write]\nvtl-speech consonants <language> [chart]\nvtl-speech read <language> <text>");
            std::process::exit(USAGE)
        }
    }
}
