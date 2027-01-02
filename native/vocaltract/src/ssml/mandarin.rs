/*! Mandarin consonants. eSpeak's stop event starts at the release
after a short gap. The speaker has been holding an oral closure in that
gap. Allocate the initial across closure, frication and aspiration in
the proportions measured in Svantesson (1987), Table 1. For the
twelve affricate and vowel combinations in Li and Gu (2015), Table 2,
use their proportions of the whole syllable. Preserve its duration. */
use super::{Breaks, Phone};
use crate::segments;
use musebots_registry::arithmetic::{PAIR, TRIPLE};

include!(concat!(env!("OUT_DIR"), "/registry-initials.rs"));

/** A Mandarin tone unfolds over the syllable (Prom-on, Xu and
Thipakorn 2009). A voiced nasal can carry it before or after the
vowel. Keep it a consonant. Check the actual voicing in the same
short windows as on the vowel. */
pub(super) fn nasal(ipa: &str, language: &str) -> bool {
    super::phones_in(ipa, language).is_some_and(|(names, _)| names.iter().any(|name| {
        crate::inventory::phone(name).is_some_and(|p| p.manner == Some(crate::inventory::Manner::Nasal))
    }))
}

const STOPS: [&str; TRIPLE] = ["p", "t", "k"];
const AFFRICATES: [&str; TRIPLE] = ["ts", "ts`", "ts\\"];

/** The reader accepts the BCP 47 tags. eSpeak NG calls Mandarin cmn
    and has a separate voice for Latin script with tone numbers. */
pub(super) fn voice(language: &str) -> &str {
    if !crate::phones::mandarin(language) { return language }
    if language.split(['-', '_']).any(|s| s.eq_ignore_ascii_case("pinyin")) { "cmn-latn-pinyin" } else { "cmn" }
}

/** A dictionary entry such as 哪儿 can switch eSpeak NG 1.52 to
English in the middle of a Han word. It then reads the digits in
the romanised form out loud. Look only beside an actual switch.
Ordinary syllabic 儿, including 女儿, needs no repair. Positions
are one-based on the entire SSML, including its tags. */
pub(super) fn suffixes(text: &str, events: &[crate::espeak::Event], language: impl Fn(i32) -> String) -> Vec<i32> {
    if !text.contains(['儿', '兒']) { return Vec::new() }
    let written: Vec<_> = text.chars().collect();
    let mut places = Vec::new();
    for event in events {
        let crate::espeak::Event::Phone { ipa, text: pos, .. } = event else { continue };
        if ipa != "(en)" || *pos <= 0 || !crate::phones::mandarin(&language(*pos)) { continue }
        let at = (*pos - 1) as usize;
        let Some(word) = written.get(at..) else { continue };
        let mut adjacent = word.iter().copied().take_while(|c| ('\u{4e00}'..='\u{9fff}').contains(c));
        if let Some(offset) = adjacent.position(|c| matches!(c, '儿' | '兒')).filter(|&i| i > 0) {
            places.push(*pos + offset as i32);
        }
    }
    places.sort_unstable();
    places.dedup();
    places
}

/** Replace one character with one boundary for the retry. Keep
the document's original spelling, marks and text offsets. */
pub(super) fn stems(text: &str, positions: &[i32]) -> String {
    text.chars().enumerate().map(|(i, c)| if positions.binary_search(&(i as i32 + 1)).is_ok() { '\u{200b}' } else { c }).collect()
}

/** A suffix shares the preceding nucleus. Use the speaker's own
r-colouring. A front vowel can move into it, a back vowel carries
it. The closing n disappears, a velar nasal leaves nasality.
Lee (2005), pp. 1–3. Keep the available time, including
that of a replaced coda. */
pub(super) fn colour(phones: &mut Vec<Phone>, positions: &[i32]) -> Result<(), String> {
    use crate::marks;
    use musebots_registry::arithmetic::HALF;
    for &at in positions.iter().rev() {
        let why = || format!("no Mandarin rime at character {at} for the rhotic suffix");
        let end = phones.iter().rposition(|p| p.text.is_some_and(|t| t < at)).ok_or_else(why)?;
        let tail = phones[end].sampa.as_str();
        let nasal = tail == "N";
        let index = if nasal || tail == "n" { end.checked_sub(1).ok_or_else(why)? } else { end };
        let mut vowel = phones[index].clone();
        if !segments::is_nucleus(&vowel.sampa) || vowel.text != phones[end].text { return Err(why()) }
        let mut before = None;
        let mut after = None;
        let mut stem = match vowel.sampa.as_str() {
            "i" | "I" => { before = Some("i_^"); "3`" },
            "y" => { before = Some("H"); "3`" },
            "aI" => "a",
            "eI" | "E" | "1" | "1`" | "r\\`=" => "3`",
            "aU" | "oU" => { after = Some("r\\"); vowel.sampa.as_str() },
            x => x,
        };
        if !stem.ends_with('`') && after.is_none() { stem = marks::with(stem, '˞').ok_or_else(why)?; }
        if nasal { stem = marks::with(stem, '\u{303}').ok_or_else(why)?; }
        vowel.sampa = stem.to_owned();
        vowel.ipa.push('˞');
        vowel.stand_in = None;
        vowel.duration_s = phones[end].start_s + phones[end].duration_s - vowel.start_s;
        let start = vowel.start_s;
        if before.is_some() || after.is_some() { vowel.duration_s *= HALF; }
        if before.is_some() { vowel.start_s += vowel.duration_s; }
        let glide = |s: &str, start_s| Phone { sampa: s.to_string(), stress: 0, start_s, ..vowel.clone() };
        let mut made = Vec::new();
        if let Some(s) = before { made.push(glide(s, start)); }
        made.push(vowel.clone());
        if let Some(s) = after { made.push(glide(s, start + vowel.duration_s)); }
        phones.splice(index..=end, made);
    }
    Ok(())
}

#[derive(Clone, Copy)]
struct Initial {
    closed: f64,
    hiss: f64,
    aspirated: f64,
}

impl Initial {
    fn of(ipa: &str, name: &str) -> Option<Self> {
        let breathed = ipa.ends_with(['h', 'ʰ']);
        let index = |sounds: &[&str]| sounds.iter().position(|&s| s == name).map(|i| i + if breathed { sounds.len() } else { 0 });
        if let Some(stop) = index(&STOPS) {
            return Some(Self { closed: CLOSURE_MS[stop], hiss: 0., aspirated: ASPIRATION_MS[stop] })
        }
        let place = index(&AFFRICATES)?;
        Some(Self {
            closed: CLOSURE_MS[CLOSURE_MS.len() - FRICATION_MS.len() + place],
            hiss: FRICATION_MS[place],
            aspirated: if breathed { ASPIRATION_MS[ASPIRATION_MS.len() - AFFRICATES.len() + place % AFFRICATES.len()] } else { 0. },
        })
    }

    fn delay(self) -> f64 {
        self.aspirated / (self.closed + self.hiss + self.aspirated)
    }
}

/** Some eSpeak events already name a glide which also begins
the next written final at the same position. Keep one glide,
rounding it before a rounded front vowel. Lin and Chung (2013),
Pinyin and IPA, rows ya, you, yan, yang, yu and yuan. */
pub(super) fn glide(previous: Option<&mut Phone>, text: i32, next: &mut Vec<&str>) {
    let Some(p) = previous.filter(|p| p.text == Some(text)) else { return };
    let Some(&first) = next.first() else { return };
    if p.ipa == "j" && p.sampa == "i_^" && matches!(first, "H" | "y") {
        p.sampa = "H".into();
    }
    if next.len() > 1 && matches!(first, "w" | "i_^" | "H") && first == p.sampa {
        next.remove(0);
    }
}

/** A stop opens before the voice starts. Count the opening once. On an
    affricate the interval after frication needs its own glottal gesture. */
pub(super) fn split(ipa: &str, phones: &mut Vec<&str>) -> Option<f64> {
    let &[name, "h"] = phones.as_slice() else { return None };
    let phase = Initial::of(ipa, name)?;
    if phase.hiss == 0. {
        phones.pop();
        None
    } else {
        Some(phase.delay())
    }
}

/** eSpeak inserts part of an initial as a short silence before its
event. Give the time back to the whole initial. A separate aspiration
belongs to the same event only if it carries the very same spelling. */
pub(super) fn give_closure(phones: &[Phone], lengths: &mut [f64], extra: f64) {
    let p = &phones[0];
    if segments::is_plosive(&p.sampa) {
        lengths[0] += extra;
    } else if segments::is_affricate(&p.sampa) {
        let breathed = phones.get(1).is_some_and(|next| next.sampa == "h" && next.ipa == p.ipa && next.text == p.text);
        let breath = Initial::of(&p.ipa, &p.sampa).filter(|_| breathed).map_or(0., |phase| phase.delay() * extra);
        lengths[0] += extra - breath;
        if breathed { lengths[1] += breath; }
    }
}

/** Li and Gu (2015), Table 2. In a simple /a/ or /i/ syllable
the interval from the burst to the vowel depends on the vowel.
Their frication measure extends through aspiration to the next
F2 onset. Svantesson separates the last two phases. Preserve his
ratio within that interval. Keep the duration of the whole CV,
including the preceding closure and any following glide. */
pub(super) fn affricates(phones: &mut [Phone], lengths: &mut [f64]) {
    for k in 0..phones.len() {
        let p = &phones[k];
        if !p.mandarin_timing || p.timed_by.is_some() || p.text.is_none() { continue }
        let Some(place) = AFFRICATES.iter().position(|&s| s == p.sampa) else { continue };
        let Some(phase) = Initial::of(&p.ipa, &p.sampa) else { continue };
        let same = |q: &Phone| q.text == p.text && q.mandarin_timing && q.timed_by.is_none();
        let aspirated = phase.aspirated > 0.;
        if aspirated && !phones.get(k + 1).is_some_and(|q| same(q) && q.sampa == "h" && q.ipa == p.ipa) { continue }
        let begin = k + 1 + usize::from(aspirated);
        let glide = p.sampa == "ts\\" && phones.get(begin).is_some_and(|q| same(q) && q.sampa == "i_^");
        let vowel = begin + usize::from(glide);
        let Some(finale) = phones.get(vowel).filter(|q| same(q)) else { continue };
        if phones.get(vowel + 1).is_some_and(|q| same(q) && !q.ipa.is_empty()) { continue }
        let high = match (p.sampa.as_str(), finale.sampa.as_str()) {
            ("ts" | "ts`", "A" | "a") => false,
            ("ts\\", "A" | "a") if glide => false,
            ("ts", "1") | ("ts`", "r\\`=") | ("ts\\", "i") if !glide => true,
            _ => continue,
        };
        let slot = place * PAIR + usize::from(aspirated) + usize::from(high) * FRICATION_MS.len();
        let (closure, out) = (CLOSURE_CV[slot], FRICATION_CV[slot]);
        let onset: f64 = lengths[k..begin].iter().sum();
        let rime: f64 = lengths[begin..=vowel].iter().sum();
        if onset <= 0. || rime <= 0. { continue }
        let syllable = onset + rime;
        let closed = syllable * closure / musebots_registry::units::PERCENT;
        let available = syllable * (closure + out) / musebots_registry::units::PERCENT;
        for time in &mut lengths[begin..=vowel] { *time *= (syllable - available) / rime; }
        let breath = (available - closed) * phase.aspirated / (phase.hiss + phase.aspirated);
        lengths[k] = available - breath;
        if aspirated { lengths[k + 1] = breath; }
        phones[k].closed_share = Some(closed / lengths[k]);
    }
}

/** Preserve the length selected for the initial, including any
    subsequent changes of tempo or singing duration. */
pub(super) fn breaks(p: &Phone) -> Option<Breaks> {
    if !p.mandarin_timing { return None }
    let phase = Initial::of(&p.ipa, &p.sampa)?;
    let mut out = Breaks::default();
    if segments::is_plosive(&p.sampa) {
        out.onset_s = Some(p.duration_s * phase.delay());
    } else {
        out.closed_s = Some(p.closed_share.map_or_else(|| p.duration_s * phase.closed / (phase.closed + phase.hiss), |part| p.duration_s * part));
    }
    Some(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::phones::phones_in;
    use crate::ssml::{read, Intonation, Reading, Settings, Timing, LEVELS};

    fn settings() -> Settings {
        Settings { base_hz: 140., pitch_levels_st: [0.; LEVELS], volume_levels_db: [0.; LEVELS], f0_tau_s: 0.02,
            intonation: Intonation::Speakers, timing: Timing::Speakers, manner: None, performer: Default::default(),
            returns: None, leans: None, threshold_kpa: None }
    }

    fn chinese(text: &str, s: &Settings) -> Reading {
        read(&crate::recorded::document(text, "cmn"), s).unwrap()
    }

    #[test]
    fn written_initials_and_finals_survive_a_change_of_language() {
        let sentence = "租猪粗出苏书。七夕，开门。";
        let text = |language| crate::recorded::document(sentence, language);
        for lang in ["cmn", "zh-CN"] {
            let reading = read(&text(lang), &settings()).unwrap();
            assert!(!reading.phones.iter().any(|p| p.sampa.is_empty() && !p.ipa.is_empty()), "{:?}", reading.warnings);
            let names: Vec<_> = reading.phones.iter().map(|p| p.sampa.as_str()).collect();
            for sound in ["ts", "ts`", "s", "s`", "ts\\", "s\\", "h", "k", "n"] {
                assert!(names.contains(&sound), "{lang}: {sound} in {names:?}");
            }
            assert_eq!(reading.utterances.len(), 1);
        }
        assert_eq!(phones_in("ts.h", "en-US"), None);
        assert_eq!(phones_in("ts.h", "yue"), None);
        assert_eq!(phones_in("ts.h", "zh-yue"), None);
    }

    #[test]
    fn one_glide_between_the_initial_and_the_vowel() {
        for (word, wanted) in [("鸭", "i_^"), ("有", "i_^"), ("烟", "i_^"), ("羊", "i_^"), ("远", "H"), ("雨", "H"), ("晚", "w")] {
            let r = chinese(word, &settings());
            let phones = r.phones.iter().map(|p| p.sampa.as_str()).filter(|p| !p.is_empty()).collect::<Vec<_>>();
            assert_eq!(phones.iter().filter(|&&p| matches!(p, "w" | "H" | "i_^")).copied().collect::<Vec<_>>(), [wanted], "{word} {phones:?}");
            assert_eq!(phones.iter().filter(|p| segments::is_nucleus(p)).count(), 1, "{word} {phones:?}");
        }
    }

    #[test]
    fn the_retracted_apical_final_keeps_the_tip_raised_and_the_vowel_voiced() {
        let front = "1";
        let back = "r\\`=";
        let seq = crate::recorded::document("zi1 zhi1 ci1 chi1 si1 shi1 xi1", "cmn-latn-pinyin");
        let r = read(&seq, &settings()).unwrap();
        let nuclei = r.phones.iter().filter(|p| segments::is_nucleus(&p.sampa)).map(|p| p.sampa.as_str()).collect::<Vec<_>>();
        assert_eq!(nuclei, [front, back, front, back, front, back, "i"]);
        assert_eq!(phones_in("i.", "zh-CN"), Some((vec![back], false)));
        for ipa in ["ɻ̩", "ʅ"] {
            assert_eq!(phones_in(ipa, "cmn"), Some((vec![back], false)));
        }
        assert!(segments::is_voiced(back));
        let p = crate::inventory::phone(back).unwrap();
        assert_eq!(p.vowel_shape(), Some("1"));
        assert_eq!(p.oral.as_deref(), Some("tt-postalveolar-approximant"));
        assert!(!segments::is_nucleus("r\\`"));
    }

    #[test]
    fn the_spoken_consonant_keeps_its_name_and_borrows_only_the_gesture() {
        let settings = settings();
        let r = read(&crate::recorded::document("si1 shi1 xi1 zhu1 chu1", "cmn-latn-pinyin"), &settings).unwrap();
        let frication = r.phones.iter().filter(|p| segments::is_fricative(&p.sampa) || segments::is_affricate(&p.sampa))
            .map(|p| (p.sampa.as_str(),p.gesture())).collect::<Vec<_>>();
        assert_eq!(frication, [("s","s"), ("s`","S"), ("s\\","s\\"), ("ts`","tS"), ("ts`","tS"), ("h","h")]);
        for p in r.phones.iter().filter(|p| p.sampa=="ts`") {
            assert!(breaks(p).unwrap().closed_s.is_some());
        }
        let direct = read(r#"<speak xml:lang="cmn"><phoneme alphabet="ipa" ph="ʂɑ">沙</phoneme></speak>"#, &settings).unwrap();
        let sh = direct.phones.iter().find(|p| p.sampa=="s`").unwrap();
        assert_eq!(sh.gesture(), "s`");
        assert_eq!(crate::phones::gesture("s`", "zh-Hans"), Some("S"));
        for language in ["zh-yue","en","hi","pl"] {
            assert!(crate::phones::gesture("s`",language).is_none());
        }
    }

    #[test]
    fn a_switched_suffix_keeps_one_nucleus_and_a_word_keeps_its_own_er() {
        let s = settings();
        let names = |r: &Reading| r.phones.iter().filter(|p| !p.sampa.is_empty()).map(|p| p.sampa.clone()).collect::<Vec<_>>();
        let question = chinese("请问，洗手间在哪儿？", &s);
        assert!(question.phones.iter().all(|p| !matches!(p.ipa.as_str(), "(en)" | "(cmn)")), "{:?}", question.warnings);
        assert!(!names(&question).windows(2).any(|w| w == ["w", "w"]));
        let end = names(&question);
        assert!(end.ends_with(&["n".to_string(), "A`".to_string()]), "{end:?}");
        assert_eq!(question.phones.iter().rev().find(|p| segments::is_nucleus(&p.sampa)).unwrap().gesture(), "A3`");
        assert_eq!(crate::phones::gesture("a`", "zh-CN"), Some("a3`"));
        assert_eq!(crate::phones::gesture("A`", "en-us"), None);
        assert_eq!(names(&chinese("女儿", &s)), ["n", "y", "3`"]);
        assert_eq!(names(&chinese("儿子", &s)).first().unwrap(), "3`");
        for word in ["哪儿", "花儿", "玩儿"] {
            let got = chinese(word, &s);
            let heard = names(&got);
            assert_eq!(heard.iter().filter(|x| segments::is_nucleus(x)).count(), 1, "{word}: {heard:?}");
            assert!(heard.last().unwrap().ends_with('`'), "{word}: {heard:?}");
        }
    }

    #[test]
    fn the_switch_can_start_several_characters_before_the_suffix() {
        let s = settings();
        for (line, syllables) in [("一会儿，就来。",4), ("小孩儿，一点儿。",4), ("他来这儿玩儿。",4), ("一会儿，女儿去了哪儿？",7)] {
            let said = chinese(line, &s);
            let heard = said.phones.iter().filter(|p| !p.sampa.is_empty()).map(|p| p.sampa.as_str()).collect::<Vec<_>>();
            assert!(said.phones.iter().all(|p| !matches!(p.ipa.as_str(), "(en)" | "(cmn)")), "{line} {heard:?}");
            assert_eq!(heard.iter().filter(|p| segments::is_nucleus(p)).count(), syllables, "{line} {heard:?}");
        }
    }

    #[test]
    fn a_retried_word_keeps_later_marks_and_the_next_language() {
        let doc = r#"<speak xml:lang="zh-CN">在哪儿<mark name="end"/><lang xml:lang="en-us">there</lang></speak>"#;
        let r = read(doc, &settings()).unwrap();
        let d = r.phones.iter().find(|p| p.sampa == "D").unwrap();
        assert_eq!(r.marks[0].0, "end");
        assert!((d.start_s - r.marks[0].1).abs() < 1e-4, "{:?}", r.marks);
        assert_eq!(d.written.as_ref().unwrap().1, "en-us");
        assert!(!d.mandarin_timing);
    }

    #[test]
    fn a_spoken_tone_can_begin_on_a_nasal_without_making_another_note() {
        for (ipa, expected) in [("m", true), ("n", true), ("ŋ", true), ("th", false), ("s.", false), ("", false)] {
            assert_eq!(super::nasal(ipa, "cmn"), expected, "{ipa}");
        }
        let mut s = settings();
        let inside = |r: &Reading, index| {
            let m = r.phones.iter().filter(|p| p.sampa == "m").nth(index).unwrap();
            let from = m.start_s * super::super::MS_PER_SECOND;
            let end = from + m.duration_s * super::super::MS_PER_SECOND;
            r.intonation.iter().any(|(at, _)| *at > from && *at < end)
        };
        let spoken = chinese("他说麻。", &s);
        assert!(inside(&spoken, 0));
        let words = |r: &Reading| r.phones.iter().map(|p| p.sampa.clone()).collect::<Vec<_>>();
        s.intonation = Intonation::Espeak;
        let own = chinese("他说麻。", &s);
        assert!(!inside(&own, 0));
        assert_eq!(words(&own), words(&spoken));
        s.intonation = Intonation::Speakers;
        let english = read(&crate::recorded::document("Me.", "en-us"), &s).unwrap();
        assert!(!inside(&english, 0));
        let switched = read(r#"<speak xml:lang="en-us"><lang xml:lang="cmn">麻。</lang>Me.</speak>"#, &s).unwrap();
        assert!(inside(&switched, 0));
        assert!(!inside(&switched, 1));
    }

    /// (Two readings of one text: their times within what a millisecond of eSpeak's own comes to over the note, espeak.rs `events`.)
    #[test]
    fn a_fully_sung_ma_keeps_its_note_through_the_nasal() {
        use crate::part::{Note, Part};
        const READ_ALIKE_MS: f64 = 6.;
        let s = settings();
        let make = |pitched| {
            let note = Note { pitch: 60., end: Some(0.6), text: "麻".into(), pitched, ..Note::default() };
            Part { notes: vec![note], ..Part::default() }.perform(Some("zh-CN"), &s).unwrap()
        };
        let spoken = make(vec![(0., 0.)]);
        assert!(spoken.intonation.iter().any(|p| p.0 < spoken.notes[0].begin_ms));
        let sung = make(vec![]);
        let marked = make(vec![(0., 1.)]);
        let times = |r: &Reading| r.intonation.iter().map(|p| p.0).collect::<Vec<_>>();
        assert_eq!(sung.intonation.len(), marked.intonation.len());
        assert!(times(&sung).iter().zip(times(&marked)).all(|(a, b)| (a - b).abs() < READ_ALIKE_MS), "{:?} {:?}", times(&sung), times(&marked));
        for r in [&sung, &marked] {
            let start = r.notes[0].begin_ms;
            assert!(start > 0. && !r.intonation.is_empty() && r.intonation.iter().all(|p| p.0 >= start));
            for time in [start / 2., start, r.notes[0].until_ms].into_iter().chain(times(r)) {
                assert!((r.pitch_at(time, &s).unwrap() - r.notes[0].st).abs() < 1e-8);
            }
        }
    }

    #[test]
    fn the_syllables_keep_different_contours_in_speech() {
        let mut s = settings();
        let spoken = chinese("妈，麻，马，骂。", &s);
        let contours: Vec<_> = spoken.phones.iter().filter(|p| p.sampa == "A").map(|p| {
            let from = p.start_s * super::super::MS_PER_SECOND;
            let end = from + p.duration_s * super::super::MS_PER_SECOND;
            let values: Vec<_> = spoken.intonation.iter().filter(|(t, _)| (from..end).contains(t)).map(|p| p.1).collect();
            assert!(values.len() > 3, "{values:?}");
            (values[0], values[values.len()/2], *values.last().unwrap())
        }).collect();
        assert_eq!(contours.len(), 4);
        assert!(contours[1].2 > contours[1].0 && contours[3].2 < contours[3].0 && contours[2].1 < contours[0].1, "{contours:?}");
        s.intonation = Intonation::None;
        assert!(chinese("安，昂。", &s).intonation.is_empty());
    }

    #[test]
    fn a_spoken_syllable_can_be_given_a_note_instead() {
        use crate::part::{Note, Part};
        let s = settings();
        let make = |pitch, share| {
            let note = Note { pitch, end: Some(0.6), text: "爸".into(), pitched: vec![(0., share)], ..Note::default() };
            Part { notes: vec![note], ..Part::default() }.perform(Some("zh-CN"), &s).unwrap()
        };
        let contour = |r: &Reading| {
            let from = r.notes[0].begin_ms;
            [0.2, 0.5, 0.8].map(|x| r.pitch_at(from + x * (r.notes[0].until_ms - from), &s).unwrap())
        };
        let mut spoken = make(60., 0.);
        let shape @ [high, _, low] = contour(&spoken);
        assert!(high > low);
        spoken.notes[0].st += 12.;
        assert_eq!(shape, contour(&spoken));
        let line = contour(&make(60., 1.));
        assert!(line.iter().all(|x| (x - line[0]).abs() < 1e-8));
        assert!((contour(&make(72., 1.))[0] - line[0] - 12.).abs() < 1e-8);
    }

    #[test]
    fn the_switch_ends_and_a_requested_pause_survives() {
        let text = r#"<speak xml:lang="en-us">A <lang xml:lang="zh-CN">茶<break time="500ms"/>怕</lang> day.</speak>"#;
        let mut s = settings();
        let spoken = read(text, &s).unwrap();
        let calls: Vec<_> = spoken.phones.iter().filter(|p| p.mandarin_timing).collect();
        assert!(calls.iter().any(|p| p.sampa == "ts`") && calls.iter().any(|p| p.sampa == "p"), "{calls:?}");
        assert!(spoken.phones.iter().any(|p| p.sampa.is_empty() && p.duration_s > 0.3));
        assert!(!spoken.phones.iter().rev().find(|p| !p.ipa.is_empty()).unwrap().mandarin_timing);
        s.timing = Timing::Espeak;
        assert!(!read(text, &s).unwrap().phones.iter().any(|p| p.mandarin_timing));
    }

    #[test]
    fn a_release_depends_on_the_vowel_after_it() {
        let pairs = [
            ("za", "zi", [18.5, 14.5], [19.0, 19.1]),
            ("ca", "ci", [12.6, 27.2], [13.6, 34.8]),
            ("zha", "zhi", [21.2, 12.4], [20.4, 18.6]),
            ("cha", "chi", [15.7, 27.3], [13.5, 34.9]),
            ("jia", "ji", [15.6, 16.1], [17.3, 20.2]),
            ("qia", "qi", [12., 28.], [12.6, 35.2]),
        ];
        for (a, i, open, high) in pairs {
            for (syllable, [closure, out]) in [(a, open), (i, high)] {
                let doc = crate::recorded::document(&format!("ta1 shuo1 {syllable}1"), "cmn-latn-pinyin");
                let mut r = super::super::spoken(&doc, &settings(), false).unwrap().reading;
                let kept = r.close_phrases();
                let from = |r: &Reading| r.phones.iter().rposition(|p| segments::is_affricate(&p.sampa)).unwrap();
                let last = |r: &Reading, k: usize| k + usize::from(r.phones[k + 1].sampa == "h");
                let onset = from(&r);
                let gap = &r.phones[onset - 1];
                assert!(gap.ipa.is_empty() && !kept[onset - 1] && gap.duration_s > 0.);
                let locate = |r: &Reading, k: usize| r.phones[k..].iter().find(|p| segments::is_nucleus(&p.sampa)).map(|p| (p.start_s,p.duration_s)).unwrap();
                let (from_s, dur_s) = locate(&r, onset);
                let syllable = from_s + dur_s - gap.start_s;
                let inside = |r: &Reading, start: f64, dur: f64| {
                    r.intonation.iter().filter_map(|&(ms, st)| {
                        let part = (ms / super::super::MS_PER_SECOND - start) / dur;
                        (1e-8 < part && part < 1. - 1e-8).then_some((part, st))
                    }).collect::<Vec<_>>()
                };
                let tones = inside(&r, from_s, dur_s);
                r.lay_lengths(&kept);
                let k = from(&r);
                let p = &r.phones[k];
                let phase = Initial::of(&p.ipa, &p.sampa).unwrap();
                let closed = breaks(p).unwrap().closed_s.unwrap();
                let h = if last(&r, k) != k { r.phones[k + 1].duration_s } else { 0. };
                let total = p.duration_s + h;
                let (a, b) = locate(&r, k);
                assert!((a + b - p.start_s - syllable).abs() < 1e-8, "{syllable}: changed the whole duration");
                assert!((total / syllable - (closure + out) / 100.).abs() < 1e-8, "{syllable}: {total}");
                let after = inside(&r, a, b);
                assert_eq!(tones.len(), after.len(), "{syllable}");
                assert!(tones.iter().zip(after).all(|(&(x,u), (y,v))| u == v && (x - y).abs() < 1e-8));
                assert!((closed / total - closure / (closure + out)).abs() < 1e-8, "{syllable}: {p:?}");
                assert!((h / (total - closed) - phase.aspirated / (phase.hiss + phase.aspirated)).abs() < 1e-8);
                let mut short = p.clone();
                short.duration_s *= 0.5;
                assert_eq!(breaks(&short).unwrap().closed_s, Some(closed * 0.5));
            }
        }
    }

    #[test]
    fn only_measured_open_syllables_have_a_vowel_specific_release() {
        let s = settings();
        for word in ["扎", "支", "差", "吃", "家", "七", "鸡蛋"] {
            assert_eq!(chinese(word, &s).phones.iter().filter(|p| p.closed_share.is_some()).count(), 1, "{word}");
        }
        for word in ["张", "厂", "才", "长", "将", "抢", "朱", "出", "组", "租", "去"] {
            let r = chinese(word, &s);
            assert!(r.phones.iter().all(|p| p.closed_share.is_none()), "{word}");
        }
        let old = Settings { timing: Timing::Espeak, ..settings() };
        assert!(chinese("扎纸", &old).phones.iter().all(|p| p.closed_share.is_none()));
    }

    #[test]
    fn the_gap_before_an_affricate_times_its_three_phases_once() {
        for syllable in ["zu1", "cu1", "zhu1", "chu1", "ju1", "qu1"] {
            let doc = crate::recorded::document(&format!("ta1 shuo1 {syllable}"), "cmn-latn-pinyin");
            let mut r = super::super::spoken(&doc, &settings(), false).unwrap().reading;
            let kept = r.close_phrases();
            let index = r.phones.iter().rposition(|p| segments::is_affricate(&p.sampa)).unwrap();
            let p = &r.phones[index];
            let phase = Initial::of(&p.ipa, &p.sampa).unwrap();
            let next = &r.phones[index + 1];
            let old_end = if next.sampa == "h" { next.start_s + next.duration_s } else { p.start_s + p.duration_s };
            let gap = &r.phones[index - 1];
            assert!(gap.ipa.is_empty() && !kept[index-1] && gap.duration_s > 0., "{syllable}");
            let start = gap.start_s;
            r.lay_lengths(&kept);
            let index = r.phones.iter().rposition(|p| segments::is_affricate(&p.sampa)).unwrap();
            let p = &r.phones[index];
            let h = r.phones.get(index + 1).filter(|q| q.sampa == "h").map_or(0., |q| q.duration_s);
            let total = p.duration_s + h;
            assert!((total - (old_end - start)).abs() < 1e-8, "{syllable} {total} {} {h}", old_end - start);
            assert!((h / total - phase.delay()).abs() < 1e-8);
            assert!((breaks(p).unwrap().closed_s.unwrap() / total - phase.closed / (phase.closed + phase.hiss + phase.aspirated)).abs() < 1e-8);
        }
    }

    #[test]
    fn stops_and_affricates_keep_their_place_and_relative_release() {
        for (plain, breathed, name) in [
            ("p", "ph", "p"), ("t", "th", "t"), ("k", "kh", "k"),
            ("ts", "tsh", "ts"), ("ts.", "ts.h", "ts`"), ("tɕ", "tɕh", "ts\\"),
        ] {
            let get = |ipa: &str| {
                let (mut phones, near) = phones_in(ipa, "zh-CN").unwrap();
                assert!(!near);
                let h = split(ipa, &mut phones);
                assert_eq!(phones[0], name);
                let p = Phone { mandarin_timing: true, ipa: ipa.into(), sampa: name.into(), duration_s: 1. - h.unwrap_or(0.), ..Phone::default() };
                let b = breaks(&p).unwrap();
                let delay = b.onset_s.or(h).unwrap_or(0.);
                assert_eq!(phones.len(), if h.is_some() { 2 } else { 1 });
                if let Some(closed) = b.closed_s { assert!(closed > 0. && closed < p.duration_s) }
                delay
            };
            assert!(get(breathed) > get(plain));
        }
    }
}
