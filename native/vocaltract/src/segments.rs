/* Segment text, phone classes and gesture tier names. The rules that realize the phones
    in the tract are in v24/segments.rs. */
use crate::gestural::{GLOTTAL_SHAPE, LIP, TONGUE_BODY, TONGUE_TIP};
use crate::inventory::{inventory, manner, phone, Kind, Manner};
use musebots_registry::arithmetic::PAIR;

fn kind_is(s: &str, kind: Kind) -> bool {
    phone(s).is_some_and(|p| p.kind == kind)
}
fn manner_is(s: &str, manners: &[Manner]) -> bool {
    manner(s).is_some_and(|m| manners.contains(&m))
}

/// The phones the rules make that are one sound -- the vowels and the consonants, not the diphthongs.
pub fn single_phones() -> impl Iterator<Item = &'static str> {
    inventory().phones.iter().filter(|(_, p)| p.kind != Kind::Diphthong).map(|(n, _)| n.as_str())
}

/// A vowel or a glide: a phone made one vowel gesture.
pub fn is_vowel(s: &str) -> bool {
    phone(s).is_some_and(|p| p.vowel_shape().is_some())
}

/**
    A vowel's or glide's shape on a speaker (`has`: whether it has a shape of that name): its own, else, where the
    speaker has no shape of it (a phone learned from a corpus), its sound's nearest phone's (src/phones.rs). */
pub fn vowel_shape_on(name: &str, has: impl Fn(&str) -> bool) -> Option<String> {
    let own = phone(name)?.vowel_shape()?;
    own_shape_on(name, &has).or_else(|| crate::phones::nearest_phone(name).and_then(|n| own_shape_on(n, &has))).or(Some(own.to_string()))
}

/// The shape a language's body says one of a phone's gestures to (`which`, from 1), where it has one (blend.rs).
pub fn said_shape(name: &str, which: usize) -> String {
    format!("{name}({which})")
}

/// A vowel's or glide's own shape on a speaker: the one its language's body says it to, else the inventory's; none where it has neither.
pub fn own_shape_on(name: &str, has: impl Fn(&str) -> bool) -> Option<String> {
    let own = phone(name)?.vowel_shape()?;
    Some(said_shape(name, 1)).filter(|s| has(s)).or(Some(own.to_string()).filter(|s| has(s)))
}

/// The phone whose gesture a language's body says to a shape of this name, and which of its gestures (`said_shape`); none for a shape of the speaker's own.
pub fn said_of(name: &str) -> Option<(&str, usize)> {
    let (sound, which) = name.strip_suffix(')')?.rsplit_once('(')?;
    Some((sound, which.parse().ok()?))
}

/// The inventory's shape that a language's body has its own of by this name (`said_shape`); any other name itself.
pub fn shape_said(name: &str) -> &str {
    let of = |phone_name: &str, which: usize| {
        let p = phone(phone_name)?;
        p.vowel_shape().or(p.shapes.as_ref().and_then(|s| s.get(which.checked_sub(1)?)).map(String::as_str))
    };
    said_of(name).and_then(|(sound, which)| of(sound, which)).unwrap_or(name)
}

/// A diphthong's two shapes on a speaker, each as `own_shape_on`'s.
pub fn diphthong_shapes_on(name: &str, has: impl Fn(&str) -> bool) -> Option<[String; PAIR]> {
    let [a, b] = phone(name)?.shapes.clone()?;
    let own = |which: usize, shape: String| {
        let local = said_shape(name, which);
        if has(&local) { return local }
        if has(&shape) { return shape }
        vowel_shape_on(&shape, &has).unwrap_or(shape)
    };
    Some([own(1, a), own(PAIR, b)])
}
pub fn is_diphthong(s: &str) -> bool {
    kind_is(s, Kind::Diphthong)
}
/// A syllable's nucleus: a vowel or a diphthong, where a glide, made as a vowel is, is none.
pub fn is_nucleus(s: &str) -> bool {
    phone(s).is_some_and(|p| matches!(p.kind, Kind::Vowel | Kind::Diphthong))
}
pub fn is_phoneme(s: &str) -> bool {
    phone(s).is_some()
}
pub fn is_fricative(s: &str) -> bool {
    manner_is(s, &[Manner::Fricative, Manner::GlottalFricative])
}
pub fn is_plosive(s: &str) -> bool {
    manner_is(s, &[Manner::Plosive, Manner::GlottalStop])
}
/// A plosive made in the mouth with the glottis open (VocalTractLab's /p t k/).
pub fn is_voiceless_oral_plosive(s: &str) -> bool {
    manner_is(s, &[Manner::Plosive]) && !is_voiced(s)
}
pub fn is_affricate(s: &str) -> bool {
    manner_is(s, &[Manner::Affricate])
}
pub fn is_lateral(s: &str) -> bool {
    manner_is(s, &[Manner::Lateral])
}
pub fn is_alveolar(s: &str) -> bool {
    phone(s).is_some_and(|p| p.alveolar)
}
pub fn makes_postalveolar(s: &str) -> bool {
    phone(s).is_some_and(|p| p.makes_postalveolar)
}
pub fn is_voiced(s: &str) -> bool {
    phone(s).is_some_and(|p| p.kind != Kind::Consonant || p.voiced == Some(true))
}

/**
    Phones beyond the speaker's German, as a language's data declares them (languages/\*.json, read by
    speech2vocaltract.rs): a vowel made a vowel gesture to a shape of its own, a plosive made by another plosive's rule
    with a voice onset time of its own. German's phones are made as they were, whatever is declared here.

    `vowels`: Each vowel's symbol and the name of the speaker's shape its gesture approaches.

    `plosives`: Each plosive's symbol, the speaker's plosive whose rule makes it, and its voice onset time (s; its base's where
    none is given).

    `diphthongs`: Each diphthong's symbol and the shapes of its two vowel gestures, where the language's are not the rules'.

    `diphthongs_as_vowels`: Whether those diphthongs are made as two vowels, each half the diphthong's length, not by the diphthong's rule.

    `affricates`: Each affricate's plosive's share of its length, where the language's is not the rules'.

    `gestureless`: Phones an engine knew as phones but made no gesture for: a pause to every rule but the breath's and the voice's,
    which begin with the first phone and end with the last (VocalTractLab skips only an empty segment when it finds
    them), so that the lungs' pressure falls 50 ms past such a phone at a sentence's end, and a consonant after one at
    its start is not the first phone. */
#[derive(Clone, Debug, Default)]
pub struct Extra {
    pub vowels: Vec<(String, String)>,
    pub plosives: Vec<(String, String, Option<f64>)>,
    pub diphthongs: Vec<(String, String, String)>,
    pub diphthongs_as_vowels: bool,
    pub affricates: Vec<(String, f64)>,
    pub gestureless: Vec<String>,
}

impl Extra {
    pub fn diphthong(&self, s: &str) -> Option<(&str, &str)> {
        self.diphthongs.iter().find(|(d, _, _)| d == s).map(|(_, a, b)| (a.as_str(), b.as_str()))
    }

    /// Whether the language makes a phone a vowel gesture or two beyond the speaker's.
    pub fn is_vowel(&self, s: &str) -> bool {
        self.vowel_shape(s).is_some() || self.diphthong(s).is_some()
    }

    pub fn vowel_shape(&self, s: &str) -> Option<&str> {
        self.vowels.iter().find(|(v, _)| v == s).map(|(_, shape)| shape.as_str())
    }

    pub fn plosive(&self, s: &str) -> Option<(&str, Option<f64>)> {
        self.plosives.iter().find(|(p, _, _)| p == s).map(|(_, base, vot)| (base.as_str(), *vot))
    }
}

/**
    One phone: its SAMPA name ("" a pause), its duration, and its other labels as read (start_of_syllable, word_accent,
    phrase_accent, pitch_target_offset_st, ...). */
#[derive(Clone, Debug, Default)]
pub struct Segment {
    pub name: String,
    pub duration_s: f64,
    pub labels: Vec<(String, String)>,
}

impl Segment {
    pub fn label(&self, key: &str) -> Option<&str> {
        self.labels.iter().find(|(k, _)| k == key).map(|(_, v)| v.as_str())
    }
}

/// A .seg file: a line a segment, "key = value; key = value; ...".
pub fn parse_segments(text: &str) -> Vec<Segment> {
    let mut out = Vec::new();
    for line in text.lines() {
        let mut seg = Segment::default();
        let mut pairs = 0;
        for part in line.split(';') {
            let Some((k, v)) = part.split_once('=') else { continue };
            let (k, v) = (k.trim_start_matches([' ', '\t']).trim_end_matches(' '), v.trim_start_matches([' ', '\t']).trim_end_matches(' '));
            if k.is_empty() || v.is_empty() {
                continue;
            }
            pairs += 1;
            match k {
                "name" => seg.name = v.to_string(),
                "duration_s" => seg.duration_s = atof(v),
                _ => seg.labels.push((k.to_string(), v.to_string())),
            }
        }
        if pairs > 0 {
            out.push(seg);
        }
    }
    out
}

/// C's atof: the longest leading number, 0 where none.
pub(crate) fn atof(s: &str) -> f64 {
    let s = s.trim_start();
    let mut end = 0;
    for i in (1..=s.len()).rev() {
        if s.is_char_boundary(i) && s[..i].parse::<f64>().is_ok() {
            end = i;
            break;
        }
    }
    if end == 0 { 0.0 } else { s[..end].parse().unwrap() }
}

/// A consonant's tier: its primary articulator's (the glottis's for /h/ and the glottal stop).
pub(crate) fn tier_of(a: Option<crate::inventory::Articulator>) -> usize {
    use crate::inventory::Articulator as A;
    match a {
        Some(A::Lips) => LIP,
        Some(A::TongueTip) => TONGUE_TIP,
        Some(A::TongueBody) => TONGUE_BODY,
        _ => GLOTTAL_SHAPE,
    }
}
