/*
    VocalTractLab's gestural score (GesturalScore.cpp; Birkholz 2007, "Control of an articulatory speech synthesizer based
    on dynamic approximation of spatial articulatory targets"): eight tiers of gestures -- vowels, lips, tongue tip, tongue
    body, velum, glottal shape, F0 (in semitones re 1 Hz) and lung pressure -- each a gesture's duration, target, slope
    and time constant. The tract's tiers are cut into slices at every boundary; in each slice the vowel's shape is the
    target, a consonant's shape (made for that vowel by its prototypes in the a-i-u context) taking over where one is
    active, each articulator's time constant scaled by its speed rising or falling; every parameter then approaches its
    targets as a fifth-order critically damped system, solved analytically and sampled at 400 Hz; and those curves read at
    each frame. Each expression in the C++'s order. Its scores read from .ges files; or written by sing.rs and ssml.rs. */
use crate::v24::tract::*;
use crate::xml;

pub const REFERENCE_FREQUENCY: f64 = 1.0;
/* Gesture timing shared by live controls and score readers, from acoustics/tract.json. */
include!(concat!(env!("OUT_DIR"), "/tract-gestural.rs"));

pub const VOWEL: usize = 0;
pub const LIP: usize = 1;
pub const TONGUE_TIP: usize = 2;
pub const TONGUE_BODY: usize = 3;
pub const VELIC: usize = 4;
pub const GLOTTAL_SHAPE: usize = 5;
pub const F0: usize = 6;
pub const LUNG_PRESSURE: usize = 7;
pub const NUM_GESTURE_TYPES: usize = 8;

#[derive(Clone, Debug, Default, PartialEq)]
pub struct Gesture {
    pub duration_s: f64,
    pub d_val: f64,
    pub slope: f64,
    pub s_val: String,
    pub tau_s: f64,
    pub neutral: bool,
}

/**
    What a parameter approaches, and how; or, `stopped`, nothing: it stays at rest where it was on its way, as an
    articulator that has met what it closes on. */
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Target {
    pub duration: f64,
    pub value: f64,
    pub slope: f64,
    pub tau_s: f64,
    pub stopped: bool,
}

#[derive(Clone, Debug, Default)]
pub struct GestureSequence {
    pub abbr: &'static str,
    pub unit: &'static str,
    pub min_value: f64,
    pub max_value: f64,
    pub min_slope: f64,
    pub max_slope: f64,
    pub min_tau_s: f64,
    pub max_tau_s: f64,
    pub nominal: bool,
    pub gestures: Vec<Gesture>,
}

impl GestureSequence {
    pub fn duration_s(&self) -> f64 {
        let mut d = 0.0;
        for g in &self.gestures {
            d += g.duration_s;
        }
        d
    }

    /**
        The lungs' tier run on for `tail_s` past its end, letting go -- its last target, none, held for it -- while every
        curve still approaches its last target. (Its last frame held instead kept a voice that ends voiced vibrating on the
        pressure left in it, some 11 dPa, for good: a floor at -98 dBFS after "Ja, sehr schön!".) */
    pub fn let_go(&mut self, tail_s: f64) {
        let tau_s = self.gestures.last().map_or(DEFAULT_TIME_CONSTANT_S, |g| g.tau_s);
        self.gestures.push(Gesture { duration_s: tail_s, d_val: 0.0, slope: 0.0, s_val: String::new(), tau_s, neutral: false });
    }

    /// Puts g at start_s, cutting or dropping what lies under it (GestureSequence::putGesture).
    pub fn put(&mut self, mut g: Gesture, start_s: f64) {
        if g.duration_s < MIN_GESTURE_DURATION_S {
            g.duration_s = MIN_GESTURE_DURATION_S;
        }
        let end_s = start_s + g.duration_s;
        let (mut left, mut right): (i64, i64) = (-1, -1);
        let (mut left_start, mut right_start) = (0.0, 0.0);
        let mut pos = 0.0;
        for (i, x) in self.gestures.iter().enumerate() {
            if start_s >= pos && start_s <= pos + x.duration_s {
                left = i as i64;
                left_start = pos;
            }
            if end_s >= pos && end_s <= pos + x.duration_s {
                right = i as i64;
                right_start = pos;
            }
            pos += x.duration_s;
        }
        let total = pos;
        if left == -1 && right == -1 {
            let empty = start_s - total;
            if empty > MIN_GESTURE_DURATION_S {
                self.gestures.push(Gesture { duration_s: empty, d_val: 0.0, slope: 0.0, s_val: String::new(), neutral: true, tau_s: DEFAULT_TIME_CONSTANT_S });
            }
            self.gestures.push(g);
        } else if left != -1 {
            let (left, right) = (left as usize, right);
            let mut new: Vec<Gesture> = self.gestures[..left].to_vec();
            let mut part = self.gestures[left].clone();
            part.duration_s = start_s - left_start;
            if part.duration_s >= MIN_GESTURE_DURATION_S {
                new.push(part);
            } else {
                g.duration_s += part.duration_s;
            }
            new.push(g);
            if right != -1 {
                let right = right as usize;
                let mut part = self.gestures[right].clone();
                part.duration_s = right_start + self.gestures[right].duration_s - end_s;
                if part.duration_s < MIN_GESTURE_DURATION_S {
                    part.duration_s = MIN_GESTURE_DURATION_S;
                }
                new.push(part);
                new.extend_from_slice(&self.gestures[right + 1..]);
            }
            self.gestures = new;
        }
    }
}

pub fn f0_st(hz: f64) -> f64 {
    let hz = if hz < 1.0 { 1.0 } else { hz };
    12.0 * (hz / REFERENCE_FREQUENCY).ln() / 2f64.ln()
}

pub fn f0_hz(st: f64) -> f64 {
    REFERENCE_FREQUENCY * 2f64.powf(st / 12.0)
}

/**
    A .ges file's tiers read into `tiers` (their ranges as the score's version has them), each value held to its range;
    whether every one was in it (GesturalScore::loadGesturesXml, GestureSequence::readFromXml). */
pub fn parse_tiers(text: &str, tiers: &mut [GestureSequence]) -> Result<bool, String> {
        let root = xml::parse(text)?;
        if root.name != "gestural_score" {
            return Err(format!("<{}>: not a gestural score", root.name));
        }
        let mut in_range = true;
        for node in root.children_named("gesture_sequence") {
            let kind = node.attr("type").unwrap_or("");
            let Some(seq) = tiers.iter_mut().find(|s| s.abbr == kind) else { continue };
            seq.gestures.clear();
            for gn in node.children_named("gesture") {
                let value = gn.attr("value").unwrap_or("");
                let mut g = Gesture::default();
                if seq.nominal {
                    g.s_val = value.to_string();
                } else {
                    g.d_val = value.trim().parse::<f64>().unwrap_or(0.0);
                    if g.d_val < seq.min_value {
                        g.d_val = seq.min_value;
                        in_range = false;
                    }
                    if g.d_val > seq.max_value {
                        g.d_val = seq.max_value;
                        in_range = false;
                    }
                }
                g.slope = gn.num("slope")?;
                g.duration_s = gn.num("duration_s")?;
                g.tau_s = gn.num("time_constant_s")?;
                if g.slope < seq.min_slope {
                    g.slope = seq.min_slope;
                    in_range = false;
                }
                if g.slope > seq.max_slope {
                    g.slope = seq.max_slope;
                    in_range = false;
                }
                if g.duration_s < MIN_GESTURE_DURATION_S {
                    g.duration_s = MIN_GESTURE_DURATION_S;
                    in_range = false;
                }
                if g.duration_s > MAX_GESTURE_DURATION_S {
                    g.duration_s = MAX_GESTURE_DURATION_S;
                    in_range = false;
                }
                if g.tau_s < seq.min_tau_s {
                    g.tau_s = seq.min_tau_s;
                    in_range = false;
                }
                if g.tau_s > seq.max_tau_s {
                    g.tau_s = seq.max_tau_s;
                    in_range = false;
                }
                g.neutral = gn.num("neutral").map(|v| v as i64 > 0).unwrap_or(false);
                seq.gestures.push(g);
            }
        }
        Ok(in_range)
}

/// Tiers as a .ges file, as VocalTractLab writes one.
pub fn tiers_xml(tiers: &[GestureSequence]) -> String {
        let mut s = String::from("<gestural_score>\n");
        for seq in tiers {
            s += &format!("  <gesture_sequence type=\"{}\" unit=\"{}\">\n", seq.abbr, seq.unit);
            for g in &seq.gestures {
                let value = if seq.nominal { g.s_val.clone() } else { format!("{:.6}", g.d_val) };
                s += &format!(
                    "    <gesture value=\"{value}\" slope=\"{:.6}\" duration_s=\"{:.6}\" time_constant_s=\"{:.6}\" neutral=\"{}\" />\n",
                    g.slope, g.duration_s, g.tau_s, g.neutral as i32
                );
            }
            s += "  </gesture_sequence>\n";
        }
        s + "</gestural_score>\n"
}

/// The shapes and neutral positions the vowel and consonant rules read.
pub trait Shapes {
    fn shape_named(&self, name: &str) -> Option<[f64; NUM_PARAMS]>;
    fn neutral(&self, k: usize) -> f64;
}

impl Shapes for VocalTract {
    fn shape_named(&self, name: &str) -> Option<[f64; NUM_PARAMS]> {
        self.shape(name)
    }
    fn neutral(&self, k: usize) -> f64 {
        self.param[k].neutral
    }
}

/**
    A shape's place in the vowel subspace spanned by /a/, /i/ and /u/: the tongue's (alpha, beta) by least squares over
    its 17 parameters, the lips' from LP and LD (mapToVowelSubspace). */
pub fn map_to_vowel_subspace<T: Shapes>(vt: &T, p: &[f64; NUM_PARAMS]) -> (f64, f64, f64, f64) {
    let (Some(sa), Some(si), Some(su)) = (vt.shape_named("a"), vt.shape_named("i"), vt.shape_named("u")) else { return (0.0, 0.0, 0.0, 0.0) };
    const TONGUE: [usize; 17] = [HX, HY, JX, JA, VS, VO, TCX, TCY, TTX, TTY, TBX, TBY, TRX, TRY, TS1, TS2, TS3];
    let mut m = [[0.0; 2]; 17];
    let mut v = [0.0; 17];
    for (i, &k) in TONGUE.iter().enumerate() {
        m[i][0] = si[k] - sa[k];
        m[i][1] = su[k] - sa[k];
        v[i] = p[k] - sa[k];
    }
    let inv = pseudo_inverse_nx2(&m);
    let (mut at, mut bt) = (0.0, 0.0);
    for i in 0..17 {
        at += inv[0][i] * v[i];
        bt += inv[1][i] * v[i];
    }
    let a = si[LP] - sa[LP];
    let b = su[LP] - sa[LP];
    let c = si[LD] - sa[LD];
    let d = su[LD] - sa[LD];
    let x = p[LP] - sa[LP];
    let y = p[LD] - sa[LD];
    const EPSILON: f64 = 0.000000001;
    let mut det = a * d - b * c;
    if det.abs() < EPSILON {
        det = EPSILON;
    }
    (at, bt, (x * d - b * y) / det, (a * y - x * c) / det)
}

fn pseudo_inverse_nx2(m: &[[f64; 2]; 17]) -> [[f64; 17]; 2] {
    let mut a = [[0.0; 2]; 2];
    for x in 0..2 {
        for y in 0..2 {
            let mut sum = 0.0;
            for row in m.iter() {
                sum += row[y] * row[x];
            }
            a[x][y] = sum;
        }
    }
    const EPSILON: f64 = 0.000000001;
    let mut det = a[0][0] * a[1][1] - a[0][1] * a[1][0];
    if det.abs() < EPSILON {
        det = EPSILON;
    }
    let b = [[a[1][1] / det, -a[0][1] / det], [-a[1][0] / det, a[0][0] / det]];
    let mut inv = [[0.0; 17]; 2];
    for x in 0..17 {
        for y in 0..2 {
            inv[y][x] = b[y][0] * m[x][0] + b[y][1] * m[x][1];
        }
    }
    inv
}

/// (alpha, beta) held inside the a-i-u triangle.
pub fn limit_vowel_subspace_coord(at: &mut f64, bt: &mut f64, al: &mut f64, bl: &mut f64) {
    for (alpha, beta) in [(at, bt), (al, bl)] {
        if *alpha < 0.0 {
            *alpha = 0.0;
        }
        if *alpha > 1.0 {
            *alpha = 1.0;
        }
        if *beta < 0.0 {
            *beta = 0.0;
        }
        if *beta > 1.0 {
            *beta = 1.0;
        }
        if *alpha + *beta > 1.0 {
            let d = *alpha + *beta - 1.0;
            *alpha -= 0.5 * d;
            *beta -= 0.5 * d;
        }
    }
}

/**
    A consonant (e.g. "tt-alveolar-closure") made for a vowel's place in the subspace from its (a), (i) and (u)
    prototypes, the tongue and the lips each by their own coordinates; false (and the neutral tract) where it has none. */
pub fn context_dependent_consonant<T: Shapes>(vt: &T, name: &str, at: f64, bt: f64, al: f64, bl: f64, out: &mut [f64; NUM_PARAMS]) -> bool {
    let (Some(ca), Some(ci), Some(cu)) = (vt.shape_named(&format!("{name}(a)")), vt.shape_named(&format!("{name}(i)")), vt.shape_named(&format!("{name}(u)"))) else {
        for (k, o) in out.iter_mut().enumerate() {
            *o = vt.neutral(k);
        }
        return false;
    };
    for i in 0..NUM_PARAMS {
        out[i] = ca[i] + at * (ci[i] - ca[i]) + bt * (cu[i] - ca[i]);
    }
    for i in [LP, LD] {
        out[i] = ca[i] + al * (ci[i] - ca[i]) + bl * (cu[i] - ca[i]);
    }
    true
}

/// The same for a named context vowel (schwa where it has none).
pub fn consonant_in_context<T: Shapes>(vt: &T, consonant: &str, vowel: &str, out: &mut [f64; NUM_PARAMS]) -> bool {
    let v = vt.shape_named(vowel).or(vt.shape_named("@")).unwrap_or_else(|| {
        let mut n = [0.0; NUM_PARAMS];
        for (k, x) in n.iter_mut().enumerate() {
            *x = vt.neutral(k);
        }
        n
    });
    let (mut at, mut bt, mut al, mut bl) = map_to_vowel_subspace(vt, &v);
    limit_vowel_subspace_coord(&mut at, &mut bt, &mut al, &mut bl);
    context_dependent_consonant(vt, consonant, at, bt, al, bl, out)
}
