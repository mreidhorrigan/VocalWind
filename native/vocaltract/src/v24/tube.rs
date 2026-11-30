// The vocal tract as a tube of short sections (Tube.cpp): the trachea, the glottis, the pharynx and mouth (the only part
// that moves in speech, with the glottis), the nose with its sinuses, and the piriform fossae; each section its length,
// area and the articulator that bounds it. One array in the C++'s order of `sections[]`. VocalTractLab 2.4's (Tube.cpp):
// its pharynx 18 sections and its mouth 32 (2.3's 16 and 24), its piriform fossae coupled at the fifth; no walls, no
// aspiration and no teeth of its own (2.3's had them): its geometry alone.

use std::f64::consts::PI;

pub const NUM_TRACHEA_SECTIONS: usize = 23;
pub const NUM_GLOTTIS_SECTIONS: usize = 2;
pub const NUM_PHARYNX_SECTIONS: usize = 18;
pub const NUM_MOUTH_SECTIONS: usize = 32;
pub const NUM_PHARYNX_MOUTH_SECTIONS: usize = NUM_PHARYNX_SECTIONS + NUM_MOUTH_SECTIONS;
pub const NUM_NOSE_SECTIONS: usize = 19;
pub const NUM_SINUS_SECTIONS: usize = 4;
pub const NUM_FOSSA_SECTIONS: usize = 5;
pub const NUM_SECTIONS: usize = NUM_TRACHEA_SECTIONS + NUM_GLOTTIS_SECTIONS + NUM_PHARYNX_MOUTH_SECTIONS + NUM_NOSE_SECTIONS + NUM_SINUS_SECTIONS + NUM_FOSSA_SECTIONS;

pub const FIRST_TRACHEA_SECTION: usize = 0;
pub const FIRST_GLOTTIS_SECTION: usize = FIRST_TRACHEA_SECTION + NUM_TRACHEA_SECTIONS;
pub const LOWER_GLOTTIS_SECTION: usize = FIRST_GLOTTIS_SECTION;
pub const UPPER_GLOTTIS_SECTION: usize = FIRST_GLOTTIS_SECTION + 1;
pub const FIRST_PHARYNX_SECTION: usize = FIRST_GLOTTIS_SECTION + NUM_GLOTTIS_SECTIONS;
pub const FIRST_MOUTH_SECTION: usize = FIRST_PHARYNX_SECTION + NUM_PHARYNX_SECTIONS;
pub const FIRST_NOSE_SECTION: usize = FIRST_PHARYNX_SECTION + NUM_PHARYNX_MOUTH_SECTIONS;
pub const FIRST_FOSSA_SECTION: usize = FIRST_NOSE_SECTION + NUM_NOSE_SECTIONS;
pub const FIRST_SINUS_SECTION: usize = FIRST_FOSSA_SECTION + NUM_FOSSA_SECTIONS;
pub const LAST_TRACHEA_SECTION: usize = FIRST_TRACHEA_SECTION + NUM_TRACHEA_SECTIONS - 1;
pub const LAST_PHARYNX_SECTION: usize = FIRST_PHARYNX_SECTION + NUM_PHARYNX_SECTIONS - 1;
pub const LAST_MOUTH_SECTION: usize = FIRST_MOUTH_SECTION + NUM_MOUTH_SECTIONS - 1;
pub const LAST_NOSE_SECTION: usize = FIRST_NOSE_SECTION + NUM_NOSE_SECTIONS - 1;
pub const LAST_FOSSA_SECTION: usize = FIRST_FOSSA_SECTION + NUM_FOSSA_SECTIONS - 1;
pub const LAST_SINUS_SECTION: usize = FIRST_SINUS_SECTION + NUM_SINUS_SECTIONS - 1;
pub const FOSSA_COUPLING_SECTION: usize = 4;
pub const SINUS_COUPLING_SECTION: [usize; NUM_SINUS_SECTIONS] = [8, 9, 11, 12];

pub const MIN_AREA_CM2: f64 = 0.01e-2;
// (The static ducts' sizes, from acoustics/tract.json: DEFAULT_SUBGLOTTAL_CAVITY_LENGTH_CM,
// DEFAULT_NASAL_CAVITY_LENGTH_CM, DEFAULT_PIRIFORM_FOSSA_LENGTH_CM, DEFAULT_PIRIFORM_FOSSA_VOLUME_CM3; and the airways as
// measured, `airways`: WEIBEL_LENGTH_MM, HABIB_WALL_CM, AIRWAY_SOFT_MODULUS_CGS and the rest.)
include!(concat!(env!("OUT_DIR"), "/tract-v24-tube.rs"));
const MM_PER_CM: f64 = 10.0;
const _: () = assert!(AIRWAY_GENERATIONS_LAID <= NUM_TRACHEA_SECTIONS, "a section to each generation laid at the least");

/// The airways below the glottis a tube is laid with (the speaker's anatomy's, Anatomy::airways): VocalTractLab 2.4's
/// one duct, as long as the speaker's subglottal cavity -- the default -- or the airways as measured, E. R. Weibel's
/// symmetric tree, men's or women's (airway_tree; acoustics/tract.json `airways`).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Airways {
    #[default]
    Duct,
    Men,
    Women,
}

impl Airways {
    /// By its name in a switch (`airways=`): duct, men or women.
    pub fn named(name: &str) -> Option<Airways> {
        match name {
            "duct" => Some(Airways::Duct),
            "men" => Some(Airways::Men),
            "women" => Some(Airways::Women),
            _ => None,
        }
    }
}

/// Habib et al.'s order (counted from 0) whose diameter is nearest `d_cm`; a tie (within HABIB_TIE_CM), the larger order.
fn habib_order(d_cm: f64) -> usize {
    let nearest = HABIB_DIAMETER_CM.iter().map(|x| (x - d_cm).abs()).fold(f64::INFINITY, f64::min);
    (0..HABIB_DIAMETER_CM.len()).rev().find(|&i| (HABIB_DIAMETER_CM[i] - d_cm).abs() - nearest <= HABIB_TIE_CM).expect("an order nearest")
}

/// The trachea's sections laid as the airways measured (acoustics/tract.json `airways`), the deepest first as 2.4's
/// are: Weibel's first AIRWAY_GENERATIONS_LAID generations, each generation's 2^g branches one duct -- their summed
/// area, a wall their summed circumference (its shape the square root of their count) -- dealt the sections the longest
/// first (a tie, the shallower generation); each its wall Habib et al.'s at the order whose diameter is nearest its own.
/// A woman's, its lengths and diameters by the ratios measured of women's airways to men's (the last for every deeper
/// generation), its walls' thickness with its diameters, their cartilage's share kept.
pub fn airway_tree(airways: Airways) -> [Section; NUM_TRACHEA_SECTIONS] {
    assert!(airways != Airways::Duct, "the airways as measured: men's or women's");
    let ratio = |ratios: &[f64], g: usize| if airways == Airways::Women { ratios[g.min(ratios.len() - 1)] } else { 1.0 };
    let length = |g: usize| WEIBEL_LENGTH_MM[g] / MM_PER_CM * ratio(&WOMEN_AIRWAY_LENGTH_RATIO, g);
    let mut count = [1usize; AIRWAY_GENERATIONS_LAID];
    for _ in AIRWAY_GENERATIONS_LAID..NUM_TRACHEA_SECTIONS {
        let mut longest = 0;
        for g in 1..AIRWAY_GENERATIONS_LAID {
            if length(g) / count[g] as f64 > length(longest) / count[longest] as f64 {
                longest = g;
            }
        }
        count[longest] += 1;
    }
    let mut out = [Section::default(); NUM_TRACHEA_SECTIONS];
    let mut i = 0;
    for g in (0..AIRWAY_GENERATIONS_LAID).rev() {
        let branches = (g as f64).exp2();
        let order = habib_order(WEIBEL_DIAMETER_MM[g] / MM_PER_CM);
        let scale = ratio(&WOMEN_AIRWAY_DIAMETER_RATIO, g);
        let radius = WEIBEL_DIAMETER_MM[g] / MM_PER_CM * scale / 2.0;
        for _ in 0..count[g] {
            let s = &mut out[i];
            s.area_cm2 = branches * PI * radius * radius;
            s.length_cm = length(g) / count[g] as f64;
            s.volume_cm3 = s.area_cm2 * s.length_cm;
            s.shape = branches.sqrt();
            s.airway_wall_cm = HABIB_WALL_CM[order] * scale;
            s.airway_cartilage = HABIB_CARTILAGE[order];
            i += 1;
        }
    }
    out
}

/// The articulator bounding a section (its noise sources depend on it).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
#[repr(u8)]
pub enum Articulator {
    VocalFolds = 0,
    Tongue = 1,
    LowerIncisors = 2,
    LowerLip = 3,
    #[default]
    Other = 4,
}

impl Articulator {
    pub fn from_index(i: i32) -> Articulator {
        match i {
            0 => Articulator::VocalFolds,
            1 => Articulator::Tongue,
            2 => Articulator::LowerIncisors,
            3 => Articulator::LowerLip,
            _ => Articulator::Other,
        }
    }
}

/// A section: where it begins, its length, area and volume, and what bounds it. (2.4's tube is its geometry alone: its
/// walls are the acoustics' to make, from their properties per unit area.)
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Section {
    pub pos_cm: f64,
    pub area_cm2: f64,
    pub length_cm: f64,
    pub volume_cm3: f64,
    pub articulator: Articulator,
    /// Its wall against its equal-area circle's (1: a circle; the pharynx's and mouth's from the tract's
    /// cross-sections, VocalTract::section_shapes; the measured airways' the square root of a generation's branches,
    /// airway_tree). Not 2.4's: VocalWind's boundary layer's (src/v24/passive.rs).
    pub shape: f64,
    /// Where the section is a generation of the airways as measured (airway_tree): its branches' wall's thickness (cm)
    /// and the share of that wall that is cartilage, the rest soft tissue. 0 elsewhere, whose walls are the tract's.
    pub airway_wall_cm: f64,
    pub airway_cartilage: f64,
}

#[derive(Clone, Debug)]
pub struct Tube {
    pub section: [Section; NUM_SECTIONS],
    pub incisor_pos_cm: f64,
    pub tongue_tip_side_elevation: f64,
    trachea_length_cm: f64,
    nose_length_cm: f64,
    piriform_fossa_length_cm: f64,
    piriform_fossa_volume_cm3: f64,
}

impl Default for Tube {
    fn default() -> Self {
        Tube::new()
    }
}

impl Tube {
    pub fn new() -> Tube {
        let mut t = Tube { section: [Section::default(); NUM_SECTIONS], incisor_pos_cm: 0.0, tongue_tip_side_elevation: 0.0, trachea_length_cm: 0.0, nose_length_cm: 0.0, piriform_fossa_length_cm: 0.0, piriform_fossa_volume_cm3: 0.0 };
        t.section.iter_mut().for_each(|s| s.shape = 1.0);
        t.init_static_sections(Airways::Duct, DEFAULT_SUBGLOTTAL_CAVITY_LENGTH_CM, DEFAULT_NASAL_CAVITY_LENGTH_CM, DEFAULT_PIRIFORM_FOSSA_LENGTH_CM, DEFAULT_PIRIFORM_FOSSA_VOLUME_CM3);
        t.reset_pharynx_mouth_sections();
        t.reset_aux_params();
        t.reset_glottis_sections(0.0);
        t
    }

    /// The trachea, the nose with its sinuses, and the piriform fossae: their shapes, scaled to the speaker's lengths;
    /// the trachea's sections the airways as measured where `airways` asks (airway_tree: its length theirs).
    pub fn init_static_sections(&mut self, airways: Airways, trachea_length_cm: f64, nose_length_cm: f64, fossa_length_cm: f64, fossa_volume_cm3: f64) {
        self.trachea_length_cm = trachea_length_cm;
        self.nose_length_cm = nose_length_cm;
        self.piriform_fossa_length_cm = fossa_length_cm;
        self.piriform_fossa_volume_cm3 = fossa_volume_cm3;
        let other = Articulator::Other;
        if airways == Airways::Duct {
            for i in 0..NUM_TRACHEA_SECTIONS {
                let ts = &mut self.section[FIRST_TRACHEA_SECTION + i];
                ts.pos_cm = 0.0;
                ts.area_cm2 = 2.5;
                ts.length_cm = trachea_length_cm / NUM_TRACHEA_SECTIONS as f64;
                ts.volume_cm3 = ts.area_cm2 * ts.length_cm;
                ts.articulator = other;
                (ts.shape, ts.airway_wall_cm, ts.airway_cartilage) = (1.0, 0.0, 0.0);
            }
            for (i, a) in [(0, 4.0), (1, 3.0)] {
                let ts = &mut self.section[FIRST_TRACHEA_SECTION + i];
                ts.area_cm2 = a;
                ts.length_cm = trachea_length_cm / NUM_TRACHEA_SECTIONS as f64;
                ts.volume_cm3 = ts.area_cm2 * ts.length_cm;
            }
        } else {
            self.section[FIRST_TRACHEA_SECTION..=LAST_TRACHEA_SECTION].copy_from_slice(&airway_tree(airways));
            self.trachea_length_cm = self.section[FIRST_TRACHEA_SECTION..=LAST_TRACHEA_SECTION].iter().map(|s| s.length_cm).sum();
        }
        const NOSE_LENGTH_CM: [f64; NUM_NOSE_SECTIONS] = [0.57; NUM_NOSE_SECTIONS];
        const NOSE_AREA_CM2: [f64; NUM_NOSE_SECTIONS] = [1.30, 1.25, 1.30, 1.20, 1.60, 2.50, 3.60, 2.25, 2.50, 1.75, 2.50, 2.10, 1.50, 1.50, 0.75, 1.25, 1.60, 1.65, 1.40];
        const SINUS_VOLUME_CM3: [f64; NUM_SINUS_SECTIONS] = [11.3, 6.8, 33.0, 6.2];
        const NECK_LENGTH_CM: [f64; NUM_SINUS_SECTIONS] = [0.3, 0.3, 0.45, 1.0];
        const NECK_AREA_CM2: [f64; NUM_SINUS_SECTIONS] = [0.185, 0.185, 0.145, 0.11];
        let nose_factor = nose_length_cm / DEFAULT_NASAL_CAVITY_LENGTH_CM;
        for i in 0..NUM_NOSE_SECTIONS {
            let ts = &mut self.section[FIRST_NOSE_SECTION + i];
            ts.pos_cm = 0.0;
            ts.area_cm2 = NOSE_AREA_CM2[i];
            ts.length_cm = nose_factor * NOSE_LENGTH_CM[i];
            ts.volume_cm3 = ts.area_cm2 * ts.length_cm;
            ts.articulator = other;
        }
        for i in 0..NUM_SINUS_SECTIONS {
            let ts = &mut self.section[FIRST_SINUS_SECTION + i];
            ts.pos_cm = 0.0;
            ts.area_cm2 = NECK_AREA_CM2[i];
            ts.length_cm = NECK_LENGTH_CM[i];
            ts.volume_cm3 = SINUS_VOLUME_CM3[i];
            ts.articulator = other;
        }
        let max_area = 2.0 * fossa_volume_cm3 / fossa_length_cm;
        let length = fossa_length_cm / NUM_FOSSA_SECTIONS as f64;
        for i in 0..NUM_FOSSA_SECTIONS {
            let ts = &mut self.section[FIRST_FOSSA_SECTION + i];
            ts.pos_cm = 0.0;
            ts.area_cm2 = max_area * (1.0 - (i as f64 + 0.5) / NUM_FOSSA_SECTIONS as f64);
            ts.length_cm = length;
            ts.volume_cm3 = ts.area_cm2 * ts.length_cm;
            ts.articulator = other;
        }
        self.calc_positions();
    }

    /// A frame's geometry laid into the tube as 2.4's VocalTract::getTube lays it: the speaker's static cavities, the
    /// pharynx and mouth's sections, the velic port, the incisors and the tongue tip's sides.
    pub fn set_from_tract(&mut self, t: &crate::v24::tract::TractTube) {
        self.init_static_sections(t.airways, t.subglottal_length_cm, t.nasal_length_cm, t.fossa_length_cm, t.fossa_volume_cm3);
        self.set_pharynx_mouth_sections(&t.length_cm, &t.area_cm2, &t.articulator);
        // (The epilarynx widened, where an experiment asks it: its sections below the fossae's opening, before the
        // ventricle's volume is laid on the first of them.)
        if let Some(widened) = t.epilarynx_widened {
            for s in &mut self.section[FIRST_PHARYNX_SECTION..FIRST_PHARYNX_SECTION + FOSSA_COUPLING_SECTION] {
                s.area_cm2 *= widened;
                s.volume_cm3 = s.area_cm2 * s.length_cm;
            }
        }
        // (The laryngeal ventricle, where the anatomy is given one: its volume as area on the first section above the
        // folds, as a one-dimensional tract holds it and measured area functions show it. None: 2.4's larynx, to the
        // bit.)
        if t.ventricle_cm3 > 0.0 {
            let s = &mut self.section[FIRST_PHARYNX_SECTION];
            s.area_cm2 += t.ventricle_cm3 / s.length_cm;
            s.volume_cm3 = s.area_cm2 * s.length_cm;
        }
        for i in 0..NUM_PHARYNX_MOUTH_SECTIONS {
            self.section[FIRST_PHARYNX_SECTION + i].shape = t.shape[i];
        }
        self.set_aux_params(t.velum_opening_cm2, t.incisor_pos_cm, t.tongue_tip_side_elevation);
    }

    pub fn static_params(&self) -> (f64, f64, f64, f64) {
        (self.trachea_length_cm, self.nose_length_cm, self.piriform_fossa_length_cm, self.piriform_fossa_volume_cm3)
    }

    pub fn reset_pharynx_mouth_sections(&mut self) {
        let lengths = [16.0 / NUM_PHARYNX_MOUTH_SECTIONS as f64; NUM_PHARYNX_MOUTH_SECTIONS];
        let areas = [4.0; NUM_PHARYNX_MOUTH_SECTIONS];
        let articulators = [Articulator::Other; NUM_PHARYNX_MOUTH_SECTIONS];
        self.set_pharynx_mouth_sections(&lengths, &areas, &articulators);
    }

    pub fn set_pharynx_mouth_sections(&mut self, lengths_cm: &[f64], areas_cm2: &[f64], articulators: &[Articulator]) {
        for i in 0..NUM_PHARYNX_MOUTH_SECTIONS {
            let ts = &mut self.section[FIRST_PHARYNX_SECTION + i];
            ts.pos_cm = 0.0;
            ts.length_cm = lengths_cm[i];
            ts.area_cm2 = areas_cm2[i];
            if ts.area_cm2 < MIN_AREA_CM2 {
                ts.area_cm2 = MIN_AREA_CM2;
            }
            ts.volume_cm3 = ts.area_cm2 * ts.length_cm;
            ts.articulator = articulators[i];
        }
        self.calc_positions();
    }

    pub fn reset_glottis_sections(&mut self, area_cm2: f64) {
        self.set_glottis_sections(&GLOTTIS_LENGTHS_CM, &[area_cm2, area_cm2]);
    }

    pub fn set_glottis_sections(&mut self, lengths_cm: &[f64; 2], areas_cm2: &[f64; 2]) {
        for i in 0..NUM_GLOTTIS_SECTIONS {
            let ts = &mut self.section[FIRST_GLOTTIS_SECTION + i];
            ts.pos_cm = 0.0;
            ts.length_cm = lengths_cm[i];
            ts.area_cm2 = areas_cm2[i];
            if ts.area_cm2 < MIN_AREA_CM2 {
                ts.area_cm2 = MIN_AREA_CM2;
            }
            ts.volume_cm3 = ts.area_cm2 * ts.length_cm;
            ts.articulator = Articulator::VocalFolds;
        }
        self.calc_positions();
    }

    pub fn reset_aux_params(&mut self) {
        self.set_aux_params(0.0, TEETH_POSITION_CM, 0.0);
    }

    /// The velic port's area -- the first four nose sections opening from it toward the fifth's, by the square of their
    /// place -- the incisors' position and the tongue tip's sides.
    pub fn set_aux_params(&mut self, nasal_port_area_cm2: f64, incisor_pos_cm: f64, tongue_tip_side_elevation: f64) {
        const N: usize = 4;
        let target = self.section[FIRST_NOSE_SECTION + N].area_cm2;
        for i in 0..N {
            let ts = &mut self.section[FIRST_NOSE_SECTION + i];
            ts.area_cm2 = nasal_port_area_cm2 + ((i * i) as f64 * (target - nasal_port_area_cm2)) / (N * N) as f64;
            if ts.area_cm2 < MIN_AREA_CM2 {
                ts.area_cm2 = MIN_AREA_CM2;
            }
            ts.volume_cm3 = ts.area_cm2 * ts.length_cm;
        }
        self.incisor_pos_cm = incisor_pos_cm;
        self.tongue_tip_side_elevation = tongue_tip_side_elevation;
    }

    /// (the velic port's area as the tube holds it, the incisors, the tongue tip's sides)
    pub fn aux_params(&self) -> (f64, f64, f64) {
        (self.section[FIRST_NOSE_SECTION].area_cm2, self.incisor_pos_cm, self.tongue_tip_side_elevation)
    }

    /// Between two tubes, section by section; each section's articulator the nearer tube's. `still`: each measure equal
    /// in both taken as it is (Options::still_sections), where 2.4's weighing moves it by a unit in the last place at
    /// some ratios.
    pub fn interpolate(&mut self, left: &Tube, right: &Tube, ratio: f64, still: bool) {
        let ratio1 = 1.0 - ratio;
        let between = |x: f64, y: f64| if still && x == y { x } else { ratio1 * x + ratio * y };
        for i in 0..NUM_SECTIONS {
            let (l, r) = (&left.section[i], &right.section[i]);
            let ts = &mut self.section[i];
            ts.pos_cm = between(l.pos_cm, r.pos_cm);
            ts.area_cm2 = between(l.area_cm2, r.area_cm2);
            ts.length_cm = between(l.length_cm, r.length_cm);
            ts.volume_cm3 = between(l.volume_cm3, r.volume_cm3);
            ts.shape = between(l.shape, r.shape);
            ts.airway_wall_cm = between(l.airway_wall_cm, r.airway_wall_cm);
            ts.airway_cartilage = between(l.airway_cartilage, r.airway_cartilage);
            ts.articulator = if ratio < 0.5 { l.articulator } else { r.articulator };
        }
        self.incisor_pos_cm = between(left.incisor_pos_cm, right.incisor_pos_cm);
        self.tongue_tip_side_elevation = between(left.tongue_tip_side_elevation, right.tongue_tip_side_elevation);
    }

    /// Tube::operator==: the incisors' place and the tongue tip's sides the same, and section by section the area, the
    /// length, the place, the volume and the articulator (2.4 compares nothing else).
    pub fn same_as(&self, t: &Tube) -> bool {
        if self.incisor_pos_cm != t.incisor_pos_cm || self.tongue_tip_side_elevation != t.tongue_tip_side_elevation {
            return false;
        }
        self.section.iter().zip(t.section.iter()).all(|(a, b)| a.area_cm2 == b.area_cm2 && a.length_cm == b.length_cm && a.pos_cm == b.pos_cm && a.volume_cm3 == b.volume_cm3 && a.articulator == b.articulator)
    }

    /// Each section's position: the trachea and glottis backward from the glottis's top, the pharynx and mouth forward
    /// from it, the nose from the velum, the fossae from their coupling section, the sinuses after their coupling ones.
    pub fn calc_positions(&mut self) {
        let mut pos = 0.0;
        let s = &mut self.section;
        pos -= s[UPPER_GLOTTIS_SECTION].length_cm;
        s[UPPER_GLOTTIS_SECTION].pos_cm = pos;
        pos -= s[LOWER_GLOTTIS_SECTION].length_cm;
        s[LOWER_GLOTTIS_SECTION].pos_cm = pos;
        for i in (0..NUM_TRACHEA_SECTIONS).rev() {
            pos -= s[FIRST_TRACHEA_SECTION + i].length_cm;
            s[FIRST_TRACHEA_SECTION + i].pos_cm = pos;
        }
        let (mut fossa_pos, mut nose_pos) = (0.0, 0.0);
        pos = 0.0;
        for i in 0..NUM_PHARYNX_MOUTH_SECTIONS {
            s[FIRST_PHARYNX_SECTION + i].pos_cm = pos;
            pos += s[FIRST_PHARYNX_SECTION + i].length_cm;
            if i == FOSSA_COUPLING_SECTION {
                fossa_pos = pos;
            }
            if i == NUM_PHARYNX_SECTIONS - 1 {
                nose_pos = pos;
            }
        }
        pos = nose_pos;
        for i in 0..NUM_NOSE_SECTIONS {
            s[FIRST_NOSE_SECTION + i].pos_cm = pos;
            pos += s[FIRST_NOSE_SECTION + i].length_cm;
        }
        pos = fossa_pos;
        for i in 0..NUM_FOSSA_SECTIONS {
            s[FIRST_FOSSA_SECTION + i].pos_cm = pos;
            pos += s[FIRST_FOSSA_SECTION + i].length_cm;
        }
        for i in 0..NUM_SINUS_SECTIONS {
            let c = FIRST_NOSE_SECTION + SINUS_COUPLING_SECTION[i];
            s[FIRST_SINUS_SECTION + i].pos_cm = s[c].pos_cm + s[c].length_cm;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The airways as measured, laid: each generation's sections (its branches' count the square of their shape), dealt
    /// the longest first -- the trachea's ten, the main bronchi's four, the lobar bronchi's two, one each deeper --; each
    /// generation's summed area and its whole length; and its walls Habib et al.'s at the orders whose diameters are
    /// nearest Weibel's (counted from 0: what research/vocal-tract-passive-core/airways.py's habib_order finds), a woman's
    /// thickness with her diameters.
    #[test]
    fn the_airways_laid_as_measured() {
        const ORDERS: [usize; AIRWAY_GENERATIONS_LAID] = [34, 33, 31, 27, 26, 25, 21, 18, 16, 14];
        const COUNTS: [usize; AIRWAY_GENERATIONS_LAID] = [10, 4, 2, 1, 1, 1, 1, 1, 1, 1];
        for airways in [Airways::Men, Airways::Women] {
            let tree = airway_tree(airways);
            let ratio = |ratios: &[f64], g: usize| if airways == Airways::Women { ratios[g.min(ratios.len() - 1)] } else { 1.0 };
            let generation = |s: &Section| (s.shape * s.shape).log2().round() as usize;
            let laid: Vec<usize> = tree.iter().map(generation).collect();
            let dealt: Vec<usize> = (0..AIRWAY_GENERATIONS_LAID).rev().flat_map(|g| std::iter::repeat_n(g, COUNTS[g])).collect();
            assert_eq!(laid, dealt, "{airways:?}: the generations dealt the sections, the deepest first");
            for g in 0..AIRWAY_GENERATIONS_LAID {
                let sections: Vec<&Section> = tree.iter().filter(|s| generation(s) == g).collect();
                let branches = (g as f64).exp2();
                let d = WEIBEL_DIAMETER_MM[g] / MM_PER_CM * ratio(&WOMEN_AIRWAY_DIAMETER_RATIO, g);
                let whole = WEIBEL_LENGTH_MM[g] / MM_PER_CM * ratio(&WOMEN_AIRWAY_LENGTH_RATIO, g);
                let length: f64 = sections.iter().map(|s| s.length_cm).sum();
                assert!((length - whole).abs() < 1e-12, "{airways:?} generation {g}: {length} cm laid of {whole}");
                assert_eq!(habib_order(WEIBEL_DIAMETER_MM[g] / MM_PER_CM), ORDERS[g], "generation {g}'s order");
                for s in sections {
                    assert!((s.area_cm2 - branches * PI * d * d / 4.0).abs() < 1e-12 * s.area_cm2, "{airways:?} generation {g}: area {}", s.area_cm2);
                    assert!((s.volume_cm3 - s.area_cm2 * s.length_cm).abs() < 1e-12 * s.volume_cm3);
                    assert_eq!(s.airway_wall_cm, HABIB_WALL_CM[ORDERS[g]] * ratio(&WOMEN_AIRWAY_DIAMETER_RATIO, g), "{airways:?} generation {g}'s wall");
                    assert_eq!(s.airway_cartilage, HABIB_CARTILAGE[ORDERS[g]], "{airways:?} generation {g}'s cartilage");
                }
            }
        }
    }

    /// The women's ratios are what acoustics/tract.json's measured rows give, to the four places written: each
    /// generation's lengths' ratios' mean, and its diameters' -- an area's ratio's square root.
    #[test]
    fn the_womens_ratios_from_their_measures() {
        let table: serde_json::Value = serde_json::from_str(include_str!("../../acoustics/tract.json")).expect("acoustics/tract.json");
        let rows = table["airways"]["women"]["measured"]["rows"].as_array().expect("airways.women.measured.rows");
        let mean = |g: u64, kinds: &[&str]| {
            let ratios: Vec<f64> = rows
                .iter()
                .filter(|r| r[0].as_u64() == Some(g) && kinds.contains(&r[1].as_str().expect("a measure")))
                .map(|r| {
                    let x = r[4].as_f64().expect("women's") / r[3].as_f64().expect("men's");
                    if r[1] == "area" { x.sqrt() } else { x }
                })
                .collect();
            assert!(!ratios.is_empty(), "generation {g}: a measure of {kinds:?}");
            ratios.iter().sum::<f64>() / ratios.len() as f64
        };
        const WRITTEN: f64 = 5e-5;
        for (g, (&length, &diameter)) in WOMEN_AIRWAY_LENGTH_RATIO.iter().zip(&WOMEN_AIRWAY_DIAMETER_RATIO).enumerate() {
            let (l, d) = (mean(g as u64, &["length"]), mean(g as u64, &["diameter", "area"]));
            assert!((l - length).abs() <= WRITTEN, "generation {g}: the lengths' ratio {l}, written {length}");
            assert!((d - diameter).abs() <= WRITTEN, "generation {g}: the diameters' ratio {d}, written {diameter}");
        }
    }

    /// A tube laid with the airways as measured takes their sections, end to end (their places the tube's own), and
    /// their length; with 2.4's duct, its trachea a circle without a measured wall.
    #[test]
    fn a_tube_laid_with_the_airways() {
        for airways in [Airways::Duct, Airways::Men, Airways::Women] {
            let mut tube = Tube::new();
            tube.init_static_sections(airways, DEFAULT_SUBGLOTTAL_CAVITY_LENGTH_CM, DEFAULT_NASAL_CAVITY_LENGTH_CM, DEFAULT_PIRIFORM_FOSSA_LENGTH_CM, DEFAULT_PIRIFORM_FOSSA_VOLUME_CM3);
            let trachea = &tube.section[FIRST_TRACHEA_SECTION..=LAST_TRACHEA_SECTION];
            if airways == Airways::Duct {
                assert!(trachea.iter().all(|s| s.shape == 1.0 && s.airway_wall_cm == 0.0 && s.airway_cartilage == 0.0));
                continue;
            }
            let unplaced: Vec<Section> = trachea.iter().map(|&s| Section { pos_cm: 0.0, ..s }).collect();
            assert_eq!(unplaced, airway_tree(airways));
            for pair in trachea.windows(2) {
                assert!((pair[0].pos_cm + pair[0].length_cm - pair[1].pos_cm).abs() < 1e-12, "{airways:?}: the sections end to end");
            }
            let length: f64 = trachea.iter().map(|s| s.length_cm).sum();
            assert!((tube.trachea_length_cm - length).abs() < 1e-12, "{airways:?}: the trachea's length {} against its sections' {length}", tube.trachea_length_cm);
        }
    }

    /// The epilarynx widened, an experiment (Anatomy::epilarynx_widened): the sections below the piriform fossae's
    /// opening laid that many times their area, their volume with it, and every other section as laid without it.
    #[test]
    fn the_epilarynx_widened() {
        // (a tract's tube, its sections each a little longer and wider than the last; its incisors near the lips)
        const WIDENED: f64 = 4.0;
        const FIRST_LENGTH_CM: f64 = 0.3;
        const LENGTH_STEP_CM: f64 = 0.01;
        const FIRST_AREA_CM2: f64 = 0.5;
        const AREA_STEP_CM2: f64 = 0.1;
        const INCISORS_CM: f64 = 15.0;
        let tract = |widened| crate::v24::tract::TractTube {
            length_cm: std::array::from_fn(|i| FIRST_LENGTH_CM + LENGTH_STEP_CM * i as f64),
            area_cm2: std::array::from_fn(|i| FIRST_AREA_CM2 + AREA_STEP_CM2 * i as f64),
            articulator: [Articulator::Other; NUM_PHARYNX_MOUTH_SECTIONS],
            shape: [1.0; NUM_PHARYNX_MOUTH_SECTIONS],
            incisor_pos_cm: INCISORS_CM,
            incisor_found: true,
            tongue_tip_side_elevation: 0.0,
            velum_opening_cm2: 0.0,
            fossa_length_cm: DEFAULT_PIRIFORM_FOSSA_LENGTH_CM,
            fossa_volume_cm3: DEFAULT_PIRIFORM_FOSSA_VOLUME_CM3,
            subglottal_length_cm: DEFAULT_SUBGLOTTAL_CAVITY_LENGTH_CM,
            nasal_length_cm: DEFAULT_NASAL_CAVITY_LENGTH_CM,
            ventricle_cm3: 0.0,
            epilarynx_widened: widened,
            airways: Airways::Duct,
        };
        let (mut laid, mut widened) = (Tube::new(), Tube::new());
        laid.set_from_tract(&tract(None));
        widened.set_from_tract(&tract(Some(WIDENED)));
        let epilarynx = FIRST_PHARYNX_SECTION..FIRST_PHARYNX_SECTION + FOSSA_COUPLING_SECTION;
        for (i, (a, b)) in laid.section.iter().zip(&widened.section).enumerate() {
            if epilarynx.contains(&i) {
                assert_eq!(b.area_cm2, a.area_cm2 * WIDENED, "section {i}: its area");
                assert_eq!(b.volume_cm3, b.area_cm2 * b.length_cm, "section {i}: its volume");
                assert_eq!(Section { area_cm2: a.area_cm2, volume_cm3: a.volume_cm3, ..*b }, *a, "section {i}: the rest of it");
            } else {
                assert_eq!(b, a, "section {i}");
            }
        }
    }
}
