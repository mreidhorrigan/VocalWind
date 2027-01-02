/*
    The vocal tract as a tube of short sections (Tube.cpp): the trachea, the glottis, the pharynx and mouth, the nose with its sinuses, and the piriform fossae; each section its length,
    area and the articulator that bounds it. One array in the C++'s order of `sections[]`. VocalTractLab 2.4's (Tube.cpp):
    its pharynx 18 sections and its mouth 32 (2.3's 16 and 24), its piriform fossae coupled at the fifth; no walls, no
    aspiration and no teeth of its own (2.3's had them): its geometry alone. */

use std::f64::consts::PI;
use musebots_registry::arithmetic::{HALF, PAIR, TWO};

pub const NUM_TRACHEA_SECTIONS: usize = 23;
pub const NUM_GLOTTIS_SECTIONS: usize = 2;
pub const NUM_PHARYNX_SECTIONS: usize = 18;
pub const NUM_MOUTH_SECTIONS: usize = 32;
pub const NUM_PHARYNX_MOUTH_SECTIONS: usize = NUM_PHARYNX_SECTIONS + NUM_MOUTH_SECTIONS;
mod nose;
pub use nose::{NUM_NOSE_SECTIONS, VELIC_PORT_SECTIONS};
use nose::{NOSE_AREA_CM2, NOSE_LENGTH_CM};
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
pub const NASAL_APERTURES: [usize; PAIR] = [LAST_NOSE_SECTION - (NASAL_ISTHMUS_CM / nose::NOSE_SLICE_CM) as usize, LAST_NOSE_SECTION];
pub const RESTING_NOSE_CM2: [f64; PAIR] = [NOSE_AREA_CM2[NASAL_APERTURES[0] - FIRST_NOSE_SECTION], NOSE_AREA_CM2[NUM_NOSE_SECTIONS - 1]];
const _: () = assert!(NASAL_APERTURES[0] > FIRST_NOSE_SECTION + VELIC_PORT_SECTIONS && NASAL_APERTURES[0] < LAST_NOSE_SECTION);
pub const LAST_FOSSA_SECTION: usize = FIRST_FOSSA_SECTION + NUM_FOSSA_SECTIONS - 1;
pub const LAST_SINUS_SECTION: usize = FIRST_SINUS_SECTION + NUM_SINUS_SECTIONS - 1;
pub const FOSSA_COUPLING_SECTION: usize = 4;
pub const SINUS_COUPLING_SECTION: [usize; NUM_SINUS_SECTIONS] = [8, 9, 11, 12];

pub const MIN_AREA_CM2: f64 = 0.01e-2;
/*
    (The static ducts' sizes, from acoustics/tract.json: DEFAULT_SUBGLOTTAL_CAVITY_LENGTH_CM,
    DEFAULT_NASAL_CAVITY_LENGTH_CM, DEFAULT_PIRIFORM_FOSSA_LENGTH_CM, DEFAULT_PIRIFORM_FOSSA_VOLUME_CM3; and the airways as
    measured, `airways`: WEIBEL_LENGTH_MM, HABIB_WALL_CM, AIRWAY_SOFT_MODULUS_CGS and the rest; and the nose's portions'
    walls, `nasalWalls`.) */
include!(concat!(env!("OUT_DIR"), "/tract-v24-tube.rs"));
const MM_PER_CM: f64 = 10.0;
const _: () = assert!(AIRWAY_GENERATIONS_LAID <= NUM_TRACHEA_SECTIONS, "a section to each generation laid at the least");

/**
    A pocket beside the larynx, blind at its bottom and open into the pharynx at its top: its length as it sounds, a quarter of the
    wave that finds it an open door -- its depth and the air at its mouth that moves with it --, and what it holds. */
#[derive(Clone, Copy, Debug, PartialEq, serde::Deserialize)]
pub struct Pocket {
    pub length_cm: f64,
    pub volume_cm3: f64,
}

/**
    The piriform fossae, side branches of the pharynx: as 2.4 lays them, one horn whose area falls evenly to nothing at
    its bottom; or as they are measured, two, each a duct of its own as wide all along (voices/speakers.json `fossae`).
    What lies above their rims is the pharynx's, whose sections are measured whole. */
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Fossae {
    Horn(Pocket),
    Two([Pocket; PAIR]),
}

impl Default for Fossae {
    fn default() -> Self {
        Fossae::Horn(Pocket { length_cm: DEFAULT_PIRIFORM_FOSSA_LENGTH_CM, volume_cm3: DEFAULT_PIRIFORM_FOSSA_VOLUME_CM3 })
    }
}

impl Fossae {
    /// Of the fossae's sections, the first of the two pockets'.
    const FIRST_POCKET_SECTIONS: usize = 3;

    /// As `fossa=LENGTH_CM,VOLUME_CM3` asks for one horn, and `fossa=` with both pockets' for the two.
    pub fn asked(asked: &str) -> Result<Fossae, String> {
        let given: Vec<f64> = asked.split(',').filter_map(|x| x.parse().ok()).filter(|x: &f64| *x > 0.0).collect();
        let pocket = |length_cm, volume_cm3| Pocket { length_cm, volume_cm3 };
        match given[..] {
            [length, volume] => Ok(Fossae::Horn(pocket(length, volume))),
            [length, volume, other_length, other_volume] => Ok(Fossae::Two([pocket(length, volume), pocket(other_length, other_volume)])),
            _ => Err("fossa=LENGTH_CM,VOLUME_CM3 (one horn), or LENGTH_CM,VOLUME_CM3 of each of the two".to_string()),
        }
    }

    /// As `asked` reads them.
    pub fn told(&self) -> String {
        self.pockets().iter().map(|p| format!("{},{}", p.length_cm, p.volume_cm3)).collect::<Vec<_>>().join(",")
    }

    pub fn pockets(&self) -> &[Pocket] {
        match self {
            Fossae::Horn(horn) => std::slice::from_ref(horn),
            Fossae::Two(two) => two,
        }
    }

    /// The same for a body whose larynx is `along` times as long and `across` times as wide.
    pub fn scaled(&self, along: f64, across: f64) -> Fossae {
        let scaled = |p: &Pocket| Pocket { length_cm: p.length_cm * along, volume_cm3: p.volume_cm3 * along * across * across };
        match self {
            Fossae::Horn(horn) => Fossae::Horn(scaled(horn)),
            Fossae::Two([one, other]) => Fossae::Two([scaled(one), scaled(other)]),
        }
    }

    /// The tube's sections each is laid on, from the pharynx to its bottom.
    pub fn ducts(&self) -> Vec<std::ops::RangeInclusive<usize>> {
        let second = FIRST_FOSSA_SECTION + Self::FIRST_POCKET_SECTIONS;
        match self {
            Fossae::Horn(_) => vec![FIRST_FOSSA_SECTION..=LAST_FOSSA_SECTION],
            Fossae::Two(_) => vec![FIRST_FOSSA_SECTION..=second - 1, second..=LAST_FOSSA_SECTION],
        }
    }

    /// Each section's length and area.
    fn sections(&self) -> [(f64, f64); NUM_FOSSA_SECTIONS] {
        std::array::from_fn(|i| match self {
            Fossae::Horn(horn) => (horn.length_cm / NUM_FOSSA_SECTIONS as f64, TWO * horn.volume_cm3 / horn.length_cm * (1.0 - (i as f64 + HALF) / NUM_FOSSA_SECTIONS as f64)),
            Fossae::Two([one, other]) => {
                let (pocket, count) = if i < Self::FIRST_POCKET_SECTIONS { (one, Self::FIRST_POCKET_SECTIONS) } else { (other, NUM_FOSSA_SECTIONS - Self::FIRST_POCKET_SECTIONS) };
                (pocket.length_cm / count as f64, pocket.volume_cm3 / pocket.length_cm)
            }
        })
    }
}

/**
    The airways below the glottis a tube is laid with (the speaker's anatomy's, Anatomy::airways): VocalTractLab 2.4's
    one duct, as long as the speaker's subglottal cavity -- the default -- or the airways as measured, E. R. Weibel's
    symmetric tree, men's or women's (airway_tree; acoustics/tract.json `airways`). */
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

/**
    The trachea's sections laid as the airways measured (acoustics/tract.json `airways`), the deepest first as 2.4's
    are: Weibel's first AIRWAY_GENERATIONS_LAID generations, each generation's 2^g branches one duct -- their summed
    area, a wall their summed circumference (its shape the square root of their count) -- dealt the sections the longest
    first (a tie, the shallower generation); each its wall Habib et al.'s at the order whose diameter is nearest its own.
    A woman's, its lengths and diameters by the ratios measured of women's airways to men's (the last for every deeper
    generation), its walls' thickness with its diameters, their cartilage's share kept. */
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

/**
    Each of the nose's sections' wall against its equal-area circle's, as measured of the portion its middle lies in
    (acoustics/tract.json `nasalWalls`): the portion's surface over that of a round duct of its length and volume. */
fn nose_walls() -> &'static [f64; NUM_NOSE_SECTIONS] {
    static WALLS: std::sync::OnceLock<[f64; NUM_NOSE_SECTIONS]> = std::sync::OnceLock::new();
    WALLS.get_or_init(|| {
        let whole: f64 = NOSE_PORTION_LENGTH_CM.iter().sum();
        std::array::from_fn(|i| {
            let along = (i as f64 + HALF) / NUM_NOSE_SECTIONS as f64 * whole;
            let ends = NOSE_PORTION_LENGTH_CM.iter().scan(0.0, |end, length| {
                *end += length;
                Some(*end)
            });
            let p = ends.take_while(|&end| end < along).count();
            NOSE_PORTION_SURFACE_CM2[p] / (TWO * (PI * NOSE_PORTION_VOLUME_CM3[p] * NOSE_PORTION_LENGTH_CM[p]).sqrt())
        })
    })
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

/**
    A section: where it begins, its length, area and volume, and what bounds it. (2.4's tube is its geometry alone: its
    walls are the acoustics' to make, from their properties per unit area.)

    `shape`: Its wall against its equal-area circle's (1: a circle; the pharynx's and mouth's from the tract's
    cross-sections, VocalTract::section_shapes; the measured airways' the square root of a generation's branches,
    airway_tree; the nose's its portion's as measured, nose_walls). Not 2.4's: VocalWind's boundary layer's (src/v24/passive.rs).

    `airway_wall_cm`: Where the section is a generation of the airways as measured (airway_tree): its branches' wall's thickness (cm)
    and the share of that wall that is cartilage, the rest soft tissue. 0 elsewhere, whose walls are the tract's.

    `cut_off_cm2`: The air beside a contact (cm^2; v24::tract::TubeSection::cut_off): what lies between the section's walls beyond
    its open passage, `area_cm2`. Nothing but in the pharynx and the mouth, where a contact cuts a section. Not
    2.4's: VocalWind's walls displace air by the whole and its sound travels in the passage (src/v24/passive.rs).

    `anew_cm2`: Of the whole between its walls (`area_cm2` and `cut_off_cm2` together), what is its cutting planes' own
    motion and no wall's (cm^2). In a frame's tube, what the whole holds beyond the same tissue's on the planes
    of the frame before it (`Tube::set_from_tract`; v24::tract::TractTube::held): the standing planes' account
    of the frame, from which the planes' part of the whole's change is taken (`planes_part`). In a stepped
    tube, that part summed along the frames on their own spline (v24::synth::Stepper), so that between two
    steps its change is the planes' share of the whole's. Nothing but in the pharynx and the mouth, and nothing
    where a posture is laid alone. Not 2.4's: VocalWind's walls displace air by the rest of the whole's change
    alone, and the air in this is counted again where it lies (src/v24/passive.rs, `again`).

    `under_cm2`: Of the air beside its passage, what lies under the tongue's own top (cm^2; v24::tract::TubeSection::under):
    the air under a tip that overhangs, which opens toward the lips under the tip's face. Not 2.4's: of what
    its walls displace, VocalWind's passive core sends the passage in front of the tip what would leave its
    account (v24::tds::TubeCoefficients::sent).

    `pressed_cm2`: How far shut it is where its walls have come together (cm^2; v24::tract::TubeSection::pressed). Four frames are joined on
    it and the passage together (`Tube::spline`), so that a closure opens at its walls' speed and at its moment
    between two frames, with a corner; on the passage alone it was reached and left with no speed, and no stop
    broke open. Not 2.4's.

    `clings_cm2`: How much less open it is where its walls had met (cm^2; v24::tract::TubeSection::clings), in a frame's tube; in a
    stepped one, whose walls have met or not (v24::flesh), nothing. Not 2.4's.

    `gives_more`: How much more its wall gives under a pressure than 2.4's one wall does, a share of that (v24::tissue): 0 as
    much, -1 nothing. The passive core's.

    `pressed_in_dpa`: How hard its muscles press its wall in on its air (dPa; drawn out under 0). The passive core's. */
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Section {
    pub pos_cm: f64,
    pub area_cm2: f64,
    pub length_cm: f64,
    pub volume_cm3: f64,
    pub articulator: Articulator,
    pub shape: f64,
    pub airway_wall_cm: f64,
    pub airway_cartilage: f64,
    pub cut_off_cm2: f64,
    pub anew_cm2: f64,
    pub under_cm2: f64,
    pub pressed_cm2: f64,
    pub clings_cm2: f64,
    pub gives_more: f64,
    pub pressed_in_dpa: f64,
}

/**
    `room_cm3`: How much room the walls about the tongue have made between them since the frame before it (v24::tract::HeldSections), where it was
    laid after one. Not 2.4's. */
#[derive(Clone, Debug)]
pub struct Tube {
    pub section: [Section; NUM_SECTIONS],
    pub incisor_pos_cm: f64,
    pub tongue_tip_side_elevation: f64,
    pub room_cm3: Option<f64>,
    trachea_length_cm: f64,
    nose_length_cm: f64,
    fossae: Fossae,
}

impl Default for Tube {
    fn default() -> Self {
        Tube::new()
    }
}

impl Tube {
    /** Section containing the requested observation point below the glottis. */
    pub fn subglottal_site(&self, metres: f64) -> Option<usize> {
        let mut left = metres * musebots_registry::units::CM_PER_M;
        if !left.is_finite() || left < 0. {
            return None;
        }
        for i in (FIRST_TRACHEA_SECTION..=LAST_TRACHEA_SECTION).rev() {
            left -= self.section[i].length_cm;
            if left <= 0. {
                return Some(i);
            }
        }
        None
    }

    pub fn new() -> Tube {
        let mut t = Tube { section: [Section::default(); NUM_SECTIONS], incisor_pos_cm: 0.0, tongue_tip_side_elevation: 0.0, room_cm3: None, trachea_length_cm: 0.0, nose_length_cm: 0.0, fossae: Fossae::default() };
        t.section.iter_mut().for_each(|s| s.shape = 1.0);
        t.init_static_sections(Airways::Duct, DEFAULT_SUBGLOTTAL_CAVITY_LENGTH_CM, DEFAULT_NASAL_CAVITY_LENGTH_CM, Fossae::default());
        t.reset_pharynx_mouth_sections();
        t.reset_aux_params();
        t.reset_glottis_sections(0.0);
        t
    }

    /// Its piriform fossae, as laid (`init_static_sections`).
    pub fn fossae(&self) -> &Fossae {
        &self.fossae
    }

    /**
        The trachea, the nose with its sinuses, and the piriform fossae: their shapes, scaled to the speaker's lengths;
        the trachea's sections the airways as measured where `airways` asks (airway_tree: its length theirs). */
    pub fn init_static_sections(&mut self, airways: Airways, trachea_length_cm: f64, nose_length_cm: f64, fossae: Fossae) {
        self.trachea_length_cm = trachea_length_cm;
        self.nose_length_cm = nose_length_cm;
        self.fossae = fossae;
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
        const SINUS_VOLUME_CM3: [f64; NUM_SINUS_SECTIONS] = [11.3, 6.8, 33.0, 6.2];
        const NECK_LENGTH_CM: [f64; NUM_SINUS_SECTIONS] = [0.3, 0.3, 0.45, 1.0];
        const NECK_AREA_CM2: [f64; NUM_SINUS_SECTIONS] = [0.185, 0.185, 0.145, 0.11];
        let nose_factor = nose_length_cm / DEFAULT_NASAL_CAVITY_LENGTH_CM;
        let nose_walls = nose_walls();
        for i in 0..NUM_NOSE_SECTIONS {
            let ts = &mut self.section[FIRST_NOSE_SECTION + i];
            ts.pos_cm = 0.0;
            ts.area_cm2 = NOSE_AREA_CM2[i];
            ts.shape = nose_walls[i];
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
        for (i, (length, area)) in fossae.sections().into_iter().enumerate() {
            let ts = &mut self.section[FIRST_FOSSA_SECTION + i];
            ts.pos_cm = 0.0;
            ts.area_cm2 = area;
            ts.length_cm = length;
            ts.volume_cm3 = ts.area_cm2 * ts.length_cm;
            ts.articulator = other;
        }
        self.calc_positions();
    }

    /**
        A frame's geometry laid into the tube as 2.4's VocalTract::getTube lays it: the speaker's static cavities, the
        pharynx and mouth's sections, the velic port, the incisors and the tongue tip's sides. */
    /*
        (what each section's whole holds beyond the same tissue's, laid the same way on the planes of the frame
        before: the standing planes' account of the frame -- `Section::anew_cm2`, `planes_part`) */
    pub fn set_from_tract(&mut self, t: &crate::v24::tract::TractTube) {
        self.init_static_sections(t.airways, t.subglottal_length_cm, t.nasal_length_cm, t.fossae);
        self.lay_pharynx_mouth(t, &t.length_cm, &t.area_cm2, &t.cut_off_cm2);
        for i in 0..NUM_PHARYNX_MOUTH_SECTIONS {
            self.section[FIRST_PHARYNX_SECTION + i].under_cm2 = t.under_cm2[i];
            self.section[FIRST_PHARYNX_SECTION + i].pressed_cm2 = t.pressed_cm2[i];
            self.section[FIRST_PHARYNX_SECTION + i].clings_cm2 = t.clings_cm2[i];
            self.section[FIRST_PHARYNX_SECTION + i].gives_more = t.gives_more[i];
            self.section[FIRST_PHARYNX_SECTION + i].pressed_in_dpa = t.pressed_in_dpa[i];
        }
        for s in &mut self.section[FIRST_PHARYNX_SECTION..FIRST_PHARYNX_SECTION + NUM_PHARYNX_MOUTH_SECTIONS] {
            s.anew_cm2 = 0.0;
        }
        if let Some(h) = &t.held {
            let mut held = self.clone();
            held.lay_pharynx_mouth(t, &h.length_cm, &h.area_cm2, &h.cut_off_cm2);
            for i in FIRST_PHARYNX_SECTION..FIRST_PHARYNX_SECTION + NUM_PHARYNX_MOUTH_SECTIONS {
                let (now, was) = (&self.section[i], &held.section[i]);
                self.section[i].anew_cm2 = (now.area_cm2 + now.cut_off_cm2) - (was.area_cm2 + was.cut_off_cm2);
            }
        }
        self.room_cm3 = t.held.as_ref().map(|held| held.room_cm3);
        self.set_aux_params(t.velum_opening_cm2, t.incisor_pos_cm, t.tongue_tip_side_elevation);
        for (i, area) in NASAL_APERTURES.into_iter().zip(t.nasal_areas_cm2) {
            let s = &mut self.section[i];
            s.area_cm2 = area.max(MIN_AREA_CM2);
            s.volume_cm3 = s.area_cm2 * s.length_cm;
        }
    }

    /**
        The pharynx's and the mouth's sections of a frame's geometry `t`, from these lengths, passages and airs beside
        them -- the frame's own, or the same tissue's on the planes before it (`set_from_tract`). */
    /*
        (The epilarynx widened, where an experiment asks it: its sections below the fossae's opening, before the
        ventricle's volume is laid on the first of them.)

        (The laryngeal ventricle, where the anatomy is given one: its volume as area on the first section above the
        folds, as a one-dimensional tract holds it and measured area functions show it. None: 2.4's larynx, to the
        bit.) */
    fn lay_pharynx_mouth(&mut self, t: &crate::v24::tract::TractTube, lengths_cm: &[f64], areas_cm2: &[f64], cut_offs_cm2: &[f64]) {
        self.set_pharynx_mouth_sections(lengths_cm, areas_cm2, &t.articulator);
        if let Some(widened) = t.epilarynx_widened {
            for s in &mut self.section[FIRST_PHARYNX_SECTION..FIRST_PHARYNX_SECTION + FOSSA_COUPLING_SECTION] {
                s.area_cm2 *= widened;
                s.volume_cm3 = s.area_cm2 * s.length_cm;
            }
        }
        if t.ventricle_cm3 > 0.0 {
            let s = &mut self.section[FIRST_PHARYNX_SECTION];
            s.area_cm2 += t.ventricle_cm3 / s.length_cm;
            s.volume_cm3 = s.area_cm2 * s.length_cm;
        }
        for i in 0..NUM_PHARYNX_MOUTH_SECTIONS {
            let s = &mut self.section[FIRST_PHARYNX_SECTION + i];
            s.shape = t.shape[i];
            s.cut_off_cm2 = cut_offs_cm2[i];
        }
    }

    pub fn static_params(&self) -> (f64, f64, Fossae) {
        (self.trachea_length_cm, self.nose_length_cm, self.fossae)
    }

    pub fn reset_pharynx_mouth_sections(&mut self) {
        let lengths = [16.0 / NUM_PHARYNX_MOUTH_SECTIONS as f64; NUM_PHARYNX_MOUTH_SECTIONS];
        let areas = [4.0; NUM_PHARYNX_MOUTH_SECTIONS];
        let articulators = [Articulator::Other; NUM_PHARYNX_MOUTH_SECTIONS];
        self.set_pharynx_mouth_sections(&lengths, &areas, &articulators);
    }

    // (areas given alone are passages with nothing beside them)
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
            ts.cut_off_cm2 = 0.0;
            ts.under_cm2 = 0.0;
            ts.pressed_cm2 = 0.0;
            ts.clings_cm2 = 0.0;
            ts.gives_more = 0.0;
            ts.pressed_in_dpa = 0.0;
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

    /**
        The velic port's area -- the first four nose sections (VELIC_PORT_SECTIONS) opening from it toward the fifth's,
        by the square of their place -- the incisors' position and the tongue tip's sides. */
    pub fn set_aux_params(&mut self, nasal_port_area_cm2: f64, incisor_pos_cm: f64, tongue_tip_side_elevation: f64) {
        const N: usize = VELIC_PORT_SECTIONS;
        let target = self.section[FIRST_NOSE_SECTION + N].area_cm2;
        let areas = nose::areas(nasal_port_area_cm2, target);
        for i in 0..N {
            let ts = &mut self.section[FIRST_NOSE_SECTION + i];
            ts.area_cm2 = areas[i];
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

    /**
        Between two tubes, section by section; each section's articulator the nearer tube's. `still`: each measure equal
        in both taken as it is (Options::still_sections), where 2.4's weighing moves it by a unit in the last place at
        some ratios. */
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
            ts.cut_off_cm2 = between(l.cut_off_cm2, r.cut_off_cm2);
            ts.under_cm2 = between(l.under_cm2, r.under_cm2);
            ts.pressed_cm2 = between(l.pressed_cm2, r.pressed_cm2);
            ts.gives_more = between(l.gives_more, r.gives_more);
            ts.pressed_in_dpa = between(l.pressed_in_dpa, r.pressed_in_dpa);
            ts.articulator = if ratio < 0.5 { l.articulator } else { r.articulator };
        }
        self.incisor_pos_cm = between(left.incisor_pos_cm, right.incisor_pos_cm);
        self.tongue_tip_side_elevation = between(left.tongue_tip_side_elevation, right.tongue_tip_side_elevation);
    }

    /**
        Between four tubes a frame apart, section by section, on the uniform cubic B-spline through them: at `ratio`
        of the way from where the second stands most to where the third does. Twice differentiable in time, the walls'
        speed and its rate with it, as the gestures behind the frames are and a straight line between two frames is
        not; within the four's least and most whatever they are, so that an area at its least stays there, reached
        and left with no speed (research/VOCAL_TRACT_PASSIVE_CORE.md, "One mechanism": the air a wall displaces goes
        as the wall's speed). A measure the same in the frames that weigh is theirs to the bit (`splined`). Each
        section's articulator the nearer frame's of the middle two. */
    /*
        (the passage and what lies beside it on the same spline: their sum, the whole between the walls, as
        smooth as the walls' own motion while a contact's cut passes from one to the other)

        (and of what lies beside it, the air under the tongue's top: never more than it, the weights none
        under nothing)

        (a passage shut in any of the four: joined by how far shut it is there, and shut until that has come to nothing;
        what the frames' areas alone would have had it open by is air beside a contact till then, so that the whole, which
        the walls displace air by, goes as smoothly as ever. Keep the exact closed area. Subtracting the resulting cut
        again can leave an open path by rounding.) */
    pub fn spline(&mut self, frames: [&Tube; 4], ratio: f64) {
        let weights = spline_weights(ratio);
        let between = |x: [f64; 4]| splined(&weights, x);
        for i in 0..NUM_SECTIONS {
            let of = |get: fn(&Section) -> f64| between(frames.map(|t| get(&t.section[i])));
            let ts = &mut self.section[i];
            ts.pos_cm = of(|s| s.pos_cm);
            ts.area_cm2 = of(|s| s.area_cm2);
            ts.length_cm = of(|s| s.length_cm);
            ts.volume_cm3 = of(|s| s.volume_cm3);
            ts.shape = of(|s| s.shape);
            ts.airway_wall_cm = of(|s| s.airway_wall_cm);
            ts.airway_cartilage = of(|s| s.airway_cartilage);
            ts.cut_off_cm2 = of(|s| s.cut_off_cm2);
            ts.under_cm2 = of(|s| s.under_cm2);
            ts.gives_more = of(|s| s.gives_more);
            ts.pressed_in_dpa = of(|s| s.pressed_in_dpa);
            ts.pressed_cm2 = of(|s| s.pressed_cm2);
            if ts.pressed_cm2 > 0.0 {
                let shut = frames.iter().fold(f64::INFINITY, |least, t| least.min(t.section[i].area_cm2));
                let opening = (ts.area_cm2 - ts.pressed_cm2).max(shut).min(ts.area_cm2);
                let shut_in = ts.area_cm2 - opening;
                ts.area_cm2 = opening;
                ts.volume_cm3 -= shut_in * ts.length_cm;
                ts.cut_off_cm2 += shut_in;
            }
            ts.articulator = frames[if ratio < 0.5 { 1 } else { 2 }].section[i].articulator;
        }
        self.incisor_pos_cm = between(frames.map(|t| t.incisor_pos_cm));
        self.tongue_tip_side_elevation = between(frames.map(|t| t.tongue_tip_side_elevation));
    }

    /**
        Tube::operator==: the incisors' place and the tongue tip's sides the same, and section by section the area, the
        length, the place, the volume and the articulator (2.4 compares nothing else). */
    pub fn same_as(&self, t: &Tube) -> bool {
        if self.incisor_pos_cm != t.incisor_pos_cm || self.tongue_tip_side_elevation != t.tongue_tip_side_elevation {
            return false;
        }
        self.section.iter().zip(t.section.iter()).all(|(a, b)| a.area_cm2 == b.area_cm2 && a.length_cm == b.length_cm && a.pos_cm == b.pos_cm && a.volume_cm3 == b.volume_cm3 && a.articulator == b.articulator)
    }

    /**
        Each section's position: the trachea and glottis backward from the glottis's top, the pharynx and mouth forward
        from it, the nose from the velum, the fossae from their coupling section, the sinuses after their coupling ones. */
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
        for duct in self.fossae.ducts() {
            pos = fossa_pos;
            for i in duct {
                s[i].pos_cm = pos;
                pos += s[i].length_cm;
            }
        }
        for i in 0..NUM_SINUS_SECTIONS {
            let c = FIRST_NOSE_SECTION + SINUS_COUPLING_SECTION[i];
            s[FIRST_SINUS_SECTION + i].pos_cm = s[c].pos_cm + s[c].length_cm;
        }
    }
}

/**
    The middle of two accounts of one change and nothing: the lesser of the two where they agree in direction,
    nothing where they do not. */
#[inline]
pub fn middle(a: f64, b: f64) -> f64 {
    if a * b <= 0.0 {
        0.0
    } else if a.abs() <= b.abs() {
        a
    } else {
        b
    }
}

/**
    Of a section's whole's change from the frame before to a frame, what its cutting planes' own motion made
    (cm^2; research/VOCALWIND_DEEPER_MODELS.md, 7, *The planes move and the tissue stands*). Two rulers tell what
    the section's walls did between the two: the frame's own planes, on which its whole changed by so much; and
    the planes of the frame before, on which the frame's tissue was laid again (`Section::anew_cm2`, what the
    first holds beyond the second). A wall's motion shows on both. Each has leaps of its own: the frame's planes,
    laid anew through the middle of the airway, move over edges that stand -- the tongue's tip, the teeth --, and
    edges that travel with the tissue pass planes that stand -- the larynx's end above all, which the centre line
    follows. So the walls' part is the middle of the three, the two rulers' accounts and nothing (`middle`), and
    the planes' the rest. It is never more of a wall's motion than the whole's change, which is what the walls
    were given whole until 6 December 2026; where the standing planes' account is the walls' own and the frame's
    planes drift the walls' way, it is that account; and nothing where no plane is told, to the bit. */
#[inline]
pub fn planes_part(before: &Section, frame: &Section) -> f64 {
    let whole = (frame.area_cm2 + frame.cut_off_cm2) - (before.area_cm2 + before.cut_off_cm2);
    whole - middle(whole, whole - frame.anew_cm2)
}


/**
    The uniform cubic B-spline's weights of the first, the third and the fourth of four points a frame apart, at
    `ratio` of the way along the frame between the second and the third (the second's the rest of 1). */
pub fn spline_weights(ratio: f64) -> [f64; 3] {
    let (u, v) = (ratio, 1.0 - ratio);
    [v * v * v / 6.0, (3.0 * v * v * v - 6.0 * v * v + 4.0) / 6.0, u * u * u / 6.0]
}

/**
    Four points joined by those weights: the second, and each other's difference from it by its weight -- so that
    points that agree give themselves to the bit, whatever the weights' rounding. */
#[inline(always)]
pub fn splined(weights: &[f64; 3], x: [f64; 4]) -> f64 {
    x[1] + weights[0] * (x[0] - x[1]) + weights[1] * (x[2] - x[1]) + weights[2] * (x[3] - x[1])
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The fossae are laid as they are asked for, one horn or two pockets, each as long as it is and holding what it does, whatever part of a throat they are scaled to.
    #[test]
    fn the_fossae_hold_what_they_are_asked_to() {
        for asked in ["3,2", "2.12,1.15,1.94,0.91"] {
            let laid = Fossae::asked(asked).unwrap();
            assert_eq!(laid.told(), asked);
            for (fossae, along, across) in [(laid, 1.0, 1.0), (laid.scaled(0.8, 0.9), 0.8, 0.9)] {
                let sections = fossae.sections();
                for (pocket, (duct, whole)) in fossae.pockets().iter().zip(fossae.ducts().into_iter().zip(laid.pockets())) {
                    let of = duct.clone().map(|k| sections[k - FIRST_FOSSA_SECTION]);
                    let (length, volume) = of.fold((0.0, 0.0), |(l, v), (length, area)| (l + length, v + length * area));
                    assert!((length - pocket.length_cm).abs() < 1e-12 && (volume - pocket.volume_cm3).abs() < 1e-12, "{asked}: {duct:?}");
                    assert!((length / whole.length_cm - along).abs() < 1e-12 && (volume / whole.volume_cm3 - along * across * across).abs() < 1e-12);
                }
            }
        }
        for asked in ["", "2.1", "2.1,1.7,1.9", "0,1.7", "2.1,one"] {
            assert!(Fossae::asked(asked).is_err(), "{asked}");
        }
    }

    /**
        The walls' part of a whole's change is the middle of two rulers' accounts and nothing, and the planes' the
        rest (`planes_part`; research/VOCALWIND_DEEPER_MODELS.md, 7, *The planes move and the tissue stands*). */
    /*
        -> a section whose whole is `whole` cm2, a quarter of it beside its passage, holding `beyond` more than
        the same tissue's on the planes before

        (a whole grown from 2 to 3 cm2: no plane told, all of it the walls'; the tissue standing on the planes
        before, all the planes'; the walls making a quarter of it there, the rest the planes'; three times as
        much shown there, the whole's change the walls' and no more; and the other way shown there, none the
        walls') */
    #[test]
    fn the_walls_part_is_the_middle_of_two_rulers_and_nothing() {
        assert_eq!((middle(0.3, 0.2), middle(-0.3, -0.5), middle(0.3, -0.2), middle(0.0, 0.2)), (0.2, -0.3, 0.0, 0.0));
        let section = |whole: f64, beyond: f64| {
            let mut s = Tube::new().section[FIRST_PHARYNX_SECTION].clone();
            (s.area_cm2, s.cut_off_cm2, s.anew_cm2) = (0.75 * whole, 0.25 * whole, beyond);
            s
        };
        let before = section(2.0, 0.0);
        for (beyond, planes) in [(0.0, 0.0), (1.0, 1.0), (0.75, 0.75), (-2.0, 0.0), (1.5, 1.0)] {
            assert_eq!(planes_part(&before, &section(3.0, beyond)), planes, "a whole from 2 to 3 cm2 holding {beyond} beyond the planes before");
        }
        assert_eq!(planes_part(&before, &section(2.0, 0.5)), 0.0);
    }

    /**
        Four frames joined smoothly (Tube::spline): an area the same in all four stands as it is, to the bit; one
        at its least in three of them is reached with no speed and no bend, and never passed; and across a frame its
        value, its speed and its bend go on unbroken. */
    /*
        (the value, the speed and the bend at a frame's end and at the next's start)

        (its least reached with no speed: where the three after stand at it) */
    #[test]
    fn frames_are_joined_with_no_corner() {
        let section = FIRST_MOUTH_SECTION + 5;
        let frame = |area: f64| {
            let mut t = Tube::new();
            t.section[section].area_cm2 = area;
            t
        };
        let frames: Vec<Tube> = [2.0, 1.5, 0.6, MIN_AREA_CM2, MIN_AREA_CM2, MIN_AREA_CM2, MIN_AREA_CM2, 0.8, 1.9].into_iter().map(frame).collect();
        let at = |k: usize, u: f64| {
            let mut t = Tube::new();
            t.spline([&frames[k], &frames[k + 1], &frames[k + 2], &frames[k + 3]], u);
            (t.section[section].area_cm2, t.section[section + 1].area_cm2)
        };
        const H: f64 = 1e-4;
        for k in 0..frames.len() - 3 {
            for n in 0..=20 {
                let (area, still) = at(k, n as f64 / 20.0);
                assert!(area >= MIN_AREA_CM2 && area <= 2.0, "frame {k}: {area}");
                assert_eq!(still.to_bits(), frames[0].section[section + 1].area_cm2.to_bits(), "a section that stands");
            }
            if k + 4 < frames.len() {
                let (end, start) = ([at(k, 1.0 - 2.0 * H).0, at(k, 1.0 - H).0, at(k, 1.0).0], [at(k + 1, 0.0).0, at(k + 1, H).0, at(k + 1, 2.0 * H).0]);
                assert!((end[2] - start[0]).abs() < 1e-12, "frame {k}: {} then {}", end[2], start[0]);
                assert!(((end[2] - end[1]) / H - (start[1] - start[0]) / H).abs() < 1e-2, "frame {k}'s speed");
                assert!(((end[2] - 2.0 * end[1] + end[0]) / (H * H) - (start[2] - 2.0 * start[1] + start[0]) / (H * H)).abs() < 0.2, "frame {k}'s bend");
            }
        }
        let (reached, before) = (at(2, 1.0).0, at(2, 1.0 - H).0);
        assert_eq!(reached, MIN_AREA_CM2);
        assert!((before - reached) / H < 1e-3, "reached at {} a frame", (before - reached) / H);
    }

    /**
        The acoustic path is closed exactly at the minimum area. The cut and the remaining opening together
        still hold the whole area displaced by the lips. */
    #[test]
    fn a_pressed_lip_keeps_the_exact_minimum_area() {
        let mut open = Tube::new();
        let mut shut = Tube::new();
        let mut tube = Tube::new();
        let i = LAST_MOUTH_SECTION;
        open.section[i].area_cm2 = 0.1;
        shut.section[i].area_cm2 = MIN_AREA_CM2;
        shut.section[i].pressed_cm2 = 0.2;
        let frames = [&open, &open, &shut, &shut];
        let whole = splined(&spline_weights(0.5), frames.map(|t| t.section[i].area_cm2));
        tube.spline(frames, 0.5);
        assert_eq!(tube.section[i].area_cm2, MIN_AREA_CM2);
        assert_eq!(tube.section[i].area_cm2 + tube.section[i].cut_off_cm2, whole);
    }

    /**
        A passage pressed shut opens at its walls' speed (`Section::pressed_cm2`): one whose walls draw apart evenly, by so
        much a frame, from shut to open, is shut to the moment they come apart, then opens at once at that speed -- and
        what lies between its walls, open or not, goes as if nobody had told how far shut it was. */
    #[test]
    fn a_closure_opens_at_its_walls_speed() {
        const A_FRAME_CM2: f64 = 0.06;
        const H: f64 = 1e-3;
        let section = FIRST_MOUTH_SECTION + 5;
        let frame = |k: i32, told: bool| {
            let (mut t, opened) = (Tube::new(), k as f64 * A_FRAME_CM2);
            t.section[section].area_cm2 = opened.max(MIN_AREA_CM2);
            t.section[section].pressed_cm2 = if told { (-opened).max(0.0) } else { 0.0 };
            t
        };
        let at = |frames: f64, told: bool| {
            let (k, mut t) = (frames.floor() as i32, Tube::new());
            t.spline([&frame(k - 1, told), &frame(k, told), &frame(k + 1, told), &frame(k + 2, told)], frames - frames.floor());
            t.section[section]
        };
        for n in -300..300 {
            let (told, not) = (at(n as f64 / 100.0, true), at(n as f64 / 100.0, false));
            let walls = n as f64 / 100.0 * A_FRAME_CM2;
            assert!((told.area_cm2 - walls.max(MIN_AREA_CM2)).abs() < 2.0 * MIN_AREA_CM2, "{n}: open by {} cm2, its walls by {walls}", told.area_cm2);
            assert!((told.area_cm2 + told.cut_off_cm2 - not.area_cm2 - not.cut_off_cm2).abs() < 1e-15 && told.cut_off_cm2 >= 0.0, "{n}: what lies between its walls");
        }
        let speed = |told: bool| (at(0.05 + H, told).area_cm2 - at(0.05, told).area_cm2) / H;
        assert!(speed(true) > 0.99 * A_FRAME_CM2 && speed(false) < 0.6 * A_FRAME_CM2, "just open it opens at {} cm2 a frame, untold at {}", speed(true), speed(false));
    }

    /**
        The airways as measured, laid: each generation's sections (its branches' count the square of their shape), dealt
        the longest first -- the trachea's ten, the main bronchi's four, the lobar bronchi's two, one each deeper --; each
        generation's summed area and its whole length; and its walls Habib et al.'s at the orders whose diameters are
        nearest Weibel's (counted from 0: what research/vocal-tract-passive-core/airways.py's habib_order finds), a woman's
        thickness with her diameters. */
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

    /**
        The women's ratios are what acoustics/tract.json's measured rows give, to the four places written: each
        generation's lengths' ratios' mean, and its diameters' -- an area's ratio's square root. */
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

    /**
        A tube laid with the airways as measured takes their sections, end to end (their places the tube's own), and
        their length; with 2.4's duct, its trachea a circle without a measured wall. */
    #[test]
    fn a_tube_laid_with_the_airways() {
        for airways in [Airways::Duct, Airways::Men, Airways::Women] {
            let mut tube = Tube::new();
            tube.init_static_sections(airways, DEFAULT_SUBGLOTTAL_CAVITY_LENGTH_CM, DEFAULT_NASAL_CAVITY_LENGTH_CM, Fossae::default());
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

    /**
        The nose's walls as far around as its measured portions' surfaces: every section's longer than a circle's of its
        area, the middle ones', among the turbinates, longest; and laid on the tube's nose. */
    #[test]
    fn the_nose_has_its_measured_walls() {
        let walls = nose_walls();
        let longest = walls.iter().fold(0.0f64, |a, &b| a.max(b));
        assert!(walls.iter().all(|&w| w > 1.0) && walls[0] < longest && walls[NUM_NOSE_SECTIONS - 1] < longest && walls[NUM_NOSE_SECTIONS / 2] == longest, "{walls:?}");
        let nose = &Tube::new().section[FIRST_NOSE_SECTION..FIRST_NOSE_SECTION + NUM_NOSE_SECTIONS];
        assert!(nose.iter().zip(walls).all(|(section, &wall)| section.shape == wall));
    }

    /**
        The epilarynx widened, an experiment (Anatomy::epilarynx_widened): the sections below the piriform fossae's
        opening laid that many times their area, their volume with it, and every other section as laid without it. */
    // (a tract's tube, its sections each a little longer and wider than the last; its incisors near the lips)
    #[test]
    fn the_epilarynx_widened() {
        const WIDENED: f64 = 4.0;
        const FIRST_LENGTH_CM: f64 = 0.3;
        const LENGTH_STEP_CM: f64 = 0.01;
        const FIRST_AREA_CM2: f64 = 0.5;
        const AREA_STEP_CM2: f64 = 0.1;
        const INCISORS_CM: f64 = 15.0;
        let tract = |widened| crate::v24::tract::TractTube {
            length_cm: std::array::from_fn(|i| FIRST_LENGTH_CM + LENGTH_STEP_CM * i as f64),
            area_cm2: std::array::from_fn(|i| FIRST_AREA_CM2 + AREA_STEP_CM2 * i as f64),
            cut_off_cm2: [0.0; NUM_PHARYNX_MOUTH_SECTIONS],
            under_cm2: [0.0; NUM_PHARYNX_MOUTH_SECTIONS],
            pressed_cm2: [0.0; NUM_PHARYNX_MOUTH_SECTIONS],
            clings_cm2: [0.0; NUM_PHARYNX_MOUTH_SECTIONS],
            gives_more: [0.0; NUM_PHARYNX_MOUTH_SECTIONS],
            pressed_in_dpa: [0.0; NUM_PHARYNX_MOUTH_SECTIONS],
            articulator: [Articulator::Other; NUM_PHARYNX_MOUTH_SECTIONS],
            shape: [1.0; NUM_PHARYNX_MOUTH_SECTIONS],
            incisor_pos_cm: INCISORS_CM,
            incisor_found: true,
            tongue_tip_side_elevation: 0.0,
            velum_opening_cm2: 0.0,
            nasal_areas_cm2: RESTING_NOSE_CM2,
            fossae: Fossae::default(),
            subglottal_length_cm: DEFAULT_SUBGLOTTAL_CAVITY_LENGTH_CM,
            nasal_length_cm: DEFAULT_NASAL_CAVITY_LENGTH_CM,
            ventricle_cm3: 0.0,
            epilarynx_widened: widened,
            airways: Airways::Duct,
            held: None,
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
