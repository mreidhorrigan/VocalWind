/*
    A person's vocal folds at rest, each measure its own (research/VOCALWIND_BODIES.md). The rules have one man's and one
    woman's, and a line through the two by the folds' length; people's measures do not all keep to one line, so that what is
    measured or asked of a person stands in its place, and what is not follows the length. */
use super::*;

/// The settings' names for the measures and the tissues (`vocal-folds=`), in the order `Folds::asked` takes them.
const ASKED: [&str; 6] = ["length", "thickness", "muscle", "cover", "stiffness", "force"];

/**
    The membranous vocal folds at rest (cm; cm2): `length`, from the vocal process to the anterior commissure; `thickness`,
    how tall their medial face stands; how deep the `mucosa`, the `ligament` and the `muscle` (the thyrovocalis) lie; and
    `cover_section`, what a measured cover's stress is of. And their tissues over the measured ones: `stiffness`, the cover's
    moduli and its fibres' stress; `force`, what the thyroarytenoid pulls with at its whole activity. */
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Folds {
    pub length: f64,
    pub thickness: f64,
    pub mucosa: f64,
    pub ligament: f64,
    pub muscle: f64,
    pub cover_section: f64,
    pub stiffness: f64,
    pub force: f64,
}

impl Folds {
    /**
        Folds `size` times the rules' man's in length (a chorister's masses' size, src/singers.rs): the length by the
        size; the thickness and the depths by the size to the power that takes the man's to the woman's at her length over
        his -- a law in the folds' length read through the paper's two points, and said to be a reading. */
    pub fn of_size(size: f64) -> Folds {
        let womans = (LAW_WOMANS_REST_LENGTH_CM / LAW_REST_LENGTH_CM).ln();
        let by_size = |[man, woman]: [f64; PAIR]| man * size.powf((woman / man).ln() / womans);
        Folds {
            length: LAW_REST_LENGTH_CM * size,
            thickness: by_size(LAW_REST_THICKNESS_CM),
            mucosa: by_size(LAW_MUCOSA_DEPTH_CM),
            ligament: by_size(LAW_LIGAMENT_DEPTH_CM),
            muscle: by_size(LAW_MUSCLE_DEPTH_CM),
            cover_section: by_size(LAW_COVER_SECTION_CM2),
            stiffness: 1.0,
            force: 1.0,
        }
    }

    /**
        The folds `text` asks for (`length:1.4,thickness:0.25,muscle:0.35,cover:0.3`, cm; `stiffness:1.2,force:0.8`, over the
        measured tissue's), on a body whose own are `length_cm` long: any of them, what is not asked as the length has it; the
        cover's depth shared between the mucosa and the ligament as the rules share it, and its section by its depth and the
        thickness. */
    pub fn asked(text: &str, length_cm: f64) -> Result<Folds, String> {
        let form = || format!("vocal-folds={text}: any of {}, as NAME:VALUE, each once and over nought", ASKED.join(", "));
        let mut given = [None; ASKED.len()];
        for part in text.split(',') {
            let (name, value) = part.split_once(':').ok_or_else(form)?;
            let at = ASKED.iter().position(|asked| *asked == name).ok_or_else(form)?;
            let value = value.parse::<f64>().ok().filter(|v| v.is_finite() && *v > 0.0).ok_or_else(form)?;
            if given[at].replace(value).is_some() {
                return Err(form());
            }
        }
        let [length, thickness, muscle, cover, stiffness, force] = given;
        let own = Folds::of_size(MeasuredLaw::size_of(length.unwrap_or(length_cm)));
        let deeper = cover.map_or(1.0, |cover| cover / (own.mucosa + own.ligament));
        let thickness = thickness.unwrap_or(own.thickness);
        Ok(Folds {
            thickness,
            mucosa: own.mucosa * deeper,
            ligament: own.ligament * deeper,
            muscle: muscle.unwrap_or(own.muscle),
            cover_section: own.cover_section * deeper * thickness / own.thickness,
            stiffness: stiffness.unwrap_or(own.stiffness),
            force: force.unwrap_or(own.force),
            ..own
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// What is asked stands, and what is not follows the length as the rules have it.
    #[test]
    fn a_measure_asked_leaves_the_others_as_the_length_has_them() {
        let own = Folds::of_size(1.0);
        let thick = Folds::asked("thickness:0.4", own.length).unwrap();
        assert_eq!((thick.length, thick.muscle, thick.mucosa), (own.length, own.muscle, own.mucosa));
        assert!((thick.cover_section / own.cover_section - thick.thickness / own.thickness).abs() < 1e-12);
        let short = Folds::asked("length:1.0,cover:0.6", own.length).unwrap();
        assert!((short.mucosa + short.ligament - 0.6).abs() < 1e-12 && (short.thickness - LAW_REST_THICKNESS_CM[1]).abs() < 1e-12);
    }

    /// A measure without a name, asked twice or of nothing is refused.
    #[test]
    fn folds_that_are_none_are_refused() {
        for text in ["", "1.4", "length:0", "length:-1", "girth:2", "length:1,length:2", "length:NaN"] {
            assert!(Folds::asked(text, 1.6).is_err(), "{text}");
        }
    }

    /**
        Longer folds sound lower at one strain, folds of a stiffer cover higher, and a deeper section moves the pitch without
        the length: each of the measures is one of its own. */
    #[test]
    fn each_measure_moves_the_pitch_by_itself() {
        let hz = |asked: &str| MeasuredLaw::of(Folds::asked(asked, LAW_REST_LENGTH_CM).unwrap()).with_its_section_as_measured().lowest_hz_at(0.1);
        let own = hz("length:1.6");
        assert!(hz("length:1.2,thickness:0.3,muscle:0.4,cover:0.4") > 1.1 * own);
        assert!(hz("stiffness:1.5") > 1.05 * own);
        assert!((hz("muscle:0.6,cover:0.6") / own - 1.0).abs() > 0.005);
    }
}
