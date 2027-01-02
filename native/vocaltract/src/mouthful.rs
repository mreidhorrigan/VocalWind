/*!
    The air a mouth holds, as its tongue is moved. A tongue is muscle, which no pressure a body makes can press smaller: what it
    gives up in one place it takes in another. So while the tongue alone is moved the air over it keeps its volume, and
    when the jaw, the hyoid or the larynx moves too the air gains what they make room for: what the mouth's floor and the
    throat's walls sweep (`Mouthful::astray_cm3`). A tongue put where three coils say, its root left behind, was laid
    against the soft palate for 3 cm, and a [t] said beside [u] kept half the air its scan had
    (research/VOICE_ACCENTS_AND_LAUGH_PLAN.md, "Said as people normally say it"). */
use crate::geometry::P3;
use crate::v24::tract::{TractTube, VocalTract};
use musebots_registry::arithmetic::PAIR;

/** A mouth as it stood: its air, from the glottis to the front teeth, what lies under and beside the tongue with it (cm3), and the walls about
its tongue. */
#[derive(Clone, Debug, PartialEq)]
pub struct Mouthful {
    air_cm3: f64,
    walls: [Vec<P3>; PAIR],
}

/// A tube's air from the glottis to the front teeth, and what of it lies under or beside the tongue (cm3).
pub fn air_cm3(tube: &TractTube) -> f64 {
    let mut from = 0.0;
    let mut air = 0.0;
    for ((&long, area), beside) in tube.length_cm.iter().zip(&tube.area_cm2).zip(&tube.cut_off_cm2) {
        air += (tube.incisor_pos_cm - from).clamp(0.0, long) * (area + beside);
        from += long;
    }
    air
}

impl Mouthful {
    /// A mouth's, as it stands.
    pub fn of(tract: &VocalTract) -> Mouthful {
        Mouthful { air_cm3: air_cm3(&tract.tube()), walls: tract.about_the_tongue() }
    }

    /// How much more air a mouth holds than its walls have made room for since (cm3): what its tongue has lost, which it cannot.
    pub fn astray_cm3(&self, tract: &VocalTract) -> f64 {
        air_cm3(&tract.tube()) - self.air_cm3 - tract.room_since(&self.walls)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::v24::speaker::Speaker;
    use crate::v24::tract::{HX, HY, TBX, TCX};

    /** A mouth that stands is not astray; one whose tongue's middle alone goes forward has lost what of it was behind, or found it; and one whose larynx
    alone is lowered holds more air, for which its walls have made the room, but for what the scan's own model of them leaves. */
    #[test]
    fn a_tongue_moved_by_one_of_its_settings_is_another_size() {
        let voices = crate::blend::Voices::read(&crate::blend::voices_file()).unwrap();
        let mut tract = Speaker::read(&voices.file(&crate::blend::synthesis_home(), "JD2").unwrap()).unwrap().tract;
        let shape = tract.shape("@").unwrap();
        tract.calculate(&shape);
        let mouth = Mouthful::of(&tract);
        assert!(mouth.astray_cm3(&tract).abs() < 1e-9);
        let mut moved = |settings: &[(usize, f64)]| {
            let mut to = shape;
            settings.iter().for_each(|&(k, by)| to[k] += by);
            tract.calculate(&to);
            (mouth.astray_cm3(&tract), air_cm3(&tract.tube()) - mouth.air_cm3)
        };
        let (fuller, _) = moved(&[(TCX, -0.8), (TBX, -0.8)]);
        assert!(fuller < -3.0, "a tongue drawn back whole but for its root fills the throat: {fuller:.1} cm3");
        let (left, gained) = moved(&[(HY, -0.3), (HX, 0.1)]);
        assert!(gained > 1.0 && left < gained, "{left:.1} of {gained:.1} cm3");
    }
}
