/*!
    What is asked of the tract's walls, and how they come to it (research/VOCALWIND_DEEPER_MODELS.md, 7, *The walls are
    moved, not laid*). A score's frames say where every wall is asked to be. Laid there as asked, a wall has no weight and
    its muscles no end of strength: whatever leaps in what is asked -- a passage ruled shut a millimetre before its walls
    meet, a contact going from one cutting plane to the next, a hand on a player's slider -- leaps in the air, which cracks
    as no throat's does. A wall has a mass, a loss and a spring, as its tissue was measured to have:

    ```text
    m x'' + b x' + k (x - asked) = the air's pressure on it
    ```

    What the air's pressure does of that the passive core steps with the air (`Section::gives_more`). This is the rest, the
    muscles': they say where its spring rests, and it comes there as its weight lets it. The equation is linear, so the two
    add up. The three walls measured are each within 7 % of critically damped, and it is taken as that.

    And a muscle shortens no faster than it can: where its spring rests goes no faster than the fastest any part of a mouth was
    measured to go (`Flesh::within_reach`). No speech comes near that; it is what a leap in what is asked is held to.

    One law for all that moves, whichever part of a body it is, laid where every score, player and engine hands its frames
    over (v24::synth::Stepper): the pharynx's and the mouth's sections, the velic port, and the folds' and the breath's
    settings with them, so that all keep their time with each other. What is asked and held is stood at, to the bit; what is
    asked at once is come to in the tissue's own time, and never passed.

    One contact, too, for all that meets. Walls on their way together leave open what lies between them until they touch;
    pressed on, they give way softly (`Section::pressed_cm2`). Their muscles know nothing of the wall they are to meet: they
    are drawn through it, as far as they were asked to go, until it stops them, and what flesh settles to under them is what
    comes after. (Drawn only to there, a wall crept up to the other and met it late or, in a trill's strike, not at all.)
    Walls that have met hold on to each other: wet flesh drawn apart stays shut until its walls would stand a millimetre from
    each other, and parts over the next (`Section::clings_cm2`, which the geometry tells of every posture: sections.rs). So a
    passage shuts as slowly as its walls come together, and opens at once, as a voice's do; which of the two it is doing is
    remembered here, a section at a time (`Flesh::met`).

    And a tongue is muscle, which keeps its size: what it gives up in one place it takes in another, and the air it moves is no more
    than what the walls about it make room for. A tongue drawn by its settings keeps no such account -- its body raised by 2 mm
    alone took 2 to 4 cm3 of a mouth's 40 to 70, and from one vowel to the next, each scanned on its own, it swelled by as much as 18 --,
    and behind shut lips that was a [b]'s pressure at 14,000 dPa over lungs at 9,500, an ejective with no voice in it. So of
    what the passages change by, what the walls made no room for is the tongue's drawing and no wall's motion, as its planes' own is
    (`Section::anew_cm2`), every passage's share of it by how much air it holds (`Flesh::swollen`). */
use musebots_registry::arithmetic::{PAIR, SIX, THREE};
use super::glottis::NUM_CONTROL_PARAMS;
use super::tract::SETTLES;
use super::tube::{planes_part, Section, Tube, FIRST_NOSE_SECTION, FIRST_PHARYNX_SECTION, MIN_AREA_CM2, NASAL_APERTURES, NUM_PHARYNX_MOUTH_SECTIONS, VELIC_PORT_SECTIONS};

include!(concat!(env!("OUT_DIR"), "/tract-v24-flesh.rs"));

/**
    The measures of a section its walls carry: what they leave open where they have not met, how far shut that is, how much
    less flesh that has met leaves open, the air beside the passage and the air under the tongue's tip, its length, its shape,
    its planes' own motion's sum, how much it gives, and how hard its muscles press it in. */
const MEASURES: usize = 10;
/// The place of a section's length among them.
const LENGTH: usize = 5;

/// How many sections move.
const MOVING: usize = NUM_PHARYNX_MOUTH_SECTIONS + VELIC_PORT_SECTIONS + NASAL_APERTURES.len();

/// A passage is as open as its walls leave it where a contact holds no more of it than this (cm2).
const FREED_CM2: f64 = 1e-6;

/// As near as a thing comes to what is asked and held before it is there, of its own unit.
const THERE: f64 = 1e-12;

/// Twice: a critically damped body's loss over its mass is twice its rate, and it follows a steady motion two of its times behind.
const TWICE: f64 = 2.0;

/// The pharynx's and the mouth's sections.
fn mouth() -> std::ops::Range<usize> {
    FIRST_PHARYNX_SECTION..FIRST_PHARYNX_SECTION + NUM_PHARYNX_MOUTH_SECTIONS
}

/// Moving walls of the voice including the velic port, nasal valve and nares.
fn moving() -> impl Iterator<Item = usize> {
    mouth()
        .chain(FIRST_NOSE_SECTION..FIRST_NOSE_SECTION + VELIC_PORT_SECTIONS)
        .chain(NASAL_APERTURES)
}

/**
    One thing led: where it was asked to be, where it stands, and how fast it goes (its unit a second). */
#[derive(Clone, Copy, Debug, Default, PartialEq)]
struct Led {
    asked: f64,
    stands: f64,
    goes: f64,
}

impl Led {
    fn at(asked: f64) -> Led {
        Led { asked, stands: asked, goes: 0.0 }
    }

    /**
        `dt` (s) on, what is asked of it going in a straight line to `asked`, by its own law at `rate` (1/s), solved: behind a
        steady motion by twice its time, and what it is off that by going as a critically damped body's does. */
    fn on(&mut self, asked: f64, dt: f64, rate: f64) -> f64 {
        let speed = (asked - self.asked) / dt;
        let behind = TWICE * speed / rate;
        let off = self.stands - self.asked + behind;
        let turns = self.goes - speed + rate * off;
        let left = (-rate * dt).exp();
        let now = (off + turns * dt) * left;
        self.asked = asked;
        self.stands = asked - behind + now;
        self.goes = speed + turns * left - rate * now;
        if speed == 0.0 && (self.stands - asked).abs() < THERE && self.goes.abs() < THERE * rate {
            (self.stands, self.goes) = (asked, 0.0);
        }
        self.stands
    }
}

/**
    The tract's walls, and the folds' and the breath's settings, as they come to what is asked of them.

    `led`: Each moving section's measures in turn, the incisors' place and the tip's sides, and the glottis's controls.

    `asked`: The tube asked for last, its own planes' motion summed since the start on its sections (`Section::anew_cm2`).

    `met`: Whether each moving section's walls have met and not yet let each other go. */
#[derive(Clone, Debug)]
pub struct Flesh {
    led: Vec<Led>,
    asked: Tube,
    met: [bool; MOVING],
}

impl Flesh {
    /// Standing at `tube` and `glottis`, at rest.
    pub fn at(tube: &Tube, glottis: &[f64; NUM_CONTROL_PARAMS]) -> Flesh {
        let mut asked = tube.clone();
        asked.section.iter_mut().for_each(|s| s.anew_cm2 = 0.0);
        let led = Flesh::measures(&asked, glottis).map(Led::at).collect();
        let met = std::array::from_fn(|k| moving().nth(k).is_some_and(|i| asked.section[i].pressed_cm2 > 0.0));
        Flesh { led, asked, met }
    }

    /// Every measure of a tube and its glottis's controls that something moves, in one order (`laid`).
    fn measures<'a>(tube: &'a Tube, glottis: &'a [f64; NUM_CONTROL_PARAMS]) -> impl Iterator<Item = f64> + 'a {
        let of = |s: &Section| -> [f64; MEASURES] { [s.area_cm2, s.pressed_cm2, s.clings_cm2, s.cut_off_cm2, s.under_cm2, s.length_cm, s.shape, s.anew_cm2, s.gives_more, s.pressed_in_dpa] };
        moving().flat_map(move |i| of(&tube.section[i])).chain([tube.incisor_pos_cm, tube.tongue_tip_side_elevation]).chain(glottis.iter().copied())
    }

    /**
        A frame on: what is asked of them gone to `tube` and `glottis` in `dt` (s), and where they have come to by their own
        rate, `rate` (1/s; none, 0: laid where they are asked to be). Each section's planes' own motion comes summed since the
        start (`Section::anew_cm2`), its passage and how far shut it is as one opening (`lay`). */
    pub fn on(&mut self, tube: &Tube, glottis: &[f64; NUM_CONTROL_PARAMS], dt: f64, rate: f64) -> (Tube, [f64; NUM_CONTROL_PARAMS]) {
        let counted = crate::tally::Bracket::at(0);
        let mut next = tube.clone();
        for i in moving() {
            next.section[i].anew_cm2 = planes_part(&self.asked.section[i], &tube.section[i]);
        }
        let swollen = tube.room_cm3.map_or(0.0, |room_cm3| self.swollen(&next, room_cm3));
        for i in moving() {
            let s = &mut next.section[i];
            s.anew_cm2 += self.asked.section[i].anew_cm2 + if mouth().contains(&i) { swollen * s.area_cm2 } else { 0.0 };
        }
        self.asked = next.clone();
        let mut controls = *glottis;
        let mut stood: Vec<f64> = Flesh::measures(&next, glottis).collect();
        if rate > 0.0 {
            self.within_reach(&mut stood, dt);
            self.led.iter_mut().zip(&mut stood).for_each(|(led, own)| *own = led.on(*own, dt, rate));
        }
        self.lay(&stood, &mut next, &mut controls);
        counted.end(crate::tally::Piece::Flesh, 0);
        (next, controls)
    }

    /**
        How much the air behind the teeth has grown in a frame (`next`, its planes' own motion of this frame alone on its sections)
        beyond what the walls made room for, `room_cm3`, as a share of what its passages hold: what a tongue that keeps its size did not do. */
    fn swollen(&self, next: &Tube, room_cm3: f64) -> f64 {
        let behind = |tube: &Tube, of: &dyn Fn(&Section) -> f64| -> f64 {
            let mut from = 0.0;
            tube.section[mouth()].iter().map(|s| { from += s.length_cm; (tube.incisor_pos_cm - (from - s.length_cm)).clamp(0.0, s.length_cm) * of(s) }).sum()
        };
        let whole = |s: &Section| s.area_cm2 + s.cut_off_cm2;
        let grown = behind(next, &|s| whole(s) - s.anew_cm2) - behind(&self.asked, &whole);
        (grown - room_cm3) / behind(next, &|s| s.area_cm2)
    }

    /**
        What is asked of every section, as far as muscles can have gone toward it in `dt` (s): its walls apart or together no
        faster than the fastest measured, across the widest mouth, and none of the tract's length further along than that. A
        section goes its share of the way whole, so that its measures keep to each other; what its planes do of themselves
        (`Section::anew_cm2`) is no wall's way. */
    fn within_reach(&self, asked: &mut [f64], dt: f64) {
        let most = FASTEST_CM_PER_S * dt;
        let held = |own: &mut f64, led: &Led, far: f64, most: f64| {
            if far > most {
                *own = led.asked + most / far * (*own - led.asked);
            }
        };
        let (mut along, mut furthest) = (0.0, 0.0f64);
        for (own, led) in asked.chunks_exact_mut(MEASURES).zip(self.led.chunks_exact(MEASURES)).take(MOVING) {
            let [area, pressed, _, beside, _, length, _, planes, _, _]: [f64; MEASURES] = std::array::from_fn(|m| own[m] - led[m].asked);
            let far = (area - pressed / SETTLES + beside - planes).abs();
            own.iter_mut().zip(led).for_each(|(own, led)| held(own, led, far, WIDEST_CM * most));
            along += length;
            furthest = furthest.max(f64::abs(along));
        }
        let lengths = (0..MOVING).map(|k| k * MEASURES + LENGTH).chain([MOVING * MEASURES]);
        lengths.for_each(|k| held(&mut asked[k], &self.led[k], furthest, most));
    }

    /**
        The measures laid back on a tube and a glottis's controls. A passage on its way to shutting is as open as its walls
        leave it, and shut where that is under nothing, each on its way to where its muscles would have it with no other
        there; once they have met it is shut until they are drawn as far apart as flesh holds on, and then parts, until what
        held it holds no more of it. What its walls leave between them and the passage does not is air beside it
        (`Section::cut_off_cm2`). */
    fn lay(&mut self, stood: &[f64], tube: &mut Tube, glottis: &mut [f64; NUM_CONTROL_PARAMS]) {
        let mut left = stood;
        for (i, met) in moving().zip(&mut self.met) {
            let (own, rest) = left.split_at(MEASURES);
            let s = &mut tube.section[i];
            let (unmet, clings) = (own[0] - own[1] / SETTLES, own[2]);
            *met = if *met { clings > FREED_CM2 } else { unmet <= 0.0 };
            let opening = if *met { own[0] - own[1] - clings } else { unmet };
            let area = opening.max(MIN_AREA_CM2);
            (s.area_cm2, s.pressed_cm2, s.clings_cm2) = (area, area - opening, 0.0);
            s.cut_off_cm2 = own[3].max(0.0) + (own[0] - area).max(0.0);
            (s.under_cm2, s.length_cm, s.shape, s.anew_cm2, s.gives_more, s.pressed_in_dpa) = (own[4].clamp(0.0, s.cut_off_cm2), own[5], own[6], own[7], own[8], own[9]);
            s.volume_cm3 = s.area_cm2 * s.length_cm;
            left = rest;
        }
        (tube.incisor_pos_cm, tube.tongue_tip_side_elevation) = (left[0], left[1]);
        glottis.copy_from_slice(&left[PAIR..]);
    }
}

/**
    What muscles that press a wall in, or draw it out, by so much (dPa) lose by its motion (dyn s/cm3): one that shortens pulls
    the less the faster it goes (A. V. Hill 1938), here in a straight line, and not at all at the fastest a part of a mouth
    goes. So what they press on, let go of at once, flies no faster than flesh does. */
pub fn slows(pressed_dpa: f64) -> f64 {
    pressed_dpa.abs() / FASTEST_CM_PER_S
}

/// How far behind a steady motion walls of this rate (1/s) follow it (s): nothing where they are laid.
pub fn follows_s(rate: f64) -> f64 {
    if rate > 0.0 { TWICE / rate } else { 0.0 }
}

/**
    Where walls of this rate (1/s) stand, their steady lateness (`follows_s`) allowed for, by what is asked of them at two
    instants beside that one: how long after it each is (s), and its weight, the heavier last. What was asked `s` before
    weighs on where a critically damped body stands as r^2 s exp(-r s); of anything asked that goes no less smoothly than a
    cubic, Gauss's rule for that weight tells it whole. */
pub fn stands_by(rate: f64) -> [(f64, f64); PAIR] {
    if rate <= 0.0 {
        return [(0.0, 0.0), (0.0, 1.0)];
    }
    let root = THREE.sqrt();
    [-root, root].map(|side| ((side - 1.0) / rate, (THREE + side) / SIX))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::v24::tissue::muscled_per_s;

    const FRAME_S: f64 = 1.0 / 436.0;
    const ROUNDING: f64 = 1e-12;
    const AT_REST: [f64; NUM_CONTROL_PARAMS] = [0.0; NUM_CONTROL_PARAMS];
    const SECTION: usize = FIRST_PHARYNX_SECTION + NUM_PHARYNX_MOUTH_SECTIONS - 1;

    /** A tongue raised from one shape to another moves no more air than its walls make room for, however much smaller or larger it is drawn there, and
    the passages are as they were drawn. */
    #[test]
    fn a_tongue_keeps_its_size() {
        const FRAMES: usize = 30;
        let voices = crate::blend::Voices::read(&crate::blend::voices_file()).unwrap();
        let mut tract = crate::v24::speaker::Speaker::read(&voices.file(&crate::blend::synthesis_home(), "JD2").unwrap()).unwrap().tract;
        let [low, high] = ["a", "I"].map(|name| tract.shape(name).unwrap());
        tract.calculate(&low);
        let mut tube = Tube::new();
        tube.set_from_tract(&tract.tube());
        let mut flesh = Flesh::at(&tube, &AT_REST);
        let (mut drawn, mut moved, mut room, mut was, mut before) = (0.0, 0.0, 0.0, tube.clone(), low);
        let air = |tube: &Tube| -> f64 { tube.section[mouth()].iter().map(|s| (s.area_cm2 + s.cut_off_cm2) * s.length_cm).sum() };
        for frame in 1..=FRAMES {
            let share = frame as f64 / FRAMES as f64;
            let shape = std::array::from_fn(|k| low[k] + share * (high[k] - low[k]));
            tract.calculate_after(&before, &shape);
            tube.set_from_tract(&tract.tube());
            let now = flesh.on(&tube, &AT_REST, FRAME_S, 0.0).0;
            let grown = air(&now) - air(&was);
            let planes: f64 = mouth().map(|i| (now.section[i].anew_cm2 - was.section[i].anew_cm2) * now.section[i].length_cm).sum();
            (drawn, moved, room) = (drawn + grown, moved + grown - planes, room + tube.room_cm3.unwrap());
            assert!(mouth().all(|i| now.section[i].area_cm2 == tube.section[i].area_cm2.max(MIN_AREA_CM2)), "frame {frame}");
            (was, before) = (now, shape);
        }
        assert!((drawn - room).abs() > 5.0, "drawn {drawn:.2} cm3 larger where its walls made room for {room:.2}: no test");
        assert!((moved - room).abs() < 0.1 * (drawn - room).abs(), "{moved:.2} cm3 of air moved where there was room for {room:.2}, {drawn:.2} drawn");
    }

    /// What is asked and held is stood at, to the bit; what is asked at once is come to and never passed, by the same way whether a frame is gone in one step or in many.
    #[test]
    fn a_leap_is_come_to_and_never_passed() {
        const PARTS: usize = 7;
        const FRAMES: usize = 60;
        let rate = muscled_per_s();
        let (mut whole, mut parts) = (Led::at(0.0), Led::at(0.0));
        assert_eq!((0..FRAMES).map(|_| whole.on(0.0, FRAME_S, rate)).collect::<Vec<_>>(), [0.0; FRAMES]);
        let mut last = 0.0;
        for frame in 0..FRAMES {
            let stands = whole.on(1.0, FRAME_S, rate);
            for k in 1..=PARTS {
                parts.on(if frame == 0 { k as f64 / PARTS as f64 } else { 1.0 }, FRAME_S / PARTS as f64, rate);
            }
            assert!(stands >= last && stands <= 1.0, "frame {frame}: {last} -> {stands}");
            assert!((stands - parts.stands).abs() < ROUNDING, "frame {frame}: {stands} in one step, {} in {PARTS}", parts.stands);
            last = stands;
        }
        assert_eq!((last, whole.goes), (1.0, 0.0));
    }

    /// A muscle's whole pull, whichever way, is spent at the fastest flesh goes, and none of it at rest.
    #[test]
    fn a_pull_is_spent_at_the_fastest_flesh_goes() {
        for pull in [-191_000.0, 24_500.0] {
            assert!((slows(pull) * FASTEST_CM_PER_S - f64::abs(pull)).abs() < ROUNDING * f64::abs(pull));
        }
        assert_eq!(slows(0.0), 0.0);
    }

    /// A steady motion is followed as far behind as `follows_s` says.
    #[test]
    fn a_steady_motion_is_followed_at_its_own_distance() {
        const SPEED: f64 = 3.0;
        const FRAMES: usize = 200;
        let rate = muscled_per_s();
        let mut led = Led::at(0.0);
        let stands = (1..=FRAMES).map(|k| led.on(SPEED * k as f64 * FRAME_S, FRAME_S, rate)).last().unwrap();
        assert!((stands - SPEED * (FRAMES as f64 * FRAME_S - follows_s(rate))).abs() < ROUNDING);
        assert_eq!(follows_s(0.0), 0.0);
    }

    /// Two instants of what is asked say where the walls stand when they are to be there, of a motion as smooth as a cubic; and laid walls stand where they are asked.
    #[test]
    fn two_instants_tell_where_the_walls_stand() {
        const FRAMES: usize = 200;
        const PARTS: usize = 50;
        let asked = |s: f64| 1.0 - 30.0 * s + 2.0e3 * s * s - 9.0e4 * s * s * s;
        for rate in [muscled_per_s(), 2.0 * muscled_per_s()] {
            let dt = FRAME_S / PARTS as f64;
            let from = -(FRAMES as f64) * FRAME_S;
            let mut led = Led::at(asked(from));
            let stands = (1..=FRAMES * PARTS).map(|k| led.on(asked(from + k as f64 * dt), dt, rate)).last().unwrap();
            let told: f64 = stands_by(rate).iter().map(|(after, weight)| weight * asked(after - follows_s(rate))).sum();
            assert!((stands - told).abs() < 1e-4, "{stands} beside {told}");
        }
        assert_eq!(stands_by(0.0)[1], (0.0, 1.0));
    }

    /**
        However far it is asked to go at once, a passage opens no faster than the fastest muscle would open the widest mouth, and is
        come to at last, to the bit. A contact's cut, which is no wall's way, goes by the walls' own rate alone; and what is asked no
        faster than that is followed as if nothing held it. */
    #[test]
    fn no_wall_outruns_the_fastest_muscle() {
        const FRAMES: usize = 120;
        const FROM_CM2: f64 = 0.5;
        const TO_CM2: f64 = 12.5;
        const CUT_CM2: f64 = 1.0;
        const SPOKEN_CM2_PER_S: f64 = 100.0;
        let rate = muscled_per_s();
        let open = |area: f64, beside: f64| {
            let mut tube = Tube::new();
            let s = &mut tube.section[SECTION];
            (s.area_cm2, s.cut_off_cm2) = (area, beside);
            s.volume_cm3 = area * s.length_cm;
            tube
        };
        let on = |flesh: &mut Flesh, tube: &Tube| flesh.on(tube, &AT_REST, FRAME_S, rate).0.section[SECTION].area_cm2;
        let (mut leaps, mut last) = (Flesh::at(&open(FROM_CM2, 0.0), &AT_REST), FROM_CM2);
        for frame in 0..FRAMES {
            let now = on(&mut leaps, &open(TO_CM2, 0.0));
            assert!(now >= last && now - last <= FASTEST_CM_PER_S * WIDEST_CM * FRAME_S * (1.0 + ROUNDING), "frame {frame}: {last} -> {now} cm2");
            last = now;
        }
        assert_eq!(last, TO_CM2);
        let (mut cut, mut led) = (Flesh::at(&open(TO_CM2, 0.0), &AT_REST), Led::at(TO_CM2));
        assert_eq!(on(&mut cut, &open(TO_CM2 - CUT_CM2, CUT_CM2)), led.on(TO_CM2 - CUT_CM2, FRAME_S, rate));
        let (mut spoken, mut led) = (Flesh::at(&open(FROM_CM2, 0.0), &AT_REST), Led::at(FROM_CM2));
        for k in 1..=FRAMES / 2 {
            let asked = FROM_CM2 + SPOKEN_CM2_PER_S * FRAME_S * k as f64;
            assert_eq!(on(&mut spoken, &open(asked, 0.0)), led.on(asked, FRAME_S, rate));
        }
    }

    /// A tube whose last section's walls stand so far apart (cm), a lens as wide as a mouth, as the geometry tells it (sections.rs): open until they touch, and where they had met only from a millimetre on, all of it a millimetre further.
    fn lips(apart_cm: f64) -> Tube {
        const WIDE_CM: f64 = 2.0;
        const HELD_CM: f64 = 0.1;
        let mut tube = Tube::new();
        let opening = WIDE_CM * if apart_cm > 0.0 { apart_cm } else { SETTLES * apart_cm };
        let parted = if apart_cm < HELD_CM { WIDE_CM * (apart_cm - HELD_CM) } else { WIDE_CM * apart_cm * ((apart_cm - HELD_CM) / HELD_CM).min(1.0) };
        let s = &mut tube.section[SECTION];
        (s.area_cm2, s.pressed_cm2, s.clings_cm2) = (opening.max(MIN_AREA_CM2), (-opening).max(0.0), opening - parted);
        s.volume_cm3 = s.area_cm2 * s.length_cm;
        tube
    }

    /**
        Walls that come together leave their passage open until they touch and are then shut; drawn apart they hold until they
        are a millimetre from each other, part over the next, and are as open again as they stand. What the passage and the air
        beside it hold together goes on through both as smoothly as the walls. */
    #[test]
    fn a_passage_shuts_as_its_walls_meet_and_parts_as_flesh_that_has_met() {
        const WAY_CM: f64 = 0.4;
        const FRAMES: usize = 120;
        const AIR_CM2: f64 = 1e-9;
        for rate in [0.0, muscled_per_s()] {
            let apart = |k: usize| WAY_CM * (std::f64::consts::PI * k as f64 / FRAMES as f64).cos() + 0.5 * WAY_CM;
            let way = |k: usize| if k <= FRAMES { apart(k) } else { apart(2 * FRAMES - k) };
            let mut flesh = Flesh::at(&lips(way(0)), &AT_REST);
            let (mut shut, mut parted) = (None, None);
            for k in 1..=3 * FRAMES {
                let (tube, _) = flesh.on(&lips(way(k.min(2 * FRAMES))), &AT_REST, FRAME_S, rate);
                let s = &tube.section[SECTION];
                let asked = Flesh::measures(&flesh.asked, &AT_REST);
                let led: Vec<f64> = flesh.led.iter().zip(asked).map(|(led, asked)| if rate > 0.0 { led.stands } else { asked }).skip((NUM_PHARYNX_MOUTH_SECTIONS - 1) * MEASURES).take(MEASURES).collect();
                assert!((s.area_cm2 + s.cut_off_cm2 - led[0].max(s.area_cm2)).abs() < AIR_CM2, "frame {k}: {} open and {} beside it, of {}", s.area_cm2, s.cut_off_cm2, led[0]);
                let open = s.area_cm2 > MIN_AREA_CM2;
                match (shut, parted) {
                    (None, _) if open => assert!((s.area_cm2 - (led[0] - led[1] / SETTLES)).abs() < ROUNDING, "frame {k}: open by {} as its walls come together, which stand {} apart", s.area_cm2, led[0]),
                    (None, _) => shut = Some(led[0] - led[1] / SETTLES),
                    (Some(_), None) if open => parted = Some(led[0] - led[1]),
                    _ => {}
                }
            }
            let (shut, parted) = (shut.expect("shut"), parted.expect("parted"));
            assert!(shut <= MIN_AREA_CM2 && parted > lips(0.1).section[SECTION].area_cm2, "shut at {shut} cm2 of its walls' opening, parted at {parted}");
            let (end, _) = flesh.on(&lips(way(2 * FRAMES)), &AT_REST, FRAME_S, rate);
            assert_eq!(end.section[SECTION].area_cm2, lips(way(0)).section[SECTION].area_cm2);
            assert!(!flesh.met.iter().any(|&met| met));
        }
    }
}
