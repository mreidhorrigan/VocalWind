/*
    The folds' length as their muscles move it (VocalWind's own; the owner, 5 December 2026, of the walls: "make sure a
    similar principle applies everywhere (nothing can press with infinite force)"). Where the folds' strain is paced
    (masses.rs Masses::paced) it is a state of their body, moved each step toward the strain the law lays at the pitch
    told. Two things bound how a muscle moves it. Its speed: no faster than the muscle shortens unloaded
    (LAW_SHORTENING_PER_S, the thyroarytenoid's, shortening the folds; LAW_LENGTHENING_PER_S, the cricothyroid's,
    lengthening them). And its force: a speed is a force's doing, and a muscle's force is neither made nor let go at
    once -- the fastest it changes is a twitch, whose contraction and whose half relaxation take alike (LAW_TWITCH_S)
    -- so that the speed a muscle moves the folds at is made and unmade no faster than its greatest in its twitch's
    time (PACE_SHORTENING_PER_S2, PACE_LENGTHENING_PER_S2). Until 6 December 2026 the speed alone was bounded: the folds
    came to the law's strain at their muscle's greatest speed and stopped in one step, a stop no force makes
    (research/VOCALWIND_DEEPER_MODELS.md, *The folds' length is moved, not laid*).

    Within both bounds the folds stand at the strain asked, to the bit. Beyond them they go toward it as fast as the
    bounds allow and still meet it at its own speed: no faster, over what is left, than their muscle can brake them
    from -- the square root of twice the rate times the distance, as any body a bounded force stops. A strain asked
    that stops dead while they follow it is passed by what their speed carries them, and come back to. */
use super::masses::{LAW_HALF_FORCE_S, LAW_LENGTHENING_PER_S, LAW_SHORTENING_PER_S, LAW_TWITCH_S};

/**
    The fastest the folds' shortening speed is made or unmade (strain a second squared): the thyroarytenoid's greatest
    speed in its twitch's contraction time. */
pub const PACE_SHORTENING_PER_S2: f64 = LAW_SHORTENING_PER_S / LAW_TWITCH_S;

/**
    The fastest their lengthening speed is (strain a second squared): the cricothyroid's greatest speed in its
    twitch's time -- unmeasured where the thyroarytenoid's is, and taken as longer than it by the two muscles' times to
    half their tetanic force, the cricothyroid's two parts' mean over the thyroarytenoid's (LAW_HALF_FORCE_S): designed. */
pub const PACE_LENGTHENING_PER_S2: f64 = LAW_LENGTHENING_PER_S * LAW_HALF_FORCE_S[0] / (LAW_TWITCH_S * MEAN_OF_TWO * (LAW_HALF_FORCE_S[1] + LAW_HALF_FORCE_S[2]));

/// The mean of two: half their sum.
const MEAN_OF_TWO: f64 = 0.5;

/// Twice: a body braked at a bounded rate over a distance comes from the square root of twice their product.
const TWICE: f64 = 2.0;

/**
    The folds' strain as their muscles move it: where they stand, at what speed, and the strain asked of them at the
    step before (the asked's own speed is read from it).

    `strain`: The strain the folds stand at.

    `speed`: Its speed (strain a second; lengthening positive). */
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Pace {
    pub strain: f64,
    pub speed: f64,
    asked: f64,
}

impl Pace {
    /// Standing at `strain`, at rest.
    pub fn at(strain: f64) -> Pace {
        Pace { strain, speed: 0.0, asked: strain }
    }

    /// The strain asked of them at the last step.
    pub fn asked(&self) -> f64 {
        self.asked
    }

    /// One step `dt` (s) toward the strain `asked`; the strain stood at after it.
    /*
        (the asked's own speed over the step)

        (the speeds the muscles can bring the folds to in the step: each muscle's speed made or unmade at its own
        rate -- one through rest by the one muscle's and then the other's -- and none past its greatest)

        (at the asked itself, where the muscles reach it in the step and come to its speed in the next)

        (else toward it as fast as they can be braked to its speed over what is left: the speed after which,
        the step taken, the rest is still enough -- `closing`, its square and twice its step's braking twice
        the rate times what is left) */
    pub fn step(&mut self, dt: f64, asked: f64) -> f64 {
        let (shortening, lengthening) = (PACE_SHORTENING_PER_S2, PACE_LENGTHENING_PER_S2);
        let its = (asked - self.asked) / dt;
        let speed = self.speed;
        let (least, most) = if speed < 0.0 {
            let to_rest = -speed / shortening;
            (speed - shortening * dt, if to_rest >= dt { speed + shortening * dt } else { lengthening * (dt - to_rest) })
        } else if speed > 0.0 {
            let to_rest = speed / lengthening;
            (if to_rest >= dt { speed - lengthening * dt } else { -shortening * (dt - to_rest) }, speed + lengthening * dt)
        } else {
            (-shortening * dt, lengthening * dt)
        };
        let (least, most) = (least.max(-LAW_SHORTENING_PER_S), most.min(LAW_LENGTHENING_PER_S));
        let rate = |speed: f64| if speed < 0.0 { shortening } else { lengthening };
        let reaching = (asked - self.strain) / dt;
        if reaching >= least && reaching <= most && (reaching - its).abs() <= rate(reaching) * dt {
            (self.strain, self.speed) = (asked, reaching);
        } else {
            let apart = self.strain - self.asked;
            let (toward, left) = (if apart > 0.0 { -1.0 } else { 1.0 }, apart.abs());
            let closing = |rate: f64| (rate * rate * dt * dt + TWICE * rate * left).sqrt() - rate * dt;
            let (by_shortening, by_lengthening) = (its + toward * closing(shortening), its + toward * closing(lengthening));
            let wanted = if by_shortening < 0.0 {
                by_shortening
            } else if by_lengthening > 0.0 {
                by_lengthening
            } else {
                0.0
            };
            self.speed = wanted.max(least).min(most);
            self.strain += self.speed * dt;
        }
        self.asked = asked;
        self.strain
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const DT: f64 = 1.0 / 240_000.0;


    /**
        A strain their muscles can follow -- a vibrato's, 0.8 % of the folds' length either way 5.5 times a second,
        from its turn: 0.28 a second and 9.6 a second squared at the most -- the folds stand at, each step, to the bit. */
    #[test]
    fn the_folds_stand_at_a_strain_their_muscles_follow() {
        let (extent, hz) = (0.008, 5.5);
        let vibrato = |k: usize| 0.2 + extent * (2.0 * std::f64::consts::PI * hz * k as f64 * DT).cos();
        let (fastest, rate) = (2.0 * std::f64::consts::PI * hz * extent, (2.0 * std::f64::consts::PI * hz).powi(2) * extent);
        assert!(fastest < LAW_LENGTHENING_PER_S && rate < PACE_LENGTHENING_PER_S2 && rate < PACE_SHORTENING_PER_S2, "{fastest} a second, {rate} a second squared");
        let mut pace = Pace::at(vibrato(0));
        for k in 1..(1.0 / DT) as usize {
            assert_eq!(pace.step(DT, vibrato(k)), vibrato(k), "step {k}");
        }
    }

    /**
        A strain asked at once -- 15 % of the folds' length shorter, or longer, as the law lays where the cover hangs
        slack -- is gone to at the muscle's greatest speed and no faster, that speed made and unmade at the muscle's
        rate and no faster, and met at rest: never passed, and stood at to the bit. */
    #[test]
    fn a_strain_asked_at_once_is_gone_to_at_the_muscles_speed_and_met_at_rest() {
        for (jump, greatest, rate) in [(-0.15, LAW_SHORTENING_PER_S, PACE_SHORTENING_PER_S2), (0.15, LAW_LENGTHENING_PER_S, PACE_LENGTHENING_PER_S2)] {
            let mut pace = Pace::at(0.0);
            let (mut fastest, mut sharpest, mut passed, mut arrived) = (0.0f64, 0.0f64, false, None);
            for k in 0..(0.3 / DT) as usize {
                let before = pace.speed;
                let strain = pace.step(DT, jump);
                fastest = fastest.max(pace.speed.abs());
                sharpest = sharpest.max((pace.speed - before).abs() / DT);
                passed |= (strain - jump) * jump > 0.0;
                if arrived.is_none() && strain == jump {
                    arrived = Some(k as f64 * DT);
                }
            }
            println!("a strain of {jump}: reached in {:?} s at {fastest} a second at the most, its speed changed {sharpest} a second squared at the most", arrived);
            assert!(fastest <= greatest && fastest > 0.99 * greatest, "{jump}: {fastest} a second at the most");
            assert!(sharpest <= rate * (1.0 + 1e-9) && sharpest > 0.99 * rate, "{jump}: its speed changed {sharpest} a second squared at the most");
            assert!(!passed && pace.strain == jump && pace.speed == 0.0, "{jump}: stands at {} at {} a second", pace.strain, pace.speed);
        }
    }

    /**
        A strain followed that stops dead -- lengthening at 1 a second, then held -- is passed by what the folds'
        speed carries them, that speed squared over twice their rate, and come back to and stood at; a strain that
        starts at once is fallen behind by as much, and caught up with. */
    #[test]
    fn a_strain_that_stops_dead_is_passed_by_what_the_folds_speed_carries_them() {
        let (speed, moving, held) = (1.0, (0.2 / DT) as usize, (0.3 / DT) as usize);
        let asked = |k: usize| speed * k.min(moving) as f64 * DT;
        let mut pace = Pace::at(0.0);
        let (mut behind, mut beyond, mut sharpest, mut followed) = (0.0f64, 0.0f64, 0.0f64, false);
        for k in 1..=moving + held {
            let before = pace.speed;
            let strain = pace.step(DT, asked(k));
            sharpest = sharpest.max((pace.speed - before).abs() / DT);
            behind = behind.max(asked(k) - strain);
            beyond = beyond.max(strain - asked(k));
            followed |= k == moving && strain == asked(k);
        }
        let carried = speed * speed / (TWICE * PACE_LENGTHENING_PER_S2);
        println!("behind {behind} and beyond {beyond} at the most, for {carried}; its speed changed {sharpest} a second squared at the most");
        assert!(followed, "not at the strain asked as it stopped");
        assert!((behind / carried - 1.0).abs() < 0.01 && (beyond / carried - 1.0).abs() < 0.01, "behind {behind}, beyond {beyond}, for {carried}");
        assert!(sharpest <= PACE_SHORTENING_PER_S2 * (1.0 + 1e-9));
        assert!(pace.strain == asked(moving) && pace.speed == 0.0, "stands at {} at {} a second", pace.strain, pace.speed);

    }
}
