/*!
    A jet's turbulence as it is held and as it sounds, in whatever unit of pressure its power is given: the voice's jets
    (jet.rs) and a wind player's, at a reed or between brass lips (native/openwind src/tract/column/jet.rs), are stepped by it. */
use super::{JET_CORNER_LEAST_HZ, JET_NYQUIST_SHARE, JET_PINK_BEYOND, JET_RETUNE};
use std::f64::consts::PI;
use musebots_registry::arithmetic::{HALF, PAIR, TWO};
use musebots_registry::units::DECADE;

/// The shares by which turbulence moves a step toward what its jet makes, as it strengthens and as it weakens.
pub(super) fn shares(times_s: [f64; PAIR], rate_hz: f64) -> [f64; PAIR] {
    times_s.map(|s| 1.0 - (-1.0 / (s * rate_hz)).exp())
}

/// What a jet makes where it strikes, `on` its force a natural-log band as a share of its momentum's flux and `push` that flux over the area struck: its pressure's power a band, and its corner (Hz), `strouhal` that of its speed over its passage's hydraulic diameter.
pub(super) fn struck([on, strouhal]: [f64; PAIR], push: f64, speed: f64, diameter: f64) -> (f64, f64) {
    ((on * push).powi(2), strouhal * speed / diameter)
}

/// Turbulence as it is held: its power (a pressure's, squared, a natural-log band under its corner), the corner it was made at (`tuned`, the natural logarithm of Hz: Jet's), and its noise's filters.
#[derive(Clone, Debug)]
pub(super) struct Held {
    pub(super) power: f64,
    tuned: f64,
    noise: Falling,
}

impl Held {
    pub(super) fn new(noise: Falling) -> Held {
        Held { power: 0.0, tuned: 0.0, noise }
    }

    pub(super) fn rest(&mut self) {
        self.noise.rest();
        (self.power, self.tuned) = (0.0, 0.0);
    }

    /// One step toward `target` at `corner`, from `white`: its pressure. At rest again once nothing is left of what it held.
    pub(super) fn step(&mut self, (target, corner): (f64, f64), shares: [f64; PAIR], rate_hz: f64, white: f64) -> f64 {
        if target == 0.0 && self.power < f64::MIN_POSITIVE {
            self.rest();
            return 0.0;
        }
        stir(&mut self.power, &mut self.tuned, target, corner.max(JET_CORNER_LEAST_HZ), shares);
        self.power.sqrt() * self.noise.step(self.tuned.exp().max(JET_CORNER_LEAST_HZ), rate_hz, white)
    }
}

/// Turbulence held, a step on: its power by its share (as it strengthens, as it weakens) toward `target`, and the frequency it was made at (`tuned`, a natural logarithm) by what the jet makes now, at `at`, of all it holds.
pub(super) fn stir(power: &mut f64, tuned: &mut f64, target: f64, at: f64, [rise, fall]: [f64; PAIR]) {
    let share = if target > *power { rise } else { fall };
    let made = target * share;
    *power += (target - *power) * share;
    if made > 0.0 && *power > 0.0 {
        *tuned += (at.ln() - *tuned) * (made / *power).min(1.0);
    }
}

/**
    A first-order low-pass in its trapezoidal form, which stays itself as its frequency moves and keeps its level near the
    rate's half (V. Zavalishin 2012, "The Art of VA Filter Design"): its share a step, as last laid, and what it holds. */
#[derive(Clone, Copy, Debug, Default)]
struct LowPass {
    share: f64,
    held: f64,
}

impl LowPass {
    fn lay(&mut self, hz: f64, rate_hz: f64) {
        let g = (PI * hz.min(JET_NYQUIST_SHARE * rate_hz) / rate_hz).tan();
        self.share = g / (1.0 + g);
    }

    fn step(&mut self, x: f64) -> f64 {
        let moved = (x - self.held) * self.share;
        let y = self.held + moved;
        self.held = y + moved;
        y
    }
}

/**
    One section of the 1/f spectrum's making: a low-pass at `pole` times the corner, mixed with what it is given so that a
    quarter decade above its pole it levels (`level`: the pole over the zero). */
#[derive(Clone, Copy, Debug, Default)]
struct Section {
    pole: f64,
    level: f64,
    low: LowPass,
}

/**
    Noise as a jet's falls, as it is stepped: level up to some share of its corner, as 1/f from there on, and at its corner by
    first-order low-passes besides; its power one a natural-log band where it falls as 1/f.

    `sections`, `level`: What makes the 1/f, and their power gain times the frequency over the corner there.

    `laid_for`, `corner`: The corner the filters were last laid for (Hz), and the low-passes at it. */
#[derive(Clone, Debug)]
pub(super) struct Falling {
    sections: Vec<Section>,
    level: f64,
    laid_for: f64,
    corner: Vec<LowPass>,
}

impl Falling {
    /**
        At rest: the 1/f sections placed -- a pole each half decade from where the spectrum begins to fall, `from` times the
        corner, to JET_PINK_BEYOND times it, each with its zero a quarter decade above -- and their level read off their own
        response. */
    /*
        (their level: the mean, between where they begin and the corner, of their power gain times the frequency
        over the corner -- the 1/f they make, read at a dozen frequencies off the filters they stand for) */
    pub(super) fn new(from: f64, low_passes: usize) -> Falling {
        let (half_decade, quarter_decade) = (DECADE.sqrt(), DECADE.sqrt().sqrt());
        let mut noise = Falling { sections: Vec::new(), level: 1.0, laid_for: 0.0, corner: vec![LowPass::default(); low_passes] };
        let mut pole = from;
        while pole * quarter_decade <= JET_PINK_BEYOND {
            noise.sections.push(Section { pole, level: 1.0 / quarter_decade, low: LowPass::default() });
            pole *= half_decade;
        }
        const READINGS: i32 = 12;
        let mut sum = 0.0;
        for n in 0..READINGS {
            let x = from * (1.0 / from).powf((n as f64 + HALF) / READINGS as f64);
            sum += (noise.gain(x) * x).ln();
        }
        noise.level = (sum / READINGS as f64).exp();
        noise
    }

    /// The filters empty and not yet laid.
    pub(super) fn rest(&mut self) {
        self.sections.iter_mut().map(|p| &mut p.low).chain(&mut self.corner).for_each(|low| low.held = 0.0);
        self.laid_for = 0.0;
    }

    /// The sections' power gain at `x` times the corner: |level + (1 - level) / (1 + j x / pole)|^2 of each.
    pub(super) fn gain(&self, x: f64) -> f64 {
        let mut gain = 1.0;
        for p in &self.sections {
            let (re, im) = (1.0 / (1.0 + (x / p.pole).powi(2)), -(x / p.pole) / (1.0 + (x / p.pole).powi(2)));
            gain *= (p.level + (1.0 - p.level) * re).powi(2) + ((1.0 - p.level) * im).powi(2);
        }
        gain
    }

    /// Its power a hertz at `hz`, its corner at `corner`.
    pub(super) fn density(&self, hz: f64, corner: f64) -> f64 {
        let x = hz / corner;
        self.gain(x) / (self.level * corner) / (1.0 + x * x).powi(self.corner.len() as i32)
    }

    /**
        One step from `white`, white noise of unit variance: every filter's frequency the corner's times its own place, laid
        again where the corner has moved by JET_RETUNE of itself. A corner over what the rate holds leaves the level under it
        as it is: its filters alone are held there. */
    /*
        (white noise of unit variance a step holds 2 / rate of power a hertz; where they fall as 1/f the sections
        make that their level times the corner over the frequency.
        Each filter's level for its tuning is set at its input, so that a filter laid again never scales what it
        holds: set at its output, it multiplied what the filters held of the jet before by the square root of the
        two tunings' ratio -- some nine times as the folds closed and the jet's corner fell to the least -- and held
        it, a pressure of tens of thousands of dPa across the closed glottis that drove the flow down through the
        opening folds: research/VOCALWIND_BREATH.md, 11.) */
    pub(super) fn step(&mut self, corner: f64, rate_hz: f64, white: f64) -> f64 {
        if (corner - self.laid_for).abs() > JET_RETUNE * self.laid_for {
            self.laid_for = corner;
            self.corner.iter_mut().for_each(|low| low.lay(corner, rate_hz));
            self.sections.iter_mut().for_each(|p| p.low.lay(p.pole * corner, rate_hz));
        }
        let mut y = white * (rate_hz / (TWO * self.level * self.laid_for)).sqrt();
        for p in self.sections.iter_mut() {
            y = p.level * y + (1.0 - p.level) * p.low.step(y);
        }
        self.corner.iter_mut().fold(y, |y, low| low.step(y))
    }
}
