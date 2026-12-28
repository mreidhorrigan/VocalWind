/*
    The glottis's breath noise by its jet's own laws (VocalWind; research/VOCALWIND_BREATH.md; the owner, 19 November
    2026: "hunt and resolve, through superior physical modeling, the hash noise that has plagued the high partials of
    VocalTractLab and its successors all the way to VocalWind"). 2.4 makes every constriction's noise by a speech
    synthesizer's rule (src/v24/tds.rs calc_noise_sources): a gain on v^3 a^0.5, white noise through a low-pass at a
    cutoff tuned by ear -- the glottis's 1 kHz -- rising toward its level over 3 ms and falling at once. Read cycle by
    cycle beside recorded singers (research/voice-listening/cycles.mjs; voices/measured-cycles.json), that rule's
    breath is too dark by some 6 dB an octave above its cutoff, and nearly steady through the folds' cycle where a
    singer's swells as the folds close: so that a voice's top, from 4 kHz up, is harmonics standing clear of their
    breath where a singer's stand in it.

    Here the jet through the glottis makes its noise as jets through glottis-shaped orifices in tubes were measured to
    (acoustics/tract.json `breath` has the three papers), in two parts, the first a pressure across the tube above the
    folds, the second one within the glottis, on the flow through it:
      - the mixing noise, wherever the jet flows: the turbulence of its mixing with the air above. Its sound's power
        goes as U^6 A^2 -- its pressure as rho U^3 A / (c A_above), U the jet's speed, A the glottis's least area,
        A_above the tube's above it -- and its spectrum is a function of the Strouhal number on the tube's width,
        f D / U, alone: level under where the experiments begin, falling as 1/f from there to a corner, and as 1/f^3
        beyond: brighter the faster the jet and the narrower the tube;
      - the walls' force's noise, while the glottis widens upward past its narrowest (its upper edges further apart than
        its lower, as they are while the folds close): the flow parts from the walls unsteadily inside it, and its own
        pressure drop is unsteady with it -- the folds' drag's broadband part. Its pressure goes as rho U^2 (or, the
        first law built and a choice still, as what the jet recovers above the folds, rho U^2 A / A_above: `wall_share`),
        and its spectrum is a band about a Strouhal number of the glottis's own hydraulic diameter (twice the slit's
        width): as the slit narrows the band climbs -- the high frequencies are made as the folds close. Its size is the
        measured one (the test `the_walls_noise_is_the_one_measured`), of a slit JET_WALL_SLIT times as long as it is wide:
        along a longer one more eddies stand apart from one another, and what they push it by together, the mean over
        its length, is less by the square root of their number. A force on the walls inside the glottis, it is a
        pressure in series with the glottis's own air and losses, not one on the tube above: laid there, as it was until
        23 December 2026, it was heard the louder the higher the frequency (research/VOCALWIND_BREATH.md, 15);
      - and neither is there at once: the turbulence takes a time to be established as the jet strengthens, and what
        is made takes a time to die away -- as what it was made as: the turbulence held keeps the frequencies the jet
        gave it, and what a weakened jet makes joins it by its share of the power. (Voiced at the present jet's
        frequencies whatever made it, the noise a closing glottis left was voiced again at its chink's: the walls'
        noise, made far over what is heard, swept down through it after every closing at the level it had beyond.)
    Each part's noise is white noise drawn anew each step, shaped by filters whose frequencies follow the jet: the
    mixing noise's through sections that make its 1/f from where it begins to fall (each a first-order low-pass mixed
    with what it is given: a pole and, a quarter decade above, a zero, each half decade) and a first-order low-pass at
    its corner, all laid again as the corner moves; the walls' through a second-order band at its peak. Their levels
    are set so that the pressure's density in the band heard is the law's whatever the rate it is stepped at. */
use super::constants::{AMBIENT_DENSITY_CGS, PI, SOUND_VELOCITY_CGS};
use super::tds::MIN_AREA_CM2;

include!(concat!(env!("OUT_DIR"), "/tract-v24-jet.rs"));
mod turbulence;
use turbulence::{shares, stir, struck, Falling, Held};

/**
    The laws' sizes (acoustics/tract.json `breath`, each with what it is and where it comes from).

    `mixing`: The mixing noise's pressure a natural-log band of frequency, as a factor on rho U^3 A / (c A_above).

    `wall`: The walls' force's noise's rms pressure, as a factor on rho U^2 (A / A_above)^`wall_share`, of a slit
    JET_WALL_SLIT times as long as wide.

    `mixing_strouhal`: f D / U at the mixing noise's corner, D the width of the tube above the folds, and where its 1/f begins.

    `wall_strouhal`: f d / U at the walls' noise's peak, d the glottis's hydraulic diameter.

    `widening`: How much wider the glottis's exit than its least opening for the walls' noise to be whole (a share of the least:
    of two even sections, its upper area than its lower).

    `rise_s`: The turbulence's time to be established, and to die away (s).

    `wall_share`: The power of the jet's share of the tube above it in the walls' noise's pressure: 1, the pressure the jet
    recovers above the folds unsteady; 0, the glottis's own pressure drop unsteady. */
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct JetLaw {
    pub mixing: f64,
    pub wall: f64,
    pub mixing_strouhal: f64,
    pub mixing_strouhal_from: f64,
    pub wall_strouhal: f64,
    pub widening: f64,
    pub rise_s: f64,
    pub fall_s: f64,
    pub wall_share: f64,
}

impl Default for JetLaw {
    fn default() -> Self {
        JetLaw { mixing: JET_MIXING, wall: JET_WALL, mixing_strouhal: JET_MIXING_STROUHAL, mixing_strouhal_from: JET_MIXING_STROUHAL_FROM, wall_strouhal: JET_WALL_STROUHAL, widening: JET_WIDENING, rise_s: JET_RISE_S, fall_s: JET_FALL_S, wall_share: JET_WALL_SHARE }
    }
}

impl JetLaw {
    /**
        A switch's value: `jet`, the configuration's law, or `jet:MIXING:WALL[:MIXING_STROUHAL:WALL_STROUHAL[:RISE_MS:
        FALL_MS[:WIDENING[:MIXING_STROUHAL_FROM[:WALL_SHARE]]]]]` with sizes of its own (a fit's, a trial's), each over
        0 but the two factors and the walls' share's power, which may be 0. */
    pub fn from_switch(v: &str) -> Result<JetLaw, String> {
        let mut parts = v.split(':');
        if parts.next() != Some("jet") {
            return Err(format!("breath={v}: jet[:MIXING:WALL[:MIXING_STROUHAL:WALL_STROUHAL[:RISE_MS:FALL_MS[:WIDENING[:MIXING_STROUHAL_FROM[:WALL_SHARE]]]]]], or 2.4"));
        }
        let given: Vec<f64> = parts.map(|x| x.parse::<f64>().map_err(|_| format!("breath={v}: {x} is not a number"))).collect::<Result<_, _>>()?;
        if given.iter().any(|x| !x.is_finite() || *x < 0.0) || given.iter().take(8).skip(2).any(|x| *x <= 0.0) {
            return Err(format!("breath={v}: its factors and its walls' share's power 0 or over, its other sizes over 0"));
        }
        let mut law = JetLaw::default();
        const MS: f64 = 1e-3;
        for (place, x) in [&mut law.mixing, &mut law.wall, &mut law.mixing_strouhal, &mut law.wall_strouhal, &mut law.rise_s, &mut law.fall_s, &mut law.widening, &mut law.mixing_strouhal_from, &mut law.wall_share].into_iter().zip(&given) {
            *place = *x;
        }
        if given.len() > 4 {
            law.rise_s *= MS;
        }
        if given.len() > 5 {
            law.fall_s *= MS;
        }
        if law.mixing_strouhal_from >= law.mixing_strouhal {
            return Err(format!("breath={v}: the mixing noise's 1/f begins under its corner"));
        }
        Ok(law)
    }
}

/**
    The laws of the noise a jet makes in the mouth or the nose (acoustics/tract.json `hiss`, each size with where it comes
    from). What its turbulence throws against whatever stands in its way is a force there, and so a pressure across the
    tube where it strikes, that force over the tube's area. As jets past narrowings in ducts were measured to (O. Kårekull, G.
    Efraimsson & M. Åbom 2015), the force goes as the jet's momentum's flux, rho U^2 A, U its speed and A its passage's
    area, and its spectrum is a function of the Strouhal number f d / U alone, d the passage's hydraulic diameter: as much
    of it in every band of one ratio up to a corner, and falling beyond. So that a hiss is brighter the faster its jet and
    the narrower its passage, and one between two flat surfaces, as the lip's and the teeth's, brighter than one down a
    round groove as wide. What strikes the teeth is as wide and as slow as the jet has grown to be by then (`grown`), and its
    corner that jet's: the farther they stand from the passage the duller, as the noise of a half-round obstacle nine
    diameters from its jet was measured to be (the test `what_strikes_far_on_is_as_dull_as_measured`).

    `on_teeth`, `on_walls`: The force a natural-log band of frequency under the corner, as a share of rho U^2 A: where the jet
    strikes the teeth, and where it meets no more than the tube's walls or the open air.

    `strouhal`, `strouhal_from`: f d / U at the corner, that of two like first-order low-passes; and where the bands are first as strong as one another, the density level under it.

    `rise_s`, `fall_s`: The turbulence's time to be established, and to die away (s). */
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HissLaw {
    pub on_teeth: f64,
    pub on_walls: f64,
    pub strouhal: f64,
    pub strouhal_from: f64,
    pub rise_s: f64,
    pub fall_s: f64,
}

impl Default for HissLaw {
    fn default() -> Self {
        HissLaw { on_teeth: HISS_ON_TEETH, on_walls: HISS_ON_WALLS, strouhal: HISS_STROUHAL, strouhal_from: HISS_STROUHAL_FROM, rise_s: JET_RISE_S, fall_s: JET_FALL_S }
    }
}

impl HissLaw {
    /// A switch's value: `measured`, the configuration's law, or `ON_TEETH:ON_WALLS[:STROUHAL:STROUHAL_FROM]`, sizes of its own (a fit's, a trial's): the two forces 0 or over, the corner over where the bands begin.
    pub fn from_switch(v: &str) -> Result<HissLaw, String> {
        if v == "measured" {
            return Ok(HissLaw::default());
        }
        let refused = || format!("hisses={v}: measured, or ON_TEETH:ON_WALLS[:STROUHAL:STROUHAL_FROM], the forces 0 or over, the corner over where its bands begin");
        let given: Vec<f64> = v.split(':').map(|x| x.parse().map_err(|_| refused())).collect::<Result<_, _>>()?;
        let law = match given[..] {
            [on_teeth, on_walls] => HissLaw { on_teeth, on_walls, ..HissLaw::default() },
            [on_teeth, on_walls, strouhal, strouhal_from] => HissLaw { on_teeth, on_walls, strouhal, strouhal_from, ..HissLaw::default() },
            _ => return Err(refused()),
        };
        let sound = given.iter().all(|x| x.is_finite() && *x >= 0.0) && law.strouhal_from > 0.0 && law.strouhal > law.strouhal_from;
        sound.then_some(law).ok_or_else(refused)
    }

    /**
        What a jet's noise is once established, on the teeth and on the walls: each one's pressure's power a natural-log band
        under its corner (dPa^2), and that corner (Hz). Nothing, where there is no passage. */
    pub fn made(&self, jet: &Blown) -> [(f64, f64); STRUCK] {
        if jet.area <= 0.0 || jet.diameter <= 0.0 {
            return [(0.0, 0.0); STRUCK];
        }
        let speed = jet.speed.abs().min(SOUND_VELOCITY_CGS);
        let push = AMBIENT_DENSITY_CGS * speed * speed * jet.area / jet.struck.max(jet.area);
        let made = |share: f64, on: f64, grown: f64| {
            let (power, corner) = struck([on, self.strouhal], push, speed, jet.diameter * grown * grown);
            (share.max(0.0) * power, corner)
        };
        [made(jet.on_teeth, self.on_teeth, jet.grown.max(1.0)), made(1.0 - jet.on_teeth, self.on_walls, 1.0)]
    }

    /// That noise's power a hertz at `hz` (dPa^2), as it is stepped.
    pub fn density(&self, jet: &Blown, hz: f64) -> f64 {
        let noise = self.noise();
        self.made(jet).into_iter().filter(|(power, _)| *power > 0.0).map(|(power, corner)| power * noise.density(hz, corner)).sum()
    }

    fn noise(&self) -> Falling {
        Falling::new(self.strouhal_from / self.strouhal, HISS_LOW_PASSES)
    }
}

/// What a jet strikes, each with a noise of its own: the teeth, and the walls.
const STRUCK: usize = 2;

/**
    How many times its passage's width a jet is, `along` so many of that passage's diameters on, in a mouth `wide` times it: it
    draws in still air by JET_DRAWS_IN of what it issued with a diameter (F. Ricou & D. Spalding 1961) and keeps its momentum,
    so that it is as much slower as it is wider; its passage's own at first, and never wider than the mouth. */
pub fn grown(along: f64, wide: f64) -> f64 {
    (JET_DRAWS_IN * along).min(wide.max(1.0).sqrt()).max(1.0)
}

/**
    How much of the power of a jet's force reaches the teeth (0 to 1), `along` so many of its diameters on from where it issues,
    the mouth between `wide` times its passage. The layer it mixes in is as thick as the way it has come is long, and so is its
    force there strong: whole, here, after its first diameter, which nobody has measured in a mouth. From there on it carries its whole
    momentum with it, however wide it grows, since what it grows by is still air it draws in, by JET_DRAWS_IN of what it issued with a
    diameter (F. Ricou & D. Spalding 1961); until it fills the mouth, which has no more air to give it: from there it
    keeps no more than the mouth's width over the free jet's. */
pub fn reaches(along: f64, wide: f64) -> f64 {
    let grown = (JET_DRAWS_IN * along).max(1.0);
    along.clamp(0.0, 1.0).powi(2) * (wide / (grown * grown)).min(1.0)
}

/**
    A jet as a hiss's law takes it: its speed (cm/s), its passage's area (cm^2) and hydraulic diameter (cm), the area of the
    tube where it strikes (cm^2), how much of it strikes the teeth there (0 to 1), the rest the walls, and how many times its
    passage's width it is by then (`grown`). */
#[derive(Clone, Copy, Debug, Default)]
pub struct Blown {
    pub speed: f64,
    pub area: f64,
    pub diameter: f64,
    pub struck: f64,
    pub on_teeth: f64,
    pub grown: f64,
}

/**
    One such jet's noise as it is stepped: its law, and of its turbulence the shares it moves by a step toward what the jet
    makes, as it strengthens and as it weakens; what it holds of what strikes the teeth and of what strikes the walls; and
    its pressure this step (dPa). */
#[derive(Clone, Debug)]
pub struct Hiss {
    law: HissLaw,
    rate_hz: f64,
    shares: [f64; 2],
    held: [Held; STRUCK],
    pub sample: f64,
}

impl Hiss {
    pub fn new(law: HissLaw, rate_hz: f64) -> Hiss {
        let held = std::array::from_fn(|_| Held::new(law.noise()));
        Hiss { law, rate_hz, shares: shares([law.rise_s, law.fall_s], rate_hz), held, sample: 0.0 }
    }

    /// One step of its jet's noise, from `white` noise, two values: none drawn where nothing is made nor held.
    pub fn step(&mut self, jet: &Blown, white: impl FnOnce() -> (f64, f64)) {
        let made = self.law.made(jet);
        let any = made.iter().any(|m| m.0 > 0.0) || self.held.iter().any(|h| h.power > 0.0);
        let (one, other) = if any { white() } else { (0.0, 0.0) };
        self.sample = self.held.iter_mut().zip(made).zip([one, other]).map(|((held, made), white)| held.step(made, self.shares, self.rate_hz, white)).sum();
    }
}

/**
    The jet's noise as it is stepped: its law, its mixing noise's filters and its walls' and what they hold, each part's power
    as its turbulence stands, and each part's pressure this step (dPa).

    `tuned`: The frequency each part's turbulence was made at, as it is held (the natural logarithm of Hz: the mixing
    noise's corner, the walls' noise's peak): each step's new power comes at the jet's own, the power held keeps
    its own, the two by their shares of the power. */
#[derive(Clone, Debug)]
pub struct Jet {
    pub law: JetLaw,
    rate_hz: f64,
    falling: Falling,
    band: [f64; 2],
    stirred: [f64; 2],
    mixing_power: f64,
    wall_power: f64,
    tuned: [f64; 2],
    pub mixing: f64,
    pub wall: f64,
}

impl Jet {
    pub fn new(law: JetLaw, rate_hz: f64) -> Jet {
        let mut jet = Jet { law, rate_hz, falling: Falling::new(law.mixing_strouhal_from / law.mixing_strouhal, 1), band: [0.0; 2], stirred: [0.0; 2], mixing_power: 0.0, wall_power: 0.0, tuned: [0.0; 2], mixing: 0.0, wall: 0.0 };
        jet.set_rate(rate_hz);
        jet
    }

    /// Stepped at `rate_hz` from here on, at rest.
    pub fn set_rate(&mut self, rate_hz: f64) {
        self.rate_hz = rate_hz;
        self.stirred = shares([self.law.rise_s, self.law.fall_s], rate_hz);
        self.reset();
    }

    /// At rest: no turbulence, the filters empty and not yet laid.
    pub fn reset(&mut self) {
        self.falling.rest();
        self.band = [0.0; 2];
        self.mixing_power = 0.0;
        self.wall_power = 0.0;
        self.tuned = [0.0; 2];
        self.mixing = 0.0;
        self.wall = 0.0;
    }

    /**
        One step: the flow up through the glottis (cm^3/s; none taken where it flows down), its least opening and its
        upper area, its exit's (cm^2: of two even sections, the lesser of their areas and the upper's; of the folds'
        plate, its narrowest height's, which may lie within it, and its upper margin's), the folds' length (cm; 0 where
        it is not known: the glottis then taken as round) and the area of the tube above them (cm^2) -> `mixing` and
        `wall`, each part's pressure (dPa); from `white` noise, a value for each. */
    /*
        (the jet's share of the tube above it, never more than the whole)

        (the walls' force's mean over the slit's length: `slit`, the root of JET_WALL_SLIT widths over that length)

        The frequencies this step's jet makes its noise at: the mixing noise's corner, f = S U / D, D the width of the
        tube above; the walls' noise's peak, f = S U / d, d the glottis's hydraulic diameter -- twice a slit's width,
        the area over the folds' length.

        The turbulence's own time: each part's power toward what the jet would make steadily -- what is held dying
        away, what the jet makes this step joining it -- and its frequency with it: what is held keeps the frequency
        it was made at, what is made comes at the jet's own, by their shares of the power.

        The mixing noise: level, then 1/f, then a first-order low-pass besides at its corner (Falling): the law's pressure
        squared over the frequency.

        The walls' noise: a second-order band about its peak, its rms the law's. (A state-variable filter in its
        trapezoidal form, which stays itself as its frequency moves: V. Zavalishin 2012, "The Art of VA Filter
        Design".)

        (a band of unit peak passes pi f / 2 Q of white noise's hertz; one held under its true peak is heard by its
        lower skirt, kept at the true band's level there -- its level, as the mixing noise's, set at its input) */
    pub fn step(&mut self, flow: f64, least: f64, upper: f64, folds_length: f64, above: f64, (white_mixing, white_wall): (f64, f64)) {
        let area = least.max(MIN_AREA_CM2);
        let speed = if flow > 0.0 { (flow / area).min(SOUND_VELOCITY_CGS) } else { 0.0 };
        let share = area / above.max(area);
        let dynamic = AMBIENT_DENSITY_CGS * speed * speed;
        let widening = ((upper - least) / (self.law.widening * area)).clamp(0.0, 1.0);
        let slit = if folds_length > 0.0 { (JET_WALL_SLIT * area).sqrt() / folds_length } else { 1.0 };
        let (mixing, wall) = (self.law.mixing * dynamic * share * speed / SOUND_VELOCITY_CGS, self.law.wall * dynamic * share.powf(self.law.wall_share) * widening * slit);
        let (most, least) = (JET_NYQUIST_SHARE * self.rate_hz, JET_CORNER_LEAST_HZ);
        let width = (4.0 * above.max(area) / PI).sqrt();
        let diameter = if folds_length > 0.0 { 2.0 * area / folds_length } else { (4.0 * area / PI).sqrt() };
        let made_at = [(self.law.mixing_strouhal * speed / width).max(least), (self.law.wall_strouhal * speed / diameter).max(least)];
        let [tuned_mixing, tuned_wall] = &mut self.tuned;
        stir(&mut self.mixing_power, tuned_mixing, mixing * mixing, made_at[0], self.stirred);
        stir(&mut self.wall_power, tuned_wall, wall * wall, made_at[1], self.stirred);
        self.mixing = self.mixing_power.sqrt() * self.falling.step(self.tuned[0].exp().max(least), self.rate_hz, white_mixing);
        let peak = self.tuned[1].exp().max(least);
        let held = peak.min(most);
        let (g, k) = ((PI * held / self.rate_hz).tan(), 1.0 / JET_WALL_QUALITY);
        let level = (JET_WALL_QUALITY * self.rate_hz / (PI * peak)).sqrt() * (held / peak) * k;
        let high = (level * white_wall - (g + k) * self.band[0] - self.band[1]) / (1.0 + g * (g + k));
        let through = g * high + self.band[0];
        self.band[0] = g * high + through;
        self.band[1] = g * through + self.band[1] + g * through;
        self.wall = self.wall_power.sqrt() * through;
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::rng::Mt19937;

    /// A steady hiss's noise, its spectrum read a third of an octave about a frequency under its corner, at it and over it, lies at its law's density there, at either rate; and a jet that is not blown leaves nothing.
    #[test]
    fn a_steady_hiss_is_at_its_laws_level_at_either_rate() {
        let jet = Blown { speed: 1000.0, area: 0.8, diameter: 1.0, struck: 1.5, on_teeth: 0.7, grown: 1.2 };
        let law = HissLaw::default();
        for rate in [48_000.0, 240_000.0] {
            let (mut hiss, mut rng) = (Hiss::new(law, rate), Mt19937::new(7));
            let n = rate as usize;
            let mut said = Vec::with_capacity(n);
            for i in 0..n + n / 10 {
                hiss.step(&jet, || rng.polar_pair());
                if i >= n / 10 {
                    said.push(hiss.sample);
                }
            }
            let corner = law.made(&jet)[0].1;
            for about in [0.3 * corner, corner, 3.0 * corner] {
                let bins: Vec<f64> = (0..).map(|k| (0.89 * about).ceil() + k as f64).take_while(|hz| *hz <= 1.12 * about).step_by(5).collect();
                let heard: f64 = bins.iter().map(|&hz| {
                    let (re, im) = said.iter().enumerate().fold((0.0, 0.0), |(re, im), (i, x)| {
                        let turn = 2.0 * PI * hz * i as f64 / rate;
                        (re + x * turn.cos(), im - x * turn.sin())
                    });
                    2.0 * (re * re + im * im) / (n as f64 * rate) / law.density(&jet, hz)
                }).sum::<f64>() / bins.len() as f64;
                assert!((heard - 1.0).abs() < 4.0 / (bins.len() as f64).sqrt(), "{rate} Hz, about {about:.0} Hz: {heard:.2} of its law's power");
            }
            for _ in 0..n {
                hiss.step(&Blown { speed: 0.0, ..jet }, || rng.polar_pair());
            }
            assert_eq!(hiss.sample, 0.0);
        }
    }

    /// Where there is no passage nothing is heard, before a jet as after one; and the jet in between is.
    #[test]
    fn a_passage_that_comes_and_goes_leaves_nothing_behind() {
        let jet = Blown { speed: 3000.0, area: 0.1, diameter: 0.2, struck: 1.5, on_teeth: 0.7, grown: 1.0 };
        let (mut hiss, mut rng) = (Hiss::new(HissLaw::default(), 48_000.0), Mt19937::new(7));
        let mut loudest = |blown: &Blown, steps: usize| {
            (0..steps).map(|_| {
                hiss.step(blown, || rng.polar_pair());
                assert!(hiss.sample.is_finite());
                hiss.sample.abs()
            }).fold(0.0, f64::max)
        };
        assert_eq!(loudest(&Blown::default(), 100), 0.0);
        assert!(loudest(&jet, 4_800) > 0.0);
        loudest(&Blown::default(), 48_000);
        assert_eq!(loudest(&Blown::default(), 100), 0.0);
    }

    /// A jet has none of its force where it issues and all of it a diameter on, as far as the mouth is wider than it has grown; and no step anywhere.
    #[test]
    fn a_jet_reaches_the_teeth_until_it_fills_the_mouth() {
        assert_eq!((grown(-1.0, 50.0), grown(1.0, 50.0), grown(1000.0, 49.0), grown(1000.0, 0.5)), (1.0, 1.0, 7.0, 1.0));
        assert_eq!((reaches(-1.0, 50.0), reaches(0.0, 50.0), reaches(1.0, 50.0), reaches(10.0, 50.0)), (0.0, 0.0, 1.0, 1.0));
        let filled = 50f64.sqrt() / JET_DRAWS_IN;
        assert!((reaches(2.0 * filled, 50.0) - 0.25).abs() < 1e-12);
        let steps: Vec<f64> = (0..4_000).map(|k| reaches(0.02 * k as f64, 50.0)).collect();
        assert!(steps.windows(2).all(|w| (w[1] - w[0]).abs() <= 0.04));
        assert!(steps.iter().all(|x| (0.0..=1.0).contains(x)));
    }

    /**
        What strikes an obstacle nine diameters on falls with frequency as Shadle measured it to (HISS_OBSTACLE_*: a jet blown down a
        tube at two flows against a half-round obstacle, as at the teeth), by the jet's own width and speed there; by its
        passage's it is twice as far off or more. */
    #[test]
    fn what_strikes_far_on_is_as_dull_as_measured() {
        let [area, far, tube_diameter] = HISS_OBSTACLE_RIG_CM;
        let diameter = (4.0 * area / PI).sqrt();
        let (along, wide) = (far / diameter, PI / 4.0 * tube_diameter * tube_diameter / area);
        let apart = |flow: f64, measured_db: &[f64], grown: f64| {
            let jet = Blown { speed: flow / area, area, diameter, struck: wide * area, on_teeth: 1.0, grown };
            let off: Vec<f64> = HISS_OBSTACLE_HZ.iter().zip(measured_db).map(|(&hz, db)| 10.0 * HissLaw::default().density(&jet, hz).log10() - db).collect();
            let mean = off.iter().sum::<f64>() / off.len() as f64;
            (off.iter().map(|x| (x - mean).powi(2)).sum::<f64>() / off.len() as f64).sqrt()
        };
        for (flow, measured_db, within) in [(HISS_OBSTACLE_FLOWS_CM3_S[0], &HISS_OBSTACLE_FAST_DB, 2.0), (HISS_OBSTACLE_FLOWS_CM3_S[1], &HISS_OBSTACLE_SLOW_DB, 4.0)] {
            let (there, passage) = (apart(flow, measured_db, grown(along, wide)), apart(flow, measured_db, 1.0));
            assert!(there < within && passage > 2.0 * there, "{flow} cm3/s: {there:.1} dB by the jet's own width, {passage:.1} by its passage's");
        }
    }

    /*
        A steady jet's two parts, their power read off their spectra, whatever the rate: the mixing noise's density
        times the frequency is the law's pressure squared a natural-log band under its corner; the walls' noise's density
        about its peak is the law's rms squared over the band's width in noise (pi f / 2 Q). (Its whole rms is the
        law's only where the rate leaves room for the band's upper skirt.)

        (the walls' noise by either law: what the jet recovers above the folds, and the glottis's own pressure drop)

        (4,000 cm/s through 0.1 cm^2 of a glottis 1.4 cm long, widening upward, under a tube of 1.2 cm^2)

        (the mixing noise in the octave about 500 Hz, well under its corner at 4.9 kHz and over where its 1/f
        begins, 97 Hz: its power there is its pressure squared times ln 2; its spectrum summed directly at a few
        hundred frequencies)

        (a periodogram's density, one-sided, times the band's width a bin)

        (the walls' noise within a tenth of its peak either way, where its band passes 0.99 of what its peak does) */
    #[test]
    fn a_steady_jets_noise_is_at_its_laws_level_at_either_rate() {
        for (rate, wall_share) in [(48_000.0, 1.0), (240_000.0, 1.0), (48_000.0, 0.0)] {
            let law = JetLaw { mixing: 1.0, wall: 0.05, mixing_strouhal: 1.5, mixing_strouhal_from: 0.03, wall_strouhal: 0.3, widening: 0.2, rise_s: 1e-4, fall_s: 1e-4, wall_share };
            let mut jet = Jet::new(law, rate);
            let mut rng = Mt19937::new(7);
            let (flow, least, upper, length, above) = (400.0, 0.1, 0.13, 1.4, 1.2);
            let n = rate as usize;
            let (mut mixing, mut wall) = (Vec::with_capacity(n), Vec::with_capacity(n));
            for _ in 0..n / 10 {
                jet.step(flow, least, upper, length, above, rng.polar_pair());
            }
            for _ in 0..n {
                jet.step(flow, least, upper, length, above, rng.polar_pair());
                mixing.push(jet.mixing);
                wall.push(jet.wall);
            }
            let speed = flow / least;
            let share = least / above;
            let expected_mixing = law.mixing * AMBIENT_DENSITY_CGS * speed.powi(3) / SOUND_VELOCITY_CGS * share;
            let expected_wall = law.wall * AMBIENT_DENSITY_CGS * speed * speed * share.powf(wall_share) * (JET_WALL_SLIT * least).sqrt() / length;
            let band_power = |x: &[f64], lo: f64, hi: f64| {
                let bins = 200;
                let mut power = 0.0;
                for b in 0..bins {
                    let hz = lo + (hi - lo) * (b as f64 + 0.5) / bins as f64;
                    let (mut re, mut im) = (0.0, 0.0);
                    for (i, v) in x.iter().enumerate() {
                        let w = 2.0 * PI * hz * i as f64 / rate;
                        re += v * w.cos();
                        im += v * w.sin();
                    }
                    power += 2.0 * (re * re + im * im) / (x.len() as f64 * rate) * (hi - lo) / bins as f64;
                }
                power
            };
            let short = &mixing[..(rate as usize / 4)];
            let got = band_power(short, 354.0, 707.0);
            let want = expected_mixing * expected_mixing * 2f64.ln();
            assert!((got / want).log10().abs() < 0.12, "at {rate} Hz the mixing noise's octave about 500 Hz holds {got:.3e}, the law {want:.3e}");
            let peak = law.wall_strouhal * speed / (2.0 * least / length);
            let (got, near) = (band_power(&wall[..(rate as usize / 4)], 0.9 * peak, 1.1 * peak), 0.99);
            let want = near * expected_wall * expected_wall * 0.2 * peak / (PI * peak / (2.0 * JET_WALL_QUALITY));
            assert!((got / want).log10().abs() < 0.12, "at {rate} Hz the walls' noise about its peak holds {got:.3e}, the law {want:.3e}");
        }
    }

    /*
        The walls' noise's size and place are the measured ones: of all sizes and places, those by which a divergent
        slit in a tube without echoes sounds nearest the one measured (Zhang et al. 2004, their figure 9's lowest curve, 9
        cm H2O: JET_MEASURED_HZ, JET_MEASURED_DB, 14 cm down the tube), root mean square under 4.5 dB. The slit 1.5 by 15 mm
        in a plate 6 mm thick, its air's length over its area 2.2 cm^-1, between two tubes 2.25 cm square; the walls'
        pressure p within it, in series with its own air and its loss rho U / A, gives p Z / (Z_slit + 2 Z) in a tube of
        impedance Z; beside it the plain jet's own noise, by the papers' law of the source and of its radiation (2002,
        their figures 18 and 13). Looked for at sixty sizes, 5 % apart, and at places 0.05 apart. */
    #[test]
    fn the_walls_noise_is_the_one_measured() {
        let (side, wide, long, air, density, sound) = (2.25, 0.15, 1.5, 2.2, 1.2e-3, 34_300.0);
        let (tube, area, across) = (density * sound / (side * side), wide * long, 2.0 * wide);
        let speed = (2.0 * 9.0 * 980.7 / density as f64).sqrt();
        let dynamic = density * speed * speed;
        let decibels = |density: f64| 10.0 * (16.0 * density / (2e-4f64 * 2e-4)).log10();
        let plain = |hz: f64| {
            let (strouhal, helmholtz) = (hz * side / speed, hz * side / sound);
            let source = 10f64.powf(-7.96) * strouhal.powi(-3) / (1.0 + (strouhal / 3.3).powi(2));
            let radiates = 10f64.powf(1.4) * (helmholtz / 0.45f64).powi(if helmholtz < 0.45 { 2 } else { 4 });
            (0.5 * dynamic).powi(2) * across / speed * source * radiates
        };
        let walls = |hz: f64, size: f64, place: f64| {
            let peak = place * speed / across;
            let (x, q) = (hz / peak, JET_WALL_QUALITY);
            let made = (size * dynamic).powi(2) / (PI * peak / (2.0 * q)) * (x / q).powi(2) / ((1.0 - x * x).powi(2) + (x / q).powi(2));
            let (loses, carries) = (density * speed / area + 2.0 * tube, 2.0 * PI * hz * density * air);
            made * tube * tube / (loses * loses + carries * carries)
        };
        let apart = |size: f64, place: f64| {
            let sum: f64 = JET_MEASURED_HZ.iter().zip(&JET_MEASURED_DB).map(|(&hz, db)| (decibels(plain(hz) + walls(hz, size, place)) - db).powi(2)).sum();
            (sum / JET_MEASURED_HZ.len() as f64).sqrt()
        };
        let nearest = (0..60)
            .flat_map(|n| (4..32).map(move |m| (5e-4 * 1.05f64.powi(n), 0.05 * m as f64)))
            .min_by(|a, b| apart(a.0, a.1).total_cmp(&apart(b.0, b.1)))
            .unwrap();
        assert!((JET_WALL / nearest.0).ln().abs() < 0.05 && (JET_WALL_STROUHAL - nearest.1).abs() < 0.03, "the size and place nearest what was measured: {nearest:?}");
        assert!(apart(JET_WALL, JET_WALL_STROUHAL) < 4.5, "{:.1} dB from what was measured", apart(JET_WALL, JET_WALL_STROUHAL));
    }

    /*
        No flow, no noise; a flow downward, none; a glottis narrowing upward, narrowest at its exit, makes no walls'
        noise; and one narrowest within, its exit wider, makes it as one widening upward from its entrance does. */
    #[test]
    fn no_jet_no_noise() {
        let mut jet = Jet::new(JetLaw::default(), 48_000.0);
        let mut rng = Mt19937::new(7);
        for flow in [0.0, -300.0] {
            for _ in 0..2_000 {
                jet.step(flow, 0.1, 0.13, 1.4, 1.2, rng.polar_pair());
            }
            assert_eq!((jet.mixing, jet.wall), (0.0, 0.0));
        }
        for _ in 0..2_000 {
            jet.step(400.0, 0.1, 0.1, 1.4, 1.2, rng.polar_pair());
        }
        assert!(jet.mixing != 0.0 && jet.wall == 0.0);
        for _ in 0..2_000 {
            jet.step(400.0, 0.08, 0.1, 1.4, 1.2, rng.polar_pair());
        }
        assert!(jet.mixing != 0.0 && jet.wall != 0.0);
    }

    /*
        What a jet's turbulence sounds as it dies away is what it was made as: a fast jet through a narrowing slit makes
        its walls' noise far over what is heard, and its mixing noise's corner high; stopped but for a chink's slow
        flow -- the folds shut -- neither is voiced again at the chink's own low frequencies. Read under 20 kHz for the
        walls' and under 500 Hz for the mixing noise, each over the millisecond after the stop against the 5 ms before
        it: never more after than before. (Voiced again at the stopped jet's band, the walls' noise swept down through
        what is heard at the level it had beyond it: a burst after every closing of the folds, the model's click at the
        loudest; research/VOCALWIND_SPEAKING.md 17.)

        (20,000 cm/s through a slit of 0.02 cm^2, 1.4 cm long, widening upward, under a tube of 1.2 cm^2)

        (the folds shut but for a chink of 0.0057 cm^2, 2 cm^3/s through it, no wider above)

        (what is heard of it under a frequency: a first-order low-pass there, its mean square over a stretch) */
    #[test]
    fn a_dying_noise_keeps_the_band_it_was_made_in() {
        let rate = 240_000.0;
        let mut jet = Jet::new(JetLaw::default(), rate);
        let mut rng = Mt19937::new(7);
        let (flowing, before, after) = ((rate * 0.05) as usize, (rate * 0.005) as usize, (rate * 0.001) as usize);
        let (mut mixing, mut wall) = (Vec::new(), Vec::new());
        for _ in 0..flowing {
            jet.step(400.0, 0.02, 0.03, 1.4, 1.2, rng.polar_pair());
            mixing.push(jet.mixing);
            wall.push(jet.wall);
        }
        for _ in 0..after {
            jet.step(2.0, 0.0057, 0.0057, 1.4, 1.2, rng.polar_pair());
            mixing.push(jet.mixing);
            wall.push(jet.wall);
        }
        let heard = |x: &[f64], under_hz: f64, from: usize, to: usize| {
            let share = 1.0 - (-2.0 * PI * under_hz / rate).exp();
            let (mut held, mut sum) = (0.0, 0.0);
            for (i, v) in x.iter().enumerate() {
                held += (v - held) * share;
                if i >= from && i < to {
                    sum += held * held;
                }
            }
            (sum / (to - from) as f64).sqrt()
        };
        for (name, x, under_hz) in [("walls'", &wall, 20_000.0), ("mixing", &mixing, 500.0)] {
            let (was, dying) = (heard(x, under_hz, flowing - before, flowing), heard(x, under_hz, flowing, flowing + after));
            assert!(was > 0.0 && dying <= was, "the {name} noise under {under_hz} Hz: {dying:.3e} dPa as it dies away, {was:.3e} while the jet flowed");
        }
    }

    /*
        A jet stopped -- the folds closed -- leaves its noise to die away, never stronger than it was: its filters do
        not scale what they hold (research/VOCALWIND_BREATH.md, 11), and what they hold keeps its band, a noise still,
        whose power falls. At either rate, a steady jet widening upward, then none for 10 ms: each part's turbulence
        falls every step; its noise's mean square over those 10 ms is under a tenth of what it was while the jet
        flowed, and over the last half millisecond of them under a millionth. */
    #[test]
    fn a_stopped_jets_noise_dies_away() {
        for rate in [48_000.0, 240_000.0] {
            let mut jet = Jet::new(JetLaw::default(), rate);
            let mut rng = Mt19937::new(7);
            let (flowing, stopped, last) = ((rate * 0.05) as usize, (rate * 0.01) as usize, (rate * 0.0005) as usize);
            let (mut mixing, mut wall) = (0.0f64, 0.0f64);
            for _ in 0..flowing {
                jet.step(400.0, 0.1, 0.13, 1.4, 1.2, rng.polar_pair());
                (mixing, wall) = (mixing + jet.mixing * jet.mixing / flowing as f64, wall + jet.wall * jet.wall / flowing as f64);
            }
            let (mut mixing_after, mut wall_after, mut mixing_last, mut wall_last) = (0.0f64, 0.0f64, 0.0f64, 0.0f64);
            for n in 0..stopped {
                let held = (jet.mixing_power, jet.wall_power);
                jet.step(0.0, 0.0, 0.0, 1.4, 1.2, rng.polar_pair());
                assert!(jet.mixing_power < held.0 && jet.wall_power < held.1, "at {rate} Hz, {n} steps after the jet stopped, its turbulence does not fall");
                (mixing_after, wall_after) = (mixing_after + jet.mixing * jet.mixing / stopped as f64, wall_after + jet.wall * jet.wall / stopped as f64);
                if n + last >= stopped {
                    (mixing_last, wall_last) = (mixing_last + jet.mixing * jet.mixing / last as f64, wall_last + jet.wall * jet.wall / last as f64);
                }
            }
            assert!(mixing_after < 0.1 * mixing && wall_after < 0.1 * wall, "at {rate} Hz, over the 10 ms after the jet stopped: mixing {mixing_after:.3e} dPa^2 (flowing {mixing:.3e}), walls {wall_after:.3e} (flowing {wall:.3e})");
            assert!(mixing_last < 1e-6 * mixing && wall_last < 1e-6 * wall, "at {rate} Hz, 10 ms after the jet stopped: mixing {mixing_last:.3e} dPa^2 (flowing {mixing:.3e}), walls {wall_last:.3e} (flowing {wall:.3e})");
        }
    }
}
