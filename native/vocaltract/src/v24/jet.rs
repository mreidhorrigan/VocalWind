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
    (acoustics/tract.json `breath` has the three papers), in two parts, each a pressure across the tube above the folds:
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
        width): as the slit narrows the band climbs -- the high frequencies are made as the folds close;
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
use crate::rng::Mt19937;

include!(concat!(env!("OUT_DIR"), "/tract-v24-jet.rs"));

/**
    The laws' sizes (acoustics/tract.json `breath`, each with what it is and where it comes from).

    `mixing`: The mixing noise's pressure a natural-log band of frequency, as a factor on rho U^3 A / (c A_above).

    `wall`: The walls' force's noise's rms pressure, as a factor on rho U^2 (A / A_above)^`wall_share`.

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
    One section of the 1/f spectrum's making: a first-order low-pass at `pole` times the corner, mixed with what it is
    given so that a quarter decade above its pole it levels (`level`: the pole over the zero); its low-pass's share a
    step, as last laid, and what it holds. */
#[derive(Clone, Copy, Debug, Default)]
struct Section {
    pole: f64,
    level: f64,
    share: f64,
    held: f64,
}

/**
    The jet's noise as it is stepped: its law, its filters as last laid and what they hold, each part's power as its
    turbulence stands, and each part's pressure this step (dPa).

    `pink_level`: The sections' power gain times the frequency over the corner, where they fall as 1/f.

    `laid_for`: The corner the filters were last laid for (Hz), its low-pass's share a step, and what it holds.

    `tuned`: The frequency each part's turbulence was made at, as it is held (the natural logarithm of Hz: the mixing
    noise's corner, the walls' noise's peak): each step's new power comes at the jet's own, the power held keeps
    its own, the two by their shares of the power. */
#[derive(Clone, Debug)]
pub struct Jet {
    pub law: JetLaw,
    rate_hz: f64,
    pink: Vec<Section>,
    pink_level: f64,
    laid_for: f64,
    corner_share: f64,
    corner: f64,
    band: [f64; 2],
    rise: f64,
    fall: f64,
    mixing_power: f64,
    wall_power: f64,
    tuned: [f64; 2],
    pub mixing: f64,
    pub wall: f64,
}

impl Jet {
    pub fn new(law: JetLaw, rate_hz: f64) -> Jet {
        let mut jet = Jet { law, rate_hz, pink: Vec::new(), pink_level: 1.0, laid_for: 0.0, corner_share: 0.0, corner: 0.0, band: [0.0; 2], rise: 0.0, fall: 0.0, mixing_power: 0.0, wall_power: 0.0, tuned: [0.0; 2], mixing: 0.0, wall: 0.0 };
        jet.set_rate(rate_hz);
        jet
    }

    /**
        Stepped at `rate_hz` from here on, at rest: the 1/f sections placed -- a pole each half decade from where the
        spectrum begins to fall (the law's two Strouhal numbers' ratio, under the corner) to JET_PINK_BEYOND times the
        corner, each with its zero a quarter decade above -- and their level read off their own response. */
    /*
        (their level: the mean, between where they begin and the corner, of their power gain times the frequency
        over the corner -- the 1/f they make, read at a dozen frequencies off the filters they stand for)

        (|level + (1 - level) / (1 + j x / pole)|^2) */
    pub fn set_rate(&mut self, rate_hz: f64) {
        self.rate_hz = rate_hz;
        let (half_decade, quarter_decade) = (10f64.sqrt(), 10f64.sqrt().sqrt());
        let from = self.law.mixing_strouhal_from / self.law.mixing_strouhal;
        self.pink.clear();
        let mut pole = from;
        while pole * quarter_decade <= JET_PINK_BEYOND {
            self.pink.push(Section { pole, level: 1.0 / quarter_decade, share: 0.0, held: 0.0 });
            pole *= half_decade;
        }
        const READINGS: i32 = 12;
        let mut sum = 0.0;
        for n in 0..READINGS {
            let x = from * (1.0 / from).powf((n as f64 + 0.5) / READINGS as f64);
            let mut gain = 1.0;
            for p in &self.pink {
                let (re, im) = (1.0 / (1.0 + (x / p.pole).powi(2)), -(x / p.pole) / (1.0 + (x / p.pole).powi(2)));
                gain *= (p.level + (1.0 - p.level) * re).powi(2) + ((1.0 - p.level) * im).powi(2);
            }
            sum += (gain * x).ln();
        }
        self.pink_level = (sum / READINGS as f64).exp();
        self.rise = 1.0 - (-1.0 / (self.law.rise_s * rate_hz)).exp();
        self.fall = 1.0 - (-1.0 / (self.law.fall_s * rate_hz)).exp();
        self.reset();
    }

    /// At rest: no turbulence, the filters empty and not yet laid.
    pub fn reset(&mut self) {
        for p in self.pink.iter_mut() {
            p.held = 0.0;
        }
        self.laid_for = 0.0;
        self.corner = 0.0;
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
        `wall`, each part's pressure (dPa). Two draws from `rng`. */
    /*
        (the jet's share of the tube above it, never more than the whole)

        The frequencies this step's jet makes its noise at: the mixing noise's corner, f = S U / D, D the width of the
        tube above; the walls' noise's peak, f = S U / d, d the glottis's hydraulic diameter -- twice a slit's width,
        the area over the folds' length.

        The turbulence's own time: each part's power toward what the jet would make steadily -- what is held dying
        away, what the jet makes this step joining it -- and its frequency with it: what is held keeps the frequency
        it was made at, what is made comes at the jet's own, by their shares of the power.

        The mixing noise: level, then 1/f, then a first-order low-pass besides at its corner -- every filter's
        frequency the corner's times its own place, laid again where the corner has moved by JET_RETUNE of itself.

        (white noise of unit variance a step holds 2 / rate of power a hertz; where they fall as 1/f the sections
        make that their level times the corner over the frequency: the law's pressure squared over the frequency.
        Each filter's level for its tuning is set at its input, so that a filter laid again never scales what it
        holds: set at its output, it multiplied what the filters held of the jet before by the square root of the
        two tunings' ratio -- some nine times as the folds closed and the jet's corner fell to the least -- and held
        it, a pressure of tens of thousands of dPa across the closed glottis that drove the flow down through the
        opening folds: research/VOCALWIND_BREATH.md, 11.)

        The walls' noise: a second-order band about its peak, its rms the law's. (A state-variable filter in its
        trapezoidal form, which stays itself as its frequency moves: V. Zavalishin 2012, "The Art of VA Filter
        Design".)

        (a band of unit peak passes pi f / 2 Q of white noise's hertz; one held under its true peak is heard by its
        lower skirt, kept at the true band's level there -- its level, as the mixing noise's, set at its input) */
    pub fn step(&mut self, flow: f64, least: f64, upper: f64, folds_length: f64, above: f64, rng: &mut Mt19937) {
        let area = least.max(MIN_AREA_CM2);
        let speed = if flow > 0.0 { (flow / area).min(SOUND_VELOCITY_CGS) } else { 0.0 };
        let share = area / above.max(area);
        let dynamic = AMBIENT_DENSITY_CGS * speed * speed;
        let widening = ((upper - least) / (self.law.widening * area)).clamp(0.0, 1.0);
        let (mixing, wall) = (self.law.mixing * dynamic * share * speed / SOUND_VELOCITY_CGS, self.law.wall * dynamic * share.powf(self.law.wall_share) * widening);
        let (most, least) = (JET_NYQUIST_SHARE * self.rate_hz, JET_CORNER_LEAST_HZ);
        let width = (4.0 * above.max(area) / PI).sqrt();
        let diameter = if folds_length > 0.0 { 2.0 * area / folds_length } else { (4.0 * area / PI).sqrt() };
        let made_at = [(self.law.mixing_strouhal * speed / width).clamp(least, most), (self.law.wall_strouhal * speed / diameter).max(least)];
        let [tuned_mixing, tuned_wall] = &mut self.tuned;
        for ((power, tuned), (target, at)) in [(&mut self.mixing_power, tuned_mixing), (&mut self.wall_power, tuned_wall)].into_iter().zip([(mixing * mixing, made_at[0]), (wall * wall, made_at[1])]) {
            let share = if target > *power { self.rise } else { self.fall };
            let made = target * share;
            *power += (target - *power) * share;
            if made > 0.0 && *power > 0.0 {
                *tuned += (at.ln() - *tuned) * (made / *power).min(1.0);
            }
        }
        let (white_mixing, white_wall) = rng.polar_pair();
        let corner = self.tuned[0].exp().clamp(least, most);
        if (corner - self.laid_for).abs() > JET_RETUNE * self.laid_for {
            self.laid_for = corner;
            let share = |hz: f64| 1.0 - (-2.0 * PI * hz / self.rate_hz).exp();
            self.corner_share = share(corner);
            for p in self.pink.iter_mut() {
                p.share = share(p.pole * corner);
            }
        }
        let mut y = white_mixing * (self.rate_hz / (2.0 * self.pink_level * self.laid_for)).sqrt();
        for p in self.pink.iter_mut() {
            p.held += (y - p.held) * p.share;
            y = p.level * y + (1.0 - p.level) * p.held;
        }
        self.corner += (y - self.corner) * self.corner_share;
        self.mixing = self.mixing_power.sqrt() * self.corner;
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
                jet.step(flow, least, upper, length, above, &mut rng);
            }
            for _ in 0..n {
                jet.step(flow, least, upper, length, above, &mut rng);
                mixing.push(jet.mixing);
                wall.push(jet.wall);
            }
            let speed = flow / least;
            let share = least / above;
            let expected_mixing = law.mixing * AMBIENT_DENSITY_CGS * speed.powi(3) / SOUND_VELOCITY_CGS * share;
            let expected_wall = law.wall * AMBIENT_DENSITY_CGS * speed * speed * share.powf(wall_share);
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
        No flow, no noise; a flow downward, none; a glottis narrowing upward, narrowest at its exit, makes no walls'
        noise; and one narrowest within, its exit wider, makes it as one widening upward from its entrance does. */
    #[test]
    fn no_jet_no_noise() {
        let mut jet = Jet::new(JetLaw::default(), 48_000.0);
        let mut rng = Mt19937::new(7);
        for flow in [0.0, -300.0] {
            for _ in 0..2_000 {
                jet.step(flow, 0.1, 0.13, 1.4, 1.2, &mut rng);
            }
            assert_eq!((jet.mixing, jet.wall), (0.0, 0.0));
        }
        for _ in 0..2_000 {
            jet.step(400.0, 0.1, 0.1, 1.4, 1.2, &mut rng);
        }
        assert!(jet.mixing != 0.0 && jet.wall == 0.0);
        for _ in 0..2_000 {
            jet.step(400.0, 0.08, 0.1, 1.4, 1.2, &mut rng);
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
            jet.step(400.0, 0.02, 0.03, 1.4, 1.2, &mut rng);
            mixing.push(jet.mixing);
            wall.push(jet.wall);
        }
        for _ in 0..after {
            jet.step(2.0, 0.0057, 0.0057, 1.4, 1.2, &mut rng);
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
                jet.step(400.0, 0.1, 0.13, 1.4, 1.2, &mut rng);
                (mixing, wall) = (mixing + jet.mixing * jet.mixing / flowing as f64, wall + jet.wall * jet.wall / flowing as f64);
            }
            let (mut mixing_after, mut wall_after, mut mixing_last, mut wall_last) = (0.0f64, 0.0f64, 0.0f64, 0.0f64);
            for n in 0..stopped {
                let held = (jet.mixing_power, jet.wall_power);
                jet.step(0.0, 0.0, 0.0, 1.4, 1.2, &mut rng);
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
