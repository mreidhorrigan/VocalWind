/*
    A still tract on VocalWind's own network (v24/passive/frequency.rs): its resonances, the poles of the lips' flow for
    a flow put in above its shut glottis, on the walls and the losses it is sung and spoken with. What a body's shapes are
    brought to a language's measured resonances on (vowel_space.rs `Sounded::said`): the engine's own equations, where
    carry.rs `resonances_fine` reads 2.4's network by the sound it makes of an impulse, and quick enough to be read some
    hundreds of times a shape. languages/carry.json `poles` has its settings. */
use crate::carry::{self, PoleSettings, SHUT_GLOTTIS};
use crate::constants::WRITTEN;
use crate::measures::BANDS_HZ;
use crate::v24::constants::{AUDIO_SAMPLING_RATE_HZ, HEAD_TORSO_RADIATION_FILTER};
use crate::v24::jet::{Blown, HissLaw};
use crate::v24::passive::frequency::{Complex, Network, Stepping};
use crate::v24::passive::{PassiveModel, TongueJet};
use crate::v24::tds::{ConstrictionGeometry, Options, TdsModel, TubeCoefficients};
use crate::v24::tract::{TractTube, VocalTract};
use crate::v24::tube::{Tube, FIRST_PHARYNX_SECTION};
use musebots_registry::arithmetic::{HALF, PAIR, TWO};
use musebots_registry::pitch::ratio_cents;
use musebots_registry::units::DB_PER_BEL;

/**
    A tract held still.

    `model`: The passive core, laid for the tract's anatomy.

    `options`: What it is laid with.

    `known`: The resonances last found on the whole grid, and those of the tube last read: a tube a little moved is read
    from them. */
pub struct Still {
    model: PassiveModel,
    options: Options,
    inlets: [Option<crate::technique::Inlet>; PAIR],
    known: Option<(Vec<Complex>, Vec<Complex>)>,
}

/**
    What one of a mouth's jets makes, the mouth held still and blown: which jet it is; how strongly it drives the air where it strikes, in a
    natural-log band under its corner (dPa); how loud that is as the engine writes a sound, over the bands of `BANDS_HZ` (dB); what
    share of the breath's pressure is left as it comes to the passage (0 to 1), its noise going as that; how far the passage is from the
    glottis where it is narrowest (cm); and where it stands before the teeth. */
#[derive(Clone, Copy)]
pub struct Noise {
    pub kind: usize,
    pub dpa: f64,
    pub heard_db: f64,
    pub left: f64,
    pub at_cm: f64,
    pub stands: Option<TongueJet>,
}

/// How the engine's radiated flow (cm3/s) becomes the sound it writes, at a frequency (synth.rs `radiate`): its size.
pub fn radiated(hz: f64) -> f64 {
    let rate = f64::from(AUDIO_SAMPLING_RATE_HZ);
    let turn = TWO * std::f64::consts::PI * hz / rate;
    let (re, im) = HEAD_TORSO_RADIATION_FILTER.iter().enumerate().fold((0.0, 0.0), |(re, im), (n, tap)| (re + tap * (turn * n as f64).cos(), im - tap * (turn * n as f64).sin()));
    WRITTEN * rate * re.hypot(im)
}

impl Still {
    /// A tract as `switches` ask its acoustics (PassiveModel::take_switches: its walls' `tissue=`, its losses), its glottis shut.
    pub fn new(tract: &VocalTract, switches: &[String]) -> Still {
        let mut options = TdsModel::new().options;
        options.generate_noise_sources = false;
        PassiveModel::layout_switches(&mut options, switches);
        let mut t = tract.clone();
        t.calculate(&tract.param.iter().map(|p| p.neutral).collect::<Vec<f64>>());
        let mut tube = Tube::new();
        tube.set_from_tract(&t.tube());
        let mut model = PassiveModel::new(&tube, options);
        model.take_switches(switches);
        model.set_rate(AUDIO_SAMPLING_RATE_HZ as f64);
        model.set_glottis_sections(&SHUT_GLOTTIS.lengths_cm, &SHUT_GLOTTIS.areas_cm2);
        model.set_pressure_source(0.0, 0);
        Still { model, options, inlets: [None; PAIR], known: None }
    }

    /** Read the still tract at the same resting gaps and with the same
    tissue as the phrase. Flow-dependent transfer vanishes at rest.
    A pressure-derived frequency is needed for kargyraa. */
    pub fn supraglottal(self, controls: &crate::technique::Gestures, ventricular_hz: Option<f64>) -> Result<Still, String> {
        self.supraglottal_frame(controls, ventricular_hz, &[])
    }

    /** Freeze resting widths, adduction and stiffness at a particular
    glottal frame. As in a new phrase, the material starts undamaged. */
    pub fn supraglottal_frame(mut self, controls: &crate::technique::Gestures, ventricular_hz: Option<f64>, frame: &[f64]) -> Result<Still, String> {
        use crate::v24::synth::{INLET_AT, STIFFNESS_AT};
        let logs = frame.get(STIFFNESS_AT..INLET_AT);
        self.inlets = controls.inlets().map(|inlet| inlet.map(|i| i.at(frame)));
        for &i in self.inlets.iter().flatten() {
            let site = i.model.site();
            let hz = match site {
                crate::technique::FoldSite::Ventricular => ventricular_hz.or(i.hz),
                crate::technique::FoldSite::Aryepiglottic => i.hz,
            }.ok_or("missing supraglottal frequency")?;
            if !self.model.supports_slit(site) || !(hz > 0. && hz < f64::from(AUDIO_SAMPLING_RATE_HZ) / musebots_registry::arithmetic::TWO) {
                return Err(format!("{} measurement needs yielding sampled walls and a natural frequency in band", site.name()));
            }
            if let Some(values) = logs {
                let offset = site as usize * PAIR;
                for &v in &values[offset..offset + PAIR] {
                    let local = hz * v.exp().sqrt();
                    if !(local > 0. && local < f64::from(AUDIO_SAMPLING_RATE_HZ) / musebots_registry::arithmetic::TWO) {
                        return Err(format!("{} local stiffness outside the acoustic band", site.name()));
                    }
                }
            }
            self.model.lay_slit(hz, i.depth, i.model, controls.layer(i), controls.covers[site as usize]);
        }
        if let Some(values) = logs { self.model.inlet_springs(values); }
        self.forget();
        Ok(self)
    }

    pub fn ventricular(self, controls: &crate::technique::Gestures, natural_hz: f64) -> Result<Still, String> {
        self.supraglottal(controls, Some(natural_hz))
    }

    /// The network a tube of the tract's lays.
    pub fn network(&mut self, tube: &TractTube) -> Network {
        let k = self.coefficients(tube, false);
        self.model.network(&k)
    }

    /**
        The same with a breath through it, `pressure_dpa` above its folds; and the jets that this drives through the mouth's
        narrow passages, the narrowest's first, where each strikes and what. */
    pub fn blown(&mut self, tube: &TractTube, pressure_dpa: f64) -> (Network, Vec<(ConstrictionGeometry, Blown)>) {
        let (k, flow) = self.breathed(tube, pressure_dpa);
        (self.model.network_blown(&k, flow), k.jets_in_mouth().into_iter().map(|jet| (jet, k.blown(&jet, flow))).collect())
    }

    /// What each of the mouth's jets makes under such a breath, the one that is heard the loudest first: by what comes of it out of the lips and the nostrils, not by what it drives in the mouth, where a noise made behind a passage is kept.
    pub fn noises(&mut self, tube: &TractTube, pressure_dpa: f64) -> Vec<Noise> {
        let (k, flow) = self.breathed(tube, pressure_dpa);
        let (network, law) = (self.model.network_blown(&k, flow), HissLaw::default());
        let [every_hz, .., last_hz] = BANDS_HZ;
        let heard: Vec<(f64, f64)> = (1..).map(|n| f64::from(n) * every_hz).take_while(|hz| *hz <= last_hz).map(|hz| (hz, radiated(hz).powi(2))).collect();
        let noise = |jet: &ConstrictionGeometry| {
            let jets = [(*jet, k.blown(jet, flow))];
            let left = (self.model.left_at(jet.narrowest, pressure_dpa, flow) / pressure_dpa).max(0.0);
            let at_cm = k.length[FIRST_PHARYNX_SECTION..jet.narrowest].iter().sum::<f64>() + HALF * k.length[jet.narrowest];
            let power: f64 = heard.iter().map(|&(hz, out)| network.hissed(&jets, &law, hz) * out).sum();
            Noise { kind: jet.kind, dpa: law.made(&jets[0].1).iter().map(|(power, _)| power).sum::<f64>().sqrt(), heard_db: DB_PER_BEL * (power * every_hz).log10(), left, at_cm, stands: TongueJet::at(&k, jet.kind) }
        };
        let mut each: Vec<Noise> = k.jets_in_mouth().iter().map(noise).collect();
        each.sort_by(|a, b| b.heard_db.total_cmp(&a.heard_db));
        each
    }

    /// A tube laid with its jets, and how fast a breath goes through it (cm3/s).
    fn breathed(&mut self, tube: &TractTube, pressure_dpa: f64) -> (TubeCoefficients, f64) {
        let k = self.coefficients(tube, true);
        let flow = self.model.steady_flow(&k, pressure_dpa);
        (k, flow)
    }

    fn coefficients(&mut self, tube: &TractTube, jets: bool) -> TubeCoefficients {
        let mut laid = Tube::new();
        laid.set_from_tract(tube);
        for i in self.inlets.iter().flatten() {
            i.lay(&mut laid);
            laid.calc_positions();
        }
        let mut tds = TdsModel::new();
        tds.options = Options { generate_noise_sources: jets, jet_sources: true, hisses: jets.then(HissLaw::default), ..self.options };
        tds.set_tube(&laid, false);
        let mut k = TubeCoefficients::default();
        tds.tube_coefficients(&mut k);
        k
    }

    /// Its glottis held at these lengths (cm) and areas (cm2) from here on, as a sound's folds stand (`new`: shut).
    pub fn opened(mut self, lengths_cm: &[f64; PAIR], areas_cm2: &[f64; PAIR]) -> Still {
        self.model.set_glottis_sections(lengths_cm, areas_cm2);
        self
    }

    /**
        A tube's first `count` resonances (Hz), fewer where it has fewer under the grid's top: followed from the tube read
        before where each has moved by no more than `followed_cents` since the whole grid was searched, and otherwise the
        grid's peaks, each its pole. */
    pub fn resonances(&mut self, tube: &TractTube, count: usize) -> Vec<f64> {
        let s = &carry::settings().poles;
        let network = self.network(tube);
        let followed = self.known.as_ref().filter(|k| k.0.len() == count).and_then(|(searched, last)| follow(&network, searched, last, s));
        let found = match followed {
            Some(poles) => poles,
            None => {
                let poles = search(&network, count, s);
                self.known = Some((poles.clone(), poles.clone()));
                poles
            }
        };
        if let Some(known) = &mut self.known {
            known.1 = found.clone();
        }
        found.iter().map(|p| p.frequency_and_bandwidth().0).collect()
    }

    /// The tube next read searched on the whole grid, whatever was read before.
    pub fn forget(&mut self) {
        self.known = None;
    }
}

/// How far a pole is from another (cents).
fn cents(a: Complex, b: Complex) -> f64 {
    ratio_cents(a.frequency_and_bandwidth().0 / b.frequency_and_bandwidth().0)
}

/// Each pole found again from where it was last; none where one is not, is another's, or is too far from where the grid had it.
fn follow(network: &Network, searched: &[Complex], last: &[Complex], s: &PoleSettings) -> Option<Vec<Complex>> {
    let found = last.iter().map(|&p| network.resonance(p, Stepping::Continuous)).collect::<Option<Vec<_>>>()?;
    let apart = found.windows(PAIR).all(|w| cents(w[1], w[0]) > s.apart_cents);
    (apart && found.iter().zip(searched).all(|(&a, &b)| cents(a, b).abs() <= s.followed_cents)).then_some(found)
}

/// The first `count` peaks of the lips' flow on the grid, each its pole, lowest first.
fn search(network: &Network, count: usize, s: &PoleSettings) -> Vec<Complex> {
    let size = |hz: f64| network.response(Complex::tone(hz), Stepping::Continuous).mouth.abs();
    let mut poles: Vec<Complex> = Vec::new();
    let (mut before, mut here) = (size(s.from_hz), size(s.from_hz + s.step_hz));
    let mut hz = s.from_hz + s.step_hz;
    while hz + s.step_hz <= s.to_hz && poles.len() < count {
        let after = size(hz + s.step_hz);
        if here > before && here >= after {
            let pole = network.resonance(Complex::resonance(hz, s.width_hz), Stepping::Continuous);
            poles.extend(pole.filter(|&p| poles.last().is_none_or(|&q| cents(p, q) > s.apart_cents)));
        }
        (before, here, hz) = (here, after, hz + s.step_hz);
    }
    poles
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::blend::{synthesis_home, voices_file, Voices};
    use crate::carry::resonances_fine;
    use crate::constants::SOUND_VELOCITY_CGS;
    use crate::v24::speaker::Speaker;
    use crate::v24::tube::{Fossae, Pocket};

    /**
        A measured speaker's vowels on the two networks: VocalWind's first three resonances lie by those 2.4's makes of an
        impulse, and one followed from its neighbour is the one the whole grid finds. */
    #[test]
    fn a_still_tract_resonates_as_the_engine_it_came_from() {
        let voices = Voices::read(&voices_file()).unwrap();
        let Ok((text, _)) = voices.blend_sung(&synthesis_home(), "JD2=1", None) else {
            eprintln!("skipped: JD2's speaker file is not installed");
            return;
        };
        let mut tract = Speaker::parse(&text).unwrap().tract;
        let mut still = Still::new(&tract, &["tissue=1".to_string()]);
        let mut furthest = [0.0f64; 3];
        for vowel in ["a", "e", "i", "o", "u", "E", "I", "O", "U", "2", "y", "@"] {
            let mut shape = tract.shape(vowel).unwrap();
            tract.calculate(&shape);
            let tube = tract.tube();
            let (own, other) = (still.resonances(&tube, 3), resonances_fine(&tube, carry::settings().top_hz));
            for (k, most) in furthest.iter_mut().enumerate() {
                *most = most.max((1200.0 * (own[k] / other[k]).log2()).abs());
            }
            shape[crate::v24::tract::TCY] += 0.02;
            tract.calculate(&shape);
            let moved = still.resonances(&tract.tube(), 3);
            still.forget();
            let searched = still.resonances(&tract.tube(), 3);
            assert!(moved.iter().zip(&searched).all(|(a, b)| (a - b).abs() < 1e-3), "{vowel}: {moved:?} {searched:?}");
        }
        println!("furthest from 2.4's: {furthest:.0?} cents");
        assert!(furthest.iter().all(|&c| c < 100.0), "{furthest:?}");
    }

    /**
        Two piriform fossae laid as men's were measured each take out the wave four times their length, whatever the vowel,
        and lower an open one's first resonance by about a tenth, as a man's own did let out of the water that filled them
        (Dang & Honda 1997: [a] by 10%). */
    #[test]
    fn two_fossae_take_out_two_bands_and_lower_an_open_vowel() {
        const OPEN_LOWERED: std::ops::Range<f64> = 0.05..0.12;
        const OFF: f64 = 0.03;
        const TAKEN_DB: f64 = 15.0;
        let Some(speaker) = crate::parting::tests::jd2() else { return };
        let mut tract = speaker.tract;
        let laid = Voices::read(&voices_file()).unwrap().fossae(&[("JD2".to_string(), 1.0)]).unwrap();
        let shut = Fossae::Two([Pocket { length_cm: laid.pockets()[0].length_cm, volume_cm3: 1e-3 }; 2]);
        let mut read = |fossae: Fossae, vowel: &str| {
            tract.anatomy.fossae = fossae;
            let shape = tract.shape(vowel).unwrap();
            tract.calculate(&shape);
            let (tube, mut still) = (tract.tube(), Still::new(&tract, &["tissue=1".to_string()]));
            let network = still.network(&tube);
            let loud = |hz: usize| network.response(Complex::tone(hz as f64), Stepping::Continuous).mouth.abs();
            let level: Vec<f64> = (3700..5000).map(|hz| 20.0 * loud(hz).log10()).collect();
            (still.resonances(&tube, 1)[0], level)
        };
        for vowel in ["a", "i", "u"] {
            let ((with, open), (without, closed)) = (read(laid, vowel), read(shut, vowel));
            for pocket in laid.pockets() {
                let own = SOUND_VELOCITY_CGS / (4.0 * pocket.length_cm);
                let near = ((1.0 - OFF) * own) as usize - 3700..((1.0 + OFF) * own) as usize - 3700;
                let dip = near.clone().filter(|&k| open[k] < open[k - 1] && open[k] < open[k + 1]).min_by(|&a, &b| open[a].total_cmp(&open[b]));
                let taken = dip.map(|k| closed[k] - open[k]);
                println!("[{vowel}]: a pocket of {:.2} cm takes {taken:.0?} dB out at {:?} Hz", pocket.length_cm, dip.map(|k| k + 3700));
                assert!(taken.is_some_and(|db| db > TAKEN_DB), "[{vowel}]: {own:.0} Hz, {taken:?} dB");
            }
            if vowel == "a" {
                assert!(OPEN_LOWERED.contains(&(1.0 - with / without)), "{with:.0} Hz with them, {without:.0} without");
            }
        }
    }

    /** What three vowels send out of the mouth and the nose goes, from one part of the mouth a five-hundredth below where it stands to one above, as one solve of the vowel's own network tells within a twentieth (`Network::sent_near`). */
    #[test]
    fn a_mouth_moved_a_little_sounds_as_its_neighbour_foretells() {
        use crate::v24::tract::{JA, LP, TCX, TCY, TTX};
        const MOVED: f64 = 0.002;
        const WITHIN: f64 = 0.05;
        const UNTOLD: f64 = 1e-5;
        let Some(speaker) = crate::parting::tests::jd2() else { return };
        let mut tract = speaker.tract;
        tract.mended = true;
        crate::hisses::own_anatomy(&mut tract);
        let mut still = Still::new(&tract, &["tissue=1".to_string()]);
        for name in ["a", "i", "u"] {
            let own = tract.shape(name).unwrap();
            let mut network = |shape: &[f64]| { tract.calculate(shape); still.network(&tract.tube()) };
            let base = network(&own);
            let near: Vec<Network> = [JA, LP, TCX, TCY, TTX].iter().flat_map(|&m| [(m, -MOVED), (m, MOVED)]).map(|(m, by)| {
                let mut there = own;
                there[m] += by;
                network(&there)
            }).collect();
            for hz in [210.0, 730.0, 1_290.0, 2_450.0, 4_100.0, 6_900.0] {
                let s = Complex::tone(hz);
                let whole = |by: &Network| { let r = by.response(s, Stepping::Continuous); r.mouth + r.nostrils };
                let (is, told) = base.sent_near(&near, s);
                assert!((is - whole(&base)).abs() <= 1e-9 * is.abs(), "[{name}] at {hz} Hz");
                for (sides, told) in near.chunks_exact(2).zip(told.chunks_exact(2)) {
                    let (went, told) = (whole(&sides[1]) - whole(&sides[0]), told[1] - told[0]);
                    assert!((told - went).abs() <= WITHIN * went.abs() + UNTOLD * is.abs(), "[{name}] at {hz} Hz goes by {went:?}, is told by {told:?}");
                }
            }
        }
    }

    /**
        A hiss's mouth held still and blown on the engine, a sample a step, sounds as its jets' law and the network answer for
        the breath that is over its folds: where one jet alone strikes, where another is stopped behind its passage, as the
        tongue's is behind the lip in an [f] beside [i], and where the tongue is between the teeth. */
    #[test]
    fn a_blown_mouth_sounds_as_its_law_and_its_network_answer() {
        let Some(speaker) = crate::parting::tests::jd2() else { return };
        let mut tract = speaker.tract;
        tract.mended = true;
        crate::hisses::own_anatomy(&mut tract);
        let glottis = ([0.3, 0.3], [0.23, 0.185]);
        for name in ["ll-dental-fricative(i)", "ll-dental-fricative(a)", "tt-alveolar-fricative(a)", "tt-dental-fricative(i)"] {
            let mut shape = crate::made::held_in(&mut tract.clone(), "en-us", name, tract.shape(name).unwrap()).unwrap();
            crate::hisses::lay_passage(&mut tract.clone(), name, &mut shape).unwrap();
            tract.calculate(&shape);
            let mut laid = Tube::new();
            laid.set_from_tract(&tract.tube());
            let switches = ["tissue=1", "hisses=measured", "step=sample"].map(String::from);
            let mut still = Still::new(&tract, &switches[..1]).opened(&glottis.0, &glottis.1);
            let k = still.coefficients(&tract.tube(), true);
            let mut options = TdsModel::new().options;
            PassiveModel::layout_switches(&mut options, &switches);
            let mut model = PassiveModel::new(&laid, options);
            model.take_switches(&switches);
            let rate = AUDIO_SAMPLING_RATE_HZ as f64;
            model.set_rate(rate);
            model.set_glottis_sections(&glottis.0, &glottis.1);
            model.set_pressure_source(7_800.0, crate::v24::tube::FIRST_TRACHEA_SECTION as i32);
            let (settles, n) = ((0.1 * rate) as usize, (0.4 * rate) as usize);
            let (mut said, mut over) = (Vec::with_capacity(n), 0.0);
            for i in 0..settles + n {
                let radiated = model.proceed_time_step_with(&k);
                if i >= settles {
                    said.push(radiated.mouth + radiated.nostrils);
                    over += model.section_pressure(crate::v24::tube::UPPER_GLOTTIS_SECTION) / n as f64;
                }
            }
            let (network, jets) = still.blown(&tract.tube(), over);
            for about in [2_000.0, 4_000.0, 7_000.0] {
                let bins: Vec<f64> = (0..32).map(|k| about * (1.0 + 0.01 * (k as f64 - 15.5))).collect();
                let heard = bins.iter().map(|&hz| {
                    let (re, im) = said.iter().enumerate().fold((0.0, 0.0), |(re, im), (i, x)| {
                        let turn = 2.0 * std::f64::consts::PI * i as f64;
                        let (at, window) = (turn * hz / rate, 1.0 - (turn / n as f64).cos());
                        (re + x * window * at.cos(), im - x * window * at.sin())
                    });
                    2.0 * (re * re + im * im) / (1.5 * n as f64 * rate)
                }).sum::<f64>();
                let answered = bins.iter().map(|&hz| network.hissed(&jets, &HissLaw::default(), hz)).sum::<f64>();
                let off_db = 10.0 * (heard / answered).log10();
                assert!(off_db.abs() < 3.0, "{name}, about {about} Hz: {off_db:.1} dB from what its law and its network answer");
            }
        }
    }
}
