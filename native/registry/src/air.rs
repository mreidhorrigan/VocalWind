// The house air law, the one Rust implementation every engine takes (registry/physics/equations.json `air-*`; A.
// Ernoult 2023, "Effect of air humidity and carbon dioxide in the sound propagation for the modeling of wind musical
// instruments", Inria RR-9500; OpenWInD's 'RR' expressions, its viscosity and conduction a dry air's): the registry's own
// equations (src/equations.rs), the body maker's bores (native/openwind-maker), the impedance crate's
// (native/impedance).
// At a uniform `temperature` (C), `humidity` (its share, 0 to 1) and `carbon` (carbon dioxide's molar fraction).

use crate::arithmetic::{HALF, PAIR};
use crate::real::Real;

/** ISO 9613-1:1993: a neper's decibels as it rounds them; what still, dry air takes (its eq. 5), and the power of the
    temperature by which the two gases' relaxations fall. The standard's atmosphere, kPa; a share's hundred. */
const DECIBELS: f64 = 8.686;
const CLASSICAL: f64 = 1.84e-11;
const COOLING: f64 = -2.5;
const ATMOSPHERE: f64 = 101.325;
const PERCENT: f64 = 100.0;

/// The air's properties at a temperature, humidity and carbon dioxide: its density (kg/m^3), speed of sound (m/s), ratio
/// of specific heats, specific heat at constant pressure (J/(kg K)), viscosity (Pa s), thermal conductivity (W/(m K)),
/// and the water's molar fraction it holds.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Air<N = f64> {
    pub rho: N,
    pub c: N,
    pub gamma: N,
    pub cp: N,
    pub mu: N,
    pub kappa: N,
    pub h: N,
}

/// The air law's terms: 20 C in kelvin, the temperature in kelvin, the water's molar fraction from the relative
/// humidity (Zuckerwar's handbook, Eq. 16.11 with 16.13.a), and each term's departure from 20 C, 50 % humidity and 420
/// ppm of carbon dioxide.
pub fn air<N: Real>(temperature: N, humidity: N, carbon: N) -> Air<N> {
    let n = N::cst;
    let t0 = n(crate::own::CELSIUS_ZERO);
    let t20 = t0 + 20.0;
    let t = temperature + t0;
    let h = humidity * n(10.0).powf(n(5.21899) - n(5.8294) * t20 / t - n(1.0252) * ((t20 / t) * (t20 / t)));
    let dh = h - 0.011571;
    let dco2 = carbon - 0.00042;
    let dt = t / t20 - 1.0;
    let cp = n(1012.25)
        * (n(1.0) + n(0.5438) * dh + n(0.638) * (dh * dh) - n(0.1594) * dco2 + n(0.075) * (dco2 * dco2) + n(0.00952) * dt + n(0.0406) * (dt * dt)
            + n(0.3976) * dco2 * dt);
    let gamma = n(1.40108) * (n(1.0) - n(0.06) * dh - n(0.104) * dco2 - n(0.0087) * dt - n(0.154) * dco2 * dt);
    let rho = n(1.1993) * t20 / t * (n(1.0) - n(0.3767) * dh + n(0.4162) * dco2 - n(0.00291) * dt);
    let c = n(343.986) * (t / t20 * (n(1.0) + n(0.314) * dh - n(0.52) * dco2 + n(0.25) * (dco2 * dco2) - n(0.16) * dco2 * dt)).sqrt();
    let mu = n(1.8206e-05) * (n(1.0) + n(0.77013) * dt);
    let kappa = n(0.025562) * (n(1.0) + n(0.849) * dt);
    Air { rho, c, gamma, cp, mu, kappa, h }
}

/** How many relaxations a medium's absorption is said by. */
pub const RELAXATIONS: usize = PAIR * PAIR;

/**
    What a medium takes from a sound: a part that grows as the frequency squared, dB/m for each Hz^2, and each relaxation's
    frequency, Hz, and what it takes far above it, dB/m. */
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Absorbing {
    pub classical: f64,
    pub relaxes: [[f64; PAIR]; RELAXATIONS],
}

impl Absorbing {
    /** dB a metre at `hz`. */
    pub fn at(&self, hz: f64) -> f64 {
        let f2 = hz * hz;
        self.classical * f2 + self.relaxes.iter().filter(|[at, _]| *at > 0.0).map(|[at, most]| most * f2 / (at * at + f2)).sum::<f64>()
    }

    /** `share` of this with `there` of another: the strongest relaxations of the two are kept. */
    pub fn with(&self, share: f64, other: &Self, there: f64) -> Self {
        let mut all: Vec<[f64; PAIR]> = self.relaxes.iter().map(|[at, most]| [*at, most * share]).chain(other.relaxes.iter().map(|[at, most]| [*at, most * there])).collect();
        all.sort_by(|a, b| b[1].total_cmp(&a[1]));
        Self { classical: self.classical * share + other.classical * there, relaxes: std::array::from_fn(|k| all[k]) }
    }
}

/** ISO 9613-1:1993's oxygen and nitrogen at `temperature` C, `humidity` % relative and `pressure` atmospheres: each one's
    relaxation frequency and its strength there, and how much the temperature takes from both. */
struct Relaxing<N> {
    oxygen: [N; PAIR],
    nitrogen: [N; PAIR],
    warmth: N,
}

fn relaxing<N: Real>(temperature: N, humidity: N, pressure: N) -> Relaxing<N> {
    let n = N::cst;
    let (t, t0) = (temperature + 273.15, n(273.15) + 20.0);
    let saturation = n(10.0).powf(n(-6.8346) * (n(273.16) / t).powf(n(1.261)) + 4.6151);
    let h = humidity * saturation / pressure;
    let oxygen = pressure * (n(24.0) + n(4.04e4) * h * (n(0.02) + h) / (n(0.391) + h));
    let nitrogen = pressure * (t / t0).powf(n(-0.5)) * (n(9.0) + n(280.0) * h * (n(-4.170) * ((t / t0).powf(n(-1.0 / 3.0)) - 1.0)).exp());
    Relaxing { oxygen: [oxygen, n(0.01275) * (n(-2239.1) / t).exp()], nitrogen: [nitrogen, n(0.1068) * (n(-3352.0) / t).exp()], warmth: t / t0 }
}

/// ISO 9613-1:1993's absorption of sound by air (eqs. 3 to 5): dB a metre at `hz`,
/// the air at `temperature` C, `humidity` % relative and `kilopascals`.
pub fn absorption<N: Real>(hz: N, temperature: N, humidity: N, kilopascals: N) -> N {
    let n = N::cst;
    let pressure = kilopascals / ATMOSPHERE;
    let Relaxing { oxygen: [oxygen, some], nitrogen: [nitrogen, more], warmth } = relaxing(temperature, humidity, pressure);
    let f2 = hz * hz;
    n(DECIBELS) * f2 * (n(CLASSICAL) / pressure * warmth.powf(n(HALF)) + warmth.powf(n(COOLING)) * (some / (oxygen + f2 / oxygen) + more / (nitrogen + f2 / nitrogen)))
}

/** The same air's absorption for every frequency at once, its `humidity` a share, its `pressure` in atmospheres. */
pub fn absorbing(temperature: f64, humidity: f64, pressure: f64) -> Absorbing {
    let air = relaxing(temperature, humidity * PERCENT, pressure);
    let taken = |[at, strength]: [f64; PAIR]| [at, DECIBELS * at * strength * air.warmth.powf(COOLING)];
    let mut relaxes = [[0.0; PAIR]; RELAXATIONS];
    relaxes[0] = taken(air.oxygen);
    relaxes[1] = taken(air.nitrogen);
    Absorbing { classical: DECIBELS * CLASSICAL / pressure * air.warmth.powf(HALF), relaxes }
}
