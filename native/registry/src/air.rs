// The house air law, the one Rust implementation every engine takes (registry/physics/equations.json `air-*`; A.
// Ernoult 2023, "Effect of air humidity and carbon dioxide in the sound propagation for the modeling of wind musical
// instruments", Inria RR-9500; OpenWInD's 'RR' expressions, its viscosity and conduction a dry air's): the registry's own
// equations (src/equations.rs), the body maker's bores (native/openwind-maker), the impedance crate's
// (native/impedance) -- each operation as registry/equations.js computes it, so that both languages give the same bits.
// At a uniform `temperature` (C), `humidity` (its share, 0 to 1) and `carbon` (carbon dioxide's molar fraction).

use crate::arithmetic::{HALF, PAIR};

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
pub struct Air {
    pub rho: f64,
    pub c: f64,
    pub gamma: f64,
    pub cp: f64,
    pub mu: f64,
    pub kappa: f64,
    pub h: f64,
}

/// The air law's terms: 20 C in kelvin, the temperature in kelvin, the water's molar fraction from the relative
/// humidity (Zuckerwar's handbook, Eq. 16.11 with 16.13.a), and each term's departure from 20 C, 50 % humidity and 420
/// ppm of carbon dioxide.
pub fn air(temperature: f64, humidity: f64, carbon: f64) -> Air {
    let t0 = crate::own::CELSIUS_ZERO;
    let t20 = t0 + 20.0;
    let t = temperature + t0;
    let h = humidity * 10f64.powf(5.21899 - 5.8294 * t20 / t - 1.0252 * ((t20 / t) * (t20 / t)));
    let dh = h - 0.011571;
    let dco2 = carbon - 0.00042;
    let dt = t / t20 - 1.0;
    let cp = 1012.25
        * (1.0 + 0.5438 * dh + 0.638 * (dh * dh) - 0.1594 * dco2 + 0.075 * (dco2 * dco2) + 0.00952 * dt + 0.0406 * (dt * dt)
            + 0.3976 * dco2 * dt);
    let gamma = 1.40108 * (1.0 - 0.06 * dh - 0.104 * dco2 - 0.0087 * dt - 0.154 * dco2 * dt);
    let rho = 1.1993 * t20 / t * (1.0 - 0.3767 * dh + 0.4162 * dco2 - 0.00291 * dt);
    let c = 343.986 * (t / t20 * (1.0 + 0.314 * dh - 0.52 * dco2 + 0.25 * (dco2 * dco2) - 0.16 * dco2 * dt)).sqrt();
    let mu = 1.8206e-05 * (1.0 + 0.77013 * (t / t20 - 1.0));
    let kappa = 0.025562 * (1.0 + 0.849 * (t / t20 - 1.0));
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
struct Relaxing {
    oxygen: [f64; PAIR],
    nitrogen: [f64; PAIR],
    warmth: f64,
}

fn relaxing(temperature: f64, humidity: f64, pressure: f64) -> Relaxing {
    let (t, t0) = (temperature + 273.15, 273.15 + 20.0);
    let saturation = 10f64.powf(-6.8346 * (273.16 / t).powf(1.261) + 4.6151);
    let h = humidity * saturation / pressure;
    let oxygen = pressure * (24.0 + 4.04e4 * h * (0.02 + h) / (0.391 + h));
    let nitrogen = pressure * (t / t0).powf(-0.5) * (9.0 + 280.0 * h * (-4.170 * ((t / t0).powf(-1.0 / 3.0) - 1.0)).exp());
    Relaxing { oxygen: [oxygen, 0.01275 * (-2239.1 / t).exp()], nitrogen: [nitrogen, 0.1068 * (-3352.0 / t).exp()], warmth: t / t0 }
}

/// ISO 9613-1:1993's absorption of sound by air (eqs. 3 to 5, as registry/equations.js computes it): dB a metre at `hz`,
/// the air at `temperature` C, `humidity` % relative and `kilopascals`.
pub fn absorption(hz: f64, temperature: f64, humidity: f64, kilopascals: f64) -> f64 {
    let pressure = kilopascals / ATMOSPHERE;
    let Relaxing { oxygen: [oxygen, some], nitrogen: [nitrogen, more], warmth } = relaxing(temperature, humidity, pressure);
    let f2 = hz * hz;
    DECIBELS * f2 * (CLASSICAL / pressure * warmth.powf(HALF) + warmth.powf(COOLING) * (some / (oxygen + f2 / oxygen) + more / (nitrogen + f2 / nitrogen)))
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
