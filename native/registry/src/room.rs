/*! A room's acoustics as the registry's equations give them (registry/physics/equations.json: their sources and checks),
with no dependency, so that a maker compiled to WebAssembly takes them. */
use crate::real::Real;
use crate::units::{DB_AMPLITUDE, DB_PER_BEL, DECADE};

/// The share of its amplitude a sound keeps each sample while it falls `fall` dB in `seconds` at `rate` samples a
/// second (`reverberation-decay`).
pub fn reverberation_decay<N: Real>(fall: N, seconds: N, rate: N) -> N {
    N::cst(DECADE).powf(-fall / (seconds * DB_AMPLITUDE * rate))
}
/// The seconds air alone takes to absorb `fall` dB, its absorption dB a metre, sound travelling `speed` m/s
/// (`air-decay-seconds`).
pub fn air_decay_seconds<N: Real>(fall: N, absorption: N, speed: N) -> N {
    fall / (absorption * speed)
}
/// Two decays at once, their rates adding (`decay-rates-add`).
pub fn decay_rates_add<N: Real>(first: N, second: N) -> N {
    (first.recip() + second.recip()).recip()
}
/// An octave band's lower (`side` -1) or upper (1) edge about its centre, base two (`octave-band-edge`).
pub fn octave_band_edge<N: Real>(centre: N, side: N) -> N {
    centre * N::cst(2.0).powf(side / 2.0)
}
/// A hall's bass or treble ratio: two bands' times over the middle's two (`bass-ratio`, `treble-ratio`).
pub fn band_ratio<N: Real>(a: N, b: N, middle_low: N, middle_high: N) -> N {
    (a + b) / (middle_low + middle_high)
}

/// A diffuse room's reverberation time by Eyring's formula with its air's own losses (`eyring-reverberation`): the
/// seconds its level takes to fall `fall` dB, its volume, surfaces' area and mean absorption, its air's energy
/// attenuation a metre and its sound's speed.
pub fn eyring_reverberation<N: Real>(fall: N, volume: N, area: N, absorption: N, air: N, speed: N) -> N {
    fall * std::f64::consts::LN_10 / DB_PER_BEL * 4.0 * volume / (speed * (-area * (N::cst(1.0) - absorption).ln() + air * 4.0 * volume))
}
/// A room's mean absorption, its surfaces' coefficients weighed by their areas (`mean-absorption`).
pub fn mean_absorption(areas: &[f64], coefficients: &[f64]) -> f64 {
    areas.iter().zip(coefficients).map(|(a, c)| a * c).sum::<f64>() / areas.iter().sum::<f64>()
}
/// The air's energy attenuation constant a metre from its absorption in dB a metre (`air-attenuation-constant`).
pub fn air_attenuation_constant<N: Real>(absorption: N) -> N {
    absorption * std::f64::consts::LN_10 / DB_PER_BEL
}
/// The reflections a second arriving at `time` in a room of `volume` (`reflection-density`).
pub fn reflection_density<N: Real>(speed: N, time: N, volume: N) -> N {
    speed.powi(3) * (4.0 * std::f64::consts::PI) * time * time / volume
}
/// The time the reflections' density reaches `density` a second: a diffuse field's onset (`diffuse-onset`).
pub fn diffuse_onset<N: Real>(density: N, volume: N, speed: N) -> N {
    (density * volume / (speed.powi(3) * (4.0 * std::f64::consts::PI))).sqrt()
}
/// The time by which one reflection is expected in a room of `volume` (`first-reflection`).
pub fn first_reflection<N: Real>(volume: N, speed: N) -> N {
    (volume * 3.0 / (4.0 * std::f64::consts::PI)).cbrt() / speed
}
/// The mean free path between reflections (`mean-free-path`).
pub fn mean_free_path<N: Real>(volume: N, area: N) -> N {
    volume * 4.0 / area
}
/// The critical distance in a room of `volume` and reverberation time `t60` (`critical-distance`: Kuttruff's rounding of
/// Sabine's absorption).
pub fn critical_distance<N: Real>(volume: N, t60: N) -> N {
    (volume / t60).sqrt() * 0.057
}
