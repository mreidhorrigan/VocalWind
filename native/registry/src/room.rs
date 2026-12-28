// A room's acoustics as the registry's equations give them (registry/physics/equations.json: their sources and checks),
// pure, with no dependency, so that a maker compiled to WebAssembly takes them (public/reverb-design.js and its Rust
// maker): a reverberation time's fall a sample, air's own decay time, decay rates adding, an octave band's edges, a
// hall's band ratios. Held to registry/equations.js by the registry's test (test/registry.test.mjs).

/// The share of its amplitude a sound keeps each sample while it falls `fall` dB in `seconds` at `rate` samples a
/// second (`reverberation-decay`).
use crate::units::{DB_AMPLITUDE, DB_PER_BEL};
pub fn reverberation_decay(fall: f64, seconds: f64, rate: f64) -> f64 {
    10f64.powf(-fall / (DB_AMPLITUDE * seconds * rate))
}
/// The seconds air alone takes to absorb `fall` dB, its absorption dB a metre, sound travelling `speed` m/s
/// (`air-decay-seconds`).
pub fn air_decay_seconds(fall: f64, absorption: f64, speed: f64) -> f64 {
    fall / (absorption * speed)
}
/// Two decays at once, their rates adding (`decay-rates-add`).
pub fn decay_rates_add(first: f64, second: f64) -> f64 {
    1.0 / (1.0 / first + 1.0 / second)
}
/// An octave band's lower (`side` -1) or upper (1) edge about its centre, base two (`octave-band-edge`).
pub fn octave_band_edge(centre: f64, side: f64) -> f64 {
    centre * 2f64.powf(side / 2.0)
}
/// A hall's bass or treble ratio: two bands' times over the middle's two (`bass-ratio`, `treble-ratio`).
pub fn band_ratio(a: f64, b: f64, middle_low: f64, middle_high: f64) -> f64 {
    (a + b) / (middle_low + middle_high)
}

/// A diffuse room's reverberation time by Eyring's formula with its air's own losses (`eyring-reverberation`): the
/// seconds its level takes to fall `fall` dB, its volume, surfaces' area and mean absorption, its air's energy
/// attenuation a metre and its sound's speed.
pub fn eyring_reverberation(fall: f64, volume: f64, area: f64, absorption: f64, air: f64, speed: f64) -> f64 {
    fall * std::f64::consts::LN_10 / DB_PER_BEL * 4.0 * volume / (speed * (-area * (1.0 - absorption).ln() + 4.0 * air * volume))
}
/// A room's mean absorption, its surfaces' coefficients weighed by their areas (`mean-absorption`).
pub fn mean_absorption(areas: &[f64], coefficients: &[f64]) -> f64 {
    areas.iter().zip(coefficients).map(|(a, c)| a * c).sum::<f64>() / areas.iter().sum::<f64>()
}
/// The air's energy attenuation constant a metre from its absorption in dB a metre (`air-attenuation-constant`).
pub fn air_attenuation_constant(absorption: f64) -> f64 {
    absorption * std::f64::consts::LN_10 / DB_PER_BEL
}
/// The reflections a second arriving at `time` in a room of `volume` (`reflection-density`).
pub fn reflection_density(speed: f64, time: f64, volume: f64) -> f64 {
    4.0 * std::f64::consts::PI * speed.powi(3) * time * time / volume
}
/// The time the reflections' density reaches `density` a second: a diffuse field's onset (`diffuse-onset`).
pub fn diffuse_onset(density: f64, volume: f64, speed: f64) -> f64 {
    (density * volume / (4.0 * std::f64::consts::PI * speed.powi(3))).sqrt()
}
/// The time by which one reflection is expected in a room of `volume` (`first-reflection`).
pub fn first_reflection(volume: f64, speed: f64) -> f64 {
    (3.0 * volume / (4.0 * std::f64::consts::PI)).cbrt() / speed
}
/// The mean free path between reflections (`mean-free-path`).
pub fn mean_free_path(volume: f64, area: f64) -> f64 {
    4.0 * volume / area
}
/// The critical distance in a room of `volume` and reverberation time `t60` (`critical-distance`: Kuttruff's rounding of
/// Sabine's absorption).
pub fn critical_distance(volume: f64, t60: f64) -> f64 {
    0.057 * (volume / t60).sqrt()
}
