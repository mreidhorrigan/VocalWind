/*! The singer's reference nasal tract. Lengths in cm and areas in
cm². The velic taper operates on two areas in the same units. */
include!(concat!(env!("OUT_DIR"), "/tract-v24-nose.rs"));
pub const NUM_NOSE_SECTIONS: usize = NOSE_AREA_CM2.len();
pub(super) const NOSE_LENGTH_CM: [f64; NUM_NOSE_SECTIONS] = [NOSE_SLICE_CM; NUM_NOSE_SECTIONS];
const _: () = assert!(VELIC_PORT_SECTIONS > 1 && VELIC_PORT_SECTIONS < NUM_NOSE_SECTIONS);

/** Anatomical areas before any solver's numerical floor.
Voice and wind use the same taper for the measured opening. */
pub(super) fn areas(opening: f64, target: f64) -> [f64; NUM_NOSE_SECTIONS] {
    let mut areas = NOSE_AREA_CM2;
    for (i, area) in areas[..VELIC_PORT_SECTIONS].iter_mut().enumerate() {
        *area = port_area(i, opening, target);
    }
    areas
}

pub(super) fn port_area(i: usize, opening: f64, target: f64) -> f64 {
    debug_assert!(i < VELIC_PORT_SECTIONS);
    opening
        + ((i * i) as f64 * (target - opening)) / (VELIC_PORT_SECTIONS * VELIC_PORT_SECTIONS) as f64
}
