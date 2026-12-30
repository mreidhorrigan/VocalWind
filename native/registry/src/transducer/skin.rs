/*! Neck-surface impedance per unit area. Published factors and reference
values from https://pmc.ncbi.nlm.nih.gov/articles/PMC10732542/ equations
6–10 and Table I. Empirical fits vary across people and mountings. */
use super::{Contact, positive};

/** Mass in kg/m², resistance in kg/(m² s), stiffness in N/m³.
Sensor mass is always supplied separately. */
#[derive(Clone, Copy, Debug)]
pub struct Skin {
    pub mass: f64,
    pub resistance: f64,
    pub stiffness: f64,
}

/** Synchronous complex ratio of local pressure to acceleration, using
exp(+j omega t). Supply the analog angular frequency in rad/s. For a
discrete midpoint response use 2 fs tan(pi f / fs). */
#[derive(Clone, Copy, Debug)]
pub struct Measurement {
    pub omega: f64,
    pub real: f64,
    pub imaginary: f64,
    pub weight: f64,
}

impl Skin {
    pub const NOMINAL: Self = Self {
        mass: 24.,
        resistance: 23200.,
        stiffness: 4910000.,
    };

    /** Published fitted subject FN001. Preserve the actual tube geometry.
    The suggested observation distance below the glottis is in metres. */
    pub const FN001: (Self, f64) = (
        Self {
            mass: Self::NOMINAL.mass * 2.77,
            resistance: Self::NOMINAL.resistance * 1.40,
            stiffness: Self::NOMINAL.stiffness * 11.59,
        },
        0.05 * 0.6,
    );

    pub fn sensor(self, rate: f64, area: f64, mounting_kg: f64) -> Option<Contact> {
        if !mounting_kg.is_finite() || mounting_kg < 0. || !positive(self.mass) {
            return None;
        }
        Contact::new(
            rate,
            area,
            area * self.mass + mounting_kg,
            area * self.resistance,
            area * self.stiffness,
        )
    }

    /** Weighted least squares on P/a = M + m_sensor/area - K/omega² - j R/omega.
    Reject degenerate frequency sets and nonpassive results. */
    pub fn fit(data: &[Measurement], area: f64, mounting_kg: f64) -> Option<Self> {
        if !positive(area) || !mounting_kg.is_finite() || mounting_kg < 0. {
            return None;
        }
        let (mut w, mut x, mut y, mut xx, mut xy, mut iv) = (0., 0., 0., 0., 0., 0.);
        for m in data {
            if !positive(m.omega)
                || !positive(m.weight)
                || !m.real.is_finite()
                || !m.imaginary.is_finite()
            {
                return None;
            }
            let t = m.omega.recip();
            let z = t * t;
            w += m.weight;
            x += m.weight * z;
            y += m.weight * m.real;
            xx += m.weight * z * z;
            xy += m.weight * z * m.real;
            iv -= m.weight * m.imaginary * t;
        }
        let det = w * xx - x * x;
        if !positive(det) || det <= f64::EPSILON.sqrt() * w * xx {
            return None;
        }
        let mass = (xx * y - x * xy) / det - mounting_kg / area;
        let stiffness = (x * y - w * xy) / det;
        let resistance = iv / x;
        [mass, stiffness, resistance]
            .into_iter()
            .all(positive)
            .then_some(Self {
                mass,
                resistance,
                stiffness,
            })
    }
}

#[test]
fn measured_impedance_is_recovered_from_the_running_sensor() {
    use std::f64::consts::{PI, TAU};
    let (profile, _) = Skin::FN001;
    let (rate, area, mount) = (48000., 1e-4, 0.0003);
    let data = [100., 200., 500., 1000.].map(|hz| {
        let mut sensor = profile.sensor(rate, area, mount).unwrap();
        let mut re = 0.;
        let mut im = 0.;
        for n in 0..9600 {
            let (s, c) = (TAU * n as f64 * hz / rate).sin_cos();
            let a = sensor.acceleration(c).unwrap();
            if n >= 4800 {
                re += a * c / 2400.;
                im -= a * s / 2400.;
            }
        }
        let power = re * re + im * im;
        Measurement {
            omega: 2. * rate * (PI * hz / rate).tan(),
            real: re / power,
            imaginary: -im / power,
            weight: 1.,
        }
    });
    let found = Skin::fit(&data, area, mount).unwrap();
    assert!((found.mass / profile.mass - 1.).abs() < 1e-8);
    assert!((found.stiffness / profile.stiffness - 1.).abs() < 1e-8);
    assert!((found.resistance / profile.resistance - 1.).abs() < 1e-8);
    assert!(Skin::fit(&[data[0]; 2], area, mount).is_none());
    assert!(Skin::fit(&data, area, 1.).is_none());
}
