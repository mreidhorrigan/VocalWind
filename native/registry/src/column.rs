/*!
    A played instrument's air column, place by place, said once for every model that computes on a bore (the maker's
    pipes and junctions, as the engine plays them: native/openwind-maker; the impedance core's cones: native/impedance):
    its air -- warmed by the player's breath, falling linearly from its bore's entry to its bell, and saturated with
    water (registry `bore-warming`, `bore-humidity`: Noreland 2013), its carbon dioxide its breath's (`bore-carbon`:
    Boutin, Smith & Wolfe 2020; Fuks 1997) -- and its bends' inertance, lowered where its tube
    curves (Félix, Dalmont & Nederveen 2012, eq. 12, in the long-wavelength limit). An explicit uniform gas replaces the air law in the bore and at its ports. The default remains room air. */
pub mod profile;

use crate::air::{air, Air};
use crate::own::{BORE_CARBON, BORE_HUMIDITY, BORE_WARMING};

/// A planar bend in arclength coordinates (m). A negative radius reverses the turn for outside radiation.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Bend {
    pub from: f64,
    pub to: f64,
    pub radius: f64,
}

/**
    `temperature`, `humidity`, `carbon`: its room's air (C, a share, a molar fraction). `warmed`: its bore's entry and
    its bell's places (m), between which its played air falls; none, its room's air throughout. `bends`: its bore's
    bends. */
#[derive(Clone, Debug, PartialEq)]
pub struct Column {
    pub temperature: f64,
    pub humidity: f64,
    pub carbon: f64,
    pub warmed: Option<(f64, f64)>,
    pub gas: Option<Air>,
    pub bends: Vec<Bend>,
}

impl Column {
    /// Its room's air throughout, no bend: every body as it was before.
    pub fn uniform(temperature: f64, humidity: f64, carbon: f64) -> Column {
        Column { temperature, humidity, carbon, warmed: None, gas: None, bends: vec![] }
    }

    /// Where warmed, its temperature at its entry (C) and its fall from there to its bell (K): linear in between.
    pub fn rise(&self) -> Option<(f64, f64)> {
        let [first, last] = BORE_WARMING;
        self.warmed.filter(|_| self.gas.is_none()).map(|_| (self.temperature + first, last - first))
    }

    /// Its share of the way from its entry to its bell at `x` (m), 0 to 1; 0 where not warmed.
    pub fn share(&self, x: f64) -> f64 {
        self.warmed.map_or(0.0, |(entry, bell)| ((x - entry) / (bell - entry)).clamp(0.0, 1.0))
    }

    /// Its air's humidity: its breath's where warmed, else its room's.
    pub fn humid(&self) -> f64 {
        if self.warmed.is_some() { BORE_HUMIDITY } else { self.humidity }
    }

    /// Its air's carbon dioxide: its breath's where warmed, else its room's.
    pub fn carbonated(&self) -> f64 {
        if self.warmed.is_some() { BORE_CARBON } else { self.carbon }
    }

    /// Its air's temperature, humidity and carbon dioxide at `x` (m along its bore).
    pub fn at(&self, x: f64) -> (f64, f64, f64) {
        match self.rise() {
            None => (self.temperature, self.humidity, self.carbon),
            Some((entry, fall)) => (entry + fall * self.share(x), self.humid(), self.carbonated()),
        }
    }

    /// Outside the ports. A uniform filling has the same gas on both sides.
    pub fn room(&self) -> Air {
        self.gas.unwrap_or_else(|| air(self.temperature, self.humidity, self.carbon))
    }

    /// The fluid state at a point along the bore.
    pub fn air(&self, x: f64) -> Air {
        self.gas.unwrap_or_else(|| {
            let (t, h, c) = self.at(x);
            air(t, h, c)
        })
    }

    /// Its fastest sound (m/s): at its warmed ends, the faster; else its room's.
    pub fn fastest(&self) -> f64 {
        match self.warmed {
            None => self.air(0.0).c,
            Some((entry, bell)) => self.air(entry).c.max(self.air(bell).c),
        }
    }

    /// The radius of its axis's curve at `x` (m): a bend's there, else none.
    pub fn bent(&self, x: f64) -> Option<f64> {
        self.bends.iter().find(|b| b.from <= x && x <= b.to).map(|b| b.radius.abs())
    }

    /// The factor on its inertance at `x` where its tube's radius is `radius`: a bend's there, else none.
    pub fn bend(&self, x: f64, radius: f64) -> f64 {
        self.bent(x).map_or(1.0, |r| lighter(radius / r))
    }
}

/**
    A bend's inertance over a straight tube's at curvature `kappa` (its tube's radius over its axis's): (kappa^2 / 2) /
    (1 - sqrt(1 - kappa^2)), Félix, Dalmont & Nederveen 2012 eq. 12 (Nederveen's, Keefe & Benade's), written as its
    equal (1 + sqrt(1 - kappa^2)) / 2. */
pub fn lighter(kappa: f64) -> f64 {
    (1.0 + (1.0 - kappa * kappa).sqrt()) / 2.0
}

/// Its derivative in `kappa`: -kappa / (2 sqrt(1 - kappa^2)).
pub fn lighter_slope(kappa: f64) -> f64 {
    -kappa / (1.0 - kappa * kappa).sqrt() / 2.0
}

#[cfg(test)]
mod tests {
    use super::{lighter, lighter_slope, Bend, Column};

    /** The paper's form and its equal; its room's air unwarmed; warmed, Noreland's ends and his line between them. */
    #[test]
    fn its_air_and_its_bends() {
        for k in [0.1, 0.5, 0.7, 0.95] {
            let paper = (k * k / 2.0) / (1.0 - (1.0 - k * k as f64).sqrt());
            assert!((lighter(k) - paper).abs() < 1e-12, "{k}");
        }
        assert!((lighter(0.7) - 0.857).abs() < 1e-3);
        let step = 1e-6;
        assert!((lighter_slope(0.7) - (lighter(0.7 + step) - lighter(0.7 - step)) / (2.0 * step)).abs() < 1e-6);
        let room = Column::uniform(19.9, 0.5, 4e-4);
        assert_eq!(room.at(0.3), (19.9, 0.5, 4e-4));
        let played = Column { warmed: Some((0.0, 0.6)), bends: vec![Bend { from: 0.2, to: 0.3, radius: 0.04 }], ..room };
        assert!((played.at(0.0).0 - 31.0).abs() < 1e-9 && (played.at(0.6).0 - 21.5).abs() < 1e-9);
        assert!((played.at(0.3).0 - 26.25).abs() < 1e-9 && played.at(0.3).1 == 1.0);
        assert_eq!(played.bend(0.1, 0.02), 1.0);
        assert!((played.bend(0.25, 0.028) - lighter(0.7)).abs() < 1e-12);
    }
}
