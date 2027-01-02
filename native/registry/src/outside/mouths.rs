/*! Mouth positions and spacing, used both to build a body and to
differentiate it. At a bend the derivative of position along the bore is
the tangent. At rim contact only the radii determine the distance. */
use super::{exchange, Heard};
use crate::arithmetic::{PAIR, TWO, ZERO};
use crate::column::Bend;
use crate::real::Real;
use std::f64::consts::PI;

/** An end that radiates: its connector's place among the netlist's, where it stands along its bore, its radius, how far its
mouth stands from the bore's axis (none for the bore's own end) and how far its sound leads its inertance's flow (m). */
#[derive(Clone, Copy, Debug)]
pub struct Mouth<T = f64> {
    pub connector: usize,
    pub place: T,
    pub radius: T,
    pub beside: Option<T>,
    pub lead: T,
}

/** Where `place` along a bore stands in its plane (m), its entrance at nought and running along the first axis, its
`bends`, in their order. A negative radius turns toward the opposite side. */
fn stands<T: Real>(along: T, bends: &[Bend]) -> [T; PAIR] {
    let place = along.value();
    let (mut at, mut heading, mut gone) = ([ZERO; PAIR], ZERO, ZERO);
    let ahead = |at: [f64; PAIR], heading: f64, by: f64| [at[0] + by * heading.cos(), at[1] + by * heading.sin()];
    for bend in bends {
        let radius = bend.radius.abs();
        let turn = ((bend.to - bend.from) / radius).min(PI);
        let from = (bend.from + bend.to - turn * radius) / TWO;
        if place <= from {
            break;
        }
        at = ahead(at, heading, from - gone);
        let turned = heading + bend.radius.signum() * ((place - from) / radius).min(turn);
        at = [at[0] + bend.radius * (turned.sin() - heading.sin()), at[1] + bend.radius * (heading.cos() - turned.cos())];
        (heading, gone) = (turned, place.min(from + turn * radius));
    }
    let [x, y] = ahead(at, heading, place - gone);
    let moved = along - place;
    [moved * heading.cos() + x, moved * heading.sin() + y]
}

/** Keep the same rounded length when a coordinate carries a derivative.
Where a projection vanishes the perpendicular spacing or the rims determine
the distance. */
fn length<T: Real>(x: T, y: T) -> T {
    let d = x.value().hypot(y.value());
    if d == ZERO {
        return T::cst(ZERO);
    }
    (x - x.value()) * (x.value() / d) + (y - y.value()) * (y.value() / d) + d
}

/** Each pair in order by first mouth and then second, in the room's
air of density rho and speed c. Each lead is taken at the full opening. */
pub fn pairs<T: Real>(mouths: &[Mouth<T>], bends: &[Bend], rho: f64, c: f64) -> Vec<Heard<T>> {
    let at: Vec<_> = mouths.iter().map(|m| stands(m.place, bends)).collect();
    let mut pairs = Vec::with_capacity(mouths.len() * mouths.len().saturating_sub(1) / PAIR);
    for (a, one) in mouths.iter().enumerate() {
        for (b, other) in mouths.iter().enumerate().skip(a + 1) {
            let off = one.beside.unwrap_or(T::cst(ZERO)) - other.beside.unwrap_or(T::cst(ZERO));
            let distance = length(length(at[a][0] - at[b][0], at[a][1] - at[b][1]), off);
            let rims = one.radius + other.radius;
            let apart = if distance.value() > rims.value() { distance } else { rims };
            let side = one.beside.zip(other.beside).map(|(p, q)| (p + q) / TWO);
            pairs.push(exchange(apart, one.lead + other.lead, side, rho, c));
        }
    }
    pairs
}

#[cfg(test)]
mod tests {
    use super::*;

    /** A straight bore's places stand as far apart as they are along it; a bow's two limbs as far apart as it is wide, the
    second running back; and a place within it on its circle. */
    #[test]
    fn a_bow_sets_its_second_limb_back_beside_its_first() {
        assert_eq!(stands(0.3, &[]), [0.3, 0.0]);
        let bow = [Bend { from: 0.7, to: 0.7 + 0.04 * PI, radius: 0.04 }];
        let near = |a: [f64; PAIR], b: [f64; PAIR]| assert!((a[0] - b[0]).hypot(a[1] - b[1]) < 1e-12, "{a:?} {b:?}");
        near(stands(0.5, &bow), [0.5, 0.0]);
        near(stands(0.7 + 0.02 * PI, &bow), [0.74, 0.04]);
        near(stands(0.7 + 0.04 * PI + 0.2, &bow), [0.5, 0.08]);
        let long = [Bend { from: 0.7 - 0.01, to: 0.7 + 0.04 * PI + 0.01, radius: 0.04 }];
        near(stands(0.7 + 0.04 * PI + 0.2, &long), [0.5, 0.08]);
        let from = bow[0].to + 0.4;
        let second = Bend { from, to: from + 0.04 * PI, radius: -0.04 };
        near(stands(second.to + 0.2, &[bow[0], second]), [0.5, 0.16]);
    }
}
