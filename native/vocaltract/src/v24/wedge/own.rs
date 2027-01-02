/*
    A fold's posture on its own motions (research/VOCALWIND_REDUCTION_PLAN.md, *The folds on their own motions*): each of
    unit mass, its stiffness its square frequency and its loss its own, so that a step is solved motion by motion where
    those the section keeps (src/v24/wedge.rs) are solved together.

    They are followed as the posture changes. Those of the last posture laid are nearly those of the next, and are
    brought to them by the mass's Cholesky factor and by Jacobi's rotations (as `own_motions` finds them from nothing).
    Each is a change of coordinates and nothing else: where the fold stands, its last move and its momentum are the same
    before and after, and what the change of posture itself does to its energy is the muscles' work, as on the motions
    kept. A pair is left as it is where its motions would turn into one another by less than WEDGE_TURNED and either's
    square frequency would move by less than WEDGE_SPLIT of itself; what is left between two of them is read from the
    posture itself the next time, so that nothing left out gathers.

    What a posture makes of a motion -- how far it opens the face, its stiffness, its loss, the pitch they sound at -- is
    led from the last posture's to this one's over as long as the motions serve (`lead`). Changed all at once it moves the
    glottis's edges where the fold stands pushed aside by the breath, a knock at every laying: a tone at each multiple of
    how often they are laid, heard in every voice about its pauses until 1 January 2027. The loss, each posture's own motions' at the postures
    read (`Posture::of`), is between them each motion's own share of it: positive as the whole is. */
use super::{dot, times, Posture, MOTIONS, PUSHED, WEDGE_SPLIT, WEDGE_TURNED, WEDGE_TURNS};
use musebots_registry::arithmetic::{PAIR, TWO};

/// A number of each motion.
pub type Motions = [f64; MOTIONS];

/**
    What a posture makes of a fold's own motions.

    `square`: Each one's square frequency (1/s^2), and `lossy` its loss (1/s: a force on its speed, of unit mass).

    `opens`: Its opening of the face at each height, and the room it gives the air over the upper margin.

    `sounding`: The square of the pitch they sound at (Hz^2), and `held` the posture's. */
#[derive(Clone, Debug)]
struct Made {
    square: Motions,
    lossy: Motions,
    opens: [Motions; PUSHED],
    sounding: f64,
    held: f64,
}

/**
    `motions`: Each own motion, a row, in the motions the section keeps.

    `laid`: What the posture laid last makes of each; `behind` what the one before it made of them, less that; and `now`
    what they are stepped on, led from the one to the other. */
#[derive(Clone, Debug)]
pub struct Own {
    motions: Vec<f64>,
    laid: Made,
    behind: Made,
    now: Made,
}

impl Default for Own {
    /// The motions the section keeps themselves, no posture laid.
    fn default() -> Own {
        let motions = (0..MOTIONS * MOTIONS).map(|i| (i / MOTIONS == i % MOTIONS) as u8 as f64).collect();
        let none = Made { square: [0.0; MOTIONS], lossy: [0.0; MOTIONS], opens: [[0.0; MOTIONS]; PUSHED], sounding: 0.0, held: 0.0 };
        Own { motions, laid: none.clone(), behind: none.clone(), now: none }
    }
}

impl Made {
    /// Each of its numbers and the same one of two others'.
    fn with<'a>(&'a mut self, a: &'a Made, b: &'a Made) -> impl Iterator<Item = (&'a mut f64, (&'a f64, &'a f64))> {
        let of = |m: &'a Made| m.opens.iter().chain([&m.square, &m.lossy]).flatten().chain([&m.sounding, &m.held]);
        let own = self.opens.iter_mut().chain([&mut self.square, &mut self.lossy]).flatten().chain([&mut self.sounding, &mut self.held]);
        own.zip(of(a).zip(of(b)))
    }
}

/// Two rows of a table, or two of a list, turned into one another: the first less `s` of the second, the second and `s` of the first.
fn turned(p: &mut [f64], q: &mut [f64], c: f64, s: f64) {
    p.iter_mut().zip(q).for_each(|(p, q)| (*p, *q) = (c * *p - s * *q, s * *p + c * *q));
}

/// Rows `p` and `q` of a table of MOTIONS a row.
fn rows(table: &mut [f64], p: usize, q: usize) -> (&mut [f64], &mut [f64]) {
    let (before, after) = table.split_at_mut(q * MOTIONS);
    (&mut before[p * MOTIONS..][..MOTIONS], &mut after[..MOTIONS])
}

impl Own {
    /// Each motion's square frequency.
    pub fn square(&self) -> &Motions {
        &self.now.square
    }

    pub fn lossy(&self) -> &Motions {
        &self.now.lossy
    }

    /// Each motion's opening of the face at height `k`; past the last height, the room it gives the air over the upper margin.
    pub fn opens(&self, k: usize) -> &Motions {
        &self.now.opens[k]
    }

    pub fn sounding_hz(&self) -> f64 {
        self.now.sounding.sqrt()
    }

    pub fn held(&self) -> f64 {
        self.now.held
    }

    /// What a posture's table of the kept motions' (its lower triangle) is between each two of these, a square table.
    fn between(&self, table: &[f64]) -> Vec<f64> {
        let mut out = vec![0.0; MOTIONS * MOTIONS];
        for p in 0..MOTIONS {
            let mut on = [0.0; MOTIONS];
            times(MOTIONS, table, &self.motions[p * MOTIONS..][..MOTIONS], &mut on);
            for q in 0..=p {
                let own = dot(&on, &self.motions[q * MOTIONS..][..MOTIONS]);
                (out[p * MOTIONS + q], out[q * MOTIONS + p]) = (own, own);
            }
        }
        out
    }

    /**
        Laid on `posture`: its own motions, begun from those of the last; the fold's `places` (a place or a move, in these
        motions) and its `momentum` (one of each motion) carried over to them. Stepped on as the last posture had them,
        until they are led on (`lead`); the first posture's at once. */
    /*
        (of unit mass and none on another's: the mass between them L L^T, each motion less its share of those before it.
        Of a place the new motions' numbers are L^T's times it, of a momentum L^-1's, as the motions themselves)

        (each pair's turn: `own_motions`')

        (what the last posture made of them carried over likewise: the openings as a momentum is, exactly; a square
        frequency and a loss by the squares of the motions' shares, what would stand between two of them left out) */
    pub fn lay(&mut self, posture: &Posture, mut places: [&mut Motions; PAIR], momentum: &mut Motions) {
        let first = self.now.sounding == 0.0;
        let mut l = self.between(posture.mass());
        for p in 0..MOTIONS {
            for q in 0..=p {
                let left = l[p * MOTIONS + q] - dot(&l[p * MOTIONS..][..q], &l[q * MOTIONS..][..q]);
                l[p * MOTIONS + q] = if p == q { left.max(f64::MIN_POSITIVE).sqrt() } else { left / l[q * MOTIONS + q] };
            }
        }
        for p in 0..MOTIONS {
            for q in 0..p {
                let share = l[p * MOTIONS + q];
                let (before, own) = rows(&mut self.motions, q, p);
                own.iter_mut().zip(before).for_each(|(x, y)| *x -= share * *y);
                momentum[p] -= share * momentum[q];
                self.now.opens.iter_mut().for_each(|opens| opens[p] -= share * opens[q]);
            }
            let own = l[p * MOTIONS + p];
            self.motions[p * MOTIONS..][..MOTIONS].iter_mut().for_each(|x| *x /= own);
            momentum[p] /= own;
            self.now.opens.iter_mut().for_each(|opens| opens[p] /= own);
            (self.now.square[p], self.now.lossy[p]) = (self.now.square[p] / (own * own), self.now.lossy[p] / (own * own));
            for place in &mut places {
                place[p] = (p..MOTIONS).map(|q| l[q * MOTIONS + p] * place[q]).sum();
            }
        }
        let mut stiff = self.between(posture.stiff());
        for _ in 0..WEDGE_TURNS {
            let mut whole = true;
            for p in 0..MOTIONS {
                for q in p + 1..MOTIONS {
                    let (own, other, both) = (stiff[p * MOTIONS + p], stiff[q * MOTIONS + q], stiff[p * MOTIONS + q]);
                    if both.abs() <= WEDGE_TURNED * (other - own).abs() + WEDGE_SPLIT * (own + other) {
                        continue;
                    }
                    whole = false;
                    let theta = (other - own) / (TWO * both);
                    let t = theta.signum() / (theta.abs() + (theta * theta + 1.0).sqrt());
                    let c = 1.0 / (t * t + 1.0).sqrt();
                    let s = t * c;
                    let (row, next) = rows(&mut stiff, p, q);
                    turned(row, next, c, s);
                    (row[p], next[q], row[q], next[p]) = (own - t * both, other + t * both, 0.0, 0.0);
                    for k in 0..MOTIONS {
                        (stiff[k * MOTIONS + p], stiff[k * MOTIONS + q]) = (stiff[p * MOTIONS + k], stiff[q * MOTIONS + k]);
                    }
                    let (row, next) = rows(&mut self.motions, p, q);
                    turned(row, next, c, s);
                    for x in places.iter_mut().map(|place| &mut **place).chain([&mut *momentum]).chain(&mut self.now.opens) {
                        (x[p], x[q]) = (c * x[p] - s * x[q], s * x[p] + c * x[q]);
                    }
                    for x in [&mut self.now.square, &mut self.now.lossy] {
                        (x[p], x[q]) = (c * c * x[p] + s * s * x[q], s * s * x[p] + c * c * x[q]);
                    }
                }
            }
            if whole {
                break;
            }
        }
        for p in 0..MOTIONS {
            let own = &self.motions[p * MOTIONS..][..MOTIONS];
            let mut on = [0.0; MOTIONS];
            times(MOTIONS, posture.lossy(), own, &mut on);
            (self.laid.square[p], self.laid.lossy[p]) = (stiff[p * MOTIONS + p], dot(own, &on));
            for k in 0..PUSHED {
                self.laid.opens[k][p] = dot(posture.opens(k), own);
            }
        }
        (self.laid.sounding, self.laid.held) = (posture.sounding_hz() * posture.sounding_hz(), posture.held());
        if first {
            self.now = self.laid.clone();
        }
        self.behind.with(&self.now, &self.laid).for_each(|(behind, (now, laid))| *behind = now - laid);
    }

    /// Led on to where `left` of the way from what the last posture made of the motions to what this one does is still to go.
    pub fn lead(&mut self, left: f64) {
        self.now.with(&self.laid, &self.behind).for_each(|(now, (laid, behind))| *now = laid + left * behind);
    }
}

#[cfg(test)]
mod tests {
    use super::super::super::masses::MeasuredLaw;
    use super::super::{answers, pair, Postures, Wedge};
    use super::*;

    const FACE: f64 = 0.3;
    const PER_SHEAR: f64 = 3.9;

    /// What of `x` and `y` differs, of `x`.
    fn off(x: &[f64], y: &[f64]) -> f64 {
        (x.iter().zip(y).map(|(a, b)| (a - b) * (a - b)).sum::<f64>() / dot(x, x)).sqrt()
    }

    /**
        Laid on one posture after another, a frame's step apart and then far apart: a fold's own motions are of unit mass
        and none of it on another's; it stands where it stood, its face as far open, with the move and the momentum it had; and it answers the
        air's pushes at a voice's frequencies as it does on the motions its section keeps, but for the loss between two of
        its own motions, which they leave out. */
    /*
        (what is said of it in its own motions, back in those kept: a place the motions' sum, each by its number; a
        momentum the mass's times that) */
    #[test]
    fn laid_again_the_fold_is_as_it_was_and_answers_as_it_did() {
        let mans = |strain: f64, ta: f64| MeasuredLaw::for_size(1.0).with_the_cover_as_measured().stands_at(strain, ta);
        let postures = Postures::new(Wedge::of(FACE, PER_SHEAR, 1.0, mans), (0.0, 0.4, 3), 2, 0.3, 2);
        let (mut own, mut posture) = (Own::default(), Posture::default());
        let mut place: Motions = std::array::from_fn(|m| 0.1 * (m as f64 + 1.0).sin());
        let (mut last, mut momentum) = (place.map(|x| 0.01 * x * x), place.map(|x| 0.02 - x));
        let back = |own: &Own, x: &Motions| -> Motions { std::array::from_fn(|k| (0..MOTIONS).map(|p| own.motions[p * MOTIONS + k] * x[p]).sum()) };
        let heavy = |posture: &Posture, x: &Motions| -> Motions {
            let mut out = [0.0; MOTIONS];
            times(MOTIONS, posture.mass(), x, &mut out);
            out
        };
        let mut worst = [0.0f64; 4];
        for (n, at) in [[0.02, 0.1, 1.0], [0.021, 0.102, 1.0], [0.024, 0.104, 1.0], [0.03, 0.12, 0.99], [0.3, 0.4, 0.75]].into_iter().enumerate() {
            let (stood, moved) = (back(&own, &place), back(&own, &last));
            let carried = if n > 0 { heavy(&posture, &back(&own, &momentum)) } else { momentum };
            postures.read(at, mans, &mut posture);
            let opened: [f64; PUSHED] = std::array::from_fn(|k| dot(own.opens(k), &place));
            own.lay(&posture, [&mut place, &mut last], &mut momentum);
            if n > 0 {
                worst[1] = worst[1].max(off(&opened, &std::array::from_fn::<f64, PUSHED, _>(|k| dot(own.opens(k), &place))));
            }
            own.lead(0.0);
            let whole = own.between(posture.mass());
            worst[0] = (0..MOTIONS * MOTIONS).map(|i| (whole[i] - (i / MOTIONS == i % MOTIONS) as u8 as f64).abs()).fold(worst[0], f64::max);
            worst[1] = worst[1].max(off(&stood, &back(&own, &place))).max(off(&moved, &back(&own, &last)));
            worst[2] = worst[2].max(off(&carried, &heavy(&posture, &back(&own, &momentum))));
            for hz in [60.0, 100.0, 150.0, 200.0, 300.0, 450.0, 700.0, 1000.0] {
                let omega = 2.0 * std::f64::consts::PI * hz;
                let held = (0..MOTIONS * MOTIONS).map(|i| [posture.stiff()[pair(i / MOTIONS, i % MOTIONS)] - omega * omega * posture.mass()[pair(i / MOTIONS, i % MOTIONS)], omega * posture.lossy()[pair(i / MOTIONS, i % MOTIONS)]]).collect();
                let push: [Vec<f64>; PUSHED] = std::array::from_fn(|k| posture.opens(k).to_vec());
                let kept: Vec<f64> = answers(MOTIONS, held, &push).iter().flat_map(|answer| push.iter().flat_map(|push| [dot(push, &answer[0]), dot(push, &answer[1])]).collect::<Vec<_>>()).collect();
                let alone: Vec<f64> = (0..PUSHED * PUSHED)
                    .flat_map(|i| {
                        let mut sum = [0.0; 2];
                        for p in 0..MOTIONS {
                            let (stiff, lossy) = (own.square()[p] - omega * omega, omega * own.lossy()[p]);
                            let by = own.opens(i / PUSHED)[p] * own.opens(i % PUSHED)[p] / (stiff * stiff + lossy * lossy);
                            sum = [sum[0] + by * stiff, sum[1] - by * lossy];
                        }
                        sum
                    })
                    .collect();
                worst[3] = worst[3].max(off(&kept, &alone));
            }
        }
        assert!(worst[..3].iter().all(|w| *w < 1e-12) && worst[3] < 0.05, "their mass {:.1e} off one, their places {:.1e}, their momenta {:.1e}, their answers {:.3}", worst[0], worst[1], worst[2], worst[3]);
    }
}
