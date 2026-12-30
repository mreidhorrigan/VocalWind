//! Two independent folds reduced to the existing air and contact coordinates.
use super::*;
use super::super::bilateral::Bilateral;

fn mean(a: f64, b: f64) -> f64 { HALF * (a + b) }

fn paired<const N: usize>(a: &[f64; N], b: &[f64; N]) -> [f64; N] {
    std::array::from_fn(|k| mean(a[k], b[k]))
}

impl Begun {
    /** The air sees the two displacements added. Its coordinates
    describe half the gap. Both sides see the same impulse, so half
    the sum of the two compliances maps it to those coordinates. */
    fn between(self, b: Self) -> Self {
        Self {
            x: paired(&self.x, &b.x),
            went: paired(&self.went, &b.went),
            over: paired(&self.over, &b.over),
            answered: paired(&self.answered, &b.answered),
            from_above: paired(&self.from_above, &b.from_above),
            itself: mean(self.itself, b.itself),
            unforced: paired(&self.unforced, &b.unforced),
            unforced_over: mean(self.unforced_over, b.unforced_over),
        }
    }
}

impl Ended {
    /** These entries previously charged both sides for the one
    measured motion. Evaluate the quadratic terms on each side
    first. Averaging displacements before squaring would erase
    the energy of motion that leaves the gap unchanged. */
    fn between(self, b: Self) -> Self {
        Self {
            strained: mean(self.strained, b.strained),
            strained_middle: mean(self.strained_middle, b.strained_middle),
            resisted: mean(self.resisted, b.resisted),
            last_carried: mean(self.last_carried, b.last_carried),
            was_carried: mean(self.was_carried, b.was_carried),
            moving: mean(self.moving, b.moving),
            over: mean(self.over, b.over),
        }
    }
}

#[derive(Clone, Debug)]
struct Side {
    swung: Swung,
    place: Motions,
    last: Motions,
    carried: Motions,
    flutter: f64,
    mass: f64,
}

impl Side {
    fn at_rest(own: bool) -> Self {
        Self { swung: Swung::by(own), place: [0.; MOTIONS], last: [0.; MOTIONS], carried: [0.; MOTIONS], flutter: 1., mass: 1. }
    }

    fn stand(&mut self, law: &MeasuredLaw, to: [f64; TRIPLE], dt: f64, flutter: f64, mass: f64) -> [f64; PAIR] {
        self.mass = mass;
        self.flutter = flutter * self.swung.stand(law, to, dt, [&mut self.place, &mut self.last], &mut self.carried);
        let stiffness = LAW_SPRING_STIFFENING_PER_CM2 * self.swung.held() * self.flutter;
        let omega = TWO * PI * self.swung.sounding_hz() * self.flutter / self.mass.sqrt();
        [stiffness, omega]
    }

    fn begin(&mut self, dt: f64) -> Begun {
        self.swung.begin(dt, self.flutter, self.mass, [&self.place, &self.last, &self.carried])
    }

    fn end(&mut self, through: &[f64; HEIGHTS + 1]) -> Ended {
        self.swung.end(self.flutter, self.mass, [&mut self.place, &mut self.last, &mut self.carried], through)
    }

    fn middle(&self) -> [f64; PAIR] {
        let x: Motions = std::array::from_fn(|k| self.place[k] - HALF * self.last[k]);
        [1, HEIGHTS - 1].map(|k| match &self.swung {
            Swung::Own { own, .. } => dot(own.opens(k), &x),
            Swung::Kept { posture, .. } => dot(posture.opens(k), &x),
        })
    }
}

#[derive(Clone, Debug)]
pub(super) struct Sides {
    left: Side,
    right: Option<Box<Side>>,
}

impl Sides {
    pub(super) fn at_rest(own: bool, paired: bool) -> Self {
        Self { left: Side::at_rest(own), right: paired.then(|| Box::new(Side::at_rest(own))) }
    }

    pub(super) fn stand(&mut self, law: &MeasuredLaw, to: [f64; TRIPLE], dt: f64, flutter: f64, control: Option<&Bilateral>) -> [f64; PAIR] {
        let (Some(right), Some(b)) = (&mut self.right, control) else { return self.left.stand(law, to, dt, flutter, 1.) };
        let [strain, ta, thinned] = to;
        let [[a, m], [c, n]] = b.tissue(ta);
        let left = self.left.stand(law, [strain, a, thinned], dt, flutter, m);
        let right = right.stand(law, [strain, c, thinned], dt, flutter, n);
        paired(&left, &right)
    }

    pub(super) fn begin(&mut self, dt: f64) -> Begun {
        let left = self.left.begin(dt);
        match &mut self.right {
            None => left,
            Some(right) => left.between(right.begin(dt)),
        }
    }

    pub(super) fn end(&mut self, through: &[f64; HEIGHTS + 1]) -> Ended {
        let left = self.left.end(through);
        match &mut self.right {
            None => left,
            Some(right) => left.between(right.end(through)),
        }
    }
}

impl Masses {
    pub(in crate::v24) fn margins(&self) -> Option<[[f64; PAIR]; PAIR]> {
        let sides = &self.standing.as_ref()?.sides;
        let right = sides.right.as_ref()?;
        Some([sides.left.middle(), right.middle()])
    }
}

#[test]
fn opposite_fold_displacements_keep_their_energy_at_a_fixed_gap() {
    let law = MeasuredLaw::for_size(1.).with_its_section_as_measured();
    let dt = 1. / 48_000.;
    for own in [false, true] {
        let mut sides = Sides::at_rest(own, true);
        sides.stand(&law, [0., 0.4, 1.], dt, 1., Some(&Bilateral::default()));
        sides.left.place[0] = 0.001;
        sides.right.as_mut().unwrap().place[0] = -0.001;
        let free = sides.begin(dt);
        assert_eq!(free.x, [0.; HEIGHTS]);
        assert_eq!(free.unforced, [0.; HEIGHTS]);
        let ended = sides.end(&[0.; HEIGHTS + 1]);
        assert!(ended.moving > 0. && ended.strained_middle > 0. && ended.resisted > 0.);
        let next = ended.moving / (dt * dt) + ended.strained;
        let lost = ended.resisted / (TWO * dt);
        let residual = (next + lost - ended.strained_middle) / ended.strained_middle;
        eprintln!("own {own}, initial {:.6e} erg, final {next:.6e}, loss {lost:.6e}, relative residual {residual:.6e}", ended.strained_middle);
        assert!(residual.abs() < 1e-10);
    }
}
