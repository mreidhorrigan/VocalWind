/*! The pressure in a moving constriction. A pressure reduction a U on
the wall, for axial flow U, is paired with a pressure rise a W along
the duct, for wall flow W. Both stages use the same lagged a, so at
each stage the two extra powers cancel. Only the loss at a widening
feeds turbulence. A wall still at rest cannot drive the duct. */
use super::*;

/** The pole admittance y and the flow b from the wall's stored motion
and applied muscle pressure. W = b + y (p - a U), with p the middle
node's pressure. With an outer layer, keep the bulk current
y,b for shear and add a second current for the surface. */
#[derive(Clone, Copy, Debug)]
pub(super) struct Throat {
    element: usize,
    node: usize,
    a: f64,
    y: Complex,
    b: Complex,
    surface_y: Complex,
    surface_b: Complex,
}

/** Eliminate the one shear force with the downstream load. At the
integration pole s, λ = −K (x + r·W)/s − D r·W. The wall pressure correction
is r λ. The same sign and pressure enter the damping and the final
state. No delay of one sample is used in the elastic link. */
#[derive(Clone, Debug)]
pub(super) struct Coupled {
    sites: [Throat; PAIR],
    rates: [f64; PAIR],
    r: [f64; PAIR],
    spring: Complex,
    damping: f64,
    relative: [Complex; TRIPLE],
    response: [Gathered; PAIR],
    return_flow: Complex,
    force: [Complex; PAIR],
    applied: Complex,
    contact: [Complex; PAIR],
}

impl Coupled {
    pub(super) fn on(tree: &Tree, model: &PassiveModel, v: &slit::Slit) -> Self {
        let sites = Throat::on(tree, model, v);
        let shear = v.shear(model);
        let elastic = tree.over * shear.stiffness;
        let spring = elastic + Complex::new(shear.damping, 0.);
        let initial = if shear.damping == 0. { Complex::new(shear.displacement, 0.) }
            else { elastic * shear.displacement * spring.recip() };
        Self {
            sites,
            rates: v.margins.map(|m| {
                let el = m.element;
                let steady = tree.mass[el] * tree.stands[el][RESISTS];
                v.resistance(model, el, m.area, steady) / tree.mass[el]
            }),
            r: shear.r,
            spring,
            damping: shear.damping,
            relative: [initial, Complex::ZERO, Complex::ZERO],
            response: [Gathered::default(); PAIR],
            return_flow: Complex::ZERO,
            force: [Complex::ZERO; PAIR],
            applied: Complex::ZERO,
            contact: [Complex::ZERO; PAIR],
        }
    }

    /** Use the same strictly dissipative coefficient in the
    impedance and in the work ledger. Leave the interpolated
    background law in the tree unchanged between contact trials. */
    pub(super) fn narrow(&self, tree: &mut Tree) {
        for (t, rate) in self.sites.iter().zip(self.rates) {
            tree.inner[t.element] = Inner::lay(tree.impedance(t.element, rate), tree.on[t.node] + t.surface_y);
            tree.of[t.node] -= t.surface_b;
        }
    }

    pub(super) fn rate(&self, el: usize) -> Option<f64> {
        self.rates.get(el.wrapping_sub(self.sites[0].element)).copied()
    }

    pub(super) fn at(pairs: &mut [Self], el: usize) -> Option<&mut Self> {
        pairs.iter_mut().find(|v| el.wrapping_sub(v.sites[0].element) < PAIR)
    }

    /** Gather from the upper to the lower margin. The change under a
    unit link force adds y r to b and removes the same flow from the
    middle node. Carry the opening difference as a function of the
    incoming pressure and the force. */
    pub(super) fn fold(&mut self, element: usize, inner: &Inner, loss: f64, drives: [Complex; PAIR], middle: Complex, beyond: [Complex; PAIR]) -> (Gathered, [Complex; PAIR]) {
        let i = element - self.sites[0].element;
        let t = self.sites[i];
        let r = self.r[i];
        let (base, mut load) = t.fold(inner, loss, drives, middle, beyond);
        let unit = Throat { b: t.y * r, surface_b: Complex::ZERO, ..t };
        let zeros = [Complex::ZERO; PAIR];
        let (unit_g, unit_load) = unit.fold(inner, loss, zeros, -unit.b, [beyond[0], self.return_flow]);
        self.response[i] = unit_g;
        self.return_flow = unit_load[1];
        let w = |wall: Throat, input, mid, gathered: &Gathered| {
            let (_, p, [u, _]) = wall.unfold(inner, input, mid, gathered, Complex::ZERO);
            wall.b + wall.y * (p - u * wall.a)
        };
        let ends = Complex::ONE - base.by_near;
        let u = base.along * (Complex::ONE + base.by_near + inner.middle[2] * t.total_y() * t.a * ends);
        let p = inner.middle[0] * t.total_y() * t.a * u + inner.middle[2] * ends;
        let [constant, near, by_force] = self.relative;
        self.relative = [
            constant + near * base.far + w(t, drives, middle, &base) * r,
            t.y * (p - u * t.a) * r - near * base.by_near,
            by_force + near * unit_g.far + w(unit, zeros, -unit.b, &unit_g) * r,
        ];
        if i == 0 {
            let [constant, near, by_force] = self.relative;
            let elastic = -self.spring * (Complex::ONE + self.spring * by_force).recip();
            self.force = [elastic * constant, elastic * near];
            load[1] += self.return_flow * self.force[0];
            load[0] -= self.return_flow * self.force[1];
        }
        (base, load)
    }

    /** Complete in the opposite direction, evaluating the common force
    once at the pressure just below the pair. */
    pub(super) fn unfold(&mut self, element: usize, inner: &Inner, drives: [Complex; PAIR], middle: Complex, g: &Gathered, near: Complex) -> (Complex, Complex, [Complex; PAIR]) {
        let i = element - self.sites[0].element;
        if i == 0 { self.applied = self.force[0] + self.force[1] * near; }
        let t = self.sites[i];
        let changed = Gathered {
            through: g.through + self.response[i].through * self.applied,
            far: g.far + self.response[i].far * self.applied,
            ..*g
        };
        t.unfold(inner, drives, middle - t.y * self.r[i] * self.applied, &changed, near)
    }
}

impl Tree {
    /** Mean axial flow, pressure drop between section ends, its
    steady viscous part and pressure on the mobile mucosa before
    contact, shear or muscle pressure. Use both integration stages. */
    pub(in super::super) fn slit_loads(&self, model: &PassiveModel, index: usize) -> [SlitLoad; PAIR] {
        let pair = &self.throats[index];
        std::array::from_fn(|i| {
            let t = pair.sites[i];
            let [near, mid, far] = model.elements[t.element].nodes;
            let flow = self.flow[t.element][0];
            let mean = self.read.mean(flow);
            let drag = pair.rates[i] * self.mass[t.element];
            SlitLoad {
                flow_cm3_s: mean,
                drop_dpa: self.read.mean(self.p[near] - self.p[far]),
                steady_dpa: TWO * drag * mean,
                on_tissue_dpa: self.read.mean(self.p[mid] - flow * t.a),
                inward_dpa: model.wall_pressed[model.wall_edge[mid] - model.fe_edges],
                local_hz: model.slits[index].hz * model.slits[index].margins[i].stiffness_ratio.sqrt(),
            }
        })
    }

    /** The dashpot between the two margins takes D times the
    mean square of their relative speed at the integration stages.
    Each wall history b already includes its contact pressure. */
    pub(in super::super) fn shear_loss(&self, index: usize) -> f64 {
        let pair = &self.throats[index];
        if pair.damping == 0. { return 0. }
        let mut speed = Complex::ZERO;
        for (t, r) in pair.sites.iter().zip(pair.r) {
            let p = self.p[t.node] - self.flow[t.element][0] * t.a + pair.applied * r;
            speed += (t.b + t.y * p) * r;
        }
        self.h * pair.damping * self.read.square(speed)
    }

    /** A compressive contact pressure pushes the two walls outward.
    Apply its extra wall current with the opposite sign at the air node.
    The ordinary pass and each retry start from the same wall history. */
    pub(in super::super) fn contact_pressure(&mut self, pressure: &[f64]) {
        debug_assert_eq!(pressure.len(), self.throats.len() * PAIR);
        for (pair, applied) in self.throats.iter_mut().zip(pressure.chunks_exact(PAIR)) {
            for (j, t) in pair.sites.iter_mut().enumerate() {
                pair.contact[j] = self.over * applied[j];
                let bulk = t.y * pair.contact[j];
                let surface = t.surface_y * pair.contact[j];
                t.b += bulk;
                t.surface_b += surface;
                self.of[t.node] -= bulk + surface;
            }
        }
    }

    /** Complete only the short path from the pharyngeal root to
    the last moving margin. Predict the actual end volumes
    before committing either the wall motion or the glottal step. */
    pub(in super::super) fn slit_volumes<const N: usize>(&mut self, model: &PassiveModel, mut near: Complex) -> [f64; N] {
        debug_assert_eq!(N, model.slits.len() * PAIR);
        let v = model.slits.last().expect("active slit");
        for el in model.first_element[tube::FIRST_PHARYNX_SECTION]..=v.margins[1].element {
            let mid = model.elements[el].nodes[1];
            let (inside, drive, middle, load) = (&self.inner[el], self.drives[el], self.of[mid], &self.gathered[el]);
            (near, self.p[mid], self.flow[el]) = match Coupled::at(&mut self.throats, el) {
                Some(t) => t.unfold(el, inside, drive, middle, load, near),
                None => Tree::unfold::<true>(inside, drive, middle, load, near),
            };
        }
        std::array::from_fn(|i| {
            let mut m = model.slits[i / PAIR].margins[i % PAIR];
            if model.slits[i / PAIR].cover.is_some() {
                let t = self.throats[i / PAIR].sites[i % PAIR];
                m.compressed += self.h * self.read.mean(t.compression(self));
            }
            let wall = self.slit_wall(model, m.edge);
            let p = wall.met(Throat::pressure(self, wall), self.over, model.wall_pressed[model.walls.first + wall.which]);
            let q = wall.after(p, model.pi[m.edge], model.q[m.spring])[1];
            m.volume(model, q)
        })
    }

    /** Increment the indentation by integrating the stage velocities
    of the massless Kelvin layer. The work against the external
    pressure uses that same volume. Charge the dashpot whether
    the two surfaces meet or not. */
    pub(in super::super) fn advance_cover(&self, model: &mut PassiveModel, index: usize) -> (f64, f64) {
        if model.slits[index].cover.is_none() { return (0., 0.) }
        let (mut work, mut heat) = (0., 0.);
        for (i, t) in self.throats[index].sites.iter().enumerate() {
            let m = model.slits[index].margins[i];
            let normal = model.slits[index].normal(model, m).expect("mobile cover");
            let by = model.wall_pressed[m.edge - model.fe_edges];
            let flow = t.compression(self);
            let change = self.h * self.read.mean(flow);
            let dissipated = self.h * normal.damping * self.read.square(flow);
            work -= by * change;
            heat += dissipated;
            let v = &mut model.slits[index];
            v.margins[i].compressed += change;
            let strain = v.margins[i].compressed / normal.volume;
            let c = v.cover.as_mut().expect("mobile cover");
            c.strain_max[i] = c.strain_max[i].max(strain);
            c.strain_min[i] = c.strain_min[i].min(strain);
            c.heat[i] += dissipated;
            if v.stop.pressure[i] > 0. { c.in_contact[i] += dissipated; }
        }
        (work, heat)
    }

    fn slit_wall(&self, model: &PassiveModel, edge: usize) -> &Yielding {
        let i = edge - model.fe_edges - model.walls.first;
        self.walls.get(i).filter(|wall| wall.which == i)
            .or_else(|| self.walls.iter().find(|wall| wall.which == i)).expect("moving wall in the pharynx")
    }
}

impl Throat {
    /** Only the excess speed relative to the approach contributes
    dynamic pressure. Its coefficient uses the preceding axial velocity,
    with its sign on an inward breath. */
    pub(super) fn on(tree: &Tree, model: &PassiveModel, v: &slit::Slit) -> [Self; PAIR] {
        v.margins.map(|m| {
            let wall = tree.slit_wall(model, m.edge);
            let w = wall.which;
            let [pressed, moving] = wall.holds.map(|[re, im]| Complex::new(re, im));
            let by = model.wall_pressed[model.walls.first + w];
            let b = wall.y * wall.met(Complex::ZERO, tree.over, by) - pressed * model.q[m.spring] - moving * model.pi[m.edge];
            let flowing = tree.lagged[m.element];
            let before = if flowing >= 0.0 { v.margins[0].element - 1 } else { v.margins[PAIR - 1].element + 1 };
            let mouth = model.slits.iter().find_map(|s| s.margins.get(before.wrapping_sub(s.margins[0].element)))
                .map_or(model.laid_a[before], |s| s.area).max(MIN_AREA_CM2);
            let area = m.area.max(MIN_AREA_CM2);
            let a = HALF * AMBIENT_DENSITY_CGS * flowing * (1. / (area * area) - 1. / (mouth * mouth)).max(0.) * v.depth;
            let (surface_y, surface_b) = if let Some(law) = v.normal(model, m) {
                let y = law.admittance(tree.s);
                (y, -y * tree.over * (by + law.stiffness * m.compressed))
            } else { (Complex::ZERO, Complex::ZERO) };
            Self { element: m.element, node: m.node, a, y: wall.y, b, surface_y, surface_b }
        })
    }

    fn total_y(self) -> Complex { self.y + self.surface_y }

    /** A positive reaction and inward tissue pressure are already
    in surface_b. The link between the two masses is internal. */
    fn compression(self, tree: &Tree) -> Complex {
        self.surface_b + self.surface_y * (tree.p[self.node] - tree.flow[self.element][0] * self.a)
    }

    /** The same corrected pressure for advancing the wall and for its
    damping and muscle work. */
    pub(super) fn pressure(tree: &Tree, wall: &Yielding) -> Complex {
        let p = tree.p[wall.node];
        for pair in &tree.throats {
            if let Some((i, t)) = pair.sites.iter().enumerate().find(|(_, t)| t.node == wall.node) {
                return p - tree.flow[t.element][0] * t.a + pair.applied * pair.r[i] + pair.contact[i];
            }
        }
        p
    }

    /** Eliminate W locally. The middle node now receives y a U more
    flow. In the mean-flow equation the extra pressure enters by half,
    because the two equal axial flows share it. The two off-diagonal
    terms differ when a is nonzero. */
    pub(super) fn fold(&self, inner: &Inner, loss: f64, [whole, apart]: [Complex; PAIR], middle: Complex, [on, of]: [Complex; PAIR]) -> (Gathered, [Complex; PAIR]) {
        let ya = self.total_y() * self.a;
        let plus = Complex::ONE + inner.middle[2] * ya;
        let minus = Complex::ONE - inner.middle[2] * ya;
        let p0 = inner.middle[0] * middle + inner.middle[1] * apart;
        let z = Complex::new(inner.z.re + loss, inner.z.im) + ya * (HALF * self.a) * (Complex::ONE - inner.middle[0] * self.total_y());
        let along = z.recip() * HALF;
        let through = along * (whole * TWO + (self.b + self.surface_b + self.total_y() * p0) * self.a);
        let pushed = inner.pushed[0] * middle + inner.pushed[1] * apart;
        let same = inner.shunt + minus * plus * along;
        let outward = inner.shunt - plus * plus * along;
        let inward = inner.shunt - minus * minus * along;
        let d = (on + same).recip();
        let far = d * (of + pushed + plus * through);
        let by_near = d * outward;
        (Gathered { through, along, far, by_near }, [same - inward * by_near, pushed - minus * through - inward * far])
    }

    pub(super) fn unfold(&self, inner: &Inner, [_, apart]: [Complex; PAIR], middle: Complex, g: &Gathered, near: Complex) -> (Complex, Complex, [Complex; PAIR]) {
        let far = g.far - g.by_near * near;
        let ends = near + far;
        let ya = self.total_y() * self.a;
        let mean = g.through + g.along * (near - far + inner.middle[2] * ya * ends);
        let corrected = middle + ya * mean;
        let by = |[held, own, by_ends]: [Complex; TRIPLE]| held * corrected + own * apart + by_ends * ends;
        (far, by(inner.middle), [mean, by(inner.apart)])
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn ventricular_shear_agrees_with_both_wall_and_air_equations() {
        let c = Complex::new;
        let check = |d: Complex| assert!(d.re.abs() + d.im.abs() < 1e-12, "{d:?}");
        let inner = [Inner::lay(c(1.3, 0.2), c(0.7, 0.3)), Inner::lay(c(1.1, 0.4), c(1.6, 0.1))];
        let load = [[c(0.2, 0.4), c(0.5, -0.4)], [c(0.5, 0.07), c(0.8, -0.3)]];
        let near = c(1.7, 0.6);
        let drives = [[c(0.2, 1.4), c(-0.8, 0.7)], [c(0.3, 0.1), c(0.5, -0.8)]];
        let middle = [c(1.1, 1.9), c(-0.8, 0.3)];
        let loss = [0.4, 0.1];
        for a in [0., -2., 1.5] {
            let sites = [
                Throat { element: 0, surface_y: Complex::ZERO, surface_b: Complex::ZERO, node: 1, a, y: c(0.4, 0.11), b: c(0.1, 0.02) },
                Throat { element: 1, surface_y: Complex::ZERO, surface_b: Complex::ZERO, node: 3, a: a * 0.8, y: c(0.5, 0.3), b: c(0.6, -0.2) },
            ];
            let x = c(0.06, 0.);
            let r = [1.3, -0.9];
            let mut pair = Coupled {
                sites, rates: [0.; PAIR], r, spring: c(1., -0.2), damping: 0., relative: [x, Complex::ZERO, Complex::ZERO],
                response: [Gathered::default(); PAIR], return_flow: Complex::ZERO,
                force: [Complex::ZERO; PAIR], applied: Complex::ZERO, contact: [Complex::ZERO; PAIR],
            };
            let mut g = [Gathered::default(); PAIR];
            let mut beyond = [Complex::ZERO; PAIR];
            for i in (0..PAIR).rev() {
                (g[i], beyond) = pair.fold(i, &inner[i], loss[i], drives[i], middle[i], [load[i][0] + beyond[0], load[i][1] + beyond[1]]);
            }
            let mut at = near;
            let mut relative = x;
            let mut hanging = beyond[1] - beyond[0] * near;
            for i in 0..PAIR {
                let t = sites[i];
                let (far, p, [u, _]) = pair.unfold(i, &inner[i], drives[i], middle[i], &g[i], at);
                let lift = pair.applied * r[i];
                let w = t.b + t.y * (p - u * t.a + lift);
                relative += w * r[i];
                let mid = middle[i] + t.y * (u * t.a - lift);
                let pushed = inner[i].pushed[0] * mid + inner[i].pushed[1] * drives[i][1] - inner[i].shunt * (at + far);
                check(p - inner[i].middle[0] * mid - inner[i].middle[1] * drives[i][1] - inner[i].middle[2] * (at + far));
                check((inner[i].z + c(loss[i], 0.)) * u - drives[i][0] - (at - far + w * t.a) * HALF);
                check(hanging - pushed + u);
                hanging = load[i][0] * far - load[i][1] - pushed - u;
                at = far;
            }
            check(hanging);
            check(pair.applied + pair.spring * relative);
        }
    }

    #[test]
    fn coupled_constriction_solves_the_two_flow_balances() {
        let c = Complex::new;
        let inner = Inner::lay(c(1.3, 0.2), c(0.7, 0.3));
        let (on, of, near) = (c(0.5, 0.07), c(0.8, -0.3), c(1.7, 0.6));
        let (drives, loss, middle) = ([c(0.2, 1.4), c(-0.8, 0.7)], 0.4, c(1.1, 1.9));
        let check = |diff: Complex| assert!(diff.re.abs() + diff.im.abs() < 1e-12, "{diff:?}");
        for a in [0., -2., 1.5] {
            let t = Throat { element: 0, surface_y: Complex::ZERO, surface_b: Complex::ZERO, node: 1, a, y: c(0.4, 0.11), b: c(0.1, 0.02) };
            let (g, hangs) = t.fold(&inner, loss, drives, middle, [on, of]);
            let (far, p, [u, _]) = t.unfold(&inner, drives, middle, &g, near);
            let w = t.b + t.y * (p - u * t.a);
            let pushed = inner.pushed[0] * (middle + t.y * t.a * u) + inner.pushed[1] * drives[1] - inner.shunt * (near + far);
            check((inner.z + c(loss, 0.)) * u - drives[0] - (near - far + w * t.a) * HALF);
            check(of + pushed + u - on * far);
            check(hangs[1] - hangs[0] * near - pushed + u);
            if a == 0. {
                let (reference, at) = Tree::fold::<true>(&inner, loss, drives, middle, [on, of]);
                check(g.far - reference.far);
                check(g.by_near - reference.by_near);
                check(hangs[0] - at[0]);
                check(hangs[1] - at[1]);
            }
        }
    }
}
